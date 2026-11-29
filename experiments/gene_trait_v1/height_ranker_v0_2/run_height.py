
"""Run the frozen-input v0.2 height example without opening old held-out labels."""
import argparse
from collections import Counter
from datetime import datetime, timezone
import csv
import hashlib
import json
from pathlib import Path
import platform
import numpy as np
import pyarrow
import scipy

from ranker import MODALITIES, PATTERNS, rank_genes

HERE=Path(__file__).resolve().parent
FILES=("height_predictions_v0_2.csv","height_novel_candidates_v0_2.csv",
       "coverage_group_summary.csv","modality_score_comparison.csv","v0_2_model_report.md","v0_2_run_manifest.json")
TRAIT="PPTO:0000126"

def j(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))

def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        yield from csv.DictReader(f)

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def check(path,digest):
    if sha(path)!=digest:
        raise ValueError(f"Checksum mismatch: {path}")

def write_rows(path, data):
    it=iter(data)
    first=next(it)
    with path.open("x",encoding="utf-8-sig",newline="") as f:
        out=csv.DictWriter(f,fieldnames=list(first),lineterminator="\n")
        out.writeheader()
        out.writerow(first)
        out.writerows(it)

def truth(s):
    return s=="True"

def ordered(rs,field):
    return sorted((r for r in rs if r[field] is not None),key=lambda r:(-r[field],r["gene_id"]))

def quantile(xs):
    return {k:float(v) for k,v in zip(("min","p25","median","p75","p99","max"),
        np.quantile(xs,[0,.25,.5,.75,.99,1]))} if xs else {k:None for k in ("min","p25","median","p75","p99","max")}

def top_tie_count(rs, field):
    if len(rs)<100:
        return 0
    boundary=rs[99][field]
    return sum(r[field]==boundary for r in rs)

def order_check(rs,field,rank_field):
    valid=ordered(rs,field)
    assert [r[rank_field] for r in valid]==list(range(1,len(valid)+1))
    assert all((r[rank_field] is None)==(r[field] is None) for r in rs)
    assert all(0<=r[field]<=1 and np.isfinite(r[field]) for r in valid)

def inherited_inputs(prior):
    lock=j(prior/"final_test_lock.json")
    receipt=j(prior/"evaluation_receipt.json")
    baseline={
        **lock["code"],
        "frozen_rank_request.json":lock["run_files"]["frozen_rank_request.json"],
        "split_manifest.csv":lock["run_files"]["split_manifest.csv"],
        "height_input_manifest.json":lock["run_files"]["height_input_manifest.json"],
        "height_seed_genes.csv":lock["evidence_release_files"]["height_seed_genes.csv"],
        "height_trait_evidence.csv":lock["evidence_release_files"]["height_trait_evidence.csv"],
        "height_predictions_all_genes.csv":receipt["outputs_sha256"]["height_predictions_all_genes.csv"],
        "predictions_before_evaluation.csv":receipt["prediction_sha256"],
    }
    for file,digest in baseline.items():
        check(prior/file,digest)
    request=j(prior/"frozen_rank_request.json")
    config=j(HERE/"ranker_config.json")
    feature_path=Path(request["feature_matrix"]["path"])
    check(feature_path,request["feature_matrix"]["sha256"])
    prior_input_manifest=j(prior/"height_input_manifest.json")
    feature_provenance=prior_input_manifest["model_feature_source"]
    split=list(rows(prior/"split_manifest.csv"))
    seeds={r["gene_id"] for r in split if r["partition"]=="train"}
    validation={r["gene_id"] for r in split if r["partition"]=="validation"}
    if seeds!=set(request["train_gene_ids"]) or len(seeds)!=29:
        raise ValueError("Training seed IDs differ from the prior frozen request")
    return lock,baseline,request,config,feature_path,feature_provenance,seeds,validation

def quarantine_and_annotations(path,validation):
    # The published boolean is consumed only for quarantine/novelty exclusion.
    # No held-out rows or scores are used to design, fit or evaluate the rule.
    keep=("evidence_status","height_evidence_record_ids","height_evidence_paper_ids",
          "known_GWAS_candidate","known_literature_evidence","ambiguous_GWAS_mapping_candidate",
          "ambiguous_literature_mapping_candidate","used_as_training_seed","validation_gene","sealed_evaluation_gene")
    public={r["gene_id"]:{k:r[k] for k in keep} for r in rows(path)}
    old_heldout={g for g,r in public.items() if truth(r["sealed_evaluation_gene"])}
    assert validation=={g for g,r in public.items() if truth(r["validation_gene"])}
    assert len(old_heldout)==9
    return public,validation|old_heldout

def annotate(predictions,public,reference,prior):
    assert set(public)=={r["gene_id"] for r in predictions}
    reference=set(reference)
    novel_counter=Counter()
    novel=[]
    for row in predictions:
        g=row["gene_id"]
        data=public[g]
        assert truth(data["used_as_training_seed"])==row["training_seed"]
        any_report=any(truth(data[x]) for x in (
            "known_GWAS_candidate","known_literature_evidence","ambiguous_GWAS_mapping_candidate",
            "ambiguous_literature_mapping_candidate","validation_gene","sealed_evaluation_gene"))
        no_evidence=data["evidence_status"]=="no_recorded_height_evidence" and not any_report and not row["training_seed"]
        row.update({
            "evidence_status":data["evidence_status"],
            "development_reference_member":g in reference,
            "prediction_category":"unrecorded_exploratory_candidate" if no_evidence else "existing_evidence_or_quarantined",
            "known_gwas_candidate":truth(data["known_GWAS_candidate"]),
            "known_literature_evidence":truth(data["known_literature_evidence"]),
            "ambiguous_gwas_mapping_candidate":truth(data["ambiguous_GWAS_mapping_candidate"]),
            "ambiguous_literature_mapping_candidate":truth(data["ambiguous_literature_mapping_candidate"]),
            "prior_evaluation_excluded_from_development":truth(data["validation_gene"]) or truth(data["sealed_evaluation_gene"]),
            "evidence_record_ids":data["height_evidence_record_ids"],
            "evidence_paper_ids":data["height_evidence_paper_ids"],
            "evidence_source":str(prior/"height_trait_evidence.csv"),
            "feature_source":"v0_2_run_manifest.json#feature_matrix",
        })
        if no_evidence and row["rank"] is not None:
            novel_counter[row["coverage_group"]]+=1
            novel.append({"novel_rank_within_coverage_group":novel_counter[row["coverage_group"]],**row})
    return novel

def diagnostic(predictions, reference_genes, novel):
    for m in MODALITIES:
        order_check(predictions,m+"_score",m+"_rank")
        ref=ordered(predictions,m+"_score")
        p=[r[m+"_percentile"] for r in ref]
        assert all(v is not None and np.isfinite(v) and 0<=v<=1 for v in p)
        assert all(a>=b for a,b in zip(p,p[1:]))
    for g in PATTERNS:
        order_check([r for r in predictions if r["coverage_group"]==g],"score","rank")
    ref=set(reference_genes)
    dev=[r for r in predictions if r["gene_id"] in ref]
    assert len(dev)==len(ref)
    # Comparison diagnostic only. This list never becomes a published candidate rank.
    legacy=[]
    for r in dev:
        values=[r[m+"_score"] for m in MODALITIES if r[m+"_score"] is not None]
        if values:
            legacy.append({**r,"legacy_raw_mean":round(float(np.mean(values)),12)})
    legacy_top=Counter(r["coverage_group"] for r in ordered(legacy,"legacy_raw_mean")[:100])
    coverage, modality=[],[]
    for g in PATTERNS:
        all_g=[r for r in predictions if r["coverage_group"]==g]
        dev_g=[r for r in dev if r["coverage_group"]==g]
        top=ordered(dev_g,"score")[:100]
        coverage.append({
            "trait_id":TRAIT,"analysis_scope":"unlabeled_development_reference_for_diagnostics",
            "coverage_group":g,"n_modalities":0 if g=="none" else len(g.split("|")),
            "all_genes":len(all_g),"scored_all_genes":sum(r["rank"] is not None for r in all_g),
            "abstained_all_genes":sum(r["prediction_status"]=="abstained_no_comparable_features" for r in all_g),
            "insufficient_reference_all_genes":sum(r["prediction_status"]=="insufficient_reference" for r in all_g),
            "scored_novel_genes":sum(r["coverage_group"]==g for r in novel),
            "development_genes":len(dev_g),"development_scored_genes":sum(r["score"] is not None for r in dev_g),
            **{"development_score_"+k:v for k,v in quantile([r["score"] for r in dev_g if r["score"] is not None]).items()},
            "development_top100_within_group_count":len(top),
            "development_top100_within_group_composition":g if top else "",
            "development_top100_cutoff_tie_count":top_tie_count(ordered(dev_g,"score"),"score"),
            "legacy_pooled_top100_development_count":legacy_top[g],
        })
    # Global single-modality diagnostics are valid within their named modality.
    for scope, rr in (("development_all",dev), *((g,[r for r in dev if r["coverage_group"]==g]) for g in PATTERNS)):
        methods=MODALITIES if scope=="development_all" else (*MODALITIES,"fusion")
        for m in methods:
            field="score" if m=="fusion" else m+"_score"
            vals=ordered(rr,field)
            if m=="fusion":
                transformed=vals
                transformed_field="score"
            else:
                transformed_field=m+"_percentile"
                transformed=ordered(rr,transformed_field)
            top=Counter(r["coverage_group"] for r in vals[:100])
            raw_values=[r[field] for r in vals]
            transformed_values=[r[transformed_field] for r in transformed]
            modality.append({
                "trait_id":TRAIT,"scope":scope,"method":m,"development_genes":len(rr),
                "n_raw_or_fusion_scored":len(vals),"n_missing_raw_or_fusion":len(rr)-len(vals),
                "n_transformed_scored":len(transformed),"n_zeros":sum(v==0 for v in raw_values),
                "raw_or_fusion_largest_tie":max(Counter(raw_values).values(),default=0),
                "transformed_largest_tie":max(Counter(transformed_values).values(),default=0),
                "top100_boundary_tie":top_tie_count(vals,field),
                "top100_composition":";".join(f"{g}:{top[g]}" for g in PATTERNS if top[g]),
                **{"raw_or_fusion_"+k:v for k,v in quantile(raw_values).items()},
                **{"transformed_"+k:v for k,v in quantile(transformed_values).items()},
            })
    return coverage,modality,legacy_top

def report(path,group_rows,modal_rows,reference_stats,legacy,independent_queue,counts):
    table=["| 覆盖模式 | 全部基因 | 可评分 | 无记录候选 | 开发组内 Top 100 | 旧规则混排 Top 100 |",
           "|---|---:|---:|---:|---:|---:|"]
    table.extend(f"| {r['coverage_group'].replace('|',' + ')} | {r['all_genes']:,} | {r['scored_all_genes']:,} | "
                 f"{r['scored_novel_genes']:,} | {r['development_top100_within_group_count']:,} | {r['legacy_pooled_top100_development_count']:,} |" for r in group_rows)
    refs="、".join(f"{m} {reference_stats[m]['n_scored']:,}" for m in MODALITIES)
    diagnostics=[r for r in modal_rows if r["scope"]=="development_all"]
    coverage_text="、".join(f"{r['method']} {r['n_raw_or_fusion_scored']:,}" for r in diagnostics)
    ties="、".join(f"{r['method']} {r['raw_or_fusion_largest_tie']:,}" for r in diagnostics)
    old_top="、".join(f"{g.replace('|',' + ')} {n}" for g,n in legacy.items())
    content=[
        "# 株高排序 v0.2",
        "",
        f"运行完成，覆盖 **{counts['genome_genes']:,}** 个 B73 v5 基因。可评分 **{counts['scored_genes']:,}**，弃权 **{counts['abstained_genes']:,}**，无已收录明确或歧义证据且可评分的探索候选 **{counts['novel_scored_genes']:,}**。只发布覆盖组内排名。",
        "",
        "## 冻结规则与开发诊断",
        "",
        "复用 v0.1 三模态、29 个种子和自排除的 Top 5。Domain 用 Jaccard，Ortholog 用稻麦分物种余弦，Pan 用分组 Jaccard 和成员数比例。每模态用相同的无标签参考基因范围拟合经验分布，百分位为低于该分数的个数加同分个数的一半，再除以参考样本数。",
        f"参考背景 {counts['reference_genes']:,} 个。排除 29 个训练种子、4 个旧验证基因和 9 个已揭示留出基因。实际有可比较分数的参考计数为 {refs}。训练数据只用于提供相似性种子。旧留出标记只用于隔离和候选去除。",
        "等权平均仅用于覆盖模式完全相同的基因。缺失得分留空。不同覆盖模式间尚无科学可比的统一排名。相同分数保留同分区间，表中以 gene ID 稳定展示。发布时保留各模态独立排名和支持种子。",
        f"开发背景可评分数为 {coverage_text}。原始最大同分组为 {ties}，同分中点转换保留真实同分。排查未发现非有限输出值、分数与排名方向不一致或隐藏的缺失补零。全基因组无可比较模态的行以空分及弃权显式记录。",
        f"在同一开发背景复算旧规则，混合覆盖的前 100 个为 {old_top}。v0.2 的单模态和多模态各有自己的候选榜，单模态高分无法挤占其他覆盖组的名次。这是排序结构修复。",
        "",
        *table,
        "",
        "## 验证边界",
        "",
        f"**探索性排序版本。** 现有 v0.1 弱标签分组和来源审计中，没有经确认的全新独立株高测试集合。旧种子表中未进入任何评分分组的记录为 C/U 级（{independent_queue['C']} / {independent_queue['U']}）。本次未重开旧封存标签或对已揭示基因计算新性能。Sekhon 表达未参与。",
        "下一步应先确认一个新的、未用于开发且群体和 LD 可审查的株高来源，独立锁定其基因和标签。冻结当前评分规则，再在预先定义的相同覆盖集合内报告候选找回和弃权。",
        "",
    ]
    with path.open("x",encoding="utf-8",newline="\n") as f:
        f.write("\n".join(content))

def run(prior,out):
    prior=prior.resolve()
    out=out.resolve()
    if out==prior or prior in out.parents:
        raise ValueError("Output cannot be inside the frozen v0.1 directory")
    if any((out/f).exists() for f in FILES):
        raise FileExistsError("Use a fresh output directory to preserve an existing run")
    lock,baseline,request,config,feature_path,feature_provenance,seeds,validation=inherited_inputs(prior)
    public,quarantine=quarantine_and_annotations(prior/"height_predictions_all_genes.csv",validation)
    assert not seeds & quarantine
    runtime={**config,"reference_exclude_gene_ids":quarantine}
    result=rank_genes(TRAIT,seeds,feature_path,runtime)
    predictions=result.predictions
    assert len(predictions)==request["config"]["genome_gene_count"]==44303
    assert not (set(result.reference_gene_ids)&(seeds|quarantine))
    assert len(result.reference_gene_ids)==len(predictions)-len(seeds|quarantine)
    novel=annotate(predictions,public,result.reference_gene_ids,prior)
    coverage,mods,legacy=diagnostic(predictions,result.reference_gene_ids,novel)
    evidence_only=Counter(r["seed_tier"] for r in rows(prior/"height_seed_genes.csv") if r["partition"]=="evidence_only")
    assert set(evidence_only)<={"C","U"}
    for r in novel:
        assert r["score"] is not None and not r["training_seed"] and not r["prior_evaluation_excluded_from_development"]
    counts={"genome_genes":len(predictions), "scored_genes":sum(r["rank"] is not None for r in predictions),
            "abstained_genes":sum(r["prediction_status"]=="abstained_no_comparable_features" for r in predictions),
            "insufficient_reference_genes":sum(r["prediction_status"]=="insufficient_reference" for r in predictions),
            "novel_scored_genes":len(novel), "reference_genes":len(result.reference_gene_ids)}
    out.mkdir(parents=True,exist_ok=True)
    write_rows(out/FILES[0],predictions)
    write_rows(out/FILES[1],novel)
    write_rows(out/FILES[2],coverage)
    write_rows(out/FILES[3],mods)
    report(out/FILES[4],coverage,mods,result.reference,legacy,evidence_only,counts)
    for name,digest in baseline.items():
        check(prior/name,digest)
    check(feature_path,request["feature_matrix"]["sha256"])
    manifest={
        "model_version":config["model_version"], "trait_id":TRAIT, "status":"exploratory_no_new_independent_test",
        "created_utc":datetime.now(timezone.utc).isoformat(),"config":config,
        "code_and_config_sha256":{name:sha(HERE/name) for name in ("ranker.py","run_height.py","ranker_config.json")},
        "runtime":{"python":platform.python_version(),"numpy":np.__version__,"pyarrow":pyarrow.__version__,"scipy":scipy.__version__},
        "feature_matrix":request["feature_matrix"],"feature_provenance":feature_provenance,
        "prior_run":str(prior), "prior_files_verified_unchanged_sha256":baseline,
        "prior_sealed_label_declared_sha256_not_read":lock["sealed_labels_sha256"],
        "train_gene_ids":sorted(seeds),"prior_evaluation_quarantined_count":len(quarantine),
        "reference_gene_ids_sha256":hashlib.sha256("\n".join(result.reference_gene_ids).encode()).hexdigest(),
        "reference_distribution":result.reference,"summary":counts,
        "independent_test_eligible_confirmed":False,
        "output_sha256":{f:sha(out/f) for f in FILES[:-1]},
    }
    with (out/FILES[5]).open("x",encoding="utf-8",newline="\n") as f:
        json.dump(manifest,f,indent=2,ensure_ascii=False,sort_keys=True)
        f.write("\n")
    print(counts)
    print("Legacy pooled top 100, development only:",dict(legacy))
    print("Coverage:",{r["coverage_group"]:r["all_genes"] for r in coverage})

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prior-run",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    run(args.prior_run,args.output)
