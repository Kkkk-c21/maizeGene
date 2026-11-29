
"""Evaluate once after a verified predictions receipt, then publish the ranked tables."""
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
import statistics

import numpy as np

from common import (LOCK, PLAN, PRED, CHECKSUM, TEST, BASELINES, MODALITIES,
                    rows, write_rows, read_json, write_json, verified_lock, sha, check, bar, values, truth)
from rank import rank_values

def tie_expected(lo,hi,k):
    return max(0,min(k,hi)-lo+1)/(hi-lo+1) if lo else 0.0

def tabulate(config, predictions, train, val, test):
    genes=[r["gene_id"] for r in predictions]
    index={g:i for i,g in enumerate(genes)}
    assert len(genes)==len(index)==config["genome_gene_count"]
    available={m:np.array([r[m+"_score"]!="" for r in predictions]) for m in BASELINES}
    scores={m:np.array([float(r[m+"_score"]) if r[m+"_score"]!="" else np.nan for r in predictions]) for m in BASELINES}
    eligible=np.array([g not in train for g in genes])
    common=eligible & np.logical_and.reduce([available[m] for m in MODALITIES])
    case_labels=[x for x in test if x["label_type"]=="maize_experimental_case"]
    tests=[x for x in test if x["label_type"]=="GWAS_weak_candidate"]
    pos_scopes=(("validation",val),("test",tests))
    metrics, details=[],[]
    for scope, mask in (("all_non_training_genes",eligible),("common_all_three_modalities",common)):
        for model in BASELINES:
            rank, first, last=rank_values(scores[model],genes,mask)
            for split, labels in pos_scopes:
                in_scope=[l for l in labels if mask[index[l["gene_id"]]]]
                ix=[index[l["gene_id"]] for l in in_scope]
                groups=defaultdict(list)
                for l,i in zip(in_scope,ix):
                    groups[l["group_id"]].append(int(rank[i]))
                mids=[(int(first[i])+int(last[i]))/2 for i in ix if rank[i]]
                for k in config["evaluation_k"]:
                    hits=sum(0<rank[i]<=k for i in ix)
                    g_hit=sum(any(0<r<=k for r in group) for group in groups.values())
                    n=len(in_scope)
                    metrics.append({
                        "trait_id":config["trait_id"],"split":split,"target_type":"GWAS_candidate_retrieval",
                        "evaluation_universe":scope,"baseline":model,"K":k,"known_GWAS_labels_total":len(labels),
                        "n_positive_labels_in_universe":n,"n_positive_labels_scored":len(mids),
                        "n_candidate_genes":int(mask.sum()),"n_candidate_genes_scored":int((rank>0).sum()),
                        "coverage_candidate_genes":float((rank>0).sum()/mask.sum()) if mask.any() else "",
                        "coverage_positive_labels":len(mids)/n if n else "",
                        "abstention_candidate_genes":float((mask.sum()-(rank>0).sum())/mask.sum()) if mask.any() else "",
                        "abstention_positive_labels":(n-len(mids))/n if n else "",
                        "hits_at_k_deterministic":int(hits),"gwas_candidate_recall_at_k":hits/n if n else "",
                        "gwas_candidate_recall_at_k_tie_expected":sum(tie_expected(first[i],last[i],k) for i in ix)/n if n else "",
                        "n_study_components":len(groups),"n_components_hit_at_k":g_hit,
                        "gwas_group_hitrate_at_k":g_hit/len(groups) if groups else "",
                        "median_midrank_scored_positive_labels":statistics.median(mids) if mids else "",
                        "expected_uniform_random_recall_at_k":min(k,int(mask.sum()))/int(mask.sum()) if mask.any() else "",
                        "uncertainty":"study components too few for stable group bootstrap",
                    })
            for split, labels in (*pos_scopes,("experimental_case",case_labels)):
                for l in labels:
                    i=index[l["gene_id"]]
                    details.append({
                        **l,"split":split,"evaluation_universe":scope,"baseline":model,
                        "prediction_status":"scored" if rank[i] else "abstained" if mask[i] else "excluded_not_common_scoring",
                        "score":predictions[i][model+"_score"] if rank[i] else "",
                        "rank":int(rank[i]) or "","first_tied_rank":int(first[i]) or "","last_tied_rank":int(last[i]) or "",
                        "midrank":(int(first[i])+int(last[i]))/2 if rank[i] else "",
                        "n_candidate_genes":int(mask.sum()),"n_candidate_genes_scored":int((rank>0).sum()),
                    })
    return metrics,details

def publish(run, config, predictions, train, val, test):
    evidence=list(rows(run/"height_trait_evidence.csv"))
    by_gene=defaultdict(list)
    ambiguous_gwas, ambiguous_lit = set(),set()
    for r in evidence:
        if r["gene_id"]:
            by_gene[r["gene_id"]].append(r)
        block=ambiguous_gwas if r["source"]=="GWAS_Atlas" else ambiguous_lit
        block.update(values(r["possible_gene_ids"])-{r["gene_id"]})
    sealed={r["gene_id"] for r in test}
    validation={r["gene_id"] for r in val}
    complete, novel=[],[]
    for r in sorted(predictions,key=lambda r:(int(r["rank"]) if r["rank"] else 10**9,r["gene_id"])):
        g=r["gene_id"]
        hits=by_gene[g]
        gwas=any(h["source"]=="GWAS_Atlas" for h in hits)
        lit=any(h["source"]=="literature" for h in hits)
        case=any(h["evidence_tier"]=="A" for h in hits)
        tag=("maize_experimental_case" if case else "GWAS_weak_candidate" if any(h["evidence_tier"]=="B" for h in hits)
             else "recorded_candidate_or_literature_mention" if hits else
             "ambiguous_source_gene_candidate" if g in ambiguous_gwas|ambiguous_lit else "no_recorded_height_evidence")
        published={
            **r,"known_GWAS_candidate":gwas,"known_literature_evidence":lit,"evidence_status":tag,
            "ambiguous_GWAS_mapping_candidate":g in ambiguous_gwas,"ambiguous_literature_mapping_candidate":g in ambiguous_lit,
            "used_as_training_seed":g in train,"validation_gene":g in validation,"sealed_evaluation_gene":g in sealed,
            "height_evidence_record_ids":bar(h["evidence_id"] for h in hits),
            "height_evidence_paper_ids":bar(h["paper_id"] for h in hits),
        }
        complete.append(published)
        if tag=="no_recorded_height_evidence" and g not in train|validation|sealed and r["prediction_status"]=="scored":
            novel.append({"novel_rank":len(novel)+1,**published})
    assert all(not truth(r["known_GWAS_candidate"]) and not truth(r["known_literature_evidence"]) and r["gene_id"] not in sealed|train for r in novel)
    write_rows(run/"height_predictions_all_genes.csv",complete)
    write_rows(run/"height_novel_candidates.csv",novel)
    return complete,novel

def display(num):
    return "NA" if num=="" else f"{num:.4f}"

def report(run, config, metrics, details, complete, novel, receipt):
    summary=read_json(run/"height_input_manifest.json")["counts"]
    study=list(rows(run/"height_study_group_audit.csv"))
    p=summary["partition_genes"]
    counts={m:sum(bool(r[m+"_score"]) for r in complete) for m in (*MODALITIES,"fusion")}
    no_score=len(complete)-counts["fusion"]
    selected=[m for m in metrics if m["K"]==100]
    by={(m["split"],m["evaluation_universe"],m["baseline"],m["K"]):m for m in metrics}
    full_test=[m for m in selected if m["split"]=="test" and m["evaluation_universe"]=="all_non_training_genes"]
    common_test=[m for m in selected if m["split"]=="test" and m["evaluation_universe"]=="common_all_three_modalities"]
    fusion_test=next(m for m in full_test if m["baseline"]=="fusion")
    fusion_k=[by["test","all_non_training_genes","fusion",k]["hits_at_k_deterministic"] for k in config["evaluation_k"]]
    best_median=min((m for m in full_test if m["baseline"] in MODALITIES and m["median_midrank_scored_positive_labels"]!=""),
                   key=lambda m:m["median_midrank_scored_positive_labels"],default=None)
    best_common=min((m for m in common_test if m["baseline"] in MODALITIES and m["median_midrank_scored_positive_labels"]!=""),
                   key=lambda m:m["median_midrank_scored_positive_labels"],default=None)
    case_rows=[r for r in details if r["split"]=="experimental_case" and r["evaluation_universe"]=="all_non_training_genes" and r["baseline"]=="fusion"]
    case_lines=[]
    for r in case_rows:
        rank=f"{r['rank']}（同分区间 {r['first_tied_rank']}–{r['last_tied_rank']}）" if r["rank"] else "弃权"
        case_lines.append(f"- {r['case_symbol']} · {r['gene_id']} · 融合排名 {rank}。 [玉米原始实验]({r['case_source']})")
    cohort_lines=[f"- PMID {r['pmid']} · {r['cohort_description']} · 宽候选 {r['raw_mapped_genes']}，优先 {r['original_priority_genes']}，准入 {r['eligible_weak_genes']}。 {r['review_note']} [原文]({r['primary_source']})" for r in study]
    table=[]
    for split in ("validation","test"):
        for scope in ("all_non_training_genes","common_all_three_modalities"):
            for m in BASELINES:
                r=by[split,scope,m,100]
                top="/".join(str(by[split,scope,m,k]["hits_at_k_deterministic"]) for k in config["evaluation_k"])
                recall="/".join(display(by[split,scope,m,k]["gwas_candidate_recall_at_k"]) for k in config["evaluation_k"])
                hr="/".join(display(by[split,scope,m,k]["gwas_group_hitrate_at_k"]) for k in config["evaluation_k"])
                table.append(f"| {split} | {scope} | {m} | {r['n_positive_labels_scored']}/{r['n_positive_labels_in_universe']} | {r['n_candidate_genes_scored']:,}/{r['n_candidate_genes']:,} | {top} | {recall} | {hr} | {r['median_midrank_scored_positive_labels']} |")
    best_text=(f"在完整留出集合中，可评分正例的中位排名最低的单模态为 **{best_median['baseline']}**（{best_median['median_midrank_scored_positive_labels']}）。" if best_median else "")
    best_text+=(f"共同可评分集合中单模态最低中位排名为 **{best_common['baseline']}**（{best_common['median_midrank_scored_positive_labels']}）。" if best_common else "")
    best_text+="中位数是描述性比较，完整集合中的可评分分母可能不同。各模态保持等权配置。"
    no_evidence_abstained=sum(r["evidence_status"]=="no_recorded_height_evidence" and r["prediction_status"]!="scored" for r in complete)
    lines=[
        "# MaizeGene-Trait Similarity Ranker v0.1",
        "",
        "## 入组与留出",
        "",
        f"重读本地 GWAS 快照并核对压缩文件和审计表 SHA256。株高共有 {summary['atlas_raw_height_rows']:,} 条源位置记录，来自 {summary['atlas_height_pmids_all_locus_records']} 篇论文。{summary['atlas_mapped_candidate_genes']} 个有唯一映射的宽候选来自 {summary['mapped_candidate_papers']} 篇论文、{summary['atlas_candidate_study_ids']} 个有映射记录的 StudyId，与已有同主题基因对重叠 {summary['atlas_mapped_candidate_genes']-summary['atlas_candidates_without_old_pair']} 个。",
        f"原审计优先层为 {summary['atlas_original_single_intragenic_priority_genes']} 个基因。锁定的 B 级弱候选为 {summary['eligible_weak_genes']} 个，来自 {summary['eligible_weak_papers']} 篇论文、{summary['eligible_source_components']} 个保守来源组。要求报告单一基因、坐标双向确认落入基因体及 P 值有效。P 值保留各研究原口径。苗期低磷群体与候选提名来源存在特征依赖风险的 GEM 研究进入证据保留层。",
        f"训练 **{p['train']}**，验证 **{p['validation']}**，GWAS 测试 **{p['test']}**，单独封存的玉米功能案例 **{p['functional_case']}**。GWAS 测试预先指定来源明确的 Shoepeg 群体。验证组按最接近 15% 的整组组合选取，其余为训练。三个集合的基因 ID 互斥。重复报告基因、共享精确位点和疑似复用群体均参与来源组连通合并。",
        f"宽候选论文有 {summary['reported_panel_collections']} 个已报告群体集合和 {summary['provisional_components_all_mapped_papers']} 个保守来源组。{summary['repeat_genes_multi_paper']} 个基因跨 PMID 重复。完全独立的群体数量不可确认。统一 LD 区块数不可确定。队列整体分配和精确位置去重只能部分防止泄漏。原论文的 LD 窗口、局部验证或 QTL 不能自动转换为跨研究可比较区块。",
        "",
        *cohort_lines,
        "",
        "## 冻结预测与评价",
        "",
        f"冻结预测 SHA256 为 {receipt[PRED]}。评价进程核对预测收据、配置、输入及划分锁后，才打开本轮封存标签。评分进程只读取特征和训练种子 ID。主模型按可评分模态等权，均值使用最多 5 个可比较种子。零相似度在适用模态中保留，无可比较模态时弃权。模型评分表示相似性。",
        "评价从共同候选全集移除训练种子。全体候选口径中，弃权基因在分母中保留，且无法成为前 K 命中。共同覆盖口径限制到三模态均可评分的基因。相同分数按基因 ID 确定展示顺序，另报告同分组均匀排列期望 Recall；中位排名使用同分中位名次。HitRate 指至少找回一个基因的来源组比例。研究组不足以估计稳定的组级区间。",
        "",
        "| 集合 | 候选范围 | 方法 | 已知候选可评分/分母 | 可评分/候选全集 | 命中 @20/50/100 | Recall @20/50/100 | 组 HitRate @20/50/100 | 可评分中位排名 |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|",
        *table,
        "",
        f"全体候选口径下，融合找回 **{fusion_k[0]} / {fusion_k[1]} / {fusion_k[2]}** 个测试 GWAS 候选（K=20/50/100，分母 {p['test']}，可评分 {fusion_test['n_positive_labels_scored']}）。{best_text}",
        "",
        "## 独立于种子的玉米功能实验案例",
        "",
        *case_lines,
        "",
        "只报告这几个单基因案例。候选找回评价的标签是原研究的 GWAS 基因候选，未标注基因保持未标注。",
        "",
        "## 全基因组与探索性候选",
        "",
        f"覆盖 {len(complete):,} 个基因。Domain {counts['domain']:,}，Ortholog {counts['ortholog']:,}，Pan {counts['pan']:,}，融合 {counts['fusion']:,}，弃权 {no_score:,}（{no_score/len(complete):.2%}）。稻麦同源输入为 Ensembl Compara 冻结统计，高粱和拟南芥矩阵缺失。Pan 模态用分组和模型成员数量，当前快照缺少可验证的材料级映射。",
        f"无已收录株高证据且可评分的探索性候选为 **{len(novel):,}** 个。另有 {no_evidence_abstained:,} 个无已收录证据的基因弃权。筛选排除宽口径 GWAS、已映射文献记录、审计映射备选、训练和全部留出基因。最高的五条如下，同分区间可用于判断排名分辨率。",
        "",
        *[f"- {r['gene_id']} · 融合 {r['fusion_score']} · 全基因组排名 {r['rank']}（同分 {r['fusion_tie_first_rank']}–{r['fusion_tie_last_rank']}） · {r['feature_coverage']}" for r in novel[:5]],
        "",
        "现有群体隔离与功能样本仍不足以支持监督训练或独立生物学准确率估计。",
    ]
    with (run/"height_model_report.md").open("x",encoding="utf-8",newline="\n") as f:
        f.write("\n".join(lines)+"\n")

def evaluate(run):
    lock=verified_lock(run)
    marker=run/"evaluation_started.json"
    if marker.exists():
        raise FileExistsError("This run was already opened by the evaluator")
    expected={name:code for code,name in (l.split() for l in (run/CHECKSUM).read_text(encoding="ascii").splitlines())}
    assert set(expected)=={PRED,LOCK,"height_feature_coverage.csv"}
    for name,digest in expected.items():
        check(run/name,digest)
    for name,digest in lock["evidence_release_files"].items():
        check(run/name,digest)
    plan=read_json(run/PLAN)
    predictions=list(rows(run/PRED))
    train=set(plan["train_gene_ids"])
    assert len(predictions)==plan["config"]["genome_gene_count"]
    assert {r["gene_id"] for r in predictions if truth(r["training_seed_self_excluded"])} == train
    write_json(marker,{"opened_after_predictions_verified_utc":datetime.now(timezone.utc).isoformat(),"prediction_receipt":expected})
    check(run/TEST,lock["sealed_labels_sha256"])
    check(run/"validation_labels.csv",lock["validation_labels_sha256"])
    test=list(rows(run/TEST))
    val=list(rows(run/"validation_labels.csv"))
    val_ids={r["gene_id"] for r in val}
    test_ids={r["gene_id"] for r in test}
    assert not (train & val_ids or train & test_ids or val_ids & test_ids)
    assert len(test_ids)==len(test) and len(val_ids)==len(val)
    metrics,details=tabulate(plan["config"],predictions,train,val,test)
    write_rows(run/"height_validation_metrics.csv",metrics)
    write_rows(run/"height_heldout_gene_ranks.csv",details)
    complete,novel=publish(run,plan["config"],predictions,train,val,test)
    report(run,plan["config"],metrics,details,complete,novel,expected)
    files=("height_validation_metrics.csv","height_heldout_gene_ranks.csv","height_predictions_all_genes.csv",
           "height_novel_candidates.csv","height_model_report.md")
    write_json(run/"evaluation_receipt.json",{"completed_utc":datetime.now(timezone.utc).isoformat(),
               "prediction_sha256":expected[PRED],"sealed_labels_sha256":lock["sealed_labels_sha256"],
               "outputs_sha256":{f:sha(run/f) for f in files}})
    print(f"Evaluated frozen ranks. Genome {len(complete)}. Novel scored {len(novel)}.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run",type=Path,required=True)
    evaluate(p.parse_args().run.resolve())
