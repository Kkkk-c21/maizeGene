"""Rank a supplied trait, or reproduce height v0.2 and run flowering LOPO."""

import argparse
import hashlib
import platform
from collections import Counter, defaultdict
from pathlib import Path

import numpy
import pyarrow
import scipy

from trait_ranker import MODALITIES, STRATA, TraitRanker, read_csv, read_json, sha256, write_csv, write_json


HERE = Path(__file__).resolve().parent
CONFIG = HERE / "ranker_config.json"
METHODS = ("random", *MODALITIES, "fusion")


def hashes(paths):
    return {str(path): sha256(path) for path in paths}


def make_output(output, model):
    output = output.resolve()
    frozen = [model.trait_root / part for part in (
        "height_ranker_v0_1", "height_ranker_v0_2", "multi_trait_v0_3", "flowering_readiness_v0_1")]
    frozen.append(model.project / "experiments/gene_function_v1")
    if any(output == path or path in output.parents for path in frozen):
        raise ValueError("Use a fresh output directory outside frozen assets")
    output.mkdir(parents=True, exist_ok=False)
    return output


def identity_check(model, seed_rows):
    """Verify the audited legacy crosswalk; the kernel accepts only canonical IDs."""
    xref_path = model.project / "data/maizegdb/relationships/edges_gene_xref.csv"
    legacy = {row["original_gene_id"] for row in seed_rows}
    mapped = defaultdict(set)
    for row in read_csv(xref_path):
        raw = row["end_id"].split(":", 1)[-1]
        if raw in legacy and row["type"] == "HAS_B73_VERSION_XREF" and row["start_id"] in model.position:
            mapped[raw].add(row["start_id"])
    for row in seed_rows:
        raw, gene = row["original_gene_id"], row["gene_id"]
        if raw != gene and mapped[raw] != {gene}:
            raise ValueError(f"Historical ID does not resolve uniquely to its audited seed: {raw}")
    return xref_path


def flower_inputs(model):
    audit = model.trait_root / "flowering_readiness_v0_1"
    source = audit / "flowering_seed_review.csv"
    atlas = model.trait_root / "external_gwas_audit/gwas_gene_mapping_audit.csv"
    audit_manifest = audit / "input_manifest.json"
    audit_checksums = audit / "SHA256SUMS.txt"
    declared = {name: digest for digest, name in
                (line.split("  ", 1) for line in audit_checksums.read_text(encoding="utf-8").splitlines())}
    if sha256(source) != declared[source.name] or sha256(audit_manifest) != declared[audit_manifest.name]:
        raise ValueError("Flowering audit checksum mismatch")
    if sha256(atlas) != read_json(audit_manifest)["inputs"]["atlas_audit"]["sha256"]:
        raise ValueError("GWAS annotation table differs from the audited snapshot")
    labels, evidence = [], defaultdict(set)
    for row in read_csv(source):
        gene = row["b73_v5_gene_id"]
        if row["evidence_class"] == "strict_functional_positive":
            if row["mapping_status"] != "unique" or not row["endpoint"] or not row["original_source"]:
                raise ValueError(f"Incomplete seed evidence for {gene}")
            labels.append({
                "gene_id": gene, "symbol": row["symbol"], "original_gene_id": row["original_gene_id"],
                "endpoint": row["endpoint"], "effect_direction": row["effect_direction"],
                "pmid": row["original_pmid"], "doi": row["original_doi"], "source": row["original_source"],
                "experiment_context": row["primary_experiment_and_context"],
                "historical_training_member": row["original_inm_training_membership"],
            })
        elif row["evidence_class"] == "needs_review":
            for candidate in set(row["mapping_candidates"].split(";")) | {gene}:
                if candidate in model.position:
                    evidence[candidate].add("flowering_evidence_pending_review")
    for row in read_csv(atlas):
        if row["trait_accession"] != "PPTO:0000155":
            continue
        gene = row["b73_v5_gene_id"]
        if gene in model.position:
            evidence[gene].add("gwas_priority_association" if row["single_gene_intragenic_priority_candidate"] == "True"
                               else "gwas_other_association")
        for candidate in row["candidate_b73_v5_gene_ids"].split(";"):
            if candidate in model.position and candidate != gene:
                evidence[candidate].add("gwas_mapping_pending_review")
    seeds = model.validate_genes((row["gene_id"] for row in labels), "flowering seeds")
    if len(seeds) != 10:
        raise ValueError("Expected the ten audited strict flowering positives")
    xref = identity_check(model, labels)
    return labels, seeds, evidence, [source, audit_manifest, audit_checksums, atlas, xref]


def annotate(model, trait, result, seed_rows, other_evidence):
    seed_index = {row["gene_id"]: row for row in seed_rows}
    for row in result.predictions:
        gene = row["gene_id"]
        supporting = (seed_index[g] for g in row["supporting_seed_genes"].split("|") if g)
        seed = seed_index.get(gene)
        status = "verified_positive_seed" if seed else "|".join(sorted(other_evidence.get(gene, ())))
        yield {
            **row, "evidence_status": status or "no_record_in_audited_inputs",
            "trait_name": trait["name"],
            "seed_endpoint_if_known": seed.get("endpoint", "") if seed else "",
            "supporting_seed_reference_ids": "|".join(sorted({
                f"PMID:{s['pmid']}" if s.get("pmid") else s.get("doi") or s["source"]
                for s in supporting
            })),
            "feature_provenance_ref": "input_manifest.json#feature_provenance",
            "seed_evidence_ref": "seed_evidence.csv",
            **model.support(row),
        }


def reproduce_height(model, trait, output):
    frozen = model.trait_root / "height_ranker_v0_2"
    path = frozen / "height_predictions_v0_2.csv"
    manifest = model.height_manifest
    if sha256(path) != manifest["output_sha256"][path.name]:
        raise ValueError("Frozen height predictions fail checksum")
    public = list(read_csv(path))
    expected_order = [row["gene_id"] for row in public]
    seeds = model.validate_genes(manifest["train_gene_ids"], "height seeds")
    if len(seeds) != 29:
        raise ValueError("Expected 29 frozen height seeds")
    if set(seeds) != {r["gene_id"] for r in public if r["training_seed"] == "True"}:
        raise ValueError("Frozen height seed list disagrees with released predictions")
    excluded = {r["gene_id"] for r in public if r["development_reference_member"] == "False"} - set(seeds)
    result = model.rank(trait, seeds, excluded)
    ref_digest = hashlib.sha256("\n".join(result.reference_gene_ids).encode()).hexdigest()
    if ref_digest != manifest["reference_gene_ids_sha256"]:
        raise ValueError("Height reference population differs from v0.2")
    regenerated = result.predictions
    if [r["gene_id"] for r in regenerated] != expected_order:
        raise ValueError("Height ordering differs from v0.2")
    fields = tuple(field for field in regenerated[0] if field != "evidence_status")
    for new, old in zip(regenerated, public):
        mismatch = [f for f in fields if ("" if new[f] is None else str(new[f])) != old[f]]
        if mismatch:
            raise ValueError(f"Height parity failed for {new['gene_id']}: {mismatch}")
    scored = sum(row["rank"] is not None for row in regenerated)
    (output / "height_reproduction_report.md").write_text(
        f"# 株高 v0.2 复现\n\n"
        f"冻结版的 {len(seeds)} 个种子与 {len(result.reference_gene_ids):,} 个百分位参考基因完全一致。"
        f"{len(public):,} 个基因的顺序和 {len(fields)} 个排序字段逐行一致，"
        f"其中 {scored:,} 个有融合排名，{len(public)-scored:,} 个弃权。\n\n"
        f"比对覆盖原始分数、百分位、单模态排名、覆盖组、融合组内排名、同分区间、邻居及弃权状态。"
        f"沿用公开预测的参考成员标记，未访问历史封存标签。证据注释字段属于发布层，本报告核对排序输出。\n\n"
        f"冻结预测 SHA256 `{sha256(path)}`。\n", encoding="utf-8"
    )
    return regenerated, path


def key_for_random(seed, gene):
    return hashlib.sha256(f"{seed}:{gene}".encode()).digest()


def measure_ranks(method, rows, heldout, group, random_keys):
    """Rank every predeclared pool, then look up the held-out gene."""
    if method == "random":
        eligible = [(random_keys[row["gene_id"]], row["gene_id"]) for row in rows]
        eligible.sort()
    else:
        field = "score" if method == "fusion" else f"{method}_score"
        eligible = [(-row[field], row["gene_id"]) for row in rows if row[field] is not None
                    and (method != "fusion" or row["coverage_group"] == group)]
        eligible.sort()
    for rank, (score, gene) in enumerate(eligible, 1):
        if gene == heldout:
            tie_first = rank
            while tie_first > 1 and eligible[tie_first - 2][0] == score:
                tie_first -= 1
            tie_last = rank
            while tie_last < len(eligible) and eligible[tie_last][0] == score:
                tie_last += 1
            return len(eligible), rank, tie_first, tie_last
    return len(eligible), None, None, None


def evaluate_lopo(model, trait, seeds, labels, config, output):
    seed_set = set(seeds)
    background = set(model.genes) - seed_set
    references = tuple(sorted(background))
    random_keys = {g: key_for_random(config["random_seed"], g) for g in model.genes}
    seed_meta = {r["gene_id"]: r for r in labels}
    write_csv(output / "flowering_evaluation_universe.csv", (
        {"gene_id": gene, "predeclared_coverage_group": model.static_strata[gene],
         "pool_membership": "heldout_only_in_own_fold" if gene in seed_set else "fixed_background"}
        for gene in sorted(model.genes)
    ))
    heldout_rows, coverage = [], []
    for heldout in seeds:
        train = seed_set - {heldout}
        result = model.rank(trait, train, seed_set, config["model_version"])
        if result.reference_gene_ids != references:
            raise ValueError("LOPO reference must exclude every known positive")
        groups = {group: [] for group in STRATA}
        for row in result.predictions:
            gene = row["gene_id"]
            if gene not in train:
                groups[model.static_strata[gene]].append(row)
        if sum(map(len, groups.values())) != len(background) + 1:
            raise ValueError("LOPO candidate pool size changed unexpectedly")
        for group, rows in groups.items():
            target = next((row for row in rows if row["gene_id"] == heldout), None)
            for method in METHODS:
                n_scored, rank, first, last = measure_ranks(method, rows, heldout, group, random_keys)
                coverage.append(coverage_row(trait, "LOPO_fixed_pool", group, method,
                                             len(rows), n_scored, heldout))
                if target is None:
                    continue
                meta = seed_meta[heldout]
                field = "score" if method == "fusion" else f"{method}_score"
                reason = ""
                if rank is None:
                    reason = ("realized_coverage_mismatch" if method == "fusion" and target["coverage_group"] != group
                              else target["prediction_status"] if method == "fusion" else "no_comparable_training_seed")
                heldout_rows.append({
                    "trait_id": trait["trait_id"], "scope": "exploratory_development_LOPO",
                    "heldout_gene_id": heldout, "symbol": meta["symbol"], "endpoint": meta["endpoint"],
                    "pmid": meta["pmid"], "doi": meta["doi"], "source": meta["source"], "method": method,
                    "predeclared_coverage_group": group, "realized_coverage_group": target["coverage_group"],
                    "n_candidates": len(rows), "n_scored_candidates": n_scored, "rank_within_group": rank,
                    "tie_first_rank": first, "tie_last_rank": last,
                    "score": target.get(field) if rank is not None and method != "random" else None,
                    "abstention_reason": reason, "training_gene_ids": "|".join(sorted(train)),
                    "supporting_neighbors": target["supporting_seed_genes"] if method == "fusion"
                                            else target.get(f"{method}_top_neighbors", ""),
                    **{f"hit_at_{k}": rank is not None and rank <= k for k in config["top_k"]},
                })
        print(f"LOPO completed: {heldout}", flush=True)
    if len(heldout_rows) != len(seeds) * len(METHODS):
        raise ValueError("Missing held-out result")
    metrics = summarize_lopo(trait, heldout_rows, config["top_k"])
    write_csv(output / "flowering_heldout_ranks.csv", heldout_rows)
    write_csv(output / "flowering_loocv_metrics.csv", metrics)
    return metrics, coverage, references


def summarize_lopo(trait, heldout_rows, ks):
    metrics = []
    for group in ("pooled_counts_of_within_group_hits", *STRATA):
        for method in METHODS:
            matched = [r for r in heldout_rows if r["method"] == method
                       and (group == "pooled_counts_of_within_group_hits" or r["predeclared_coverage_group"] == group)]
            n = len(matched)
            scored = sum(r["rank_within_group"] is not None for r in matched)
            for k in ks:
                hits = sum(r[f"hit_at_{k}"] for r in matched)
                metrics.append({
                    "trait_id": trait["trait_id"], "scope": "exploratory_development_LOPO",
                    "coverage_group": group, "method": method, "k_within_group": k,
                    "n_heldout": n, "n_scored": scored, "n_abstained": n - scored,
                    "scored_fraction": scored / n if n else None, "abstention_fraction": (n - scored) / n if n else None,
                    "hits": hits, "recall_with_abstentions_in_denominator": hits / n if n else None,
                    "hits_guaranteed_across_ties": sum(r["tie_last_rank"] is not None and r["tie_last_rank"] <= k for r in matched),
                    "hits_possible_across_ties": sum(r["tie_first_rank"] is not None and r["tie_first_rank"] <= k for r in matched),
                })
    return metrics


def coverage_row(trait, scope, group, method, n, scored, heldout=""):
    return {"trait_id": trait["trait_id"], "scope": scope, "coverage_group": group, "method": method,
            "heldout_gene_id": heldout, "n_candidates": n, "n_scored": scored, "n_abstained": n - scored,
            "scored_fraction": scored / n if n else None, "abstention_fraction": (n - scored) / n if n else None}


def full_coverage(trait, rows):
    for group in ("all_groups_count_only", *STRATA):
        group_rows = rows if group == "all_groups_count_only" else [r for r in rows if r["coverage_group"] == group]
        for method in (*MODALITIES, "fusion"):
            field = "score" if method == "fusion" else f"{method}_score"
            yield coverage_row(trait, "full_ranking", group, method, len(group_rows),
                               sum(r[field] is not None for r in group_rows))


def manifest(model, config, paths, **details):
    return {
        "model_version": config["model_version"], "configuration": config, "frozen_kernel_config": model.base_config,
        "feature_matrix": str(model.feature_path), "feature_provenance": model.feature_provenance,
        "runtime": {"python": platform.python_version(), "numpy": numpy.__version__,
                    "scipy": scipy.__version__, "pyarrow": pyarrow.__version__},
        "code_and_config_sha256": {path.name: sha256(path) for path in (CONFIG, HERE / "trait_ranker.py", HERE / "run.py")},
        "input_sha256": hashes([model.kernel_path, model.base_config_path, model.feature_path,
                                model.trait_root / "height_ranker_v0_2/v0_2_run_manifest.json", *paths]),
        **details,
    }


def finalize(output, contents):
    write_json(output / "input_manifest.json", contents)
    with (output / "SHA256SUMS.txt").open("x", encoding="utf-8", newline="\n") as stream:
        for path in sorted(output.iterdir()):
            if path.name != "SHA256SUMS.txt" and path.is_file():
                stream.write(f"{sha256(path)}  {path.name}\n")


def write_report(output, flower_rows, metrics, evidence):
    scored = sum(r["rank"] is not None for r in flower_rows)
    seeds = sum(r["training_seed"] and r["rank"] is not None for r in flower_rows)
    unrecorded = sum(r["rank"] is not None and not r["training_seed"] and r["gene_id"] not in evidence
                     for r in flower_rows)
    totals = [r for r in metrics if r["coverage_group"] == "pooled_counts_of_within_group_hits"]
    table = ["| 方法 | Top10 | Top20 | Top50 | Top100 | 留出可评分 |",
             "|---|---:|---:|---:|---:|---:|"]
    for method in METHODS:
        subset = [r for r in totals if r["method"] == method]
        values = [f"{r['hits']}/{r['n_heldout']}" for r in subset]
        table.append(f"| {method} | " + " | ".join(values) + f" | {subset[0]['n_scored']}/{subset[0]['n_heldout']} |")
    domain_50 = next(r for r in totals if r["method"] == "domain" and r["k_within_group"] == 50)
    domain_100 = next(r for r in totals if r["method"] == "domain" and r["k_within_group"] == 100)
    full_fusion = next(r for r in metrics if r["coverage_group"] == "domain|ortholog|pan"
                       and r["method"] == "fusion" and r["k_within_group"] == 100)
    (output / "experiment_report.md").write_text("\n".join([
        "# MaizeGene 通用性状排序 v0.4",
        "",
        "株高的冻结输出已逐基因复现。广义花期是 10 个已审计玉米功能正例的探索性开发实验。",
        f"广义花期的 44,303 个基因中，{scored:,} 个获得组内融合评分（含 {seeds} 个种子），"
        f"{len(flower_rows)-scored:,} 个弃权。{unrecorded:,} 个有评分且在本轮审计输入中无关联记录。",
        "",
        *table,
        "",
        f"Domain-only 在 Top100 命中 {domain_100['hits']} 个。若更改同分内顺序，"
        f"其 Top50 命中可为 {domain_50['hits_guaranteed_across_ties']}–{domain_50['hits_possible_across_ties']} 个，"
        f"Top100 可为 {domain_100['hits_guaranteed_across_ties']}–{domain_100['hits_possible_across_ties']} 个。"
        f"三模态齐全组的融合 Top100 命中 {full_fusion['hits']}/{full_fusion['n_heldout']}。",
        "",
        "每折仅使用另外 9 个已核验正例作为种子。每折候选池为同一 44,293 个背景基因加该折留出基因。",
        "在运行前根据冻结输入模态定义所有覆盖组。每种方法都使用相同的组内候选池和 K。"
        "单模态和融合模型的弃权计入分母，随机对照可对同组所有候选排列。",
        "表中汇总各组的命中计数，分组指标、候选池大小、每个正例实际名次和同分范围见 CSV。",
        "表格的 Recall@K 是组内找回率。无单一跨组全基因组榜单。",
        "",
        "散粉、吐丝、抽雄、热时和花转变代理等证据保留各自定义。已知正例之间可能共享基因家族或机制，"
        "LOPO 未隔离同源家族、论文来源或群体，只有 10 折，无法估计独立泛化。"
        "结构域和 Pan 相似度可产生大量同分。同源特征描述稻麦同源关系谱，当前输入缺少可直接隔离近缘家族的分组。",
        "花期训练及评价使用 10 条功能证据。GWAS 与其他审计记录仅用于结果注释，历史对照保持未标注。",
        "",
    ]), encoding="utf-8")
    return {"scored": scored, "abstained": len(flower_rows)-scored,
            "scored_training_seeds": seeds, "scored_without_audited_evidence": unrecorded}


def experiments(model, config, output):
    flowering, height = config["flowering_trait"], config["height_trait"]
    labels, seeds, evidence, paths = flower_inputs(model)
    output = make_output(output, model)
    height_rows, frozen_predictions = reproduce_height(model, height, output)
    print("Frozen height parity verified", flush=True)
    write_csv(output / "seed_evidence.csv", labels)
    result = model.rank(flowering, seeds, seeds, config["model_version"])
    write_csv(output / "flowering_predictions.csv", annotate(model, flowering, result, labels, evidence))
    metrics, lopo_coverage, references = evaluate_lopo(model, flowering, seeds, labels, config, output)
    write_csv(output / "coverage_report.csv", [
        *full_coverage(height, height_rows), *full_coverage(flowering, result.predictions), *lopo_coverage])
    counts = write_report(output, result.predictions, metrics, evidence)
    model.check_inputs()
    finalize(output, manifest(model, config, [*paths, frozen_predictions], run_type="height_parity_and_flowering_LOPO",
                             flowering_seed_ids=seeds, reference_count=len(references),
                             flowering_reference_sha256=hashlib.sha256("\n".join(references).encode()).hexdigest(),
                             flowering_counts=counts, independent_validation=False))
    print(counts, flush=True)


def rank_custom(model, config, args):
    labels = list(read_csv(args.seeds))
    if any(not row.get("source", "").strip() for row in labels):
        raise ValueError("Each verified seed needs a source")
    seeds = model.validate_genes((row["gene_id"] for row in labels), "trait seeds")
    trait = {"trait_id": args.trait_id, "name": args.trait_name, "definition": args.definition}
    result = model.rank(trait, seeds, seeds, config["model_version"])
    output = make_output(args.output, model)
    write_csv(output / "seed_evidence.csv", labels)
    write_csv(output / "predictions.csv", annotate(model, trait, result, labels, {}))
    write_csv(output / "coverage_report.csv", full_coverage(trait, result.predictions))
    model.check_inputs()
    finalize(output, manifest(model, config, [args.seeds.resolve()], run_type="custom_trait_rank", trait=trait,
                             seed_ids=seeds, reference_count=len(result.reference_gene_ids)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", default=Path(r"D:\cyq\maizeGene"), type=Path)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("experiments").add_argument("--output", type=Path, required=True)
    custom = sub.add_parser("rank")
    custom.add_argument("--output", type=Path, required=True)
    custom.add_argument("--seeds", type=Path, required=True)
    custom.add_argument("--trait-id", required=True)
    custom.add_argument("--trait-name", required=True)
    custom.add_argument("--definition", required=True)
    args = parser.parse_args()
    config = read_json(CONFIG)
    ranker = TraitRanker(args.project.resolve())
    if len(ranker.genes) != config["genome_gene_count"]:
        raise ValueError("Frozen B73 v5 candidate universe must contain 44,303 genes")
    if args.command == "experiments":
        experiments(ranker, config, args.output)
    else:
        rank_custom(ranker, config, args)
