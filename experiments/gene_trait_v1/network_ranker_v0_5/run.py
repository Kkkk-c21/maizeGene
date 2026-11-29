"""Build, evaluate and release the MaizeGene positive-only v0.5 experiment."""

import argparse
import hashlib
import importlib.util
import json
import platform
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import scipy

from evaluate import ABLATION, CORE, M0, M2, M3, M4, evaluate, random_orders, summarize, summarize_random
from network_builder import LAYERS, build_layers, multiplex, read_csv, stats
from predict import predict


HERE = Path(__file__).resolve().parent


def json_data(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load_v04(root):
    declared = {name: digest for digest, name in
                (line.split("  ", 1) for line in (root / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines())}
    files = [root / name for name in ("run.py", "trait_ranker.py", "ranker_config.json",
                                     "seed_evidence.csv", "flowering_loocv_metrics.csv", "flowering_heldout_ranks.csv")]
    for path in files:
        if sha(path) != declared[path.name]:
            raise ValueError(f"v0.4 checksum mismatch: {path}")
    sys.path.insert(0, str(root))
    previous = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec = importlib.util.spec_from_file_location("maizegene_v04_run", root / "run.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = previous
        sys.path.pop(0)
    return module, files + [root / "SHA256SUMS.txt"]


def trait_inputs(model, legacy, root):
    definitions = json_data(root / "ranker_config.json")
    _, ids, flowering_evidence, paths = legacy.flower_inputs(model)
    label_file = root / "seed_evidence.csv"
    flowering = {r["gene_id"]: {**r, "reference": "PMID:" + r["pmid"] if r["pmid"] else r["doi"] or r["source"]}
                 for r in read_csv(label_file)}
    if set(flowering) != set(ids):
        raise ValueError("Flowering seed list differs from v0.4")
    frozen = model.trait_root / "height_ranker_v0_2/height_predictions_v0_2.csv"
    if sha(frozen) != model.height_manifest["output_sha256"][frozen.name]:
        raise ValueError("Height prediction checksum mismatch")
    height_ids = set(model.height_manifest["train_gene_ids"])
    # Only released membership and annotation flags are used from this table.
    quarantine = set()
    height_evidence = {}
    for r in read_csv(frozen):
        g = r["gene_id"]
        if r["development_reference_member"] == "False" and g not in height_ids:
            quarantine.add(g)
        if r["known_gwas_candidate"] == "True" or r["known_literature_evidence"] == "True":
            height_evidence[g] = {"known_gwas_or_literature"}
        elif r["ambiguous_gwas_mapping_candidate"] == "True" or r["ambiguous_literature_mapping_candidate"] == "True":
            height_evidence[g] = {"height_mapping_pending_review"}
    seed_file = model.trait_root / "height_ranker_v0_1/height_seed_genes.csv"
    height = {r["gene_id"]: {"reference": r["gwas_source_papers"], "endpoint": "height_GWAS_weak_seed",
                            "evidence_ids": r["evidence_ids"]}
              for r in read_csv(seed_file) if r["gene_id"] in height_ids and r["used_as_train_seed"] == "True"}
    if set(height) != height_ids or len(height) != 29 or len(quarantine) != 13:
        raise ValueError("Height positive/quarantine boundary differs from frozen setup")
    return {
        "height": (definitions["height_trait"], height, quarantine, height_evidence),
        "flowering": (definitions["flowering_trait"], flowering, set(), flowering_evidence),
    }, [frozen, seed_file, label_file, *paths]


def verify_flower_baselines(folds, root):
    old = {(r["heldout_gene_id"], r["method"]): r for r in read_csv(root / "flowering_heldout_ranks.csv")}
    mapping = dict(zip(CORE[:2], ("domain", "fusion")))
    compared = 0
    for row in folds:
        if row["scope"] != "feature_group" or row["method"] not in mapping:
            continue
        expected = old[(row["heldout_gene_id"], mapping[row["method"]])]
        for field, legacy in (("rank", "rank_within_group"), ("tie_first", "tie_first_rank"),
                              ("tie_last", "tie_last_rank"), ("candidates_in_pool", "n_candidates"),
                              ("scored_in_pool", "n_scored_candidates")):
            if ("" if row[field] is None else str(row[field])) != expected[legacy]:
                raise ValueError(f"v0.4 evaluation mismatch: {row['heldout_gene_id']} {field}")
        compared += 1
    if compared != 20:
        raise ValueError("Incomplete v0.4 flowering parity check")


def index_rows(genes, graphs):
    for i, gene in enumerate(genes):
        row = {"gene_id": gene}
        for name in (*LAYERS, "multiplex"):
            graph = graphs[name]
            row[f"{name}_degree"] = int(graph.degree[i])
            row[f"{name}_weighted_degree"] = float(graph.strength[i])
            row[f"{name}_component"] = int(graph.component[i])
            row[f"{name}_component_size"] = int(graph.component_sizes[graph.component[i]])
        yield row


def write_report(output, metrics, stats_rows, draws, diagnostics, family, traits, prediction_counts):
    report = ["# MaizeGene v0.5 网络传播实验", "",
              "花期 10 个功能正例与株高 29 个历史 GWAS 弱种子分别进行 LOPO。所有结果属于探索性开发评价。",
              "正例以标准 B73 v5 ID 去重。花期旧编号已通过 v0.4 交叉引用核对，株高旧验证和公开揭示留出成员 13 个排除在开发池及参考背景之外。历史封存标签未参与。",
              "", "## 网络结构", "",
              "| 层 | 不重复基因边 | 有邻居基因 | 孤立基因 | 非平凡连通分量 | 最大分量 |",
              "|---|---:|---:|---:|---:|---:|"]
    for s in stats_rows:
        if s["layer"] in (*LAYERS, "multiplex"):
            report.append(f"| {s['layer']} | {s['n_gene_edges_undirected']:,} | {s['n_connected_genes']:,} | "
                          f"{s['n_isolates']:,} | {s['n_nontrivial_components']:,} | {s['largest_component_genes']:,} |")
    report += ["", "Domain 共享来自 InterProScan 原始命中。Ortholog 边表示共享稻麦 Compara 对应基因。Pan 边表示共享 B73 家族。"
               "后两类分别保留其同源或家族关系含义。原始对应基因、物种、关系类型、target_perc_id 和证据号可在 manifest 固定的源表中追溯。",
               "每个共享连接体对任一 B73 成员的总权重为 1。各层独立行归一化，M3 在每个基因的可用层中等权混合。",
               "PPR 重启概率固定为 0.3，悬挂节点质量回到训练种子。孤立或无法由种子分量到达的基因留空。", ""]
    for name, (trait, labels, _, _) in traits.items():
        tid = trait["trait_id"]
        report.extend([f"## {trait['name']}", ""])
        for scope, group, title in (
            ("feature_group", "all_groups_count_only", "v0.4 覆盖组内配对"),
            ("feature_and_network_group", "all_groups_count_only", "进一步按可传播层分组的配对"),
            ("global_network", "whole_pool", "每折单一全局网络榜"),
        ):
            report += [f"### {title}", "",
                       "| 方法 | Top10 | Top20 | Top50 | Top100 | 可评分 |",
                       "|---|---:|---:|---:|---:|---:|"]
            picked = [r for r in metrics if r["trait_id"] == tid and r["scope"] == scope and r["coverage_group"] == group]
            for method in dict.fromkeys(r["method"] for r in picked):
                lines = [r for r in picked if r["method"] == method]
                values = " | ".join(f"{r['hits']}/{r['n_positives']}" for r in lines)
                report.append(f"| {method} | {values} | {lines[0]['n_scored']}/{len(labels)} |")
            report.append("")
            random = next(r for r in draws if r["trait_id"] == tid and r["scope"] == scope and r["k"] == 100)
            report += [f"固定 {random['n_replicates']} 个随机排列的 Top100 平均命中 {random['mean_hits']:.2f}，"
                       f"2.5%–97.5% 分位为 {random['p025_hits']:.2f}–{random['p975_hits']:.2f} 个。", ""]
        count = prediction_counts[name]
        focus = [r for r in family if r["trait_id"] == tid]
        diag = next(r for r in diagnostics if r["trait_id"] == tid and r["method"] == M3)
        report += [
            f"全种子 M3 为 {count['scored']:,} 个基因评分，{count['abstained']:,} 个弃权。"
            f"其中 {count['unrecorded_scored']:,} 个得分基因在已审计输入中没有关联记录。",
            f"M3 非种子得分与节点度的 Spearman ρ 为 {diag['spearman_score_degree']:.3f}。"
            f"Top100 中 {diag['top100_at_or_above_degree_p99']} 个达到已评分背景度数 P99，"
            f"{diag['top100_in_largest_component']} 个位于最大分量。"
            f"可评分背景中 {diag['n_scored_in_largest_component']:,}/{diag['n_scored_nonseeds']:,} 位于最大分量。",
            f"{sum(r['direct_proxy_seed_count'] > 0 for r in focus)}/{len(focus)} 个留出基因与训练种子共享外部同源基因或 B73 Pan 家族。"
            f"去除共享关系联合分量中的种子后，{sum(r['train_remaining_after_component_removal'] == 0 for r in focus)} 折没有剩余训练种子。"
            "这些是来源依赖代理，连通分量包含跨多跳的邻居。",
            "",
        ]
    report += [
        "## 解释边界", "",
        "M0/M1 对照和 M2/M3 在同一 v0.4 组内预算比较。M4 使用覆盖组合相同的组内榜。"
        "全局表每折只在同一候选池截取一张 TopK 榜，按模型独立排序。弃权保留在召回分母，未知标签保留为未知。",
        "消融对同一折和预算执行。对比只能反映当前标签集合中的排序变化。独立生物学增益需要按来源和家族分组的新增留出数据。",
        "花期表型包括抽雄、散粉、吐丝和花转变代理。株高 GWAS 候选提供关联证据。"
        "模型分数表示相对传播优先级。探索性候选需独立验证。", "",
    ]
    (output / "experiment_report.md").write_text("\n".join(report), encoding="utf-8")


def run(project, output):
    trait_root = project / "experiments/gene_trait_v1"
    baseline_root = trait_root / "universal_trait_ranker_v0_4"
    legacy, baseline_files = load_v04(baseline_root)
    from trait_ranker import TraitRanker, write_csv, write_json

    model = TraitRanker(project)
    config = json_data(HERE / "model_config.json")
    if len(model.genes) != 44303:
        raise ValueError("Expected the frozen 44,303 gene universe")
    traits, trait_files = trait_inputs(model, legacy, baseline_root)
    graphs, raw_files, provenance = build_layers(project, model.genes, model.features)
    if any(graphs[layer].adjacency.nnz == 0 for layer in LAYERS):
        raise ValueError("No observed shared B73 connectors for a configured graph")
    graphs["multiplex"] = multiplex([graphs[layer] for layer in LAYERS])
    for excluded in LAYERS:
        graphs[f"without_{excluded}"] = multiplex([graphs[layer] for layer in LAYERS if layer != excluded])
    stats_rows = [stats(name, graph, provenance.get(name, {})) for name, graph in graphs.items()]
    print("Graphs:", [(r["layer"], r["n_gene_edges_undirected"], r["n_connected_genes"]) for r in stats_rows], flush=True)
    output = output.resolve()
    if any(output == path or path in output.parents for path in
           [project / "experiments/gene_function_v1", baseline_root, *(trait_root / k for k in
             ("height_ranker_v0_1", "height_ranker_v0_2", "multi_trait_v0_3", "flowering_readiness_v0_1"))]):
        raise ValueError("Use a new directory outside frozen assets")
    output.mkdir(parents=True, exist_ok=False)
    write_csv(output / "network_statistics.csv", stats_rows)
    write_csv(output / "network_gene_index.csv", index_rows(model.genes, graphs))
    write_csv(output / "network_component_sizes.csv", (
        {"layer": name, "component": i, "n_genes": int(size)}
        for name, graph in graphs.items() for i, size in enumerate(graph.component_sizes)
    ))
    permutations = random_orders(config, len(model.genes))
    heldout, coverage, random_draws, family, folds_meta = [], [], [], [], []
    prediction_metadata, prediction_counts, degree_stats = {}, {}, []
    for name, (trait, labels, quarantine, evidence) in traits.items():
        folds, cover, draws, sensitivity, metadata = evaluate(model, graphs, trait, labels, quarantine, permutations, config)
        if name == "flowering":
            verify_flower_baselines(folds, baseline_root)
        heldout.extend(folds)
        coverage.extend(cover)
        random_draws.extend(draws)
        family.extend(sensitivity)
        folds_meta.extend(metadata)
    for name, (trait, labels, quarantine, evidence) in traits.items():
        rows, diag, meta = predict(model, graphs, trait, labels, quarantine, config)
        for row in rows:
            gene = row["gene_id"]
            row["audited_evidence_status"] = "known_seed" if gene in labels else "|".join(sorted(evidence.get(gene, ()))) or "no_record_in_audited_inputs"
            row["historical_exclusion_from_development"] = gene in quarantine
            if row["status"] == "exploratory_candidate" and row["audited_evidence_status"] != "no_record_in_audited_inputs":
                row["status"] = "scored_existing_evidence"
        write_csv(output / f"{name}_predictions.csv", rows)
        counts = Counter(r["prediction_status"] for r in rows)
        counts["unrecorded_scored"] = sum(r["prediction_status"] == "scored" and r["audited_evidence_status"] == "no_record_in_audited_inputs" and not r["historical_exclusion_from_development"] for r in rows)
        prediction_counts[name] = dict(counts)
        prediction_metadata[name] = meta
        degree_stats.extend(diag)
        for scope, field in (("full_genome_global", "rank"), ("full_genome_layer_fusion", "layer_fusion_rank_within_group")):
            cover_groups = ("whole_pool",) if field == "rank" else tuple(sorted({r["layer_fusion_group"] for r in rows}))
            for group in cover_groups:
                pool = [r for r in rows if group == "whole_pool" or r["layer_fusion_group"] == group]
                n = sum(r[field] is not None for r in pool)
                coverage.append({"trait_id": trait["trait_id"], "heldout_gene_id": "", "scope": scope,
                                 "coverage_group": group, "method": M3 if field == "rank" else M4,
                                 "n_candidates": len(pool), "n_scored": n, "n_abstained": len(pool) - n})
    metrics = summarize(heldout, config)
    random_summary = summarize_random(random_draws, config)
    write_csv(output / "heldout_ranks.csv", heldout)
    write_csv(output / "comparison_metrics.csv", metrics)
    write_csv(output / "ablation_results.csv", (r for r in metrics if r["method"] in ABLATION or r["method"] == M3))
    write_csv(output / "coverage_report.csv", coverage)
    write_csv(output / "random_baseline_distribution.csv", random_summary)
    write_csv(output / "random_heldout_ranks.csv", random_draws)
    write_csv(output / "family_sensitivity.csv", family)
    write_csv(output / "degree_component_diagnostics.csv", degree_stats)
    write_report(output, metrics, stats_rows, random_summary, degree_stats, family, traits, prediction_counts)
    model.check_inputs()
    input_files = [*raw_files.values(), *baseline_files, *trait_files, model.feature_path, model.kernel_path, model.base_config_path,
                   trait_root / "height_ranker_v0_2/v0_2_run_manifest.json"]
    write_json(output / "network_manifest.json", {
        "config": config, "scope": "exploratory_development_no_independent_validation", "raw_network_provenance": provenance,
        "inputs_sha256": {str(path): sha(path) for path in dict.fromkeys(input_files)},
        "code_sha256": {path.name: sha(path) for path in sorted(HERE.iterdir()) if path.suffix == ".py" or path.name == "model_config.json"},
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
        "gene_order_sha256": hashlib.sha256("\n".join(model.genes).encode()).hexdigest(),
        "traits": {name: {"definition": t, "seeds": s, "historical_exclusions": sorted(q)}
                   for name, (t, s, q, _) in traits.items()},
        "comparison": {"flowering_v04_heldout_model_ranks_exact_match": 20,
                       "random_generator": "numpy.PCG64 independent fixed seeds"},
        "folds": folds_meta, "predictions": prediction_metadata, "prediction_counts": prediction_counts,
    })
    (output / "SHA256SUMS.txt").write_text("".join(f"{sha(path)}  {path.name}\n" for path in sorted(output.iterdir())), encoding="utf-8")
    print(prediction_counts, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path(r"D:\cyq\maizeGene"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    run(args.project.resolve(), args.output)
