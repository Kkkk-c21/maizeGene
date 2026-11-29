"""Explain observed PPR ranks with one-step and degree-only post hoc controls."""

import argparse
import csv
from pathlib import Path

import numpy as np

from evaluate import M0, M2, M3, rank_target
from network_builder import build_layers, read_csv
from run import json_data, load_v04, sha


def diagnose(project, output):
    root = project / "experiments/gene_trait_v1/universal_trait_ranker_v0_4"
    load_v04(root)
    from trait_ranker import TraitRanker

    model = TraitRanker(project)
    graphs, _, _ = build_layers(project, model.genes, model.features)
    domain = graphs["domain"]
    manifest = json_data(output / "network_manifest.json")
    rows = list(read_csv(output / "heldout_ranks.csv"))
    traits = {entry["definition"]["trait_id"]: entry for entry in manifest["traits"].values()}
    detail = []
    for source in rows:
        if source["method"] != M2 or source["scope"] != "feature_group":
            continue
        trait = source["trait_id"]
        gene = source["heldout_gene_id"]
        i = model.position[gene]
        train = [model.position[g] for g in source["training_gene_ids"].split("|")]
        exclude = set(source["training_gene_ids"].split("|")) | set(traits[trait]["historical_exclusions"])
        background = np.array([j for j, g in enumerate(model.genes)
                               if g not in exclude and model.static_strata[g] == source["coverage_group"]])
        if len(background) != int(source["candidates_in_pool"]):
            raise ValueError("Post hoc diagnostic candidate pool mismatch")
        one_step = np.asarray(domain.transition_t[:, train].sum(axis=1)).ravel() / len(train)
        direct = [j for j in train if domain.adjacency[i, j] > 0]
        shared = set(model.features["domains"][i] or ()) & {
            token for j in direct for token in model.features["domains"][j] or ()
        }
        one_step[one_step == 0] = np.nan
        reachable = np.isin(domain.component, domain.component[train]) & (domain.degree > 0)
        degree = np.where(reachable, domain.degree, np.nan)
        detail.append({"trait_id": trait, "heldout_gene_id": gene, "symbol": source["symbol"],
                       "scope": "post_hoc_same_v04_feature_group", "coverage_group": source["coverage_group"],
                       "domain_rwr_rank": source["rank"], "one_step_domain_rank": rank_target(one_step, background, i)[1],
                       "reachable_degree_only_rank": rank_target(degree, background, i)[1], "direct_domain_seed_count": len(direct),
                       "direct_domain_seed_ids": "|".join(model.genes[j] for j in direct),
                       "shared_domain_signature_ids": ";".join(sorted(shared)),
                       "candidate_pool_n": len(background)})
    with (output / "domain_mechanism_diagnosis.csv").open("x", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(detail[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(detail)
    metrics = list(read_csv(output / "comparison_metrics.csv"))
    def top100(trait, scope, method):
        group = "whole_pool" if scope == "global_network" else "all_groups_count_only"
        row = next(r for r in metrics if r["trait_id"] == trait and r["scope"] == scope
                   and r["coverage_group"] == group and r["method"] == method and r["k"] == "100")
        return int(row["hits"])
    report = ["# v0.5 科学决定", "",
              "保留 Domain 传播作为广义花期的后续研究对照，维持株高 v0.4。当前数据不支持升级多关系传播或声明独立泛化。", ""]
    for trait, entry in traits.items():
        selected = [r for r in detail if r["trait_id"] == trait]
        n = len(selected)
        domain_hits = [r for r in selected if r["domain_rwr_rank"] and int(r["domain_rwr_rank"]) <= 100]
        direct_hits = sum(r["direct_domain_seed_count"] > 0 for r in domain_hits)
        one = sum(r["one_step_domain_rank"] is not None and r["one_step_domain_rank"] <= 100 for r in selected)
        deg = sum(r["reachable_degree_only_rank"] is not None and r["reachable_degree_only_rank"] <= 100 for r in selected)
        b, d, m = [top100(trait, "feature_group", method) for method in (M0, M2, M3)]
        global_d, global_m = [top100(trait, "global_network", method) for method in (M2, M3)]
        report += [
            f"## {entry['definition']['name']}", "",
            f"相同 v0.4 覆盖组的 Top100 命中分别为 Domain 相似度 {b}/{n}、Domain PPR {d}/{n}、多关系 PPR {m}/{n}。"
            f"全局单榜中，Domain PPR 为 {global_d}/{n}，多关系 PPR 为 {global_m}/{n}。",
            f"事后诊断沿用相同候选池。一跳加权 Domain 为 {one}/{n}，可达分量内按节点度排名为 {deg}/{n}。"
            f"Domain PPR 的 {len(domain_hits)} 个命中中，{direct_hits} 个有直接共享 Domain 的训练种子。"
            "可达度数对照和一跳对照用于解释机制，未用于选择参数。", "",
        ]
    report += ["Ortholog 和 Pan 单层均无法给当前留出正例评分。Ortholog 使株高多关系模型多覆盖一个留出基因，Top100 未增加命中。"
               "花期移除 Ortholog 或 Pan 都使多关系全局 Top100 从 4 个回到 5 个。消融没有显示两个附加层带来可靠的独立命中增益。",
               "下一轮应先增加独立表型一致的功能标签、预先分组隔离同源家族或研究来源，并对比一跳结构域邻居与 PPR。"
               "当前 39 折只支持开发集结论。", ""]
    with (output / "scientific_decision.md").open("x", encoding="utf-8") as stream:
        stream.write("\n".join(report))
    with (output / "SHA256SUMS.txt").open("a", encoding="utf-8") as stream:
        for name in ("domain_mechanism_diagnosis.csv", "scientific_decision.md"):
            stream.write(f"{sha(output / name)}  {name}\n")
    print("\n".join(report))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path(r"D:\cyq\maizeGene"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    diagnose(args.project.resolve(), args.output.resolve())
