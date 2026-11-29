"""Identical-pool ranking, coverage diagnostics and frozen PCG64 controls."""

from collections import defaultdict

import numpy as np


def rank_target(scores, pool, target):
    valid = pool[np.isfinite(scores[pool])]
    if not np.any(valid == target):
        return len(valid), None, None, None
    value = scores[target]
    start = 1 + int((scores[valid] > value).sum())
    ties = valid[scores[valid] == value]
    return len(valid), start + int((ties < target).sum()), start, start + len(ties) - 1


def observe(name, fold, genes, scores, pool, group, target, methods):
    result = []
    for method in methods:
        scored, rank, first, last = rank_target(scores[method], pool, target)
        result.append({
            "trait": name, "heldout_gene_id": genes[target], "symbol": fold["symbol"], "endpoint": fold["endpoint"],
            "scope": group[0], "comparison_id": group[1], "v05_feature_group": fold["coverage_group"],
            "method": method, "rank": rank, "tie_first": first, "tie_last": last,
            "score": float(scores[method][target]) if np.isfinite(scores[method][target]) else None,
            "n_candidates": len(pool), "n_scored_candidates": scored, "target_in_pool": bool(np.any(pool == target)),
            "abstention_reason": "" if rank is not None else
                "outside_common_coverage" if group[0].startswith("paired") else "method_unavailable",
            "training_gene_ids": fold["training_gene_ids"],
        })
    return result


def collect(name, fold, genes, scores, pool, group_pool, target, config, random_order, coverage_groups):
    key = "height" if name == "height" else "flowering"
    methods = tuple(scores)
    definitions = [
        ("whole_fold", "whole_fold", pool, methods),
        ("v05_feature_group", "heldout_fixed_group", group_pool, methods),
    ]
    comparisons = [("paired_core", "core", config[f"{key}_core"])]
    comparisons += [("paired_common", f"{a}__{b}", [a, b]) for a, b in config[f"{key}_pairs"]
                    if a in scores and b in scores]
    for scope, ident, selected in comparisons:
        complete = np.logical_and.reduce([np.isfinite(scores[m][pool]) for m in selected])
        common = pool[complete]
        definitions.append((scope, ident, common, selected))
        if scope == "paired_common":
            fixed = common[coverage_groups[common] == fold["coverage_group"]]
            definitions.append(("paired_fixed_feature_group", ident, fixed, selected))
    rows, paired, draws = [], [], []
    cached = {}
    for scope, ident, candidates, selected in definitions:
        result = observe(name, fold, genes, scores, candidates, (scope, ident), target, selected)
        rows.extend(result)
        if scope in {"paired_common", "paired_fixed_feature_group"}:
            left, right = result
            both = left["rank"] is not None and right["rank"] is not None
            paired.append({"trait": name, "scope": scope, "comparison_id": ident, "heldout_gene_id": genes[target],
                           "v05_feature_group": fold["coverage_group"], "candidate_count": len(candidates),
                           "baseline": left["method"], "method": right["method"],
                           "baseline_rank": left["rank"], "method_rank": right["rank"],
                           "baseline_tie_first": left["tie_first"], "baseline_tie_last": left["tie_last"],
                           "method_tie_first": right["tie_first"], "method_tie_last": right["tie_last"],
                           "delta_rank_method_minus_baseline": right["rank"] - left["rank"] if both else None,
                           "disjoint_tie_improvement": bool(both and right["tie_last"] < left["tie_first"]),
                           "disjoint_tie_decline": bool(both and right["tie_first"] > left["tie_last"])})
        if scope == "paired_fixed_feature_group":
            continue
        pool_key = candidates.tobytes()
        if pool_key not in cached:
            cached[pool_key] = (1 + np.count_nonzero(random_order[:, candidates] < random_order[:, target, None], axis=1)
                                if target in candidates else np.zeros(len(random_order), dtype=int))
        draws.append((name, scope, ident, genes[target], cached[pool_key]))
    return rows, paired, draws


def summarize(rows, config):
    groups = defaultdict(list)
    for row in rows:
        base = (row["trait"], row["scope"], row["comparison_id"], row["method"])
        groups[(*base, "all")].append(row)
        if row["scope"] in {"v05_feature_group", "paired_fixed_feature_group"}:
            groups[(*base, row["v05_feature_group"])].append(row)
    output = []
    for (trait, scope, ident, method, feature_group), group in sorted(groups.items()):
        ranks = [r["rank"] for r in group if r["rank"] is not None]
        n, covered = len(group), len(ranks)
        row = {"trait": trait, "scope": scope, "comparison_id": ident, "feature_group": feature_group, "method": method,
               "n_folds": n, "n_scored": covered, "n_abstained": n - covered, "scored_fraction": covered/n,
               "abstention_fraction": 1-covered/n, "median_rank_scored": float(np.median(ranks)) if ranks else None,
               "median_reciprocal_rank_scored": float(np.median([1/rank for rank in ranks])) if ranks else None,
               "median_reciprocal_rank_all_folds": float(np.median([1/rank for rank in ranks] + [0]*(n-covered))),
               "median_candidates": float(np.median([r["n_candidates"] for r in group]))}
        for k in config["top_k"]:
            hits = sum(rank <= k for rank in ranks)
            row[f"hits_at_{k}"] = hits
            row[f"recall_at_{k}"] = hits/n
            row[f"recall_among_scored_at_{k}"] = hits/covered if covered else None
            row[f"hits_guaranteed_at_{k}"] = sum(r["tie_last"] is not None and r["tie_last"] <= k for r in group)
            row[f"hits_possible_at_{k}"] = sum(r["tie_first"] is not None and r["tie_first"] <= k for r in group)
        output.append(row)
    return output


def paired_summary(pairs):
    groups = defaultdict(list)
    for row in pairs:
        groups[(row["trait"], row["scope"], row["comparison_id"])].append(row)
    output = []
    for (trait, scope, ident), group in sorted(groups.items()):
        delta = [r["delta_rank_method_minus_baseline"] for r in group if r["delta_rank_method_minus_baseline"] is not None]
        output.append({"trait": trait, "scope": scope, "comparison_id": ident, "n_folds": len(group),
                       "n_paired": len(delta), "improved": sum(d < 0 for d in delta), "same": sum(d == 0 for d in delta),
                       "worsened": sum(d > 0 for d in delta), "median_delta_rank": float(np.median(delta)) if delta else None,
                       "disjoint_tie_improved": sum(r["disjoint_tie_improvement"] for r in group),
                       "disjoint_tie_worsened": sum(r["disjoint_tie_decline"] for r in group)})
    return output


def random_summary(draws, config):
    groups = defaultdict(list)
    for trait, scope, ident, _, values in draws:
        groups[(trait, scope, ident)].append(values)
    result = []
    for (trait, scope, ident), values in sorted(groups.items()):
        ranks = np.stack(values)
        for k in config["top_k"]:
            hit_counts = ((ranks > 0) & (ranks <= k)).sum(axis=0)
            result.append({"trait": trait, "scope": scope, "comparison_id": ident, "k": k,
                           "n_folds": len(ranks), "replicates": ranks.shape[1], "mean_hits": float(hit_counts.mean()),
                           "median_hits": float(np.median(hit_counts)), "p025_hits": float(np.quantile(hit_counts, .025)),
                           "p975_hits": float(np.quantile(hit_counts, .975)), "max_hits": int(hit_counts.max())})
    return result
