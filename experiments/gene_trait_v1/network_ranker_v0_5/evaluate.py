"""Paired, positive-only LOPO evaluation with fixed pools and explicit rank scopes."""

from collections import defaultdict

import numpy as np

from network_builder import LAYERS
from network_rwr import modalities, rwr, stratified


NETWORKS = {"M2_domain_RWR": "domain", "M3_multiplex_RWR": "multiplex",
            "ortholog_RWR": "ortholog", "pan_RWR": "pan",
            "without_domain": "without_domain", "without_ortholog": "without_ortholog", "without_pan": "without_pan"}
M0, M1, M2, M3, M4 = "M0_v04_domain", "M1_v04_fusion", "M2_domain_RWR", "M3_multiplex_RWR", "M4_layer_fusion"
CORE = (M0, M1, M2, M3)
ABLATION = ("ortholog_RWR", "pan_RWR", "without_domain", "without_ortholog", "without_pan")


def random_orders(config, size):
    seeds = range(config["random_seed_start"], config["random_seed_start"] + config["random_replicates"])
    return np.array([np.random.Generator(np.random.PCG64(seed)).permutation(size) for seed in seeds], dtype=np.int32)


def rank_target(values, pool, target):
    scored = pool[np.isfinite(values[pool])]
    if not np.isfinite(values[target]):
        return len(scored), None, None, None
    score = values[target]
    first = 1 + int((values[scored] > score).sum())
    ties = scored[values[scored] == score]
    # Indices are canonical gene-ID order.
    return len(scored), first + int((ties < target).sum()), first, first + len(ties) - 1


def network_scores(graphs, train, reference, config):
    scores, iterations = {}, {}
    for model, name in NETWORKS.items():
        scores[model], count, error = rwr(graphs[name], train, config)
        iterations[model] = {"iterations": count, "residual_l1": error}
    layer_scores = {key: scores[model] for key, model in zip(LAYERS, (M2, "ortholog_RWR", "pan_RWR"))}
    scores[M4], masks, fits = stratified(layer_scores, reference)
    return scores, masks, fits, iterations


def groups_for_scope(feature_groups, network_masks, candidates, scope):
    groups = defaultdict(list)
    for i in candidates:
        group = "whole_pool" if scope == "global_network" else feature_groups[i]
        if scope == "feature_and_network_group":
            group = f"{group} / {modalities(network_masks[i])}"
        groups[group].append(i)
    return {group: np.array(members, dtype=int) for group, members in groups.items()}


def evaluate(model, graphs, trait, labels, known_exclusions, random, config):
    genes = tuple(sorted(model.genes))
    if genes != model.genes:
        raise ValueError("Frozen candidate universe must be canonical sorted order")
    seed_ids = model.validate_genes(labels, trait["trait_id"])
    seeds = [model.position[g] for g in seed_ids]
    static = [model.static_strata[g] for g in genes]
    quarantine = set(known_exclusions)
    if set(seed_ids) & quarantine:
        raise ValueError("Quarantine intersects evaluated positive set")
    excluded = set(seed_ids) | quarantine
    reference = np.array([g not in excluded for g in genes])
    bg = np.flatnonzero(reference)
    bg_ids = {genes[i] for i in bg}
    family = multiplex_family(graphs)
    folds, coverage, random_stats, sensitivity, diagnostics = [], [], [], [], []
    for target in seeds:
        training = [i for i in seeds if i != target]
        train_ids = [genes[i] for i in training]
        if len(train_ids) != len(seeds) - 1 or genes[target] in train_ids:
            raise ValueError("Invalid holdout isolation")
        candidates = np.sort(np.append(bg, target))
        source = model.rank(trait, train_ids, set(seed_ids) | quarantine)
        if set(source.reference_gene_ids) != bg_ids:
            raise ValueError("v0.4 and network reference pools differ")
        scores, network_masks, fits, iterations = network_scores(graphs, training, reference, config)
        scores[M0] = np.full(len(genes), np.nan)
        scores[M1] = np.full(len(genes), np.nan)
        for row in source.predictions:
            i = model.position[row["gene_id"]]
            if row["domain_score"] is not None:
                scores[M0][i] = row["domain_score"]
            if row["score"] is not None and row["coverage_group"] == static[i]:
                scores[M1][i] = row["score"]
        trait_id = trait["trait_id"]
        for scope, methods in {
            "feature_group": (*CORE, *ABLATION),
            "feature_and_network_group": (*CORE, M4),
            "global_network": (M2, M3, *ABLATION),
        }.items():
            for group, pool in groups_for_scope(static, network_masks, candidates, scope).items():
                in_group = bool((pool == target).any())
                for method in methods:
                    values = scores[method]
                    if in_group:
                        scored, rank, first, last = rank_target(values, pool, target)
                        folds.append({
                            "trait_id": trait_id, "scope": scope, "coverage_group": group,
                            "heldout_gene_id": genes[target], "symbol": labels[genes[target]].get("symbol", ""),
                            "endpoint": labels[genes[target]].get("endpoint", ""),
                            "method": method, "rank": rank, "tie_first": first, "tie_last": last,
                            "score": float(values[target]) if rank else None, "candidates_in_pool": len(pool),
                            "scored_in_pool": scored, "abstention_reason": "unreachable_or_unavailable" if rank is None else "",
                            "training_gene_ids": "|".join(train_ids), "whole_fold_candidate_count": len(candidates),
                        })
                    else:
                        scored = int(np.isfinite(values[pool]).sum())
                    coverage.append({"trait_id": trait_id, "heldout_gene_id": genes[target],
                                     "scope": scope, "coverage_group": group, "method": method,
                                     "n_candidates": len(pool), "n_scored": scored, "n_abstained": len(pool) - scored})
                if in_group:
                    ranks = 1 + np.count_nonzero(random[:, pool] < random[:, target, None], axis=1)
                    random_stats.extend({"trait_id": trait_id, "scope": scope, "coverage_group": group,
                                         "heldout_gene_id": genes[target], "seed": config["random_seed_start"] + j,
                                         "rank": int(rank), "n_candidates": len(pool)} for j, rank in enumerate(ranks))
        sensitivity.append(family_sensitivity(graphs, family, training, target, candidates, genes, scores[M3],
                                              trait_id, config))
        diagnostics.append({"trait_id": trait_id, "heldout_gene_id": genes[target],
                            "fold_candidate_count": len(candidates), "calibration": fits, "convergence": iterations})
        print(f"{trait_id} LOPO {genes[target]}", flush=True)
    return folds, coverage, random_stats, sensitivity, diagnostics


def multiplex_family(graphs):
    from scipy.sparse.csgraph import connected_components

    combined = (graphs["ortholog"].adjacency + graphs["pan"].adjacency).tocsr()
    _, components = connected_components(combined, directed=False)
    return combined, components


def family_sensitivity(graphs, family, train, target, candidates, genes, baseline, trait, config):
    combined, components = family
    direct = set(combined.indices[combined.indptr[target]:combined.indptr[target + 1]]) & set(train)
    transitive = [i for i in train if components[i] == components[target]]
    remaining = [i for i in train if i not in direct]
    if not direct:
        modified = baseline
    elif remaining:
        modified, _, _ = rwr(graphs["multiplex"], remaining, config)
    else:
        modified = np.full(len(genes), np.nan)
    before = rank_target(baseline, candidates, target)[1]
    after = rank_target(modified, candidates, target)[1]
    component_remaining = [i for i in train if components[i] != components[target]]
    if not transitive:
        component_rank = before
    elif component_remaining:
        component_scores, _, _ = rwr(graphs["multiplex"], component_remaining, config)
        component_rank = rank_target(component_scores, candidates, target)[1]
    else:
        component_rank = None
    return {"trait_id": trait, "heldout_gene_id": genes[target],
            "direct_proxy_seed_count": len(direct), "direct_proxy_seed_ids": "|".join(genes[i] for i in sorted(direct)),
            "transitive_union_component_seed_count": len(transitive), "train_remaining_after_direct_removal": len(remaining),
            "train_remaining_after_component_removal": len(train) - len(transitive),
            "global_m3_rank_original": before, "global_m3_rank_without_direct_proxy_seeds": after,
            "global_m3_rank_without_proxy_component_seeds": component_rank,
            "interpretation": "shared external ortholog or B73 PanGene, not a validated pedigree or biological family"}


def summarize(folds, config):
    groups = defaultdict(list)
    for row in folds:
        group = row["coverage_group"]
        for key in dict.fromkeys((group, "all_groups_count_only")):
            groups[(row["trait_id"], row["scope"], key, row["method"])].append(row)
    metrics = []
    for (trait, scope, group, method), rows in sorted(groups.items()):
        if scope == "global_network" and group == "all_groups_count_only":
            continue
        count = len(rows)
        scored = sum(r["rank"] is not None for r in rows)
        for k in config["top_k"]:
            hits = sum(r["rank"] is not None and r["rank"] <= k for r in rows)
            metrics.append({
                "trait_id": trait, "scope": scope, "coverage_group": group, "method": method, "k": k,
                "n_positives": count, "n_scored": scored, "n_abstained": count - scored, "scored_fraction": scored / count,
                "abstention_fraction": (count - scored) / count, "hits": hits, "recall": hits / count,
                "guaranteed_hits_across_ties": sum(r["tie_last"] is not None and r["tie_last"] <= k for r in rows),
                "possible_hits_across_ties": sum(r["tie_first"] is not None and r["tie_first"] <= k for r in rows),
            })
    lookup = {(r["trait_id"], r["scope"], r["coverage_group"], r["method"], r["k"]): r for r in metrics}
    for row in metrics:
        for name, method in (("m0", M0), ("m1", M1), ("m3", M3)):
            baseline = lookup.get((row["trait_id"], row["scope"], row["coverage_group"], method, row["k"]))
            row[f"delta_hits_vs_{name}"] = row["hits"] - baseline["hits"] if baseline else None
    return metrics


def summarize_random(draws, config):
    grouped = defaultdict(list)
    for row in draws:
        group = "whole_pool" if row["scope"] == "global_network" else "all_groups_count_only"
        grouped[(row["trait_id"], row["scope"], group, row["seed"])].append(row["rank"])
    distributions = defaultdict(list)
    for (trait, scope, group, _), ranks in grouped.items():
        for k in config["top_k"]:
            distributions[(trait, scope, group, k, len(ranks))].append(sum(rank <= k for rank in ranks))
    return [{"trait_id": trait, "scope": scope, "coverage_group": group, "k": k,
             "n_positives": n, "n_replicates": len(hits), "mean_hits": float(np.mean(hits)),
             "p025_hits": float(np.quantile(hits, .025)), "median_hits": float(np.median(hits)),
             "p975_hits": float(np.quantile(hits, .975)), "max_hits": int(max(hits)),
             "hit_count_frequency": "|".join(f"{h}:{hits.count(h)}" for h in sorted(set(hits)))}
            for (trait, scope, group, k, n), hits in sorted(distributions.items())]
