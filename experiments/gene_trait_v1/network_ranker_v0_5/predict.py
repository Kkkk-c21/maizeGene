"""Genome-wide positive-seed network scores and graph diagnostics."""

from collections import defaultdict

import numpy as np
from scipy.stats import spearmanr

from evaluate import M2, M3, M4, network_scores
from network_builder import LAYERS
from network_rwr import modalities


def ranked(values, positions):
    positions = positions[np.isfinite(values[positions])]
    order = positions[np.lexsort((positions, -values[positions]))]
    return {int(i): rank for rank, i in enumerate(order, 1)}


def diagnostic(trait, method, graph, scores, candidate):
    scored = candidate[np.isfinite(scores[candidate])]
    order = list(ranked(scores, scored))
    top = np.asarray(order[:100], dtype=int)
    giant = int(np.argmax(graph.component_sizes))
    degree_cutoff = float(np.quantile(graph.degree[scored], .99)) if len(scored) else None
    degree = graph.degree[scored]
    strength = graph.strength[scored]
    def correlation(values):
        return float(spearmanr(values, scores[scored]).statistic) if np.unique(values).size > 1 and np.unique(scores[scored]).size > 1 else None
    return {"trait_id": trait, "method": method, "n_scored_nonseeds": len(scored),
            "spearman_score_degree": correlation(degree), "spearman_score_strength": correlation(strength),
            "median_degree_scored": float(np.median(degree)) if len(scored) else None,
            "median_degree_top100": float(np.median(graph.degree[top])) if len(top) else None,
            "degree_p99_scored": degree_cutoff,
            "top100_at_or_above_degree_p99": int((graph.degree[top] >= degree_cutoff).sum()) if len(top) else None,
            "n_scored_in_largest_component": int((graph.component[scored] == giant).sum()),
            "top100_in_largest_component": int((graph.component[top] == giant).sum()), "n_top": len(top)}


def predict(model, graphs, trait, labels, excluded, config):
    seed_ids = model.validate_genes(labels, "prediction seeds")
    train = [model.position[gene] for gene in seed_ids]
    genes = model.genes
    reference = np.array([g not in labels and g not in excluded for g in genes])
    scores, masks, fits, convergence = network_scores(graphs, train, reference, config)
    indices = np.arange(len(genes))
    primary = scores[M3]
    ranks = ranked(primary, indices)
    subgroups = {m: np.flatnonzero(masks == m) for m in range(1, 8)}
    group_ranks = {i: rank for members in subgroups.values() for i, rank in ranked(scores[M4], members).items()}
    reachable = {key: defaultdict(list) for key in (*LAYERS, "multiplex")}
    for layer, groups in reachable.items():
        for i in train:
            if graphs[layer].degree[i]:
                groups[int(graphs[layer].component[i])].append(genes[i])
    evidence_keys = {"domain": "HAS_DOMAIN", "ortholog": "ORTHOLOG_OF", "pan": "MEMBER_OF_PAN_GENE"}
    layer_values = dict(zip(LAYERS, (scores[M2], scores["ortholog_RWR"], scores["pan_RWR"])))
    rows = []
    for i, gene in enumerate(genes):
        raw_layers = [layer for layer in LAYERS if np.isfinite(layer_values[layer][i])]
        status = "known_seed" if gene in labels else "exploratory_candidate" if i in ranks else "abstained"
        reason = ""
        if i not in ranks:
            reason = "no_incident_network_edge" if graphs["multiplex"].degree[i] == 0 else "component_has_no_training_seed"
        references = [f"{evidence_keys[layer]}:component={graphs[layer].component[i]}" for layer in raw_layers]
        if i in ranks:
            references.append(f"multiplex:component={graphs['multiplex'].component[i]}")
        if gene in labels:
            references.append(labels[gene]["reference"])
        rows.append({
            "gene_id": gene, "trait_id": trait["trait_id"], "model_version": config["model_version"],
            **{f"{layer}_score": float(layer_values[layer][i]) if layer in raw_layers else None for layer in LAYERS},
            "network_score": float(primary[i]) if i in ranks else None, "rank": ranks.get(i),
            "rank_scope": "whole_genome_multiplex", "available_modalities": "|".join(raw_layers) or "none",
            "layer_fusion_score": float(scores[M4][i]) if i in group_ranks else None,
            "layer_fusion_rank_within_group": group_ranks.get(i), "layer_fusion_group": modalities(masks[i]),
            "status": status, "prediction_status": "scored" if i in ranks else "abstained",
            "evidence_refs": "|".join(references), "abstention_reason": reason,
            "connected_seed_gene_ids": "|".join(reachable["multiplex"][int(graphs["multiplex"].component[i])]),
            "known_seed_endpoint": labels[gene].get("endpoint", "") if gene in labels else "",
        })
    diagnostics = [diagnostic(trait["trait_id"], method, graphs[layer], scores[method], np.flatnonzero(reference))
                   for method, layer in ((M2, "domain"), (M3, "multiplex"), ("ortholog_RWR", "ortholog"), ("pan_RWR", "pan"))]
    return rows, diagnostics, {"calibration": fits, "convergence": convergence}
