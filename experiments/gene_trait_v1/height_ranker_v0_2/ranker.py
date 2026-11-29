
"""Trait-agnostic similarity scoring and coverage-stratified percentile ranking."""
from dataclasses import dataclass
from pathlib import Path
from collections.abc import Mapping

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.sparse import csr_matrix

MODALITIES = ("domain", "ortholog", "pan")
PATTERNS = ("domain", "ortholog", "pan", "domain|ortholog", "domain|pan",
            "ortholog|pan", "domain|ortholog|pan", "none")

@dataclass
class RankedTrait:
    predictions: list[dict]
    reference: dict
    reference_gene_ids: tuple[str, ...]

def feature_columns(matrix):
    if isinstance(matrix, (str, Path)):
        matrix = pq.read_table(matrix)
    if isinstance(matrix, pa.Table):
        return matrix.to_pydict()
    if isinstance(matrix, Mapping):
        return matrix
    raise TypeError("feature_matrix must be a Parquet path, PyArrow table or column mapping")

def binary_sets(values):
    index, columns, row_ptr = {}, [], [0]
    for row in values:
        for value in sorted(set(row or ())):
            columns.append(index.setdefault(value, len(index)))
        row_ptr.append(len(columns))
    return csr_matrix((np.ones(len(columns)), columns, row_ptr),
                      shape=(len(values), len(index)))

def jaccard(values, seed_rows):
    x = binary_sets(values)
    shared = (x @ x[seed_rows].T).toarray()
    n = x.getnnz(axis=1)
    possible = (n[:, None] > 0) & (n[seed_rows][None, :] > 0)
    union = n[:, None] + n[seed_rows][None, :] - shared
    result = np.divide(shared, union, out=np.zeros_like(shared), where=possible)
    return result, possible

def ortholog_similarity(features, seed_rows):
    names = ("count", "one2one", "one2many", "many2many", "identity_mean", "identity_max", "identity_sd")
    taxa = sorted(k.split("_")[1] for k in features if k.startswith("ortholog_") and k.endswith("_count"))
    dims = (len(features["gene_id"]), len(seed_rows))
    total, shared_taxa = np.zeros(dims), np.zeros(dims, dtype=int)
    for taxon in taxa:
        matrix = np.asarray([features[f"ortholog_{taxon}_{n}"] for n in names], dtype=float).T.copy()
        good = (matrix[:, 0] > 0) & np.isfinite(matrix).all(axis=1)
        if np.any(matrix[good] < 0):
            raise ValueError(f"Negative ortholog profile value in taxon {taxon}")
        matrix[~good] = 0
        matrix[:, :4] = np.log1p(matrix[:, :4]) / np.log(101)
        matrix[:, 4:] /= 100
        norm = np.linalg.norm(matrix, axis=1)
        unit = np.divide(matrix, norm[:, None], out=np.zeros_like(matrix), where=norm[:, None] > 0)
        shared = good[:, None] & good[seed_rows][None, :]
        total += np.clip(unit @ unit[seed_rows].T, 0, 1) * shared
        shared_taxa += shared
    return np.divide(total, shared_taxa, out=np.zeros_like(total), where=shared_taxa > 0), shared_taxa > 0

def pan_similarity(features, seed_rows):
    group_score, comparable = jaccard(features["pan_groups"], seed_rows)
    totals = np.asarray(features["pan_member_models"], dtype=float)
    valid = np.isfinite(totals) & (totals > 0)
    comparable &= valid[:, None] & valid[seed_rows][None, :]
    larger = np.maximum(totals[:, None], totals[seed_rows][None, :])
    smaller = np.minimum(totals[:, None], totals[seed_rows][None, :])
    ratio = np.divide(smaller, larger, out=np.zeros_like(larger), where=comparable)
    return (group_score + ratio) / 2, comparable

def aggregate_neighbors(sim, comparable, genes, seed_rows, k):
    comparable[seed_rows, np.arange(len(seed_rows))] = False
    candidate = np.where(comparable, sim, -1)
    order = np.argsort(-candidate, axis=1, kind="stable")[:, :k]
    top = np.take_along_axis(candidate, order, axis=1)
    n = (top >= 0).sum(axis=1)
    score = np.divide(np.maximum(top, 0).sum(axis=1), n, out=np.full(len(genes), np.nan), where=n > 0)
    # Seed columns were sorted by gene ID before scoring, which also makes neighbor ties reproducible.
    neighbors = [[(genes[seed_rows[j]], float(s)) for j, s in zip(ix, vs) if s >= 0]
                 for ix, vs in zip(order, top)]
    return score, neighbors, comparable.sum(axis=1)

def empirical_mid_cdf(raw, reference_mask, min_n, min_distinct):
    fitted = np.sort(raw[reference_mask & np.isfinite(raw)])
    n = len(fitted)
    distinct = int(np.unique(fitted).size)
    result = np.full(len(raw), np.nan)
    if n >= min_n and distinct >= min_distinct:
        valid = np.isfinite(raw)
        lo = np.searchsorted(fitted, raw[valid], side="left")
        hi = np.searchsorted(fitted, raw[valid], side="right")
        result[valid] = (lo + hi) / (2 * n)
    return result, {"n_scored":n,"n_distinct":distinct,
                    "minimum":float(fitted[0]) if n else None,"maximum":float(fitted[-1]) if n else None,
                    "status":"fitted" if np.isfinite(result).any() else "insufficient_reference"}

def descending_ranks(scores, genes, positions):
    order = sorted((i for i in positions if np.isfinite(scores[i])), key=lambda i: (-scores[i], genes[i]))
    ranks = {}
    a = 0
    while a < len(order):
        b = a + 1
        while b < len(order) and scores[order[a]] == scores[order[b]]:
            b += 1
        for offset, i in enumerate(order[a:b], a + 1):
            ranks[i] = (offset, a + 1, b)
        a = b
    return ranks

def rank_genes(trait_id, seed_gene_ids, feature_matrix, config):
    """Return per-gene rows plus label-free reference metadata.

    Training genes are excluded from their own comparisons and the reference.
    Optional reference_exclude_gene_ids is only a quarantine list. Trait
    evidence and novelty are joined by the caller after scoring.
    """
    if not isinstance(trait_id, str) or not trait_id.strip():
        raise ValueError("trait_id is required")
    features = feature_columns(feature_matrix)
    genes = list(features["gene_id"])
    positions = {g:i for i,g in enumerate(genes)}
    seed_set = set(seed_gene_ids)
    seeds = sorted(seed_set)
    if not genes or len(positions) != len(genes) or any(not isinstance(g, str) or not g for g in genes):
        raise ValueError("feature_matrix must contain nonempty, unique gene IDs")
    if not seeds or not set(seeds) <= positions.keys():
        raise ValueError("Provide at least one seed, all seeds must occur in feature_matrix")
    k = int(config["k_neighbors"])
    decimals = int(config["score_decimal_places"])
    if k < 1 or decimals < 0:
        raise ValueError("Invalid neighbor count or precision")
    seed_rows = np.array([positions[g] for g in seeds], dtype=int)
    reference_exclusion = set(seeds) | set(config.get("reference_exclude_gene_ids", ()))
    ref_mask = np.array([g not in reference_exclusion for g in genes])

    raw, pct, neighbors, n_comparable, reference, modality_ranks = {}, {}, {}, {}, {}, {}
    for name, func in (("domain", lambda: jaccard(features["domains"], seed_rows)),
                       ("ortholog", lambda: ortholog_similarity(features, seed_rows)),
                       ("pan", lambda: pan_similarity(features, seed_rows))):
        similarity, available = func()
        values, neighbors[name], n_comparable[name] = aggregate_neighbors(similarity, available, genes, seed_rows, k)
        if np.isinf(values).any() or np.any((values < 0) | (values > 1 + 1e-12)):
            raise ValueError(f"Unexpected {name} similarity")
        raw[name] = np.round(values, decimals)
        pct[name], reference[name] = empirical_mid_cdf(raw[name], ref_mask,
            config["minimum_reference_size"], config["minimum_distinct_reference_values"])
        modality_ranks[name] = descending_ranks(raw[name], genes, range(len(genes)))

    raw_stack = np.stack([raw[m] for m in MODALITIES], axis=1)
    pct_stack = np.stack([pct[m] for m in MODALITIES], axis=1)
    raw_valid = np.isfinite(raw_stack)
    n_mod = raw_valid.sum(axis=1)
    calibrated = (n_mod > 0) & (np.isfinite(pct_stack).sum(axis=1) == n_mod)
    scores = np.divide(np.nansum(pct_stack, axis=1), n_mod, out=np.full(len(genes), np.nan), where=calibrated)
    scores = np.round(scores, decimals)
    groups = ["|".join(m for m, good in zip(MODALITIES, flags) if good) or "none" for flags in raw_valid]
    strata_ranks = {}
    for group in PATTERNS:
        strata_ranks.update(descending_ranks(scores, genes, (i for i, g in enumerate(groups) if g == group)))

    predictions = []
    for i, gene in enumerate(genes):
        rank, first, last = strata_ranks.get(i, (None, None, None))
        status = ("abstained_no_comparable_features" if n_mod[i] == 0 else
                  "insufficient_reference" if not calibrated[i] else
                  "scored_full_coverage" if n_mod[i] == len(MODALITIES) else "scored_partial_coverage")
        support = sorted({seed for m in MODALITIES for seed, similarity in neighbors[m][i] if similarity > 0})
        row = {
            "trait_id":trait_id, "gene_id":gene, "score":float(scores[i]) if rank is not None else None,
            "rank":rank, "coverage_group":groups[i], "n_scored_modalities":int(n_mod[i]),
            "rank_scope":"within_exact_coverage_group", "tie_first_rank":first, "tie_last_rank":last,
            "supporting_seed_genes":"|".join(support), "evidence_status":"not_annotated",
            "prediction_status":status, "model_version":config["model_version"],
            "training_seed":gene in seed_set,
        }
        for m in MODALITIES:
            row[m+"_score"] = float(raw[m][i]) if raw_valid[i, MODALITIES.index(m)] else None
            row[m+"_percentile"] = float(pct[m][i]) if np.isfinite(pct[m][i]) else None
            row[m+"_rank"] = modality_ranks[m].get(i, (None,))[0]
            row[m+"_comparable_seed_count"] = int(n_comparable[m][i])
            row[m+"_top_neighbors"] = "|".join(f"{g}:{v:.8f}" for g,v in neighbors[m][i])
        predictions.append(row)
    order = {g:i for i,g in enumerate(PATTERNS)}
    predictions.sort(key=lambda r:(order[r["coverage_group"]], r["rank"] is None, r["rank"] or 0, r["gene_id"]))
    return RankedTrait(predictions, reference, tuple(sorted(g for g, include in zip(genes, ref_mask) if include)))
