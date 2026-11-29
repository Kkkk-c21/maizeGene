
from collections import Counter

import numpy as np
from scipy import sparse

from common import BRANCHES, FEATURES

WEIGHTS = {
    "fusion": (0.75, 0.15, 0.10),
    "domain": (1.0, 0.0, 0.0),
    "ortholog_pan": (0.0, 0.6, 0.4),
    "ortholog": (0.0, 1.0, 0.0),
    "pan": (0.0, 0.0, 1.0),
}
K_GRID = (5, 10, 20, 50)
MIN_SIMILARITY = 1e-7


def fit(features, labels, train_ids, columns):
    genes = features.gene_id.tolist()
    gene_to_row = {gene: row for row, gene in enumerate(genes)}
    train = np.array([gene_to_row[gene] for gene in train_ids])
    domain_lists = features.domains.tolist()
    counts = Counter(str(token) for i in train for token in domain_lists[i])
    vocab = {token: i for i, token in enumerate(sorted(counts))}
    weights = np.array([1 + np.log((1 + len(train)) / (1 + counts[t]))
                        for t in vocab], dtype=np.float32)
    row_ids, col_ids = [], []
    for i, tokens in enumerate(domain_lists):
        known = [vocab[token] for token in tokens if token in vocab]
        row_ids.extend([i] * len(known))
        col_ids.extend(known)
    domain = sparse.csr_matrix((np.sqrt(weights[col_ids]), (row_ids, col_ids)),
                               shape=(len(genes), len(vocab)), dtype=np.float32)
    domain_mass = np.asarray(domain.power(2).sum(axis=1)).ravel()
    numeric = {}
    metadata = {}
    for name in ("ortholog", "pan"):
        cols = columns[name]
        raw = features[cols].to_numpy(dtype=np.float64, copy=True)
        available = features["has_" + name].to_numpy()
        count_features = [i for i, col in enumerate(cols) if "identity" not in col]
        raw[:, count_features] = np.log1p(raw[:, count_features])
        rows = train[available[train]]
        keep = np.isfinite(raw[rows]).any(axis=0)
        clean = raw[:, keep]
        medians = np.nanmedian(clean[rows], axis=0) if keep.any() else np.empty(0)
        clean = np.where(np.isfinite(clean), clean, medians)
        means = clean[rows].mean(axis=0) if keep.any() else np.empty(0)
        std = clean[rows].std(axis=0) if keep.any() else np.empty(0)
        varying = std > 1e-9
        clean = (clean[:, varying] - means[varying]) / std[varying]
        norms = np.linalg.norm(clean, axis=1)
        comparable = available & (norms > 1e-9)
        clean[comparable] /= norms[comparable, None]
        clean[~comparable] = 0
        numeric[name] = clean.astype(np.float32), comparable
        metadata[name] = {
            "columns_after_all_missing_filter": [c for c, use in zip(cols, keep) if use],
            "medians": medians.tolist(), "means": means.tolist(), "std": std.tolist(),
            "kept_nonconstant": varying.tolist(),
        }
    branches = {}
    for branch in BRANCHES:
        subset = labels[labels.namespace == branch]
        references = sorted(set(subset.gene_id))
        terms = sorted(set(subset.GO_id))
        row_index = {gene: i for i, gene in enumerate(references)}
        term_index = {term: i for i, term in enumerate(terms)}
        row = subset.gene_id.map(row_index).to_numpy(dtype=int)
        col = subset.GO_id.map(term_index).to_numpy(dtype=int)
        matrix = sparse.csr_matrix((np.ones(len(subset), dtype=np.float32), (row, col)),
                                   shape=(len(references), len(terms)))
        branches[branch] = {
            "refs": np.array([gene_to_row[gene] for gene in references]),
            "terms": terms, "labels": matrix,
            "frequency": np.asarray(matrix.sum(axis=0)).ravel().astype(int),
            "evidence": {(int(r), int(c)): ref for r, c, ref in
                         zip(row, col, subset.evidence_refs)},
        }
    return {"genes": genes, "gene_to_row": gene_to_row, "domain": domain,
            "domain_mass": domain_mass, "numeric": numeric, "branches": branches,
            "preprocessing": {"domain_idf": dict(zip(vocab, weights.tolist())),
                              "numeric": metadata}}


def neighbors(model, queries, branch, mode, max_k=50, batch_size=192):
    refs = model["branches"][branch]["refs"]
    k = min(max_k, len(refs))
    all_indices = np.empty((len(queries), k), dtype=np.int32)
    all_scores = np.empty((len(queries), k), dtype=np.float32)
    for start in range(0, len(queries), batch_size):
        q = queries[start:start + batch_size]
        numerator = np.zeros((len(q), len(refs)), dtype=np.float32)
        denominator = np.zeros_like(numerator)
        for modality, weight in zip(FEATURES, WEIGHTS[mode]):
            if not weight:
                continue
            if modality == "domain":
                domain = model["domain"]
                mass = model["domain_mass"]
                intersection = (domain[q] @ domain[refs].T).toarray()
                union = mass[q, None] + mass[refs] - intersection
                valid = (mass[q, None] > 0) & (mass[refs] > 0)
                similarity = np.divide(intersection, union, out=intersection, where=valid)
                np.clip(similarity, 0, 1, out=similarity)
            else:
                vectors, present = model["numeric"][modality]
                valid = present[q, None] & present[refs]
                similarity = vectors[q] @ vectors[refs].T
                np.clip(similarity, 0, 1, out=similarity)
            numerator += weight * similarity
            denominator += weight * valid
        np.divide(numerator, denominator, out=numerator, where=denominator > 0)
        numerator[q[:, None] == refs] = 0
        if k == 0:
            continue
        boundary = np.partition(numerator, -k, axis=1)[:, -k]
        for i, values in enumerate(numerator):
            higher = np.flatnonzero(values > boundary[i])
            ties = np.flatnonzero(values == boundary[i])[:k - len(higher)]
            candidates = np.concatenate((higher, ties))
            order = np.lexsort((candidates, -values[candidates]))
            ix = candidates[order]
            all_indices[start + i] = ix
            all_scores[start + i] = values[ix]
    all_scores[all_scores <= MIN_SIMILARITY] = 0
    return all_indices, all_scores


def scores(model, branch, neighbor_rows, similarities, k):
    labels = model["branches"][branch]["labels"]
    ix = neighbor_rows[:, :k]
    values = similarities[:, :k]
    total = values.sum(axis=1, keepdims=True)
    normalized = np.divide(values, total, out=np.zeros_like(values), where=total > 0)
    edges = sparse.csr_matrix(
        (normalized.ravel(), ix.ravel(),
         np.arange(0, normalized.size + 1, ix.shape[1], dtype=np.int64)),
        shape=(len(ix), labels.shape[0]),
    )
    edges.eliminate_zeros()
    result = (edges @ labels).tocsr()
    result.sort_indices()
    return result

