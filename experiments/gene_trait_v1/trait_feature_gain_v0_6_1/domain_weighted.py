"""Unweighted and IDF Jaccard on verified raw domain membership."""

from collections import defaultdict

import numpy as np
from scipy import sparse


def load_domain(genes, columns, edges, nodes, read_rows, network_builder):
    signature = {r["id"]: r["signature_id"] for r in read_rows(nodes)}
    index = {g: i for i, g in enumerate(genes)}
    groups = defaultdict(set)
    observed = defaultdict(set)
    for r in read_rows(edges):
        if r["type"] != "HAS_DOMAIN":
            raise ValueError("Unexpected non-domain edge")
        gene = index[r["start_id"]]
        domain = r["end_id"] + "|" + signature[r["end_id"]]
        groups[domain].add(gene)
        observed[gene].add(domain)
    if any(set(ds or ()) != observed.get(i, set()) for i, ds in enumerate(columns["domains"])):
        raise ValueError("Raw domain relationships disagree with frozen v0.4 features")
    # The v0.5 sparse projection depends on original connector insertion order.
    ppr = network_builder.projection(groups, len(genes))
    domain_ids = sorted(groups)
    df = np.array([len(groups[d]) for d in domain_ids])
    weights = np.log((len(genes) + 1) / (df + 1))
    rows = [g for d in domain_ids for g in sorted(groups[d])]
    cols = np.repeat(np.arange(len(df)), df)
    incidence = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(genes), len(df)))
    return incidence, weights, ppr, domain_ids, df


def weighted_jaccard(incidence, weights, seeds):
    scaled = incidence.multiply(weights).tocsr()
    intersect = (scaled @ incidence[seeds].T).toarray()
    mass = np.asarray(scaled.sum(axis=1)).ravel()
    union = mass[:, None] + mass[seeds] - intersect
    comparable = (mass[:, None] > 0) & (mass[seeds] > 0)
    return np.divide(intersect, union, out=np.zeros_like(intersect), where=comparable), comparable


def score_domains(kernel, domains, incidence, weights, genes, seeds, config):
    raw, valid = kernel.jaccard(domains, seeds)
    score, _, _ = kernel.aggregate_neighbors(raw, valid, genes, seeds, config["domain_k"])
    raw, valid = weighted_jaccard(incidence, weights, seeds)
    weighted, _, _ = kernel.aggregate_neighbors(raw, valid, genes, seeds, config["domain_k"])
    return np.round(score, config["decimals"]), np.round(weighted, config["decimals"])
