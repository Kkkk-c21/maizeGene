
from collections import defaultdict
import hashlib

import numpy as np

from common import SEED

GENE_K = (5, 10, 20)
CONCEPT_K = (10, 50, 100)
BOOTSTRAPS = 500
PROTOCOL = {
    "gene_to_GO": "Macro recall over held-out genes with positives in each branch. "
                  "Denominator includes positives absent from the training vocabulary.",
    "GO_to_gene": "Macro recall over training vocabulary terms with held-out positives. "
                  "All held-out genes are the candidate pool, including genes without a branch label.",
    "ties": "GO IDs or B73 gene IDs in ascending order; positive KNN scores alone receive ranks.",
    "first_positive": "Median first known-positive rank over terms with a ranked positive; report miss count.",
    "intervals": "Percentile bootstrap across genes or GO terms, 500 resamples, conditional on frozen split.",
    "baselines": "Uniform random on full candidate sets; training GO frequency for gene-to-GO only.",
}


def summary(values, uncertainty, median=False):
    values = np.asarray(values, dtype=np.float64)
    if not len(values):
        return {"estimate": None, "ci95": None, "n": 0}
    stat = np.median if median else np.mean
    ci = None
    if uncertainty:
        rng = np.random.default_rng(SEED)
        stats = [stat(values[rng.integers(0, len(values), len(values))])
                 for _ in range(BOOTSTRAPS)]
        ci = np.percentile(stats, [2.5, 97.5]).tolist()
    return {"estimate": float(stat(values)), "ci95": ci, "n": len(values)}


def permutation(n, branch, key, axis):
    token = f"{SEED}/{branch}/{key}/{axis}".encode()
    seed = int.from_bytes(hashlib.sha256(token).digest()[:8], "little")
    ranks = np.empty(n, dtype=np.int32)
    ranks[np.random.default_rng(seed).permutation(n)] = np.arange(1, n + 1)
    return ranks


def ranks(indices, values, expected):
    order = np.lexsort((indices, -values))
    return {idx: rank for rank, idx in enumerate(indices[order], 1) if idx in expected}


def evaluate(labels, query_ids, terms, branch, method, matrix=None, frequency=None,
             uncertainty=False):
    query_map = {gene: i for i, gene in enumerate(query_ids)}
    term_map = {term: j for j, term in enumerate(terms)}
    truth = defaultdict(set)
    by_term = defaultdict(set)
    subset = labels[labels.namespace == branch]
    for gene, term in subset[["gene_id", "GO_id"]].itertuples(index=False, name=None):
        i = query_map[gene]
        j = term_map.get(term)
        truth[i].add(term)
        if j is not None:
            by_term[j].add(i)
    observed_terms = set(subset.GO_id)
    gene_recall, term_recall = defaultdict(list), defaultdict(list)
    vocabulary_recall, score_recall = [], []
    if method == "frequency":
        order = np.lexsort((np.arange(len(terms)), -frequency))
        baseline_ranks = np.empty(len(order), dtype=int)
        baseline_ranks[order] = np.arange(1, len(order) + 1)
    for i, positives in truth.items():
        known = {term_map[term] for term in positives if term in term_map}
        vocabulary_recall.append(len(known) / len(positives))
        if method == "random":
            uniform = permutation(len(terms), branch, query_ids[i], "term")
            row_ranks = [uniform[j] for j in known]
        elif method == "frequency":
            row_ranks = [baseline_ranks[j] for j in known]
        else:
            start, end = matrix.indptr[i:i + 2]
            row_ranks = list(ranks(matrix.indices[start:end], matrix.data[start:end],
                                   known).values())
        score_recall.append(len(row_ranks) / len(positives))
        for k in GENE_K:
            gene_recall[k].append(sum(rank <= k for rank in row_ranks) / len(positives))
    terms_detail = []
    first = []
    if method != "frequency":
        csc = matrix.tocsc() if matrix is not None else None
        for j, positives in sorted(by_term.items()):
            if method == "random":
                uniform = permutation(len(query_ids), branch, terms[j], "gene")
                known_ranks = [uniform[i] for i in positives]
            else:
                start, end = csc.indptr[j:j + 2]
                known_ranks = list(ranks(csc.indices[start:end], csc.data[start:end],
                                         positives).values())
            first_rank = int(min(known_ranks)) if known_ranks else None
            if first_rank is not None:
                first.append(first_rank)
            detail = {"GO_id": terms[j], "known_positives": len(positives),
                      "ranked_positives": len(known_ranks), "first_positive_rank": first_rank}
            for k in CONCEPT_K:
                recall = sum(rank <= k for rank in known_ranks) / len(positives)
                term_recall[k].append(recall)
                detail[f"recall_at_{k}"] = recall
            terms_detail.append(detail)
    scorable = np.diff(matrix.indptr) > 0 if matrix is not None else np.ones(len(query_ids), bool)
    return {
        "candidate_genes": len(query_ids),
        "labeled_genes": len(truth),
        "known_positive_pairs": len(subset),
        "observed_terms": len(observed_terms),
        "evaluable_terms": len(by_term),
        "out_of_training_vocab_terms": len(observed_terms) - len(by_term),
        "scored_genes": int(scorable.sum()),
        "unscored_fraction": 1 - float(scorable.mean()),
        "labeled_unscored_fraction": (
            1 - float(scorable[list(truth)].mean()) if truth else None
        ),
        "known_label_vocab_coverage": summary(vocabulary_recall, uncertainty),
        "known_label_scored_coverage": summary(score_recall, uncertainty),
        "gene_to_GO": {f"recall_at_{k}": summary(gene_recall[k], uncertainty) for k in GENE_K},
        "GO_to_gene": ({f"recall_at_{k}": summary(term_recall[k], uncertainty)
                       for k in CONCEPT_K} if method != "frequency" else None),
        "first_positive_rank_median": summary(first, uncertainty, median=True),
        "terms_with_no_ranked_positive": len(by_term) - len(first) if method != "frequency" else None,
    }, terms_detail
