"""Strict training-fold transforms, comparisons and positive-only genome ranking."""

import numpy as np
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, f1_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.preprocessing import StandardScaler


GRID = [(c, intercept) for c in (.1, 1., 10.) for intercept in (True, False)]
K = (10, 20, 50, 100, 443)


def inner_splits(train, labels, groups, seed):
    y = labels[train]
    if groups is None:
        indices = StratifiedKFold(3, shuffle=True, random_state=seed).split(train, y)
    else:
        indices = StratifiedGroupKFold(3, shuffle=True, random_state=seed).split(train, y, groups[train])
    result = [(train[a], train[b]) for a, b in indices if len(np.unique(y[a])) == len(np.unique(y[b])) == 2]
    if len(result) < 2:
        raise ValueError("Too few usable inner folds")
    return result


def prepare(matrix, target):
    kept = np.isfinite(matrix).sum(axis=0) >= 2
    finite = np.isfinite(matrix[:, kept]).any(axis=1)
    if not kept.any() or len(np.unique(target[finite])) != 2:
        raise ValueError("Insufficient training coverage for logistic regression")
    imp = SimpleImputer(strategy="median")
    scaler = StandardScaler()
    values = scaler.fit_transform(imp.fit_transform(matrix[finite][:, kept]))
    return kept, finite, imp, scaler, values


def classify(known, scores, threshold):
    usable = np.isfinite(scores)
    y, s = known[usable], scores[usable]
    if len(np.unique(y)) != 2:
        return None, None, None
    return roc_auc_score(y, s), average_precision_score(y, s), f1_score(y, s >= threshold, zero_division=0)


def train_lr(features, variant, train, labels, inner):
    results = np.zeros(len(GRID))
    counts = np.zeros(len(GRID))
    for build, test in inner:
        x, _ = features.assemble(variant, build, build)
        z, _ = features.assemble(variant, build, test)
        try:
            kept, finite, imp, scaler, values = prepare(x, labels[build])
        except ValueError:
            continue
        raw = z[:, kept]
        eligible = np.isfinite(raw).any(axis=1)
        if len(np.unique(labels[test][eligible])) != 2:
            continue
        z_values = scaler.transform(imp.transform(raw[eligible]))
        for i, (c, intercept) in enumerate(GRID):
            lr = LogisticRegression(C=c, fit_intercept=intercept, solver="liblinear", max_iter=2000, random_state=0)
            lr.fit(values, labels[build][finite])
            results[i] += roc_auc_score(labels[test][eligible], lr.decision_function(z_values))
            counts[i] += 1
    if not counts.max():
        return None
    means = np.divide(results, counts, out=np.full(len(GRID), -np.inf), where=counts > 0)
    c, intercept = GRID[int(np.argmax(means))]
    x, names = features.assemble(variant, train, train)
    kept, finite, imp, scaler, values = prepare(x, labels[train])
    lr = LogisticRegression(C=c, fit_intercept=intercept, solver="liblinear", max_iter=2000, random_state=0)
    lr.fit(values, labels[train][finite])
    return {"kept": kept, "imputer": imp, "scaler": scaler, "estimator": lr, "names": names,
            "train_gene_count": int(finite.sum()), "c": c, "fit_intercept": intercept,
            "inner_auc": float(means.max()), "anchor_ids": [features.gene_ids[i] for i in train]}


def predict_lr(features, variant, train, fitted, positions=None, explain=False):
    n = len(features.gene_ids) if positions is None else len(positions)
    scores, contribution, observed = np.full(n, np.nan), [""] * n, np.zeros(n, dtype=int)
    if fitted is None:
        return scores, contribution, observed
    raw, names = features.assemble(variant, train, positions)
    if names != fitted["names"]:
        raise ValueError("Fold feature schema changed")
    x = raw[:, fitted["kept"]]
    observed = np.isfinite(x).sum(axis=1)
    eligible = observed > 0
    if not eligible.any():
        return scores, contribution, observed
    values = fitted["scaler"].transform(fitted["imputer"].transform(x[eligible]))
    scores[eligible] = fitted["estimator"].predict_proba(values)[:, 1]
    if explain:
        weights = fitted["estimator"].coef_[0]
        labels = np.asarray(names)[fitted["kept"]]
        for i, row in zip(np.flatnonzero(eligible), values * weights):
            live = np.flatnonzero(np.isfinite(x[i]))
            top = live[np.argsort(-np.abs(row[live]), kind="stable")[:3]]
            contribution[i] = "|".join(f"{labels[j]}={row[j]:+.5f}" for j in top)
    return scores, contribution, observed


def best_threshold(y, score):
    valid = np.isfinite(score)
    if len(np.unique(y[valid])) != 2:
        return np.inf
    y, score = y[valid], score[valid]
    levels = np.unique(score)
    return max(levels, key=lambda x: (f1_score(y, score >= x, zero_division=0), x))


def rank_map(scores, pool):
    scored = pool[np.isfinite(scores[pool])]
    ordering = scored[np.lexsort((scored, -scores[scored]))]
    rank = np.zeros(len(scores), dtype=int)
    rank[ordering] = np.arange(1, len(ordering) + 1)
    return rank


def evaluate_fold(split_name, fold_id, train, test, groups, score_map, thresholds, labels, genes):
    n = len(genes)
    pool = np.setdiff1d(np.arange(n), train)
    positive = test[labels[test] == 1]
    comparisons = []
    methods = tuple(score_map)
    definitions = [("per_method_coverage", methods, pool, test)]
    main = tuple(m for m in ("M0_random", "M1_domain", "M2_domain_PPR", "M4_multimodal_LR") if m in methods)
    if len(main) >= 2:
        common = np.logical_and.reduce([np.isfinite(score_map[m]) for m in main])
        definitions.append(("main_common", main, pool[common[pool]], test[common[test]]))
    for base, model in [
        ("M1_domain", "M4_multimodal_LR"), ("M2_domain_PPR", "M4_multimodal_LR"),
        ("M0_random", "M4_multimodal_LR"), ("M4_network_only_LR", "M4_multimodal_LR"),
        ("M4_expression_only_LR", "M4_multimodal_LR"), ("M4_Walley_only_LR", "M4_multimodal_LR"),
        ("M3_author_workbook_LR", "M4_multimodal_LR"),
        ("M1_domain", "M3_author_workbook_LR"), ("M2_domain_PPR", "M3_author_workbook_LR"),
    ]:
        if base in score_map and model in score_map:
            mask = np.isfinite(score_map[base]) & np.isfinite(score_map[model])
            author = "author_workbook" in base or "author_workbook" in model
            definitions.append((f"{base}__{model}", (base, model), None if author else pool[mask[pool]], test[mask[test]]))
    metrics, ranks = [], []
    for scope, models, candidates, classified in definitions:
        pair = {}
        for model in models:
            s = score_map[model]
            auc, ap, f1 = classify(labels[classified], s[classified], thresholds[model])
            coverage = int(np.isfinite(s[classified]).sum())
            row = {"split": split_name, "fold": fold_id, "scope": scope, "method": model,
                   "n_train": len(train), "n_test_historical_labels": len(test), "n_test_classification_pool": len(classified),
                   "n_classified": coverage, "n_test_positives": len(positive),
                   "classification_coverage": coverage / len(test), "roc_auc": auc, "auprc_average_precision": ap, "f1": f1,
                   "threshold": float(thresholds[model]) if np.isfinite(thresholds[model]) else None}
            if candidates is not None and "author_workbook" not in model:
                by_gene = rank_map(s, candidates)
                scores = s[candidates[np.isfinite(s[candidates])]]
                row["genome_candidate_pool"] = len(candidates)
                row["genome_scored"] = len(scores)
                row["genome_coverage_relative_to_eligible_universe"] = len(scores) / len(pool)
                row["genome_abstention_relative_to_eligible_universe"] = 1 - len(scores) / len(pool)
                row["n_ranked_heldout_positives"] = int(np.count_nonzero(by_gene[positive]))
                for k in K:
                    row[f"hits_at_{k}"] = int(((by_gene[positive] > 0) & (by_gene[positive] <= k)).sum())
                    row[f"recall_at_{k}"] = row[f"hits_at_{k}"] / len(positive)
                for i in positive:
                    rank = int(by_gene[i])
                    value = float(s[i]) if np.isfinite(s[i]) else None
                    first = 1 + int((scores > s[i]).sum()) if rank else None
                    last = first + int((scores == s[i]).sum()) - 1 if rank else None
                    ranks.append({"split": split_name, "fold": fold_id, "scope": scope, "method": model,
                                  "gene_id": genes[i], "family_proxy": int(groups[i]), "score": value,
                                  "rank": rank or None, "tie_first": first, "tie_last": last,
                                  "status": "ranked" if rank else "abstained_or_outside_common_pool"})
                pair[model] = by_gene
            metrics.append(row)
        if "__" in scope:
            base, model = models
            ref, alt = metrics[-2:]
            for i in positive:
                a = int(pair[base][i]) if base in pair else 0
                b = int(pair[model][i]) if model in pair else 0
                comparisons.append({"split": split_name, "fold": fold_id, "comparison": scope, "gene_id": genes[i],
                                    "baseline_rank": a or None, "model_rank": b or None,
                                    "delta_rank_model_minus_baseline": b-a if a and b else None,
                                    "baseline_roc_auc": ref["roc_auc"], "model_roc_auc": alt["roc_auc"],
                                    "classification_pool": len(classified), "genome_pool": len(candidates) if candidates is not None else None})
    return metrics, ranks, comparisons
