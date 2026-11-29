"""Replay Section5's logistic-regression holdout on the public training workbook."""

import argparse
import csv
import hashlib
import json
import platform
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import openpyxl
import sklearn
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegressionCV
from sklearn.metrics import average_precision_score, f1_score, roc_auc_score
from sklearn.model_selection import GridSearchCV
from threadpoolctl import threadpool_limits


TRAIN_SHA256 = "82db4a703c0c25bd2901d510dd25928771c7216c133bee9aaad65297ae0f34bf"
SOURCE_COMMIT = "4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb"
PARAM_GRID = {
    "fit_intercept": [True, False],
    "solver": ["newton-cg", "lbfgs", "liblinear", "sag", "saga"],
    "random_state": [0],
    "max_iter": [10000],
}


def load_author_training(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != TRAIN_SHA256:
        raise ValueError("Expected the exact public Section5 train.xlsx workbook")
    workbook = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        header, *rows = workbook.active.values
    finally:
        workbook.close()
    genes = [row[1] for row in rows]
    labels = np.array([row[0] for row in rows], dtype=int)
    features = np.array([row[2:] for row in rows], dtype=float)
    if (
        features.shape != (68, 124)
        or list(header[:2]) != ["label", "00gene"]
        or len(set(genes)) != 68
        or set(header[2:70]) != set(genes)
        or list(header[70:74]) != ["eccentricity", "closeness", "degree", "eigen_centrality"]
        or not all(name.startswith("trans-") for name in header[74:105])
        or not all(name.startswith("ribo-") for name in header[105:])
        or list(np.bincount(labels)) != [34, 34]
        or not np.isfinite(features).all()
    ):
        raise ValueError("Unexpected public training schema or label distribution")
    anchor_column = {gene: column for column, gene in enumerate(header[2:70])}
    anchor_order = [anchor_column[gene] for gene in genes]
    distances = features[:, anchor_order]
    if not np.array_equal(distances, distances.T) or np.any(distances.diagonal()):
        raise ValueError("Distance block must be symmetric with a zero diagonal")
    return labels, distances, features[:, 68:72], features[:, 72:]


def evaluate_split(task):
    repeat, order, labels, distances, topology, expression = task
    train, validation = order[:55], order[55:]
    if len(np.unique(labels[validation])) != 2:
        raise ValueError(f"Repeat {repeat} has a single-class validation set")
    graph = np.column_stack((distances[:, train], topology))
    variants = {
        "integrative": np.column_stack((graph, expression)),
        "interactome": graph,
        "expression": expression,
    }
    folds = []
    with threadpool_limits(limits=1):
        for variant, matrix in variants.items():
            search = GridSearchCV(
                LogisticRegressionCV(cv=5), PARAM_GRID, cv=5,
                scoring="roc_auc", refit=True, n_jobs=1, error_score="raise",
            )
            with warnings.catch_warnings(record=True) as captured:
                warnings.simplefilter("always", ConvergenceWarning)
                search.fit(matrix[train], labels[train])
            probabilities = search.predict_proba(matrix[validation])[:, 1]
            folds.append({
                "repeat": repeat,
                "variant": variant,
                "features": matrix.shape[1],
                "positive_in_validation": int(labels[validation].sum()),
                "roc_auc": roc_auc_score(labels[validation], probabilities),
                "f1": f1_score(labels[validation], search.predict(matrix[validation]),
                               zero_division=0),
                "average_precision": average_precision_score(labels[validation], probabilities),
                "solver": search.best_params_["solver"],
                "fit_intercept": search.best_params_["fit_intercept"],
                "C": float(search.best_estimator_.C_[0]),
                "convergence_warnings": sum(
                    issubclass(item.category, ConvergenceWarning) for item in captured
                ),
                "selected_refit_hit_iteration_limit": bool(
                    search.best_estimator_.n_iter_.max() >= PARAM_GRID["max_iter"][0]
                ),
                "validation_row_indices": " ".join(map(str, validation)),
            })
    return folds


def replay(labels, distances, topology, expression, seed, jobs):
    rng = np.random.RandomState(seed)
    tasks = [
        (repeat, rng.permutation(len(labels)), labels, distances, topology, expression)
        for repeat in range(1, 21)
    ]
    if jobs == 1:
        return [row for task in tasks for row in evaluate_split(task)]
    folds = []
    with ProcessPoolExecutor(max_workers=jobs) as executor:
        for repeat, rows in enumerate(executor.map(evaluate_split, tasks), start=1):
            folds.extend(rows)
            print(f"Completed repeat {repeat}/20", flush=True)
    return folds


def summarize(folds):
    result = {}
    for variant in ("integrative", "interactome", "expression"):
        rows = [row for row in folds if row["variant"] == variant]
        result[variant] = {
            metric: {
                "mean": float(np.mean([row[metric] for row in rows])),
                "sd": float(np.std([row[metric] for row in rows], ddof=1)),
            }
            for metric in ("roc_auc", "f1", "average_precision")
        }
        result[variant]["repeats"] = len(rows)
        result[variant]["repeats_with_convergence_warnings"] = sum(
            row["convergence_warnings"] > 0 for row in rows
        )
        result[variant]["repeats_with_selected_fit_at_iteration_limit"] = sum(
            row["selected_refit_hit_iteration_limit"] for row in rows
        )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--train", required=True, type=Path, help="Public INM train.xlsx")
    parser.add_argument("--output", required=True, type=Path, help="New results directory")
    parser.add_argument("--seed", default=20261112, type=int)
    parser.add_argument("--jobs", default=4, type=int, choices=range(1, 9))
    args = parser.parse_args()
    training = load_author_training(args.train)
    args.output.mkdir()
    folds = replay(*training, seed=args.seed, jobs=args.jobs)
    with (args.output / "fold_metrics.csv").open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(folds[0]))
        writer.writeheader()
        writer.writerows(folds)
    result = {
        "scope": "Internal replay of public INM training labels, with paired feature ablations",
        "source_commit": SOURCE_COMMIT,
        "workbook_sha256": TRAIN_SHA256,
        "seed": args.seed,
        "outer_train": 55,
        "outer_validation": 13,
        "outer_stratified": False,
        "grid": PARAM_GRID,
        "python": platform.python_version(),
        "scikit_learn": sklearn.__version__,
        "numpy": np.__version__,
        "openpyxl": openpyxl.__version__,
        "metrics": summarize(folds),
    }
    with (args.output / "summary.json").open("x", encoding="utf-8") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
