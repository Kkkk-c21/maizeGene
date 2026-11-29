
import argparse
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from common import SEED, ids, read_json, require, sha_map, table, write_json
from knn import K_GRID, MIN_SIMILARITY, WEIGHTS, fit, neighbors, scores
from metrics import PROTOCOL, evaluate

MODELS = ("fusion", "domain", "ortholog_pan", "ortholog", "pan")


def objective(metrics):
    gene = metrics["gene_to_GO"]["recall_at_10"]["estimate"]
    concept = metrics["GO_to_gene"]["recall_at_50"]["estimate"]
    return ((gene or 0) + (concept or 0)) / 2


def train(run):
    require((run / "data/preparation_complete.json").is_file(), "Prepare the run first")
    require(not (run / "models/model_config.json").exists(), "Configuration already written")
    features = pd.read_parquet(run / "data/features.parquet")
    train_ids = ids(run / "splits/train_gene_ids.csv")
    validation_ids = ids(run / "splits/validation_gene_ids.csv")
    train_labels = pd.read_parquet(run / "splits/train_labels.parquet")
    validation_labels = pd.read_parquet(run / "splits/validation_labels.parquet")
    require(set(train_labels.gene_id) == set(train_ids)
            and set(validation_labels.gene_id) == set(validation_ids)
            and not set(train_ids) & set(validation_ids),
            "Development gene assignments do not match labels")
    provenance = read_json(run / "data/feature_provenance.json")
    model = fit(features, train_labels, train_ids, provenance["model_numeric_columns"])
    queries = np.array([model["gene_to_row"][g] for g in validation_ids])
    metrics = {}
    selected = {}
    ablation = []
    go_stats = table(run / "data/term_catalog.csv")
    go_stats["train_positive_genes"] = go_stats.GO_id.map(train_labels.GO_id.value_counts()).fillna(0).astype(int)
    go_stats["validation_positive_genes"] = go_stats.GO_id.map(
        validation_labels.GO_id.value_counts()).fillna(0).astype(int)
    go_stats.to_csv(run / "data/go_term_statistics.csv", index=False, encoding="utf-8-sig")
    for branch, branch_model in model["branches"].items():
        require(len(branch_model["refs"]) and branch in set(validation_labels.namespace),
                f"{branch} lacks training or validation positives")
        terms = branch_model["terms"]
        results = {}
        for method in ("random", "frequency"):
            results[method], _ = evaluate(validation_labels, validation_ids, terms, branch,
                                          method, frequency=branch_model["frequency"])
        selected[branch] = {}
        for mode in MODELS:
            ix, sim = neighbors(model, queries, branch, mode, max(K_GRID))
            grid = {}
            for k in K_GRID:
                prediction = scores(model, branch, ix, sim, k)
                grid[k], _ = evaluate(validation_labels, validation_ids, terms,
                                      branch, mode, prediction)
            best = max(K_GRID, key=lambda k: (objective(grid[k]), -k))
            selected[branch][mode] = best
            results[mode] = {"grid": grid, "selected_k": best}
            record = grid[best]
            ablation.append({
                "namespace": branch, "model": mode, "k": best,
                "selection_objective": objective(record),
                "gene_recall_at_10": record["gene_to_GO"]["recall_at_10"]["estimate"],
                "concept_recall_at_50": record["GO_to_gene"]["recall_at_50"]["estimate"],
                "unscored_fraction": record["unscored_fraction"],
            })
        metrics[branch] = results
        print(f"{branch}: validation selected {selected[branch]}", flush=True)
    model["selected_k"] = selected
    model["target_tier"] = read_json(run / "data/label_audit.json")["target_tier"]
    joblib.dump(model, run / "models/model.joblib", compress=3)
    write_json(run / "results/validation_metrics.json", metrics)
    pd.DataFrame(ablation).to_csv(run / "results/feature_ablation.csv", index=False)
    write_json(run / "models/model_config.json", {
        "primary": "fusion", "target_tier": model["target_tier"], "seed": SEED,
        "weights": WEIGHTS, "k_grid": K_GRID, "chosen_k": selected,
        "final_test_models": list(MODELS),
        "minimum_positive_similarity": MIN_SIMILARITY,
        "selection": "Mean of macro gene Recall@10 and macro concept Recall@50, tie to smaller k",
        "training_fits": model["preprocessing"],
        "evaluation_protocol": PROTOCOL,
        "development_inputs": sha_map(run, (
            "data/features.parquet", "splits/train_labels.parquet",
            "splits/validation_labels.parquet", "splits/train_gene_ids.csv",
            "splits/validation_gene_ids.csv",
        )),
    })


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run", type=Path, required=True)
    args = parser.parse_args()
    with threadpool_limits(limits=4):
        train(args.run)


if __name__ == "__main__":
    main()

