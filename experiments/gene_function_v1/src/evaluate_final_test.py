
import argparse
from datetime import datetime, timezone
import hashlib
import json
from io import BytesIO
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import load_npz

from common import BRANCHES, code_hashes, digest, ids, read_json, require, verify, write_json
from metrics import PROTOCOL, evaluate


def final_test(run):
    seal = run / "sealed_test"
    claim = seal / "final_test_claim.json"
    lock = seal / "final_test_lock.json"
    require(not claim.exists() and not lock.exists(), "Final holdout already consumed or claimed")
    freeze = read_json(run / "models/freeze.json")
    require(code_hashes() == freeze["code_sha256"], "Experiment code changed after freeze")
    verify(run, freeze["run_sha256"])
    config = read_json(run / "models/model_config.json")
    require(config["evaluation_protocol"] == PROTOCOL, "Evaluation protocol changed")
    manifest = read_json(seal / "split_manifest.json")
    require(manifest["data_manifest_sha256"] == digest(run / "data/manifest.json"),
            "Snapshot manifest differs from split")
    hashes = {name: value for value, name in (
        line.split() for line in (seal / "SHA256SUMS").read_text(encoding="ascii").splitlines()
    )}
    for name in ("test_gene_ids.csv", "split_manifest.json", "test_all_snapshot_annotations.parquet"):
        require(digest(seal / name) == hashes[name], f"Seal mismatch: {name}")
    test_ids = ids(seal / "test_gene_ids.csv")
    require(test_ids == ids(run / "splits/test_gene_ids.csv")
            and len(test_ids) == manifest["gene_counts"]["test"], "Test roster mismatch")
    # Exclusive creation makes the one-shot gate safe across concurrent evaluators.
    with claim.open("x", encoding="utf-8") as stream:
        json.dump({"claimed_at_utc": datetime.now(timezone.utc).isoformat()}, stream)
    payload = (seal / "test_labels.parquet").read_bytes()
    require(hashlib.sha256(payload).hexdigest() == hashes["test_labels.parquet"],
            "Sealed labels checksum mismatch")
    labels = pd.read_parquet(BytesIO(payload))
    require(set(labels.gene_id) == set(test_ids)
            and not labels.duplicated(["gene_id", "GO_id"]).any(), "Invalid sealed label roster")
    coverage = pd.read_csv(run / "data/feature_coverage.csv").set_index("gene_id").loc[test_ids]
    full = {}
    details = []
    for branch in BRANCHES:
        vocab = read_json(run / f"results/frozen_predictions/{branch}_terms.json")
        metrics = {}
        for method in ("random", "frequency", *config["final_test_models"]):
            matrix = None
            if method in config["final_test_models"]:
                matrix = load_npz(run / f"results/frozen_predictions/{branch}_{method}.npz")
                require(matrix.shape == (len(test_ids), len(vocab["terms"])),
                        "Prediction axes mismatch")
            metrics[method], per_term = evaluate(
                labels, test_ids, vocab["terms"], branch, method, matrix,
                frequency=np.asarray(vocab["frequency"]), uncertainty=True,
            )
            details.extend({"namespace": branch, "model": method, **item} for item in per_term)
        labeled_ids = sorted(set(labels.loc[labels.namespace == branch, "gene_id"]))
        sub_coverage = coverage.loc[labeled_ids]
        full[branch] = {
            "labeled_feature_coverage": {name: float(sub_coverage[name].mean())
                                         for name in sub_coverage} if labeled_ids else {},
            "models": metrics,
        }
    result = {
        "target_tier": config["target_tier"], "primary": config["primary"],
        "evaluation_protocol": PROTOCOL, "test_genes": len(test_ids),
        "test_positive_pairs": len(labels),
        "test_feature_coverage": {name: float(coverage[name].mean()) for name in coverage},
        "test_no_feature_fraction": float((~coverage.any(axis=1)).mean()),
        "branches": full,
    }
    metrics_path = run / "results/final_test_metrics.json"
    write_json(metrics_path, result)
    pd.DataFrame(details).to_csv(run / "results/final_test_per_term.csv", index=False)
    write_json(lock, {
        "state": "evaluated_once",
        "evaluated_at_utc": datetime.now(timezone.utc).isoformat(),
        "dataset_snapshot_manifest_sha256": manifest["data_manifest_sha256"],
        "test_gene_ids_sha256": hashes["test_gene_ids.csv"],
        "sealed_labels_sha256": hashes["test_labels.parquet"],
        "model_config_sha256": freeze["run_sha256"]["models/model_config.json"],
        "model_sha256": freeze["run_sha256"]["models/model.joblib"],
        "prediction_sha256": freeze["prediction_sha256"],
        "freeze_sha256": digest(run / "models/freeze.json"),
        "results_sha256": digest(metrics_path),
        "evaluation": result,
    })
    print(f"Evaluated {len(test_ids)} sealed {config['target_tier']} genes once.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--run", type=Path, required=True)
    final_test(parser.parse_args().run)

