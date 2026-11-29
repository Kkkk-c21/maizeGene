
import argparse
from datetime import datetime, timezone
from pathlib import Path

import joblib
import numpy as np
from scipy.sparse import save_npz
from threadpoolctl import threadpool_limits

from common import BRANCHES, code_hashes, digest, ids, read_json, require, sha_map, verify, write_json
from knn import neighbors, scores


def freeze(run):
    freeze_path = run / "models/freeze.json"
    require(not freeze_path.exists() and not (run / "sealed_test/final_test_claim.json").exists(),
            "Run already frozen or consumed")
    config = read_json(run / "models/model_config.json")
    verify(run, config["development_inputs"])
    model = joblib.load(run / "models/model.joblib")
    test_ids = ids(run / "splits/test_gene_ids.csv")
    require(len(test_ids) == len(set(test_ids)) and test_ids == sorted(test_ids),
            "Test gene ID order invalid")
    for split in ("train", "validation"):
        require(not set(test_ids) & set(ids(run / f"splits/{split}_gene_ids.csv")),
                "Test IDs overlap with development")
    queries = np.array([model["gene_to_row"][g] for g in test_ids])
    pred = run / "results/frozen_predictions"
    pred.mkdir(exist_ok=False)
    prediction_files = []
    for branch in BRANCHES:
        branch_model = model["branches"][branch]
        for mode in config["final_test_models"]:
            k = config["chosen_k"][branch][mode]
            ix, sim = neighbors(model, queries, branch, mode, k)
            name = f"results/frozen_predictions/{branch}_{mode}.npz"
            save_npz(run / name, scores(model, branch, ix, sim, k))
            prediction_files.append(name)
        name = f"results/frozen_predictions/{branch}_terms.json"
        write_json(run / name, {"terms": branch_model["terms"],
                                "frequency": branch_model["frequency"].tolist()})
        prediction_files.append(name)
    write_json(freeze_path, {
        "frozen_at_utc": datetime.now(timezone.utc).isoformat(),
        "code_sha256": code_hashes(),
        "run_sha256": sha_map(run, [
            "data/manifest.json", "data/feature_coverage.csv",
            "models/model_config.json", "models/model.joblib",
            "splits/test_gene_ids.csv", "sealed_test/SHA256SUMS",
            "sealed_test/split_manifest.json",
        ] + prediction_files),
        "prediction_sha256": sha_map(run, prediction_files),
    })
    print(f"Froze {len(prediction_files)} prediction and vocabulary artifacts.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--run", type=Path, required=True)
    with threadpool_limits(limits=4):
        freeze(parser.parse_args().run)
