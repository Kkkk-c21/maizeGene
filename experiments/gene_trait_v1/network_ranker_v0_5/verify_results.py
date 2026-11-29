"""Verify frozen input hashes and positive-only evaluation invariants."""

import argparse
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

from evaluate import M0, M1, M4
from network_builder import read_csv


def digest(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def verify(output):
    files = set()
    for entry in (output / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        expected, name = entry.split("  ", 1)
        assert digest(output / name) == expected, name
        files.add(name)
    assert {p.name for p in output.iterdir() if p.is_file()} == files | {"SHA256SUMS.txt"}
    manifest = json.loads((output / "network_manifest.json").read_text(encoding="utf-8"))
    for path, expected in manifest["inputs_sha256"].items():
        assert digest(Path(path)) == expected, path
    for name, expected in manifest["code_sha256"].items():
        assert digest(Path(__file__).resolve().with_name(name)) == expected, name
    traits = {data["definition"]["trait_id"]: data for data in manifest["traits"].values()}
    assert len(manifest["folds"]) == 39
    assert all(d["residual_l1"] <= manifest["config"]["l1_tolerance"]
               for fold in manifest["folds"] for d in fold["convergence"].values())

    predictions = {}
    for name, trait in manifest["traits"].items():
        rows = list(read_csv(output / f"{name}_predictions.csv"))
        assert len(rows) == len({r["gene_id"] for r in rows}) == 44303
        predictions[trait["definition"]["trait_id"]] = {r["gene_id"] for r in rows}
        assert {r["gene_id"] for r in rows if r["status"] == "known_seed"} == set(trait["seeds"])
        scored = [(-float(r["network_score"]), r["gene_id"], int(r["rank"])) for r in rows if r["rank"]]
        assert [r for _, _, r in sorted(scored)] == list(range(1, len(scored) + 1))
        assert all(math.isfinite(s) and s < 0 for s, _, _ in scored)
        assert sum(r["prediction_status"] == "scored" for r in rows) == len(scored)
        assert all(r["abstention_reason"] and not r["network_score"] for r in rows if not r["rank"])

    folds = list(read_csv(output / "heldout_ranks.csv"))
    for row in folds:
        trait = traits[row["trait_id"]]
        seeds = set(trait["seeds"])
        heldout = row["heldout_gene_id"]
        exclusions = set(trait["historical_exclusions"])
        assert heldout in seeds and set(row["training_gene_ids"].split("|")) == seeds - {heldout}
        assert heldout not in exclusions and not (seeds & exclusions)
        assert int(row["whole_fold_candidate_count"]) == len(predictions[row["trait_id"]]) - len(exclusions) - len(seeds) + 1
        if row["scope"] == "global_network":
            assert row["method"] not in {M0, M1, M4}
            assert row["candidates_in_pool"] == row["whole_fold_candidate_count"]
        if row["rank"]:
            assert int(row["tie_first"]) <= int(row["rank"]) <= int(row["tie_last"]) <= int(row["scored_in_pool"])
        else:
            assert row["abstention_reason"]
    for row in read_csv(output / "comparison_metrics.csv"):
        group = row["coverage_group"]
        sample = [r for r in folds if all(r[key] == row[key] for key in ("trait_id", "method", "scope"))
                  and (group == "all_groups_count_only" or r["coverage_group"] == group)]
        assert int(row["n_positives"]) == len(sample)
        assert int(row["n_scored"]) == sum(bool(r["rank"]) for r in sample)
        assert int(row["hits"]) == sum(bool(r["rank"]) and int(r["rank"]) <= int(row["k"]) for r in sample)
    random = Counter((r["trait_id"], r["scope"], r["heldout_gene_id"])
                     for r in read_csv(output / "random_heldout_ranks.csv"))
    assert len(random) == 39 * 3 and set(random.values()) == {manifest["config"]["random_replicates"]}
    print("Verified source/output SHA256, 88,606 prediction rows, 39 disjoint LOPO folds, rank scopes and random replicates.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    verify(parser.parse_args().output)
