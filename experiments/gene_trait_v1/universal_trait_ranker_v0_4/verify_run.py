"""Check a completed experiment release without reranking or changing its files."""

import argparse
import math
from collections import Counter, defaultdict
from pathlib import Path

from trait_ranker import MODALITIES, STRATA, read_csv, read_json, sha256
from run import METHODS, key_for_random


def verify(output):
    manifest = read_json(output / "input_manifest.json")
    seeds = set(manifest["flowering_seed_ids"])
    config = manifest["configuration"]
    assert len(seeds) == 10
    for entry in (output / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        expected, name = entry.split("  ", 1)
        assert sha256(output / name) == expected, name
    for name, expected in manifest["code_and_config_sha256"].items():
        assert sha256(Path(__file__).resolve().parent / name) == expected, name
    for path, expected in manifest["input_sha256"].items():
        assert sha256(path) == expected, path

    universe = list(read_csv(output / "flowering_evaluation_universe.csv"))
    groups = {row["gene_id"]: row["predeclared_coverage_group"] for row in universe}
    assert len(universe) == len(groups) == config["genome_gene_count"]
    assert {r["gene_id"] for r in universe if r["pool_membership"] == "heldout_only_in_own_fold"} == seeds
    background_groups = Counter(groups[g] for g in groups.keys() - seeds)
    predictions = list(read_csv(output / "flowering_predictions.csv"))
    assert len(predictions) == len(groups) and {r["gene_id"] for r in predictions} == groups.keys()
    by_group = defaultdict(list)
    for row in predictions:
        group = row["coverage_group"]
        assert group in STRATA and row["rank_scope"] == "within_exact_coverage_group"
        assert row["model_version"] == config["model_version"]
        for modality in MODALITIES:
            score = row[f"{modality}_score"]
            if score:
                assert math.isfinite(float(score)) and 0 <= float(score) <= 1
                assert row[f"{modality}_rank"]
        assert bool(row["rank"]) == bool(row["score"])
        assert (row["training_seed"] == "True") == (row["gene_id"] in seeds)
        if row["rank"]:
            score = float(row["score"])
            assert math.isfinite(score) and 0 <= score <= 1
            by_group[group].append((-score, row["gene_id"], int(row["rank"])))
        else:
            assert row["prediction_status"] in {"abstained_no_comparable_features", "insufficient_reference"}
    for ordered in by_group.values():
        assert ordered == sorted(ordered)
        assert [rank for _, _, rank in ordered] == list(range(1, len(ordered) + 1))
    assert manifest["flowering_counts"]["scored"] == sum(map(len, by_group.values()))

    heldout = list(read_csv(output / "flowering_heldout_ranks.csv"))
    assert len(heldout) == len(seeds) * len(METHODS)
    assert {(r["heldout_gene_id"], r["method"]) for r in heldout} == {(g, m) for g in seeds for m in METHODS}
    for row in heldout:
        gene = row["heldout_gene_id"]
        group = row["predeclared_coverage_group"]
        assert group == groups[gene]
        assert set(row["training_gene_ids"].split("|")) == seeds - {gene}
        assert int(row["n_candidates"]) == background_groups[group] + 1
        rank = int(row["rank_within_group"]) if row["rank_within_group"] else None
        if rank:
            assert int(row["tie_first_rank"]) <= rank <= int(row["tie_last_rank"]) <= int(row["n_scored_candidates"])
        else:
            assert row["abstention_reason"]
        if row["method"] == "random":
            key = (key_for_random(config["random_seed"], gene), gene)
            assert rank == 1 + sum((key_for_random(config["random_seed"], g), g) < key
                                   for g in groups.keys() - seeds if groups[g] == group)
        for k in config["top_k"]:
            assert (row[f"hit_at_{k}"] == "True") == (rank is not None and rank <= k)
    for row in read_csv(output / "flowering_loocv_metrics.csv"):
        method, group = row["method"], row["coverage_group"]
        k = int(row["k_within_group"])
        matching = [r for r in heldout if r["method"] == method
                    and (group == "pooled_counts_of_within_group_hits" or r["predeclared_coverage_group"] == group)]
        assert int(row["n_heldout"]) == len(matching)
        assert int(row["n_scored"]) == sum(bool(r["rank_within_group"]) for r in matching)
        assert int(row["hits"]) == sum(r[f"hit_at_{k}"] == "True" for r in matching)
    print("Verified checksums, canonical cohort, full rankings, fold exclusions, random ranks and metric counts.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    verify(parser.parse_args().output)
