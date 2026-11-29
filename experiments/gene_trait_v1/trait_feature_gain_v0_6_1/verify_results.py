"""Check mathematical kernels, rank scopes, paired cohorts and data integrity."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

from domain_weighted import weighted_jaccard
from expression_ranker import ExpressionRanker
from fusion import fuse
from run import read_json, sha


def check_kernels():
    incidence = sparse.csr_matrix([[1, 1], [0, 1], [0, 0]])
    score, valid = weighted_jaccard(incidence, np.array([2., 1.]), np.array([1]))
    np.testing.assert_allclose(score.ravel(), [1/3, 1, 0])
    np.testing.assert_array_equal(valid.ravel(), [True, True, False])
    model = ExpressionRanker(np.array([[0.], [1.], [3.], [np.nan]]), np.array([True, True, True, False]))
    np.testing.assert_allclose(model.score(np.array([1]))[0], [.5, 1, .5, np.nan])
    result, n = fuse([np.array([0., 1., np.nan]), np.array([3., 1., 5.])], np.array([True, True, True]), 12)
    assert n == 2
    np.testing.assert_allclose(result, [.5, .5, np.nan], equal_nan=True)


def verify(out):
    check_kernels()
    hashes = {name: digest for digest, name in
              (line.split("  ", 1) for line in (out / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines())}
    assert set(hashes) | {"SHA256SUMS.txt"} == {p.name for p in out.iterdir() if p.is_file()}
    for name, digest in hashes.items():
        assert sha(out / name) == digest, name
    manifest = read_json(out / "input_manifest.json")
    assert manifest["n_folds"] == 39 and manifest["n_genes"] == 44303
    assert manifest["baseline_parity_checks"] == 97 and manifest["random_parity_checks"] == 7800
    for path, digest in manifest["input_sha256"].items():
        assert sha(Path(path)) == digest, path
    for name in ("height", "flowering"):
        p = pd.read_csv(out / f"{name}_predictions.csv", float_precision="round_trip")
        assert len(p) == p.gene_id.nunique() == 44303
        assert p.gene_id.is_monotonic_increasing
        assert p.candidate_status.eq("known_seed").sum() == {"height": 29, "flowering": 10}[name]
        for column in [col for col in p if col.endswith("_rank")]:
            score = column.removesuffix("_rank") + "_score"
            r = p.loc[p[column].notna()].sort_values([score, "gene_id"], ascending=[False, True])
            assert r[column].tolist() == list(range(1, len(r)+1))
            assert r.candidate_status.eq("unlabeled_development_candidate").all()
        if name == "flowering":
            assert not any(c.startswith(("H4", "H5", "H6")) for c in p)
    held = pd.read_csv(out / "heldout_ranks.csv")
    for (trait, scope, comparison, gene), group in held.groupby(["trait", "scope", "comparison_id", "heldout_gene_id"]):
        assert group.n_candidates.nunique() == 1
        if scope.startswith("paired"):
            assert group.n_scored_candidates.eq(group.n_candidates).all()
            assert group["rank"].notna().nunique() == 1
        assert not any(gene in ids.split("|") for ids in group.training_gene_ids)
    print("Verified weighted Jaccard, expression and fusion; 39 folds, 88,606 predictions, frozen parity, shared pools and SHA256.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    verify(parser.parse_args().output)
