"""Check input hashes, fold identity, final model replay, and file integrity."""

import argparse
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

from run_transfer import read_json, sha
from transfer_features import import_frozen


def verify(out):
    sums = dict((name, digest) for digest, name in
                (line.split("  ", 1) for line in (out / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()))
    assert set(sums) | {"SHA256SUMS.txt"} == {p.name for p in out.iterdir() if p.is_file()}
    for path, digest in sums.items():
        assert sha(out / path) == digest, path
    manifest = read_json(out / "feature_manifest.json")
    for path, digest in manifest["input_sha256"].items():
        assert sha(Path(path)) == digest, path
    frame = pd.read_csv(out / "label_mapping.csv")
    historical = set(frame.gene_id.dropna())
    assert len(historical) == 61
    mapping_module = next(Path(path) for path in manifest["input_sha256"]
                          if Path(path).name == "common.py" and "feature_enrichment_v0_6" in path)
    mapper = import_frozen("verify_frozen_mapping", mapping_module).Mapping(mapping_module.parents[3])
    independent_mapping = mapper.audit(frame.original_gene_id).set_index("original_id").reindex(frame.original_gene_id)
    assert independent_mapping.gene_id.tolist() == frame.gene_id.fillna("").tolist()
    assert independent_mapping.mapping_status.eq("v4_v5_reciprocal").tolist() == frame.gene_id.notna().tolist()
    split = pd.read_csv(out / "splits.csv")
    assert split.split.value_counts().to_dict() == {"stratified_random": 20, "family_proxy_grouped": 5}
    families = pd.read_csv(out / "family_proxy_groups.csv").set_index("gene_id").family_proxy
    for r in split.itertuples(index=False):
        train, test = set(r.train.split("|")), set(r.heldout.split("|"))
        assert not (train & test) and train | test == historical
        if r.split == "family_proxy_grouped":
            assert not (set(families[list(train)]) & set(families[list(test)]))
    for (split_name, fold, scope), part in pd.read_csv(out / "fold_metrics.csv").groupby(["split", "fold", "scope"]):
        if scope != "per_method_coverage":
            assert part.n_test_classification_pool.nunique() == 1
            assert part.n_classified.nunique() == 1
            assert part.genome_candidate_pool.nunique(dropna=False) == 1
    model = joblib.load(out / "trained_model.joblib")["fit"]
    design = pd.read_parquet(out / "b73v5_transfer_features.parquet")
    expected = list(np.asarray(model["names"])[model["kept"]])
    assert len(design) == 44303 and list(design.columns) == expected and design.index.is_unique
    for anchor in historical:
        key = f"y2h_distances:{anchor}"
        if key in design:
            assert np.isnan(design.loc[anchor, key])
    p = pd.read_csv(out / "flowering_predictions.csv", float_precision="round_trip").set_index("gene_id")
    assert p.index.equals(design.index)
    observed = design.notna().any(axis=1)
    transformed = model["scaler"].transform(model["imputer"].transform(design.loc[observed].to_numpy()))
    np.testing.assert_allclose(p.loc[observed, "prediction_score"], model["estimator"].predict_proba(transformed)[:, 1])
    assert p.loc[~observed, "prediction_score"].isna().all()
    assert p.loc[list(historical), "prediction_rank"].isna().all()
    ranked = p[p.prediction_rank.notna()].reset_index().sort_values(["prediction_score", "gene_id"], ascending=[False, True])
    assert ranked.prediction_rank.tolist() == list(range(1, len(ranked)+1))
    print("Verified 25 historical-label folds, family isolation, identical pools, no self-distance, 44,303 scores and SHA256.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    verify(parser.parse_args().output)
