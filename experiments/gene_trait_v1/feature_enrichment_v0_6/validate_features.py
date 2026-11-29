"""Validate a completed feature bundle and all frozen source checksums."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

from common import sha


def validate(out):
    inventory = out / "manifests/SHA256SUMS.txt"
    entries = {}
    for line in inventory.read_text(encoding="utf-8").splitlines():
        digest, filename = line.split("  ", 1)
        entries[filename] = digest
        assert sha(out / filename) == digest, filename
    assert set(entries) | {"manifests/SHA256SUMS.txt"} == {p.relative_to(out).as_posix() for p in out.rglob("*") if p.is_file()}
    inputs = json.loads((out / "manifests/input_manifest.json").read_text(encoding="utf-8"))
    for path, digest in inputs["local_input_sha256"].items():
        assert sha(Path(path)) == digest, path
    for record in inputs["external_sources"].values():
        assert sha(out / record["path"]) == record["sha256"], record["path"]
    report = json.loads((out / "manifests/feature_manifest.json").read_text(encoding="utf-8"))
    genes = pd.read_csv(out / "data/metadata/b73_gene_order.csv")["gene_id"].tolist()
    universe = set(genes)
    assert len(genes) == len(universe) == 44303
    expr = pd.read_parquet(out / "data/expression/geo_gene_features.parquet")
    assert expr.index.tolist() == genes
    sample = pd.read_csv(out / "data/metadata/geo_expression_samples.csv")
    assert len(sample) == sample.gsm.nunique() == 26 and set(sample.unit) == {"TPM"}
    for column in sample.column_id:
        raw = expr[f"tpm_{column}"].to_numpy()
        logged = expr[f"log1p_tpm_{column}"].to_numpy()
        np.testing.assert_allclose(logged, np.log1p(raw), equal_nan=True)
        detect = expr[f"tpm_positive_{column}"]
        assert detect.isna().tolist() == np.isnan(raw).tolist()
        assert detect.dropna().tolist() == (raw[~np.isnan(raw)] > 0).tolist()
        assert (raw[~np.isnan(raw)] >= 0).all()
    expr_ids = set(expr.index[expr.filter(regex=r"^tpm_total-").notna().any(axis=1)])
    assert len(expr_ids) == report["expression"]["mapped_genes_with_values"]
    walley = pd.read_parquet(out / "data/expression/walley_gene_features.parquet")
    walley_raw = pd.read_parquet(out / "data/expression/walley_mapped_columns_audit_only.parquet")
    assert walley.index.tolist() == genes and walley_raw.index.tolist() == genes
    walley_groups = pd.read_csv(out / "data/metadata/walley_verified_groups.csv")
    for row in walley_groups.itertuples(index=False):
        inputs = walley_raw[[f"fpkm_raw_{c}" for c in row.matrix_columns.split(";")]]
        expected = inputs.median(axis=1).where(inputs.notna().all(axis=1))
        np.testing.assert_allclose(walley[f"fpkm_median_{row.group_id}"], expected, equal_nan=True)
    walley_ids = set(walley.index[walley.filter(regex=r"^fpkm_median_").notna().any(axis=1)])
    assert len(walley_ids) == report["walley_expression"]["mapped_genes"]
    networks = {}
    for name, stat in (("geo_y2h", "experimental_y2h"), ("poretsky_b73", "predicted_string")):
        edges = pd.read_parquet(out / f"data/ppi/{name}_edges.parquet")
        graph = sparse.load_npz(out / f"data/ppi/{name}_adjacency.npz").tocsr()
        assert graph.shape == (44303, 44303) and not graph.diagonal().any() and (graph != graph.T).nnz == 0
        assert edges.gene_a.lt(edges.gene_b).all() and not edges.duplicated(["gene_a", "gene_b"]).any()
        assert (set(edges.gene_a) | set(edges.gene_b)) <= universe
        assert graph.nnz // 2 == report["ppi"][stat]["graph_edges"]
        assert np.isfinite(graph.data).all() and (graph.data > 0).all()
        if name == "geo_y2h":
            assert edges.original_score.isna().all()
        else:
            assert edges.normalized_score.between(0, 1).all()
        networks[stat] = set(gene for gene, degree in zip(genes, graph.getnnz(axis=1)) if degree)
    gwas = pd.read_csv(out / "data/gwas/target_trait_association_evidence.csv", dtype={"candidate_gene": "string"})
    assert set(gwas.candidate_gene.dropna()) <= universe
    assert not gwas.model_feature_allowed.any()
    assert gwas.effect_size.isna().all() and gwas.ld_start.isna().all() and gwas.ld_end.isna().all()
    flags = pd.read_parquet(out / "data/metadata/gene_modality_availability.parquet")
    assert flags.index.tolist() == genes
    assert set(flags.index[flags.has_geo_expression]) == expr_ids
    assert set(flags.index[flags.has_walley_expression]) == walley_ids
    for source, covered in networks.items():
        assert set(flags.index[flags[f"has_{source}"]]) == covered
    assert report["coexpression"]["constructed_edges"] == 0 and not report["predictor_trained"]
    print(f"Verified {len(entries)} checksummed files, 44,303 IDs, TPM nulls/zeros, Walley group medians, both CSR graphs, and GWAS exclusion.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    validate(parser.parse_args().output)
