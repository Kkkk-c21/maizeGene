
import hashlib
import json
import os
from pathlib import Path

import pandas as pd

SEED = 20261109
BRANCHES = ("BP", "MF", "CC")
ASSEMBLY = "Zm-B73-REFERENCE-NAM-5.0"
ANNOTATION = "Zm00001eb.1"
RELEASE = f"{ASSEMBLY}_{ANNOTATION}_full_downloads_20260719"
N_GENES = 44303
FEATURES = ("domain", "ortholog", "pan")
GRAPH = "data/maizegdb"
TRAIT = "maize_literature/01_数据/02_清洗数据/delivery_v1_0"
FILES = {
    "graph_manifest": f"{GRAPH}/manifest.json",
    "provenance": f"{GRAPH}/provenance/graph.manifest.json",
    "pan_provenance": f"{GRAPH}/provenance/download_tables/manifest.json",
    "genes": f"{GRAPH}/core/nodes_gene.csv",
    "transcripts": f"{GRAPH}/relationships/edges_gene_transcript.csv",
    "xref_nodes": f"{GRAPH}/core/nodes_gene_model_xref.csv",
    "xref_edges": f"{GRAPH}/relationships/edges_gene_xref.csv",
    "go_nodes": f"{GRAPH}/core/nodes_go.csv",
    "go_edges": f"{GRAPH}/relationships/edges_gene_go.csv",
    "go_aggregate": f"{GRAPH}/provenance/maizegdb/{ASSEMBLY}-GMs-GOTerms.csv.gz",
    "pannzer": f"{GRAPH}/supplementary/go/B73_v5_GO.out",
    "evidence": f"{GRAPH}/core/nodes_evidence.csv",
    "ortho_evidence": f"{GRAPH}/supplementary/evidence/nodes_evidence.source.csv",
    "domain_nodes": f"{GRAPH}/core/nodes_protein_domain.csv",
    "domain_edges": f"{GRAPH}/relationships/edges_gene_domain.csv",
    "ortho_nodes": f"{GRAPH}/supplementary/ortholog/nodes_ortholog.csv",
    "ortho_edges": f"{GRAPH}/supplementary/ortholog/edges_gene_ortholog.csv",
    "pan_nodes": f"{GRAPH}/core/nodes_pan_gene.csv",
    "pan_edges": f"{GRAPH}/relationships/edges_gene_pan_gene.csv",
    "pan_members": f"{GRAPH}/supplementary/pan_gene/pan_genes.jsonl",
    **{f"trait_{n}": f"{TRAIT}/{n}" for n in (
        "gene_trait_labels.csv", "gene_trait_evidence.csv", "gene_id_mapping.csv",
        "trait_sample_statistics.csv", "gene_features.parquet", "quality_report.md",
    )},
}


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_json(path, data):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(
        json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    os.replace(temporary, path)


def table(path, cols=None, **kwargs):
    return pd.read_csv(path, usecols=cols, dtype=str, keep_default_na=False, **kwargs)


def ids(path):
    return table(path, ["gene_id"]).gene_id.tolist()


def sha_map(root, names):
    return {name: digest(root / name) for name in names}


def verify(root, hashes):
    for name, expected in hashes.items():
        require(digest(root / name) == expected, f"SHA256 mismatch: {name}")


def code_hashes():
    source = Path(__file__).resolve().parent
    return {path.name: digest(path) for path in sorted(source.glob("*.py"))}

