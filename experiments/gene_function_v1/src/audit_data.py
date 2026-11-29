
from collections import Counter
from datetime import datetime, timezone
from importlib.metadata import version

import pyarrow.parquet as pq

from common import ANNOTATION, ASSEMBLY, FILES, GRAPH, N_GENES, RELEASE
from common import digest, read_json, require, table, write_json


def audit(project, ontology, run, roadmap=None, verified=None):
    paths = {name: project / path for name, path in FILES.items()}
    paths["ontology"] = ontology
    if roadmap is not None:
        paths["roadmap"] = roadmap
    if verified is not None:
        paths["verified_go"] = verified
    missing = [str(path) for path in paths.values() if not path.is_file()]
    require(not missing, f"Missing snapshot inputs: {missing}")
    recorded = {
        entry["target"].replace("\\", "/"): entry["sha256"]
        for entry in read_json(paths["graph_manifest"])["files"]
    }
    hashes = {}
    for name, path in paths.items():
        actual = digest(path)
        project_file = FILES.get(name, "")
        if project_file.startswith(GRAPH + "/"):
            expected = recorded.get(project_file.removeprefix(GRAPH + "/"))
            if expected:
                require(actual == expected, f"Project manifest mismatch: {name}")
        hashes[name] = {"path": str(path.resolve()), "bytes": path.stat().st_size, "sha256": actual}
    genes = table(paths["genes"], ["id", "gene_id", "assembly", "annotation_release",
                                  "dataset_release_id"])
    require(len(genes) == genes.gene_id.nunique() == N_GENES, "B73 universe mismatch")
    require(genes.gene_id.str.fullmatch(r"Zm00001eb\d{6}").all(), "Noncanonical B73 ID")
    require((genes.gene_id == genes.id).all(), "Gene node ID does not match gene_id")
    for col, expected in (
        ("assembly", ASSEMBLY), ("annotation_release", ANNOTATION),
        ("dataset_release_id", RELEASE),
    ):
        require(set(genes[col]) == {expected}, f"Gene version mismatch: {col}")
    trait = table(paths["trait_gene_trait_labels.csv"], ["label", "review_status",
                                                       "trait_normalized"])
    trait_meta = pq.ParquetFile(paths["trait_gene_features.parquet"])
    summary = {
        "label_counts": dict(Counter(trait.label)),
        "positive_status": trait[trait.label == "positive_relation"].to_dict("records"),
        "identity_parquet_rows": trait_meta.metadata.num_rows,
        "identity_parquet_columns": trait_meta.schema.names,
        "trait_training": False,
    }
    for key in ("gene_trait_evidence.csv", "gene_id_mapping.csv", "trait_sample_statistics.csv"):
        frame = table(paths[f"trait_{key}"])
        summary[key] = {"rows": len(frame), "columns": frame.columns.tolist()}
    manifest = {
        "assembly": ASSEMBLY, "annotation_release": ANNOTATION, "graph_release": RELEASE,
        "created_utc": datetime.now(timezone.utc).isoformat(), "inputs": hashes,
        "dependencies": {n: version(n) for n in (
            "numpy", "scipy", "pandas", "pyarrow", "joblib", "threadpoolctl",
        )},
        "trait_audit": summary,
    }
    write_json(run / "data/manifest.json", manifest)
    return paths, genes.gene_id.sort_values().tolist()
