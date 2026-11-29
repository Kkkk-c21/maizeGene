"""Read-only adapter for the frozen Domain, Ortholog and Pan ranker."""

import csv
import hashlib
import importlib.util
import json
import re
import sys
from pathlib import Path

import pyarrow.parquet as pq


MODALITIES = ("domain", "ortholog", "pan")
STRATA = ("domain", "ortholog", "pan", "domain|ortholog", "domain|pan",
          "ortholog|pan", "domain|ortholog|pan", "none")
CANONICAL = re.compile(r"Zm00001eb\d{6}")


def sha256(path):
    with Path(path).open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def write_json(path, value):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(value, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")


def read_csv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as file:
        yield from csv.DictReader(file)


def write_csv(path, rows):
    rows = iter(rows)
    first = next(rows)
    with path.open("x", encoding="utf-8-sig", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(first), lineterminator="\n")
        writer.writeheader()
        writer.writerow(first)
        writer.writerows(rows)


class TraitRanker:
    def __init__(self, project):
        self.project = project
        self.trait_root = project / "experiments/gene_trait_v1"
        height = self.trait_root / "height_ranker_v0_2"
        manifest = self.height_manifest = read_json(height / "v0_2_run_manifest.json")
        self.feature_provenance = manifest["feature_provenance"]
        self.feature_path = Path(manifest["feature_matrix"]["path"])
        self.feature_hash = manifest["feature_matrix"]["sha256"]
        self.kernel_path = height / "ranker.py"
        self.base_config_path = height / "ranker_config.json"
        self.check_inputs()
        self.base_config = read_json(self.base_config_path)
        if self.base_config != manifest["config"]:
            raise ValueError("Frozen ranker configuration disagrees with the manifest")
        self.kernel = self._load_kernel()
        columns = self.feature_provenance["model_numeric_columns"]
        allowed = ["gene_id", "domains", "pan_groups", "pan_member_models",
                   *[f"has_{modality}" for modality in MODALITIES], *columns["ortholog"]]
        self.features = pq.read_table(self.feature_path, columns=allowed).to_pydict()
        self.genes = tuple(self.features["gene_id"])
        self.position = {gene: i for i, gene in enumerate(self.genes)}
        if len(self.position) != len(self.genes) or any(not CANONICAL.fullmatch(gene) for gene in self.genes):
            raise ValueError("Invalid canonical gene universe")
        self.static_strata = {
            gene: "|".join(modality for modality in MODALITIES if self.features[f"has_{modality}"][i]) or "none"
            for i, gene in enumerate(self.genes)
        }

    def _load_kernel(self):
        name = "maizegene_frozen_height_v0_2"
        spec = importlib.util.spec_from_file_location(name, self.kernel_path)
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        # Loading a dependency from a frozen directory must not create bytecode there.
        original = sys.dont_write_bytecode
        try:
            sys.dont_write_bytecode = True
            spec.loader.exec_module(module)
        finally:
            sys.dont_write_bytecode = original
        return module

    def check_inputs(self):
        hashes = self.height_manifest["code_and_config_sha256"]
        for path, expected in ((self.kernel_path, hashes[self.kernel_path.name]),
                               (self.base_config_path, hashes[self.base_config_path.name]),
                               (self.feature_path, self.feature_hash)):
            if sha256(path) != expected:
                raise ValueError(f"Frozen input SHA256 mismatch: {path}")

    def validate_genes(self, gene_ids, label):
        ids = tuple(gene_ids)
        if not ids or len(set(ids)) != len(ids):
            raise ValueError(f"{label} requires nonempty, distinct canonical B73 v5 IDs")
        invalid = set(ids) - self.position.keys()
        if invalid:
            raise ValueError(f"{label} contains noncanonical or unknown IDs: {sorted(invalid)}")
        return tuple(sorted(ids))

    def rank(self, trait, seeds, excluded_reference=(), model_version=None):
        if not all(isinstance(trait.get(key), str) and trait[key].strip()
                   for key in ("trait_id", "name", "definition")):
            raise ValueError("trait_id, name and definition are required")
        config = dict(self.base_config)
        config["reference_exclude_gene_ids"] = tuple(excluded_reference)
        if set(excluded_reference) - self.position.keys():
            raise ValueError("Reference exclusions must be canonical genes in the frozen universe")
        if model_version:
            config["model_version"] = model_version
        return self.kernel.rank_genes(
            trait["trait_id"], self.validate_genes(seeds, "seeds"), self.features, config
        )

    def support(self, row):
        i = self.position[row["gene_id"]]
        features = self.features
        result = {}
        for mode, key in (("domain", "domains"), ("pan", "pan_groups")):
            neighbors = self._positive_neighbors(row, mode)
            shared = set(features[key][i] or ()) & {
                value for j in neighbors for value in (features[key][j] or ())
            }
            result[f"shared_{mode}_ids"] = "|".join(sorted(shared))
        neighbors = self._positive_neighbors(row, "ortholog")
        count_columns = (k for k in features if k.startswith("ortholog_") and k.endswith("_count"))
        result["ortholog_shared_taxa"] = "|".join(sorted(
            key.split("_")[1] for key in count_columns
            if features[key][i] and any(features[key][j] for j in neighbors)
        ))
        result["pan_member_models"] = features["pan_member_models"][i]
        return result

    def _positive_neighbors(self, row, modality):
        # Frozen neighbor values are rendered to eight decimals in the source model.
        return [self.position[gene] for value in row[f"{modality}_top_neighbors"].split("|") if value
                for gene, similarity in [value.split(":")] if float(similarity) > 0]
