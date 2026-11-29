
from collections import defaultdict
from math import ceil

import numpy as np
import pandas as pd

from common import SEED, digest, require, sha_map, write_json


def split(labels, graph, run, audit):
    genes = sorted(set(labels.gene_id))
    seed = np.random.default_rng(SEED)
    test_size = ceil(len(genes) * .20)
    validation_size = ceil((len(genes) - test_size) * .20)
    if audit["target_tier"] == "snapshot_proxy":
        shuffled = seed.permutation(genes)
        test = set(shuffled[:test_size])
        validation = set(shuffled[test_size:test_size + validation_size])
    else:
        # Each publication-connected component stays within one partition.
        parent = {gene: gene for gene in genes}

        def root(gene):
            while parent[gene] != gene:
                parent[gene] = parent[parent[gene]]
                gene = parent[gene]
            return gene

        representative = {}
        for gene, refs in labels[["gene_id", "evidence_refs"]].itertuples(index=False, name=None):
            for ref in refs.split("|"):
                first = representative.setdefault(ref, gene)
                parent[root(gene)] = root(first)
        components = defaultdict(list)
        for gene in genes:
            components[root(gene)].append(gene)
        groups = list(components.values())
        groups = [groups[i] for i in seed.permutation(len(groups))]
        test, validation = set(), set()
        for group in groups:
            if abs(test_size - len(test) - len(group)) < abs(test_size - len(test)):
                test.update(group)
            elif abs(validation_size - len(validation) - len(group)) < abs(
                validation_size - len(validation)
            ):
                validation.update(group)
    train = set(genes) - test - validation
    groups = {"train": train, "validation": validation, "test": test}
    require(min(map(len, groups.values())) > 0 and not test & validation,
            "Insufficient independent gene groups")
    grouped_labels = {}
    for name, group in groups.items():
        pd.DataFrame({"gene_id": sorted(group)}).to_csv(
            run / f"splits/{name}_gene_ids.csv", index=False
        )
        grouped_labels[name] = labels[labels.gene_id.isin(group)]
        if name == "test":
            pd.DataFrame({"gene_id": sorted(group)}).to_csv(
                run / "sealed_test/test_gene_ids.csv", index=False
            )
            grouped_labels[name].to_parquet(run / "sealed_test/test_labels.parquet", index=False)
            pd.DataFrame(sorted((g, t) for g, t in graph if g in group),
                         columns=["gene_id", "GO_id"]).to_parquet(
                run / "sealed_test/test_all_snapshot_annotations.parquet", index=False
            )
        else:
            grouped_labels[name].to_parquet(run / f"splits/{name}_labels.parquet", index=False)
    ref_sets = {
        name: {ref for refs in frame.evidence_refs for ref in refs.split("|")}
        for name, frame in grouped_labels.items()
    }
    overlaps = {
        f"{a}_{b}": sorted(ref_sets[a] & ref_sets[b])
        for a, b in (("train", "validation"), ("train", "test"), ("validation", "test"))
    }
    if audit["paper_level_references_available"]:
        require(not any(overlaps.values()), "PMID leakage across partitions")
    manifest = {
        "seed": SEED, "target_tier": audit["target_tier"], "unit": "B73 v5 gene_id",
        "requested_gene_counts": {"test": test_size, "validation": validation_size,
                                  "train": len(genes) - test_size - validation_size},
        "gene_counts": {name: len(g) for name, g in groups.items()},
        "shares": {name: len(g) / len(genes) for name, g in groups.items()},
        "gene_id_hashes": sha_map(run, [f"splits/{n}_gene_ids.csv" for n in groups]),
        "gene_intersections": 0,
        "duplicate_gene_GO_pairs_across_splits": 0,
        "shared_evidence_refs": overlaps,
        "PMID_and_paper_overlap": (
            "zero, components grouped by shared PMID" if audit["paper_level_references_available"]
            else "unmeasurable; all rows point to one aggregate release and lack paper IDs"
        ),
        "data_manifest_sha256": digest(run / "data/manifest.json"),
    }
    seal = run / "sealed_test"
    write_json(seal / "split_manifest.json", manifest)
    hashes = sha_map(seal, ["test_gene_ids.csv", "test_labels.parquet",
                           "test_all_snapshot_annotations.parquet", "split_manifest.json"])
    (seal / "SHA256SUMS").write_text(
        "".join(f"{value}  {name}\n" for name, value in hashes.items()), encoding="ascii"
    )
    return manifest
