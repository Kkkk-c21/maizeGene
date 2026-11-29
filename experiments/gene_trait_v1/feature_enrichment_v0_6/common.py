"""Read-only input helpers and conservative MaizeGDB ID mapping."""

import csv
import hashlib
import json
from collections import defaultdict

import pandas as pd


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rows(path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter=delimiter)


def write_csv(path, data):
    pd.DataFrame(data).to_csv(path, index=False, encoding="utf-8-sig", lineterminator="\n")


def write_json(path, data):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(data, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")


def relation(path):
    result = defaultdict(set)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for raw, ids in csv.reader(stream, delimiter="\t"):
            result[raw].update(g for g in ids.split(",") if g)
    return result


class Mapping:
    def __init__(self, project):
        graph = project / "data/maizegdb"
        self.gene_file = graph / "core/nodes_gene.csv"
        self.genes = sorted({r["gene_id"] for r in rows(self.gene_file)})
        self.universe = set(self.genes)
        if len(self.genes) != 44303:
            raise ValueError("Wrong frozen B73 v5 gene universe")
        self.old_to_v4 = graph / "supplementary/xref/B73v3_to_B73v4_official.tsv"
        self.v4_to_v5 = graph / "supplementary/xref/B73v4_to_B73v5_official.tsv"
        self.v3 = relation(self.old_to_v4)
        self.v4 = relation(self.v4_to_v5)
        self.v4_reverse = self.reverse(self.v4)
        self.v3_reverse = self.reverse(self.v3)

    @staticmethod
    def reverse(source):
        reverse = defaultdict(set)
        for raw, values in source.items():
            for value in values:
                reverse[value].add(raw)
        return reverse

    def resolve(self, raw):
        if raw in self.universe:
            return raw, "native_v5", raw
        if raw in self.v4:
            return self.resolve_v4(raw)
        if raw in self.v3:
            v4 = self.v3[raw]
            targets = set().union(*(self.v4.get(g, set()) for g in v4))
            if len(v4) != 1:
                return "", "ambiguous_v3_to_v4", ";".join(sorted(targets))
            bridge = next(iter(v4))
            if self.v3_reverse[bridge] != {raw}:
                return "", "nonreciprocal_v3_to_v4", ";".join(sorted(targets))
            gene, status, candidates = self.resolve_v4(bridge)
            return gene, "v3_v4_v5_reciprocal" if gene else status, candidates
        return "", "unmapped_original_id", ""

    def resolve_v4(self, raw):
        targets = self.v4.get(raw, set())
        candidates = ";".join(sorted(targets))
        if len(targets) != 1:
            return "", "ambiguous_v4_to_v5" if targets else "unmapped_v4", candidates
        gene = next(iter(targets))
        if gene not in self.universe:
            return "", "v5_outside_candidate_universe", candidates
        if self.v4_reverse[gene] != {raw}:
            return "", "nonreciprocal_v4_to_v5", candidates
        return gene, "v4_v5_reciprocal", candidates

    def audit(self, identifiers):
        return pd.DataFrame(
            [(raw, *self.resolve(raw)) for raw in sorted(set(identifiers))],
            columns=["original_id", "gene_id", "mapping_status", "candidate_v5_ids"],
        )
