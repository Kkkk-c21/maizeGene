"""Keep TPM observations and missingness on the fixed B73 v5 axis."""

import csv
import gzip
import re

import numpy as np
import pandas as pd

from common import write_csv


def metadata(path, names):
    text = gzip.decompress(path.read_bytes()).decode("utf-8")
    records = {}
    for block in text.split("^SAMPLE = ")[1:]:
        lines = block.splitlines()
        fields = {}
        for line in lines[1:]:
            if " = " in line and line.startswith("!Sample_"):
                key, value = line.split(" = ", 1)
                fields.setdefault(key, []).append(value)
        title = fields.get("!Sample_title", [""])[0]
        if title not in names:
            continue
        attrs = dict((k.strip().lower(), v.strip()) for s in fields.get("!Sample_characteristics_ch1", [])
                     if ":" in s for k, v in [s.split(":", 1)])
        tissue = fields["!Sample_source_name_ch1"][0]
        platform = fields["!Sample_platform_id"][0]
        if title in records or attrs["cultivar"] != "B73" or platform != "GPL25842":
            raise ValueError("Duplicate sample, unexpected cultivar or platform")
        records[title] = {"column_id": title, "gsm": lines[0], "tissue": tissue, "stage": attrs.get("age", ""),
                          "cultivar": attrs["cultivar"], "treatment": attrs.get("treatment", ""),
                          "biological_replicate_id": attrs.get("biological replicate", ""),
                          "batch": attrs.get("batch", ""), "platform": "GPL25842 Illumina HiSeq X Ten",
                          "sra_experiment": ";".join(fields.get("!Sample_relation", [])), "unit": "TPM",
                          "replicate_status": "one_library_per_reported_condition_or_stage",
                          "source_pmid": "36581701", "source_doi": "10.1038/s41588-022-01262-1"}
    if set(records) != set(names):
        raise ValueError("GEO metadata does not cover matrix columns")
    return [records[name] for name in names]


def build_expression(raw, output, mapping):
    with gzip.open(raw / "expression_tpm.gz", "rt", encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader)
        data, rejected = [], []
        for line, fields in enumerate(reader, 2):
            if len(fields) == len(header):
                data.append(fields)
            else:
                rejected.append({"source_line": line, "expected_fields": len(header), "observed_fields": len(fields),
                                 "first_source_id": fields[0] if fields else "", "reason": "malformed_record_width"})
    write_csv(output / "data/expression/rejected_source_rows.csv", rejected)
    original = pd.DataFrame(data, columns=header)
    names = [c for c in original if c != "gene"]
    sample_rows = metadata(raw / "geo_family.soft.gz", names)
    for row in sample_rows:
        tissue = row["tissue"]
        row["height_context"] = bool(re.search(r"\b(?:stem|internode|SAM)\b", tissue, re.I))
        row["flowering_context"] = bool(re.search(r"\b(?:SAM|ear(?! leaf)|tassel|inflorescence|ear leaf|husk leaf)\b", tissue, re.I))
        row["reproductive_stage_explicit"] = row["stage"].startswith("R")
    write_csv(output / "data/metadata/geo_expression_samples.csv", sample_rows)
    numeric = original[names].replace({"": None, "NA": None, "NaN": None}).apply(pd.to_numeric, errors="raise")
    if np.isinf(numeric).any().any() or numeric.lt(0).any().any():
        raise ValueError("TPM must be finite and nonnegative wherever reported")
    audit = mapping.audit(original["gene"])
    ids = audit.set_index("original_id")["gene_id"]
    linked = original["gene"].map(ids)
    collisions = set(linked[linked.ne("") & linked.duplicated(keep=False)])
    audit.loc[audit["gene_id"].isin(collisions), "mapping_status"] = "source_gene_collision_excluded"
    audit.loc[audit["gene_id"].isin(collisions), "gene_id"] = ""
    audit.to_csv(output / "data/expression/id_mapping.csv", index=False, encoding="utf-8-sig")
    use = linked.ne("") & ~linked.isin(collisions)
    numeric = numeric.loc[use].set_index(linked[use]).reindex(mapping.genes)
    values = numeric.add_prefix("tpm_")
    features = np.log1p(numeric).add_prefix("log1p_tpm_")
    detected = numeric.gt(0).astype("boolean").mask(numeric.isna()).add_prefix("tpm_positive_")
    state = pd.Series("source_uncovered_or_not_reported", index=mapping.genes, dtype="string")
    # A v5 gene in the candidate set of an excluded source row has unresolved mapping.
    ambiguous = set().union(*(set(v.split(";")) for v in audit.loc[audit.gene_id.eq(""), "candidate_v5_ids"]))
    state.loc[state.index.isin(ambiguous)] = "id_mapping_unresolved"
    state.loc[state.index.isin(collisions)] = "id_mapping_collision"
    state.loc[linked[use]] = "mapped_source_row"
    expression = pd.concat([state.rename("expression_mapping_state"), values, features, detected], axis=1)
    expression.index.name = "gene_id"
    expression.to_parquet(output / "data/expression/geo_gene_features.parquet")
    per_sample = [{"column_id": c, "reported_values": int(numeric[c].notna().sum()), "observed_zeros": int(numeric[c].eq(0).sum()),
                   "mapped_sample_missing": int((numeric[c].isna() & state.eq("mapped_source_row")).sum())} for c in names]
    write_csv(output / "data/expression/sample_coverage.csv", per_sample)
    mapped = set(numeric.index[numeric.notna().any(axis=1)])
    counts = {"source_data_lines": len(original) + len(rejected), "malformed_source_lines": len(rejected),
              "source_gene_rows": len(original), "unique_original_ids": original.gene.nunique(),
              "samples": len(names), "mapped_genes_with_values": len(mapped), "collision_targets": len(collisions),
              "observed_zeros": int(numeric.eq(0).sum().sum()),
              "mapped_sample_missing": sum(row["mapped_sample_missing"] for row in per_sample),
              "tpm_nonmissing_values": int(numeric.notna().sum().sum()),
              "mapping_status": {k: int(v) for k, v in audit.mapping_status.value_counts().items()}}
    return mapped, sample_rows, counts
