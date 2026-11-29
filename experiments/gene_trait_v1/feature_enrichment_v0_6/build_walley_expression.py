"""Preserve an independent FPKM atlas and release only identifiable tissue groups."""

import gzip
import re
from collections import Counter

import numpy as np
import pandas as pd

from common import write_csv


DOI = "10.1126/science.aag1125"
URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50191"
GROUPS = {
    "internode_6_7": (r"Int6_7_\d+", "Internode 6-7"),
    "internode_7_8": (r"Int7_8_\d+", "Internode 7-8"),
    "vegetative_meristem": (r"VMS\d+", "Vegetative Meristem & Surrounding Tissue"),
}


def build_walley(raw, out, mapping):
    fpkm = pd.read_csv(raw / "walley_fpkm.gz", sep="\t", compression="gzip", dtype={"tracking_id": str})
    ids = fpkm.pop("tracking_id")
    matrix = fpkm.apply(pd.to_numeric, errors="raise")
    if np.isinf(matrix).any().any() or matrix.lt(0).any().any():
        raise ValueError("Invalid atlas FPKM")
    info = pd.read_csv(raw / "walley_runinfo.csv", dtype=str).set_index("SampleName")
    soft = gzip.decompress((raw / "walley_family.soft.gz").read_bytes()).decode("utf-8")
    libraries = []
    for block in soft.split("^SAMPLE = ")[1:]:
        gsm, *lines = block.splitlines()
        field = dict(line.split(" = ", 1) for line in lines if " = " in line and line.startswith("!Sample_"))
        source = info.loc[gsm]
        if not any(line == "!Sample_characteristics_ch1 = genotype: B73" for line in lines):
            raise ValueError(f"Non-B73 library {gsm}")
        libraries.append({"gsm": gsm, "title": field["!Sample_title"], "tissue": field["!Sample_source_name_ch1"],
                          "genotype": "B73", "platform": field["!Sample_platform_id"],
                          "sra_experiment": source["Experiment"], "sra_run": source["Run"], "biosample": source["BioSample"],
                          "batch": "", "treatment": "", "matrix_column_link": "unresolved_at_individual_library_level"})
    write_csv(out / "data/metadata/walley_geo_libraries.csv", libraries)
    conditions, matched = [], {}
    for group, (pattern, geo_tissue) in GROUPS.items():
        columns = [column for column in matrix if re.fullmatch(pattern, column)]
        geo = [row for row in libraries if row["tissue"] == geo_tissue]
        if len(columns) != len(geo) or not columns:
            raise ValueError(f"Unmatched tissue group: {group}")
        matched[group] = columns
        conditions.append({"group_id": group, "tissue": geo_tissue, "unit": "FPKM",
                           "matrix_columns": ";".join(columns), "geo_candidate_libraries": ";".join(row["gsm"] for row in geo),
                           "n_libraries": len(geo), "mapping_status": "group_name_and_count_match_no_individual_assignment"})
    write_csv(out / "data/metadata/walley_verified_groups.csv", conditions)
    column_groups = {c: group for group, columns in matched.items() for c in columns}
    write_csv(out / "data/metadata/walley_matrix_columns.csv", (
        {"column_id": c, "unit": "FPKM", "verified_group": column_groups.get(c, ""),
         "individual_library_id": "", "use_status": "group_summary_only" if c in column_groups else "exclude_unresolved_column"}
        for c in matrix
    ))
    audit = mapping.audit(ids)
    linked = ids.map(audit.set_index("original_id").gene_id)
    collision = set(linked[linked.ne("") & linked.duplicated(keep=False)])
    audit.loc[audit.gene_id.isin(collision), "mapping_status"] = "source_gene_collision_excluded"
    audit.loc[audit.gene_id.isin(collision), "gene_id"] = ""
    audit.to_csv(out / "data/expression/walley_id_mapping.csv", index=False, encoding="utf-8-sig")
    keep = linked.ne("") & ~linked.isin(collision)
    matrix = matrix.loc[keep].set_index(linked[keep]).reindex(mapping.genes)
    state = pd.Series("source_uncovered_or_not_reported", index=mapping.genes, dtype="string")
    ambiguous = set().union(*(set(v.split(";")) for v in audit.loc[audit.gene_id.eq(""), "candidate_v5_ids"]))
    state.loc[state.index.isin(ambiguous)] = "id_mapping_unresolved"
    state.loc[state.index.isin(collision)] = "id_mapping_collision"
    state.loc[linked[keep]] = "mapped_source_row"
    result = state.rename("expression_mapping_state").to_frame()
    for group, cols in matched.items():
        values = matrix[cols]
        complete = values.notna().all(axis=1)
        result[f"fpkm_median_{group}"] = values.median(axis=1).where(complete)
        result[f"log1p_fpkm_median_{group}"] = np.log1p(result[f"fpkm_median_{group}"])
        result[f"fpkm_n_measured_{group}"] = values.notna().sum(axis=1).astype("Int64").where(state.eq("mapped_source_row"))
    result.index.name = "gene_id"
    result.to_parquet(out / "data/expression/walley_gene_features.parquet")
    raw_mapped = matrix.add_prefix("fpkm_raw_")
    raw_mapped.index.name = "gene_id"
    raw_mapped.to_parquet(out / "data/expression/walley_mapped_columns_audit_only.parquet")
    coverage = set(result.index[result.filter(regex=r"^fpkm_median_").notna().any(axis=1)])
    return coverage, {
        "sample_columns": len(matrix.columns), "geo_libraries": len(libraries),
        "verified_group_columns": len(column_groups), "verified_individual_column_links": 0,
        "source_gene_rows": len(ids), "mapped_genes": len(coverage), "collision_targets": len(collision),
        "max_group_libraries": max(r["n_libraries"] for r in conditions),
        "explicit_zero_cells_selected_groups": int(matrix[list(column_groups)].eq(0).sum().sum()),
        "mapping_status": {k: int(v) for k, v in Counter(audit.mapping_status).items()},
    }
