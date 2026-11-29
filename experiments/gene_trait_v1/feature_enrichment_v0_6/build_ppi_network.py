"""Build separate experimental and STRING-predicted B73 edge sets."""

import csv
import io
import re
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import connected_components

from common import write_csv


GEO = "GSE160288"
PREDICTED = "Poretsky_2024_B73_STRING_STRG0A74HWH"


def geo_edges(raw, output, mapping):
    frame = pd.read_csv(raw / "ppi_y2h.gz", sep="\t", compression="gzip", dtype=str)
    if list(frame) != ["Gene1", "Gene2"]:
        raise ValueError("Unexpected GEO PPI schema")
    audit = mapping.audit(pd.concat([frame.Gene1, frame.Gene2]))
    audit.to_csv(output / "data/ppi/geo_id_mapping.csv", index=False, encoding="utf-8-sig")
    by_id = audit.set_index("original_id")
    return gene_edges(frame, by_id, GEO, "experimental_binary_Y2H", "RLL_Y2H_gene_pair", "36581701",
                      "10.1038/s41588-022-01262-1", output)


def poretsky_edges(raw, output, mapping):
    with ZipFile(raw / "poretsky.cys") as archive:
        member, = [name for name in archive.namelist()
                   if name.endswith("/SHARED_ATTRS-org.cytoscape.model.CyEdge-2576016+shared+edge.cytable")]
        membership, = [name for name in archive.namelist()
                       if name.endswith("/2576084-B73.ppi.csv/LOCAL_ATTRS-org.cytoscape.model.CyEdge-B73.ppi.csv+default+edge.cytable")]
        with archive.open(membership) as stream:
            table = csv.reader(io.TextIOWrapper(stream, encoding="utf-8"))
            for _ in range(5):
                next(table)
            b73_edge_ids = {row[0] for row in table}
        with archive.open(member) as stream:
            table = csv.reader(io.TextIOWrapper(stream, encoding="utf-8"))
            version, header, *_ = [next(table) for _ in range(5)]
            if version != ["CyCSV-Version", "1"] or header[-2:] != ["universality", "weight"]:
                raise ValueError("Unexpected CYS source table")
            pairs = []
            excluded_other_network = 0
            for row in table:
                if row[0] not in b73_edge_ids:
                    excluded_other_network += 1
                    continue
                if row[1] != "interacts with":
                    raise ValueError("Unexpected CYS edge relation")
                match = re.fullmatch(r"(\S+) \(interacts with\) (\S+)", row[2])
                if not match:
                    raise ValueError("Malformed CYS edge")
                weight = float(row[4])
                if not np.isfinite(weight) or not 0 <= weight <= 1:
                    raise ValueError("B73 archived weight outside [0,1]")
                pairs.append((*match.groups(), row[0], weight))
            if {pair[2] for pair in pairs} != b73_edge_ids:
                raise ValueError("B73 view membership differs from shared attribute table")
    frame = pd.DataFrame(pairs, columns=["Gene1", "Gene2", "source_edge_id", "original_score"])
    ids = mapping.audit(pd.concat([frame.Gene1, frame.Gene2]))
    ids.to_csv(output / "data/ppi/poretsky_id_mapping.csv", index=False, encoding="utf-8-sig")
    results, counts = gene_edges(frame, ids.set_index("original_id"), PREDICTED, "predicted_physical_association",
                                 "STRING_combined_channel_breakdown_unavailable", "38492232", "10.1093/g3journal/jkae059", output)
    counts["archive_member"] = member
    counts["archive_membership_table"] = membership
    counts["shared_table_other_network_rows_excluded"] = excluded_other_network
    return results, counts


def gene_edges(frame, by_id, source, interaction, channel, pmid, doi, output):
    source_fields = {"source": source, "source_release": "GEO 2022-12-25" if source == GEO else "Figshare v1, 2024-03-13",
                     "interaction_type": interaction, "evidence_channel": channel, "pmid": pmid, "doi": doi}
    frame = frame.copy()
    frame["source_row"] = np.arange(1, len(frame) + 1)
    a, b = frame.Gene1.map(by_id.gene_id), frame.Gene2.map(by_id.gene_id)
    valid = a.ne("") & b.ne("")
    self_pair = valid & a.eq(b)
    use = valid & ~self_pair
    kept = frame[use].copy()
    swapped = a[use].gt(b[use])
    kept["gene_a"] = a[use].where(~swapped, b[use])
    kept["gene_b"] = b[use].where(~swapped, a[use])
    kept["raw_gene_a"] = kept.Gene1.where(~swapped, kept.Gene2)
    kept["raw_gene_b"] = kept.Gene2.where(~swapped, kept.Gene1)
    kept["mapping_status_a"] = kept.raw_gene_a.map(by_id.mapping_status)
    kept["mapping_status_b"] = kept.raw_gene_b.map(by_id.mapping_status)
    kept["protein_id_a"] = pd.Series(pd.NA, index=kept.index, dtype="string")
    kept["protein_id_b"] = pd.Series(pd.NA, index=kept.index, dtype="string")
    if "original_score" not in kept:
        kept["original_score"] = np.nan
    kept["normalized_score"] = kept.original_score  # Published B73 weights are already in [0,1].
    grouped = kept.groupby(["gene_a", "gene_b"], sort=False)
    kept["source_pair_rows"] = grouped.source_row.transform("size")
    kept = kept.sort_values(["original_score", "source_row"], ascending=[False, True], na_position="last")
    kept = kept.drop_duplicates(["gene_a", "gene_b"]).sort_values(["gene_a", "gene_b"])
    kept = kept.drop(columns=["Gene1", "Gene2"]).assign(**source_fields)
    stem = "geo_y2h" if source == GEO else "poretsky_b73"
    kept.to_parquet(output / f"data/ppi/{stem}_edges.parquet", index=False)
    return kept, {"original_rows": len(frame), "unmapped_rows": int((~valid).sum()), "self_rows": int(self_pair.sum()),
                  "duplicate_rows_collapsed": int(use.sum()) - len(kept),
                  "unique_unordered_edges": len(kept), "observed_endpoints": len(set(kept.gene_a) | set(kept.gene_b))}


def network_files(frame, output, name, genes):
    pos = {g: i for i, g in enumerate(genes)}
    a = frame.gene_a.map(pos).to_numpy()
    b = frame.gene_b.map(pos).to_numpy()
    values = frame.normalized_score.to_numpy()
    # Experimental support is an unweighted adjacency, with raw evidence scores left null.
    weight = np.ones(len(values)) if np.isnan(values).all() else values
    graph = sparse.csr_matrix((np.tile(weight, 2), (np.r_[a, b], np.r_[b, a])), shape=(len(genes), len(genes)))
    graph.eliminate_zeros()
    sparse.save_npz(output / f"data/ppi/{name}_adjacency.npz", graph)
    degree = graph.getnnz(axis=1)
    n_components, components = connected_components(graph, directed=False)
    component_sizes = np.bincount(components)
    pd.DataFrame({"gene_id": genes, "network_degree": pd.Series(degree, dtype="Int64").mask(degree == 0),
                  "network_status": np.where(degree > 0, "observed_network_edge", "source_has_no_mapped_edge"),
                  "component_id": pd.Series(components, dtype="Int64").mask(degree == 0)}).to_parquet(
                      output / f"data/ppi/{name}_nodes.parquet", index=False)
    return {
        "graph_edges": graph.nnz // 2, "graph_covered_genes": int(np.count_nonzero(degree)),
        "largest_component": int(component_sizes.max()), "components_including_isolated": n_components,
        "degree_p99_connected": float(np.quantile(degree[degree > 0], .99)),
        "max_degree": int(degree.max()),
        "max_degree_gene_ids": [g for g, d in zip(genes, degree) if d == degree.max()],
    }, set(g for g, d in zip(genes, degree) if d > 0)


def build_ppi(raw, output, mapping):
    measured, e_stats = geo_edges(raw, output, mapping)
    predicted, p_stats = poretsky_edges(raw, output, mapping)
    experimental_graph, e_genes = network_files(measured, output, "geo_y2h", mapping.genes)
    predicted_graph, p_genes = network_files(predicted, output, "poretsky_b73", mapping.genes)
    shared = measured[["gene_a", "gene_b"]].merge(predicted[["gene_a", "gene_b"]], validate="one_to_one")
    shared.to_parquet(output / "data/ppi/shared_gene_pairs.parquet", index=False)
    write_csv(output / "data/ppi/network_statistics.csv", [
        {"source": GEO, **e_stats, **experimental_graph},
        {"source": PREDICTED, **p_stats, **predicted_graph},
    ])
    return {"experimental_y2h": e_genes, "predicted_string": p_genes}, {
        "experimental_y2h": {**e_stats, **experimental_graph}, "predicted_string": {**p_stats, **predicted_graph},
        "shared_gene_pairs": len(shared), "shared_covered_genes": len(e_genes & p_genes),
    }
