"""Construct sparse B73 graphs using only observed shared biological relations."""

import csv
from collections import Counter, defaultdict
from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components


LAYERS = ("domain", "ortholog", "pan")


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


@dataclass
class Graph:
    adjacency: sparse.csr_matrix
    transition_t: sparse.csr_matrix
    degree: np.ndarray
    strength: np.ndarray
    component: np.ndarray
    component_sizes: np.ndarray

    @classmethod
    def build(cls, adjacency, transition=None):
        adjacency = adjacency.tocsr()
        if adjacency.shape[0] != adjacency.shape[1] or (adjacency.data < 0).any() or not np.isfinite(adjacency.data).all():
            raise ValueError("Graph must be square, finite and nonnegative")
        if adjacency.diagonal().any() or (adjacency != adjacency.T).nnz:
            raise ValueError("Projection must be symmetric with no self-loops")
        degree = adjacency.getnnz(axis=1)
        strength = np.asarray(adjacency.sum(axis=1)).ravel()
        if transition is None:
            scale = np.divide(1, strength, out=np.zeros_like(strength), where=strength > 0)
            transition = adjacency.multiply(scale[:, None])
        row_sum = np.asarray(transition.sum(axis=1)).ravel()
        if not np.allclose(row_sum, degree > 0, atol=1e-13, rtol=0):
            raise ValueError("Invalid transition row sums")
        _, component = connected_components(adjacency, directed=False)
        return cls(adjacency, transition.T.tocsr(), degree, strength, component, np.bincount(component))


def projection(groups, n):
    active = [members for members in groups.values() if len(members) > 1]
    rows = [gene for group in active for gene in sorted(group)]
    cols = np.repeat(np.arange(len(active)), [len(g) for g in active])
    membership = sparse.csr_matrix((np.ones(len(rows)), (np.asarray(rows, dtype=int), cols)),
                                   shape=(n, len(active)))
    weights = np.asarray([1 / (len(g) - 1) for g in active])
    adjacency = (membership.multiply(weights) @ membership.T).tocsr()
    adjacency.setdiag(0)
    adjacency.eliminate_zeros()
    adjacency.sort_indices()
    return Graph.build(adjacency)


def multiplex(graphs):
    first = graphs[0]
    adjacency = sum((g.adjacency for g in graphs[1:]), first.adjacency.copy())
    weight = sum((g.degree > 0).astype(float) for g in graphs)
    inv = np.divide(1, weight, out=np.zeros_like(weight), where=weight > 0)
    transition_t = sum((g.transition_t for g in graphs[1:]), first.transition_t.copy())
    return Graph.build(adjacency, transition_t.T.multiply(inv[:, None]))


def build_layers(project, genes, features):
    root = project / "data/maizegdb"
    paths = {
        "domain_edges": root / "relationships/edges_gene_domain.csv",
        "domain_nodes": root / "core/nodes_protein_domain.csv",
        "ortholog_edges": root / "supplementary/ortholog/edges_gene_ortholog.csv",
        "ortholog_nodes": root / "supplementary/ortholog/nodes_ortholog.csv",
        "pan_edges": root / "relationships/edges_gene_pan_gene.csv",
        "pan_nodes": root / "core/nodes_pan_gene.csv",
    }
    node_tables = {layer: {r["id"]: r for r in read_csv(paths[f"{layer}_nodes"])} for layer in LAYERS}
    gene_pos = {g: i for i, g in enumerate(genes)}
    types = {"domain": "HAS_DOMAIN", "ortholog": "ORTHOLOG_OF", "pan": "MEMBER_OF_PAN_GENE"}
    layer_graphs, provenance = {}, {}
    for layer in LAYERS:
        groups = defaultdict(set)
        grouped_counts, raw_counts, sources, releases, evidence = Counter(), Counter(), set(), set(), set()
        nodes = node_tables[layer]
        validated_by_gene = defaultdict(set)
        quality_min, quality_max = 100.0, 0.0
        for row in read_csv(paths[f"{layer}_edges"]):
            if row["type"] != types[layer]:
                raise ValueError(f"Unexpected relation in {layer}: {row['type']}")
            gene, connector = gene_pos[row["start_id"]], row["end_id"]
            node = nodes[connector]
            sources.add(row["source_id"])
            releases.add(row["dataset_release_id"])
            if row.get("evidence_id"):
                evidence.add(row["evidence_id"])
            key = connector
            if layer == "domain":
                key = connector + "|" + node["signature_id"]
                validated_by_gene[gene].add(key)
                group_key = node["signature_db"]
            elif layer == "pan":
                if node["analysis_version"] != "pan-zea.v4":
                    raise ValueError("Unexpected PanGene release")
                validated_by_gene[gene].add(key)
                group_key = node["analysis_version"]
            else:
                if node["taxon_id"] not in {"4530", "4565"} or row["source_id"] != "ensembl_compara":
                    raise ValueError("Unexpected species or source in Compara")
                homology = row["homology_type"]
                if homology not in {"ortholog_one2one", "ortholog_one2many", "ortholog_many2many"}:
                    raise ValueError(f"Unexpected homology type: {homology}")
                key = f"{node['taxon_id']}:{connector}"
                identity = float(row["target_perc_id"])
                if not 0 <= identity <= 100:
                    raise ValueError("Invalid target_perc_id")
                quality_min, quality_max = min(quality_min, identity), max(quality_max, identity)
                group_key = f"{node['species']}|{homology}"
                grouped_counts[(node["taxon_id"], gene)] += 1
            groups[key].add(gene)
            raw_counts[group_key] += 1
        if layer == "ortholog":
            for taxon in ("4530", "4565"):
                if any(grouped_counts[(taxon, i)] != int(value)
                       for i, value in enumerate(features[f"ortholog_{taxon}_count"])):
                    raise ValueError("Raw Compara counts differ from frozen feature matrix")
        else:
            field = "domains" if layer == "domain" else "pan_groups"
            if any(set(values or ()) != validated_by_gene.get(i, set()) for i, values in enumerate(features[field])):
                raise ValueError(f"Raw {layer} membership differs from frozen feature matrix")
        group_sizes = Counter(map(len, groups.values()))
        layer_graphs[layer] = projection(groups, len(genes))
        provenance[layer] = {
            "source_files": [str(paths[f"{layer}_edges"]), str(paths[f"{layer}_nodes"])],
            "relation": types[layer], "raw_rows": sum(raw_counts.values()), "raw_row_groups": dict(raw_counts),
            "unique_gene_feature_edges": sum(map(len, groups.values())),
            "source_ids": sorted(sources), "release_ids": sorted(releases), "evidence_ids": sorted(evidence),
            "connector_count": len(groups), "singleton_connectors": group_sizes[1],
            "shared_connectors": len(groups) - group_sizes[1], "connector_b73_size_histogram": dict(sorted(group_sizes.items())),
            "projected_pair_contributions": sum(k * (k - 1) // 2 * n for k, n in group_sizes.items()),
        }
        if layer == "ortholog":
            provenance[layer]["raw_quality"] = {
                "field": "target_perc_id", "minimum": quality_min, "maximum": quality_max,
                "interpretation": "Source percent identity retained in the raw edge table; no cross-species probability or weight calibration.",
            }
    return layer_graphs, paths, provenance


def stats(name, graph, source):
    degree = graph.degree
    nonisolated = int(np.count_nonzero(degree))
    return {
        "layer": name, "n_genes": len(degree), "n_gene_edges_undirected": graph.adjacency.nnz // 2,
        "n_connected_genes": nonisolated, "n_isolates": len(degree) - nonisolated,
        "n_components": len(graph.component_sizes), "n_nontrivial_components": int((graph.component_sizes > 1).sum()),
        "largest_component_genes": int(graph.component_sizes.max()),
        "mean_degree": float(degree.mean()), "median_degree": float(np.median(degree)),
        "p90_degree": float(np.quantile(degree, 0.9)), "p99_degree": float(np.quantile(degree, 0.99)),
        "max_degree": int(degree.max()), "raw_source_rows": source.get("raw_rows"),
        "n_feature_connectors": source.get("connector_count"), "n_singleton_connectors": source.get("singleton_connectors"),
        "n_shared_connectors": source.get("shared_connectors"),
    }
