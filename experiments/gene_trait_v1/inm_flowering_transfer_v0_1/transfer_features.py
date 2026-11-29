"""Construct native B73 feature blocks and fold-specific reference distances."""

import csv
import gzip
import importlib.util
import sys
from collections import defaultdict

import numpy as np
import openpyxl
import pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import connected_components, shortest_path


def import_frozen(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    previous = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = previous
    return module


def workbook(path):
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        header, *rows = list(book.active.values)
    finally:
        book.close()
    genes = [r[1] for r in rows]
    matrix = np.asarray([r[2:] for r in rows], dtype=float)
    if (matrix.shape != (68, 124) or len(set(genes)) != 68 or list(header[:2]) != ["label", "00gene"]
            or set(header[2:70]) != set(genes) or list(header[70:74]) != ["eccentricity", "closeness", "degree", "eigen_centrality"]
            or not all(n.startswith("trans-") for n in header[74:105])
            or not all(n.startswith("ribo-") for n in header[105:]) or not np.isfinite(matrix).all()):
        raise ValueError("Unexpected public workbook schema")
    distances = matrix[:, [header[2:70].index(g) for g in genes]]
    if not np.array_equal(distances, distances.T) or np.any(distances.diagonal()):
        raise ValueError("Original distance matrix has invalid ordering")
    return genes, np.array([r[0] for r in rows], dtype=int), list(header[2:]), distances, matrix[:, 68:]


def family_groups(path, genes):
    table = pd.read_csv(path, usecols=["gene_id", "ortholog_component", "pan_component"]).set_index("gene_id").reindex(genes)
    if table.isna().any().any():
        raise ValueError("Frozen graph index does not span the genome")
    parent = np.arange(len(genes))

    def root(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for column in table:
        first = {}
        for i, group in enumerate(table[column]):
            previous = first.setdefault(group, i)
            parent[root(i)] = root(previous)
    return np.asarray([root(i) for i in range(len(genes))])


def ribo_matrix(path, mapping, genes, out):
    records, rejects = [], []
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader)
        if header[0] != "gene" or len(header) != 21 or len(set(header)) != 21:
            raise ValueError("Unexpected public Ribo-seq schema")
        for line, row in enumerate(reader, 2):
            if len(row) == len(header):
                records.append(row)
            else:
                rejects.append(line)
    frame = pd.DataFrame(records, columns=header)
    raw = frame.pop("gene")
    audit = mapping.audit(raw)
    linked = raw.map(audit.set_index("original_id").gene_id)
    collisions = set(linked[linked.ne("") & linked.duplicated(keep=False)])
    audit.loc[audit.gene_id.isin(collisions), "mapping_status"] = "source_gene_collision_excluded"
    audit.loc[audit.gene_id.isin(collisions), "gene_id"] = ""
    audit.to_csv(out / "ribo_id_mapping.csv", index=False, encoding="utf-8-sig")
    keep = linked.ne("") & ~linked.isin(collisions)
    values = frame[keep].replace({"": None, "NA": None}).apply(pd.to_numeric, errors="raise").set_index(linked[keep]).reindex(genes)
    if np.isinf(values).any().any() or values.lt(0).any().any():
        raise ValueError("Invalid Ribo-seq abundance")
    return values.to_numpy(float), [f"GSE160288_TPM_{n}" for n in header[1:]], {
        "n_source_rows": len(frame), "malformed_source_lines": rejects, "collision_targets": len(collisions),
        "n_genes": int(values.notna().any(axis=1).sum()),
    }


def topology(graph, n_landmarks, excluded_landmarks):
    """Degree and spectral centrality plus sampled distance summaries per component."""
    n = graph.shape[0]
    degree = graph.getnnz(axis=1)
    _, labels = connected_components(graph, directed=False)
    result = np.full((n, 4), np.nan)
    result[degree > 0, 0] = degree[degree > 0]
    groups = defaultdict(list)
    for i, component in enumerate(labels):
        if degree[i]:
            groups[component].append(i)
    rng = np.random.default_rng(20261112)
    for members in groups.values():
        subset = np.array(members)
        block = graph[subset][:, subset]
        background = np.flatnonzero(~np.isin(subset, excluded_landmarks))
        if len(background):
            take = np.sort(rng.choice(background, size=min(n_landmarks, len(background)), replace=False))
            d = shortest_path(block, directed=False, unweighted=True, indices=take)
            result[subset, 1] = d.max(axis=0)
            observed = len(take) - (d == 0).sum(axis=0)
            result[subset, 2] = np.divide(observed, d.sum(axis=0), out=np.full(len(subset), np.nan), where=observed > 0)
        v = np.ones(len(subset)) / np.sqrt(len(subset))
        for _ in range(4000):
            nxt = block @ v + v
            nxt /= np.linalg.norm(nxt)
            if np.linalg.norm(nxt - v) < 1e-10:
                v = nxt
                break
            v = nxt
        else:
            raise ArithmeticError("Topology eigenvector did not converge")
        result[subset, 3] = v
    return result


def anchor_distances(graph, ids):
    distance = shortest_path(graph, directed=False, unweighted=True, indices=ids).T
    distance[~np.isfinite(distance) | (distance == 0)] = np.nan
    return distance


class Features:
    def __init__(self, static, anchors, distances, gene_ids):
        self.static = static
        self.distances = distances
        self.anchor_columns = {i: c for c, i in enumerate(anchors)}
        self.gene_ids = gene_ids

    def assemble(self, variant, train, positions=None):
        blocks, names = [], []
        for block in variant:
            if block in {"author_distances", "y2h_distances"}:
                selected = [i for i in train if i in self.anchor_columns]
                cols = [self.anchor_columns[i] for i in selected]
                source = self.distances[block]
                values = source[:, cols] if positions is None else source[np.ix_(positions, cols)]
                if selected and np.isfinite(source[selected, cols]).any():
                    raise ValueError("A self-distance entered the model")
                labels = [f"{block}:{self.gene_ids[i]}" for i in selected]
            else:
                values, labels = self.static[block]
                if positions is not None:
                    values = values[positions]
            blocks.append(values)
            names.extend(labels)
        return np.column_stack(blocks), names
