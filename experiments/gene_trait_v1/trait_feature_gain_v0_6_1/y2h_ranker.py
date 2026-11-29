"""Degree-normalized one-hop scoring for the experimental Y2H graph."""

import numpy as np
from scipy import sparse


class Y2HRanker:
    def __init__(self, path, size):
        graph = sparse.load_npz(path).tocsr()
        if (graph.shape != (size, size) or graph.nnz != 2 * 248245 or graph.diagonal().any()
                or (graph != graph.T).nnz or (graph.data != 1).any()):
            raise ValueError("The experimental-only v0.6 graph does not match the frozen source")
        self.graph = graph
        self.degree = graph.getnnz(axis=1)
        self.inverse_root = np.divide(1, np.sqrt(self.degree), out=np.zeros(size), where=self.degree > 0)

    def score(self, seeds):
        covered_seeds = seeds[self.degree[seeds] > 0]
        values = np.full(len(self.degree), np.nan)
        if len(covered_seeds):
            weighted = np.asarray(self.graph[:, covered_seeds] @ self.inverse_root[covered_seeds]).ravel()
            covered = self.degree > 0
            values[covered] = weighted[covered] * self.inverse_root[covered]
        return values, len(covered_seeds)
