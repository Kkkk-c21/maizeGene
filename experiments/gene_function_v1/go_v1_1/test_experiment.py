"""Deterministic checks for scoring, abstention, and Recall denominators."""
import unittest

import numpy as np
from scipy import sparse

from experiment import build_domain, metric_rows, random_ranks, score_branch


class ExperimentTests(unittest.TestCase):
    def test_transform_ignores_validation_only_signature(self):
        x, weights, terms = build_domain([["A"], ["A", "B"], ["C"], []], [0, 1])
        self.assertEqual(terms, ["A", "B"])
        self.assertEqual(x[2].nnz, 0)
        np.testing.assert_allclose(weights, [1, 1 + np.log(3 / 2)])

    def test_jaccard_votes_self_exclusion_and_abstention(self):
        x = sparse.csr_matrix([[1, 0], [1, 1], [0, 1], [0, 0]], dtype=float)
        labels = sparse.eye(2, format="csr")
        scores, votes = score_branch(x, np.array([2.0, 1.0]), np.array([0, 1]), labels, 2, 2)
        np.testing.assert_allclose(scores.toarray(), [[0, 1], [1, 0], [0, 1], [0, 0]])
        self.assertEqual(votes[0, 0], 0)
        self.assertEqual(votes[1, 1], 0)
        self.assertEqual(votes[3].nnz, 0)

        x = sparse.csr_matrix([[1, 0], [0, 1], [1, 1]], dtype=float)
        scores, _ = score_branch(x, np.array([2.0, 1.0]), np.array([0, 1]), labels, 2, 1)
        np.testing.assert_allclose(scores[2].toarray(), [[2 / 3, 1 / 3]])

    def test_recall_counts_unseen_term_and_abstention(self):
        truth = {0: ({0}, 2), 1: ({1}, 1)}
        scores = sparse.csr_matrix([[0.5, 0.0], [0, 0], [0.6, 0]])
        config = {"gene_to_go_k": [1], "go_to_gene_k": [1, 2], "seed": 17}
        rows = list(metric_rows(truth, ["g0", "g1", "g2"], ["t0", "t1"], "BP", "all",
                                scores, np.array([3, 2]), config))
        weighted = {(r["direction"], r["k"]): r for r in rows if r["method"] == "weighted_domain_knn"}
        self.assertAlmostEqual(weighted["gene_to_GO", 1]["recall_macro"], 0.25)
        self.assertEqual(weighted["gene_to_GO", 1]["known_positive_pairs"], 3)
        self.assertEqual(weighted["GO_to_gene", 1]["recall_macro"], 0)
        self.assertEqual(weighted["GO_to_gene", 2]["recall_macro"], 0.5)
        self.assertEqual(weighted["GO_to_gene", 2]["known_positive_pairs"], 2)
        self.assertEqual(weighted["GO_to_gene", 2]["queries_without_ranked_positive"], 1)

    def test_random_baseline_is_a_repeatable_permutation(self):
        args = (19, 20261110, "MF", "GO:001", "GO_to_gene")
        ranks = random_ranks(*args)
        np.testing.assert_array_equal(ranks, random_ranks(*args))
        np.testing.assert_array_equal(np.sort(ranks), np.arange(1, 20))


if __name__ == "__main__":
    unittest.main()

