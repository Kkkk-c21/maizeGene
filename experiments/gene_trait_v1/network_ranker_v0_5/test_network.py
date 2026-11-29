"""Small numerical checks for projection, normalization and positive-only PPR."""

import unittest

import numpy as np

from evaluate import rank_target
from network_builder import multiplex, projection
from network_rwr import rwr, stratified


CONFIG = {"alpha": .3, "l1_tolerance": 1e-12, "max_iterations": 250}


class NetworkTests(unittest.TestCase):
    def test_projection_and_degree_downweighting(self):
        graph = projection({"common": {0, 1, 2}, "specific": {0, 1}, "singleton": {3}}, 4)
        expected = np.array([[0, 1.5, .5, 0], [1.5, 0, .5, 0], [.5, .5, 0, 0], [0, 0, 0, 0]])
        np.testing.assert_allclose(graph.adjacency.toarray(), expected)
        np.testing.assert_allclose(np.asarray(graph.transition_t.sum(axis=0)).ravel(), [1, 1, 1, 0])

    def test_multiplex_equal_weight_per_outgoing_layer(self):
        first = projection({"a": {0, 1}}, 4)
        second = projection({"b": {0, 2}}, 4)
        transition = multiplex([first, second]).transition_t.T.toarray()
        np.testing.assert_allclose(transition[0], [0, .5, .5, 0])
        np.testing.assert_allclose(transition[1], [1, 0, 0, 0])

    def test_rwr_matches_linear_solution_with_dangling_seed(self):
        graph = projection({"a": {0, 1, 2}, "b": {2, 3}, "disconnected": {4, 5}}, 7)
        start = np.zeros(7)
        start[[0, 6]] = .5
        operator = graph.transition_t.toarray() + np.outer(start, graph.degree == 0)
        expected = np.linalg.solve(np.eye(7) - .7 * operator, .3 * start)
        found, _, residual = rwr(graph, [0, 6], CONFIG)
        np.testing.assert_allclose(found[:4], expected[:4], atol=1e-11)
        self.assertTrue(np.isnan(found[4:]).all())
        self.assertLessEqual(residual, CONFIG["l1_tolerance"])
        with self.assertRaises(ValueError):
            rwr(graph, [0, 0], CONFIG)
        with self.assertRaises(ArithmeticError):
            rwr(graph, [0], {**CONFIG, "max_iterations": 1})

    def test_fusion_ignores_unfitted_layer_and_keeps_abstention(self):
        raw = {"domain": np.array([.3, .6, .8, np.nan]), "ortholog": np.array([.2, .2, .2, np.nan]),
               "pan": np.full(4, np.nan)}
        scores, group, _ = stratified(raw, np.array([True, True, False, False]))
        np.testing.assert_equal(group, [1, 1, 1, 0])
        np.testing.assert_allclose(scores, [.25, .75, 1, np.nan])
        self.assertEqual(rank_target(np.array([.2, .2, .1, np.nan]), np.arange(4), 1), (3, 2, 1, 2))
        self.assertEqual(rank_target(np.array([.2, .2, .1, np.nan]), np.arange(4), 3), (3, None, None, None))


if __name__ == "__main__":
    unittest.main()
