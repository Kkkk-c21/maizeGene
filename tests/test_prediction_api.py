import os
from pathlib import Path
import unittest
from unittest.mock import patch

from fastapi.testclient import TestClient

from backend import main
from backend.api_v1_prediction import load_frozen_service


ROOT = Path(os.environ.get("MAIZEGENE_FROZEN_PROJECT", ".")).resolve()
PUBLISHED_INPUTS = (ROOT / "experiments/gene_trait_v1/multi_trait_v0_3/query.py").is_file()


@unittest.skipUnless(PUBLISHED_INPUTS, "Set MAIZEGENE_FROZEN_PROJECT to the published model root")
class FrozenPredictionAPITest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.client = TestClient(main.app)

    def get_json(self, path, **params):
        response = self.client.get("/api/v1" + path, params=params)
        self.assertEqual(response.status_code, 200, response.text)
        self.assertNotIn(str(ROOT).replace("\\", "\\\\"), response.text)
        return response.json()

    def test_br2_go_and_pagination(self):
        full = self.get_json("/genes/br2/predictions", limit=100)
        self.assertEqual(full["gene_id"], "Zm00001eb038710")
        self.assertEqual(len(full["observed_go"]), 26)
        observed = {row["GO_id"] for row in full["observed_go"]}
        self.assertEqual({row["namespace"] for row in full["go_branches"]}, {"BP", "MF", "CC"})
        self.assertTrue(all(observed.isdisjoint(row["GO_id"] for row in branch["candidates"])
                            for branch in full["go_branches"]))
        second = self.get_json("/genes/br2/predictions", limit=1, offset=1)
        self.assertEqual(second["observed_go"], full["observed_go"][1:2])

    def test_unknown_predictions_and_no_features_abstention(self):
        result = self.get_json("/genes/Zm00001eb000060/predictions", limit=2)
        self.assertEqual(result["observed_go"], [])
        bp = next(row for row in result["go_branches"] if row["namespace"] == "BP")
        self.assertEqual(bp["candidates"][0]["GO_id"], "GO:0000723")
        self.assertAlmostEqual(bp["candidates"][0]["score"], 0.099999994, places=8)
        self.assertEqual(bp["candidates"][0]["rank"], 1)
        result = self.get_json("/genes/Zm00001eb000030/predictions")
        self.assertTrue(all(row["abstention_reason"] == "abstained_no_features" and not row["candidates"]
                            for row in result["go_branches"]))
        result = self.get_json("/genes/Zm00001eb000030/traits")
        self.assertIsNone(result["enabled_trait_scores"][0]["score"])
        self.assertIsNone(result["enabled_trait_scores"][0]["rank"])
        self.assertEqual(result["enabled_trait_scores"][0]["abstention_reason"],
                         "abstained_no_comparable_features")
        self.assertFalse(result["exploratory_predictions"])

    def test_go_term_candidates_and_unknown_listing(self):
        first = self.get_json("/go/GO:0000723/genes", limit=1)
        second = self.get_json("/go/GO:0000723/genes", limit=1, offset=1)
        self.assertTrue(first["page"]["has_more"])
        self.assertEqual(first["candidates"][0]["rank_scope"], "within_GO_term_across_genes")
        self.assertLess(first["candidates"][0]["rank"], second["candidates"][0]["rank"])
        self.assertGreater(first["candidates"][0]["score"], 0)
        result = self.get_json("/predictions/unknown-genes", namespace="BP", limit=1)
        self.assertEqual(result["annotation_scope"], "no_GO_in_frozen_snapshot")
        self.assertEqual(result["candidates"][0]["gene_id"], "Zm00001eb000060")

    def test_height_groups_and_reverse_lookup(self):
        result = self.get_json("/traits/PPTO:0000126/genes", limit=1)
        groups = {group["coverage_group"]: group for group in result["exploratory_groups"]}
        self.assertEqual(set(groups), {"domain", "ortholog", "pan", "domain|ortholog", "domain|pan",
                                       "ortholog|pan", "domain|ortholog|pan"})
        self.assertEqual(sum(group["scored_genes"] for group in groups.values()), 38071)
        self.assertEqual(sum(group["novel_candidates"] for group in groups.values()), 37613)
        self.assertEqual(result["trait"]["frozen_seed_count"], 29)
        self.assertEqual(result["unscored_genes_by_status"], {"abstained_no_comparable_features": 6232})
        candidate = groups["pan"]["candidates"][0]
        reverse = self.get_json("/genes/" + candidate["gene_id"] + "/traits", limit=1)
        self.assertIn(candidate, reverse["exploratory_predictions"])
        self.assertEqual(candidate["rank_scope"], "within_exact_coverage_group")

    def test_flowering_and_grain_yield_are_evidence_only(self):
        for trait_id, name in (("PPTO:0000155", "开花时间"), ("PPTO:0000355", "籽粒产量")):
            with self.subTest(trait_id=trait_id):
                result = self.get_json(f"/traits/{trait_id}/genes", limit=1)
                self.assertEqual(result["trait"]["trait_name"], name)
                self.assertEqual(result["trait"]["prediction_status"], "evidence_only")
                self.assertIsNone(result["model_version"])
                self.assertEqual(result["exploratory_groups"], [])
                self.assertTrue(result["known_associations"][0]["evidence"])
        service = load_frozen_service(ROOT)
        self.assertEqual(len(service.query.catalog), 73)
        self.assertEqual(len(service.query.registry), 1)

    def test_not_found_and_invalid_pagination(self):
        for path in ("/genes/Zm00001eb999999/predictions", "/genes/Zm00001eb999999/traits",
                     "/go/GO:9999999/genes", "/traits/missing/genes"):
            with self.subTest(path=path):
                self.assertEqual(self.client.get("/api/v1" + path).status_code, 404)
        self.assertEqual(self.client.get("/api/v1/genes/br2/predictions?limit=101").status_code, 422)


class CompatibilityAPITest(unittest.TestCase):
    def setUp(self):
        self.client = TestClient(main.app)

    def test_legacy_gene_detail_and_literature(self):
        gene_id = "Zm00001eb081920"
        detail = {"gene": {"gene_id": gene_id}, "go": [], "protein_domains": [], "transcripts": []}
        with patch.object(main, "read_neo4j", return_value=detail):
            response = self.client.get(f"/genes/{gene_id}")
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.json()["counts"], {"go": 0, "protein_domains": 0, "transcripts": 0})
        papers = [{"source_record_key": "MED:123", "title": f"Study of {gene_id}"}]
        with patch.object(main, "read_neo4j", return_value={"gene_id": gene_id}), patch(
            "backend.gene_literature.load_paper_metadata", return_value=(papers, {})
        ):
            response = self.client.get(f"/genes/{gene_id}/literature")
        self.assertEqual(response.status_code, 200, response.text)
        self.assertIn("MED:123", {row["source_record_key"] for row in response.json()["candidates"]})

    def test_legacy_search_routes(self):
        import json
        from io import BytesIO
        import numpy as np

        gene_id = "Zm00001eb081920"
        embedding = BytesIO(json.dumps({"data": [{"embedding": [1.0, 0.0]}]}).encode())
        with patch.object(main, "gene_ids", [gene_id]), \
             patch.object(main, "load_gene_vectors", return_value=np.array([[1.0, 0.0]], dtype=np.float32)), \
             patch.object(main.urllib.request, "urlopen", return_value=embedding):
            response = self.client.post("/search", json={"query": "br2"})
            self.assertEqual(response.status_code, 200)
            self.assertEqual(response.json()["results"][0]["gene_id"], gene_id)
            unified = self.client.post("/api/search", json={"query": gene_id})
            self.assertEqual(unified.json()["genes"][0]["match_type"], "exact_id")
        self.assertEqual(self.client.get("/site/index.html").status_code, 200)
