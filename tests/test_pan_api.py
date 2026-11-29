import unittest
from unittest.mock import MagicMock, patch

from fastapi.testclient import TestClient
from neo4j import READ_ACCESS

from backend import main
from backend.api_v1_graph import PAN_QUERY


GENE = "Zm00001eb070010"


class PanAPITest(unittest.TestCase):
    def setUp(self):
        self.tx = MagicMock()
        self.session = MagicMock()
        self.session.execute_read.side_effect = lambda operation, *args: operation(self.tx, *args)
        self.driver = MagicMock()
        self.driver.session.return_value.__enter__.return_value = self.session
        patcher = patch.multiple(main.app.state, create=True, neo4j_driver=self.driver,
                                 neo4j_database="neo4j", neo4j_error="not configured")
        patcher.start()
        self.addCleanup(patcher.stop)
        self.client = TestClient(main.app)

    def test_known_gene_family_member_page(self):
        member = {
            "member_gene_id": "mock_member_001",
            "model_id": None, "species": None, "member_key": None,
            "material_id": "mock_material",
            "assembly": None, "annotation_release": None, "source_id": "maizegdb",
            "dataset_release_id": "mock_release",
        }
        family = {
            "pan_gene_id": "pan-zea.v4.pan00001", "analysis_version": "pan-zea.v4",
            "source_id": "maizegdb", "dataset_release_id": "mock_release",
            "member_count": 3, "members": [member, {**member, "member_gene_id": "mock_member_002"}],
        }
        self.tx.run.return_value.single.return_value.data.return_value = {"gene_id": GENE, "families": [family]}
        response = self.client.get(f"/api/v1/genes/{GENE}/pan?offset=1&limit=1&family_limit=1")
        self.assertEqual(response.status_code, 200)
        body = response.json()
        self.assertEqual(body["gene_id"], GENE)
        self.assertEqual(body["families"][0]["pan_gene_id"], "pan-zea.v4.pan00001")
        self.assertEqual(body["families"][0]["member_count"], 3)
        self.assertEqual(body["families"][0]["members"], [member])
        self.assertTrue(body["families"][0]["member_page"]["has_more"])
        self.driver.session.assert_called_once_with(database="neo4j", default_access_mode=READ_ACCESS)
        self.tx.run.assert_called_once_with(PAN_QUERY, gene_id=GENE, family_offset=0, family_fetch=2,
                                           member_offset=1, member_fetch=2)

    def test_existing_family_without_members_reports_unknown_count(self):
        self.tx.run.return_value.single.return_value.data.return_value = {
            "gene_id": GENE, "families": [{
                "pan_gene_id": "pan-zea.v4.pan00001", "analysis_version": "pan-zea.v4",
                "source_id": None, "dataset_release_id": None, "member_count": 0, "members": [],
            }],
        }
        family = self.client.get(f"/api/v1/genes/{GENE}/pan").json()["families"][0]
        self.assertIsNone(family["member_count"])
        self.assertEqual(family["member_data_status"], "pan_member_data_unavailable")

    def test_missing_gene_and_invalid_limit(self):
        self.tx.run.return_value.single.return_value = None
        self.assertEqual(self.client.get("/api/v1/genes/Zm00001eb999999/pan").status_code, 404)
        self.assertEqual(self.client.get(f"/api/v1/genes/{GENE}/pan?limit=101").status_code, 422)

    def test_unavailable_message_does_not_expose_pool_detail(self):
        with patch.object(main.app.state, "neo4j_driver", None):
            response = self.client.get(f"/api/v1/genes/{GENE}/pan")
        self.assertEqual(response.status_code, 503)
        self.assertEqual(response.json(), {"detail": "图数据库暂不可用"})
