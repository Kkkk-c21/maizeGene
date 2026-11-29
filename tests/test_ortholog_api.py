import unittest
from unittest.mock import MagicMock, patch

from fastapi.testclient import TestClient
from neo4j import READ_ACCESS

from backend import main
from backend.api_v1_graph import ORTHOLOG_QUERY


GENE = "Zm00001eb274190"


class OrthologAPITest(unittest.TestCase):
    def setUp(self):
        self.tx = MagicMock()
        driver = MagicMock()
        self.session = driver.session
        session = driver.session.return_value.__enter__.return_value
        session.execute_read.side_effect = lambda operation, *args: operation(self.tx, *args)
        patcher = patch.multiple(main.app.state, create=True, neo4j_driver=driver, neo4j_database="neo4j")
        patcher.start()
        self.addCleanup(patcher.stop)
        self.client = TestClient(main.app)

    def test_rice_and_wheat_with_bound_filters(self):
        for species, target, taxon_id, identity in (
            ("Oryza sativa", "BGIOSGA020710", "4530", 95.7101),
            ("Triticum aestivum", "TraesCS7A02G471000", "4565", 92.422),
        ):
            with self.subTest(species=species):
                self.tx.reset_mock()
                self.session.reset_mock()
                row = {
                    "target_gene_id": target, "species": species, "taxon_id": taxon_id,
                    "homology_type": "ortholog_one2many", "target_perc_id": identity,
                    "evidence_id": "mock_evidence", "source_id": "ensembl_compara", "dataset_release_id": "mock_release",
                }
                self.tx.run.return_value.single.return_value.data.return_value = {
                    "gene_id": GENE, "orthologs": [row, {**row, "target_gene_id": "mock_second"}],
                }
                response = self.client.get(f"/api/v1/genes/{GENE}/orthologs", params={
                    "species": species, "homology_type": "ortholog_one2many", "limit": 1, "offset": 2,
                })
                self.assertEqual(response.status_code, 200)
                self.assertEqual(response.json()["orthologs"], [row])
                self.assertTrue(response.json()["page"]["has_more"])
                self.session.assert_called_once_with(database="neo4j", default_access_mode=READ_ACCESS)
                self.tx.run.assert_called_once_with(ORTHOLOG_QUERY, gene_id=GENE, species=species,
                                                   homology_type="ortholog_one2many", offset=2, fetch=2)
                self.assertIn("hit.target_perc_id DESC", ORTHOLOG_QUERY)

    def test_empty_and_invalid_page(self):
        self.tx.run.return_value.single.return_value.data.return_value = {"gene_id": GENE, "orthologs": []}
        response = self.client.get(f"/api/v1/genes/{GENE}/orthologs")
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.json()["orthologs"], [])
        self.assertEqual(self.client.get(f"/api/v1/genes/{GENE}/orthologs?offset=-1").status_code, 422)
