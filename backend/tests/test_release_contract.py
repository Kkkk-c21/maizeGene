"""Offline contract tests and explicitly labelled real read-only SQLite checks."""
import ast
import json
import os
from pathlib import Path
import unittest
from unittest.mock import patch

from fastapi.testclient import TestClient

from backend import main
from backend.function_prediction_service import FunctionPredictionService, get_service
from backend.prediction_rank_store import RankingStore, get_ranking_store
from backend.scientific_qa_service import ScientificQA
from backend.integrated_scientific_qa import IntegratedScientificQA


class ReleaseCodeTests(unittest.TestCase):
    def test_expected_routes_are_registered(self):
        paths=main.app.openapi()['paths']
        for p in ['/genes/{gene_id}', '/api/v1/go/{go_id}/genes',
                  '/api/v1/rankings/functions', '/api/v1/rankings/functions/{function_id}/export',
                  '/api/v1/rankings/genes/{gene_id}/functions', '/api/v1/custom-predictions/predict',
                  '/api/v1/qa/answer', '/literature/search', '/api/search']:
            self.assertIn(p,paths)

    def test_no_experiment_script_import_is_required_for_sd(self):
        source=Path(__file__).resolve().parents[1]/'function_prediction_service.py'
        tree=ast.parse(source.read_text(encoding='utf-8'))
        self.assertNotIn('spec_from_file_location',ast.dump(tree))

    def test_unknown_references_are_not_functional_positives(self):
        from backend.api_v1_custom_prediction import CustomRequest
        with self.assertRaises(ValueError):CustomRequest(seed_genes=[])


@unittest.skipUnless(os.getenv('MAIZE_RANKING_DB'), 'Real production DB requires MAIZE_RANKING_DB; no fixture substitution')
class ProductionSQLiteTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.store=RankingStore()
        cls.client=TestClient(main.app)  # no context/lifespan: no HTTP server or Neo4j connection
        cls.function='trait:kernel_development'
        cls.first=cls.store.candidates(cls.function,status='SCORED',limit=1)['items'][0]

    @classmethod
    def tearDownClass(cls):cls.client.close()

    def test_ready_release_and_universe(self):
        version=self.store.versions()
        self.assertEqual(version['active_release'],'sd_721_20261130_v1')
        page=self.store.functions(limit=200)
        self.assertEqual(page['total'],298)
        self.assertEqual(self.store.candidates(self.function)['total'],44303)

    def test_fixed_queries_never_run_sd(self):
        with patch('backend.function_prediction_service.make_engine',side_effect=AssertionError('Fixed query cannot load or run SD')):
            response=self.client.get('/api/v1/rankings/functions/'+self.function+'/candidates',params={'limit':2,'status':'SCORED'})
        self.assertEqual(response.status_code,200,response.text)
        self.assertEqual(len(response.json()['items']),2)

    def test_actual_pagination_score_and_ties(self):
        a=self.store.candidates(self.function,limit=2,status='SCORED')
        b=self.store.candidates(self.function,limit=1,offset=1,status='SCORED')
        self.assertEqual(a['items'][1],b['items'][0])
        for row in a['items']:
            self.assertAlmostEqual(row['score'],row['N1']+.01*row['N2'])
            self.assertLessEqual(row['rank_min'],row['rank_max'])
        self.assertEqual(a['release']['release_id'],'sd_721_20261130_v1')

    def test_reverse_and_region_retain_original_rank(self):
        row=self.first
        self.assertEqual(self.store.gene_functions(row['gene_id'])['total'],298)
        page=self.store.candidates(self.function,chromosome=row['chromosome'],start=row['start'],end=row['end'],limit=200)
        selected=next(r for r in page['items'] if r['gene_id']==row['gene_id'])
        self.assertEqual((row['rank_min'],row['rank_max']),(selected['rank_min'],selected['rank_max']))

    def test_readonly_evidence_has_real_network_support(self):
        page=self.store.evidence(self.function,self.first['gene_id'],limit=3)
        self.assertEqual(page['candidate']['score'],self.first['score'])
        self.assertEqual(page['network_support_total'],self.first['N1']+self.first['N2'])
        with self.store.connection() as db:
            with self.assertRaises(Exception):db.execute('DELETE FROM active_release')

    def test_complete_export_keeps_all_statuses(self):
        from collections import Counter
        rows=self.store.export_rows(self.function)
        counts=Counter();total=0
        for row in rows:
            total+=1;counts[row['status']]+=1
            self.assertEqual(row['release_id'],'sd_721_20261130_v1')
        self.assertEqual(total,44303)
        self.assertIn('UNMAPPED',counts);self.assertIn('REFERENCE',counts)

    def test_qa_reads_sqlite_without_generation(self):
        qa=IntegratedScientificQA(store=self.store)
        with patch.object(ScientificQA,'_generate',side_effect=AssertionError('No paid or local LLM call')):
            response=qa.answer({'question':'籽粒发育候选有什么网络证据？',
                                'function_ids':[self.function],'mode':'evidence','max_evidence':6})
        self.assertFalse(response['generation_used'])
        self.assertTrue(response['authoritative_rankings'])
        self.assertEqual(response['authoritative_rankings'][0]['release_id'],'sd_721_20261130_v1')
        self.assertIn('NEO4J_NOT_CONFIGURED',{r['code'] for r in response['source_warnings']})


if __name__=='__main__':unittest.main()
