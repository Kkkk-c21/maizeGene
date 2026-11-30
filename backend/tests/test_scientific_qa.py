"""Offline QA contract, provenance and local-generator safety tests."""
import json,os
from pathlib import Path
import unittest
from unittest.mock import patch
from fastapi import FastAPI
from fastapi.testclient import TestClient
from backend.scientific_qa_service import ScientificQA,QAError
from backend.api_v1_scientific_qa import router,get_qa_service
from backend.function_prediction_service import PROJECT

class ScientificQATests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.service=ScientificQA()
        app=FastAPI();app.include_router(router)
        app.dependency_overrides[get_qa_service]=lambda:cls.service
        cls.client=TestClient(app)
        cls.gene=next(r['_seeds'][0]['gene_id_v5'] for r in cls.service.predictor.catalog if r['function_id']=='trait:kernel_development')

    def setUp(self):
        self.prohibit=patch.object(self.service.predictor,'predict',side_effect=AssertionError('QA must not calculate new SD predictions'))
        self.prohibit.start()
    def tearDown(self):self.prohibit.stop()

    def test_capabilities_does_not_require_or_start_model(self):
        with patch.dict(os.environ,{'MAIZE_QA_LLM_BASE_URL':'','MAIZE_QA_LLM_MODEL':''}):
            r=self.client.get('/api/v1/qa/capabilities')
        self.assertEqual(r.status_code,200)
        self.assertTrue(r.json()['prediction_model_frozen']);self.assertFalse(r.json()['local_generation_configured'])

    def test_frozen_sd_formula_and_boundary_answer(self):
        r=self.client.post('/api/v1/qa/answer',json={'question':'SD的N1、N2评分能当概率吗？','mode':'evidence'})
        self.assertEqual(r.status_code,200,r.text)
        d=r.json();self.assertFalse(d['generation_used']);self.assertEqual(d['answer_type'],'evidence_summary')
        self.assertIn('N1 + 0.01 * N2',d['answer']);self.assertIn('score_is_probability',d['answer']);self.assertIn('false',d['answer'])

    def test_gene_registry_and_provenance(self):
        d=self.service.retrieve({'question':'这个基因有哪些原始注释？','gene_ids':[self.gene]})
        self.assertEqual(d['status'],'EVIDENCE_FOUND')
        self.assertTrue(any(r['evidence_type']=='gene_registry' for r in d['evidence']))
        for r in d['evidence']:
            self.assertTrue(r['source_key']);self.assertTrue(r['source_locator']);self.assertTrue(r['source_file'])

    def test_trait_seed_qualification_not_changed(self):
        d=self.service.retrieve({'question':'已知籽粒功能参考有哪些？','function_ids':['trait:kernel_development']})
        self.assertTrue(any(r['evidence_type']=='qualified_reference' for r in d['evidence']))
        self.assertEqual(d['independent_study_count'],None)

    def test_version_mapping_is_explicit(self):
        native=sorted(self.service.predictor.engine.forward)[0]
        d=self.service.retrieve({'question':'版本对应？','gene_ids':[native]})
        r=next(r for r in d['evidence'] if r['evidence_type']=='gene_mapping')
        self.assertEqual(r['fields']['gene_id_v5'],self.service.predictor.engine.forward[native])

    def test_unmapped_id_not_forced(self):
        d=self.service.retrieve({'question':'请映射这个ID。','gene_ids':['Zm00001d999999']})
        r=next(r for r in d['evidence'] if r['evidence_type']=='gene_mapping')
        self.assertIsNone(r['fields']['gene_id_v5']);self.assertIn('不能强制',r['text'])

    def test_unknown_gene_abstains(self):
        d=self.service.answer({'question':'这个基因的功能证据？','gene_ids':['Zm00001eb999999'],'mode':'evidence'})
        self.assertEqual(d['status'],'INSUFFICIENT_EVIDENCE');self.assertFalse(d['generation_used'])

    def test_unknown_function_is_not_invented(self):
        d=self.service.answer({'question':'xyz987qqq不存在的研究对象','mode':'evidence'})
        self.assertEqual(d['status'],'INSUFFICIENT_EVIDENCE')

    def test_ambiguity_is_preserved(self):
        bank=[json.loads(x) for x in (PROJECT/'experiments/scientific_qa_backend_v1/question_bank.jsonl').read_text(encoding='utf-8').splitlines()]
        q=next((x for x in bank if x['category']=='ambiguous_endpoint' and x['split']=='development'),None)
        if q is None:self.skipTest('No development ambiguity question; reserved bank is not executed')
        d=self.service.answer({k:q[k] for k in ['question','gene_ids','function_ids','retrieval_mode']}|{'mode':'evidence'})
        self.assertEqual(d['status'],'NEEDS_CLARIFICATION')

    def test_not_annotation_not_upgraded(self):
        self.assertIn('NEGATED',self.service.boundary({'evidence_class':'GO_EXPERIMENTAL','qualifier':'NOT|enables'}))
        self.assertIn('NOT_CAUSAL',self.service.boundary({'evidence_class':'genetic_association'}))

    def test_auto_without_model_labels_evidence_fallback(self):
        with patch.dict(os.environ,{'MAIZE_QA_LLM_BASE_URL':'','MAIZE_QA_LLM_MODEL':''}):
            d=self.service.answer({'question':'SD评分是什么？','mode':'auto'})
        self.assertFalse(d['generation_used']);self.assertTrue(any(w['code']=='EVIDENCE_ONLY_NO_LOCAL_LLM' for w in d['source_warnings']))

    def test_generate_requires_local_model_configuration(self):
        with patch.dict(os.environ,{'MAIZE_QA_LLM_BASE_URL':'','MAIZE_QA_LLM_MODEL':''}):
            r=self.client.post('/api/v1/qa/answer',json={'question':'SD评分是什么？','mode':'generate'})
        self.assertEqual(r.status_code,503);self.assertEqual(r.json()['detail']['code'],'LOCAL_LLM_NOT_CONFIGURED')

    def test_remote_generation_url_is_not_used(self):
        with patch.dict(os.environ,{'MAIZE_QA_LLM_BASE_URL':'https://example.com/v1','MAIZE_QA_LLM_MODEL':'not-called'}):
            self.assertFalse(self.service.config()['configured'])

    def test_mock_generation_valid_citations(self):
        with patch.object(self.service,'_generate',return_value=('SD为网络关联分数。[S1]','mock_contract_only')):
            d=self.service.answer({'question':'SD评分是什么？','mode':'generate'})
        self.assertTrue(d['generation_used']);self.assertEqual(d['generation_model'],'mock_contract_only')
        self.assertEqual(d['validation']['scientific_entailment_review'],'NOT_AUTOMATICALLY_VERIFIED')

    def test_mock_unknown_citation_withholds_answer(self):
        with patch.object(self.service,'_generate',return_value=('结论。[S999]','mock')):
            d=self.service.answer({'question':'SD评分是什么？','mode':'generate'})
        self.assertEqual(d['status'],'ANSWER_WITHHELD');self.assertIsNone(d['answer'])

    def test_mock_no_citation_withholds_answer(self):
        with patch.object(self.service,'_generate',return_value=('没有来源的断言','mock')):
            d=self.service.answer({'question':'SD评分是什么？','mode':'generate'})
        self.assertEqual(d['status'],'ANSWER_WITHHELD')

    def test_mock_invented_gene_and_DOI_withholds(self):
        for text in ['新基因Zm00001eb999999有功能。[S1]','新来源10.9999/fake支持此结论。[S1]']:
            with patch.object(self.service,'_generate',return_value=(text,'mock')):
                d=self.service.answer({'question':'SD评分是什么？','mode':'generate'})
            self.assertEqual(d['status'],'ANSWER_WITHHELD')

    def test_generation_failure_has_explicit_fallback(self):
        with patch.dict(os.environ,{'MAIZE_QA_LLM_BASE_URL':'http://127.0.0.1:19999/v1','MAIZE_QA_LLM_MODEL':'mock'}),\
             patch.object(self.service,'_generate',side_effect=QAError(503,'LOCAL_LLM_UNAVAILABLE','mock unavailable')):
            d=self.service.answer({'question':'SD评分是什么？','mode':'auto'})
        self.assertFalse(d['generation_used']);self.assertIn('LOCAL_LLM_UNAVAILABLE',{w['code'] for w in d['source_warnings']})

    def test_literature_failure_not_equated_to_no_evidence(self):
        with patch('backend.literature_api.find_similar_papers',side_effect=OSError('mock unavailable')):
            d=self.service.retrieve({'question':'SD评分是什么？','retrieval_mode':'hybrid'})
        self.assertIn('LITERATURE_RETRIEVAL_UNAVAILABLE',{w['code'] for w in d['source_warnings']})
        self.assertTrue(d['evidence'])

    def test_evidence_ids_unique_and_limit(self):
        d=self.service.retrieve({'question':'275个可排序覆盖概念是什么？','max_evidence':3})
        self.assertLessEqual(len(d['evidence']),3)
        self.assertEqual(len(d['evidence']),len({r['citation_id'] for r in d['evidence']}))
        self.assertEqual(len(d['evidence']),len({r['source_key'] for r in d['evidence']}))

    def test_input_validation(self):
        for body in [{'question':'  '},{'question':'x','api_key':'not-accepted'},
                     {'question':'x','gene_ids':['not-a-gene']},{'question':'x','max_evidence':21}]:
            self.assertEqual(self.client.post('/api/v1/qa/answer',json=body).status_code,422,str(body))

    def test_shared_app_keeps_all_prediction_routes(self):
        from backend.main import app
        paths=app.openapi()['paths']
        self.assertIn('/api/v1/qa/answer',paths)
        self.assertIn('/api/v1/function-prediction/predict',paths)
        self.assertIn('/api/v1/function-prediction/predictions/{prediction_id}/export',paths)


if __name__=='__main__':unittest.main(verbosity=2)
