"""Backend contract tests. Tiny synthetic graphs are engineering fixtures only."""
import csv
from contextlib import closing
from io import StringIO
import json
import os
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from fastapi import FastAPI
from fastapi.testclient import TestClient

from backend.api_v1_rankings import router
from backend.prediction_rank_store import RankingStore, get_ranking_store
from backend.ranking_precompute import build, activate
from backend.function_prediction_service import PredictionError
from backend.integrated_scientific_qa import IntegratedScientificQA, GRAPH_QUERY
from backend.scientific_qa_service import ScientificQA
from backend.api_v1_custom_prediction import router as custom_router
from backend.function_prediction_service import get_service


GENES=['Zm00001eb%06d'%i for i in range(1,7)]
NATIVE=['Zm00001d%06d'%i for i in range(1,7)]


class FixtureEngine:
    nodes=np.array(NATIVE[:4]+['Zm00001d999999'])
    index={g:i for i,g in enumerate(nodes)}
    forward=dict(zip(NATIVE[:5],GENES[:5]));reverse={v:k for k,v in forward.items()}
    def score(self,seeds):
        return {'q':np.array([0,100,100,0,0]),'N1':np.array([0,1,1,0,0]),'N2':np.zeros(5,dtype=int)}
    def distance(self,seed):return np.array([0,1,1,3,3])


class FixtureAdapter:
    engine=FixtureEngine();model_version='ENGINEERING_FIXTURE';score_scale=100
    def score(self,seeds):return self.engine.score(seeds)


class FixtureSource:
    manifest={'data_version':'fixture'}
    def __init__(self,directory):
        self.data=directory
        self.coordinates={g:{'chromosome':'chr1','start':str(10*i+1),'end':str(10*i+8)} for i,g in enumerate(GENES)}
    def function(self,fid):
        return {'function_id':fid,'function_name':'测试功能 '+fid,'function_kind':'TRAIT','can_rank':True,
                '_seeds':[{'gene_id_v4':NATIVE[0],'gene_id_v5':GENES[0]}]}
    def public_function(self,f):return {k:v for k,v in f.items() if not k.startswith('_')}
    def evidence(self,**kwargs):return {'items':[{'record_id':'R1','gene_id_v5':GENES[0],
                                              'evidence_class':'functional_experiment','source_file':'fixture.csv','source_row':2}], 'has_more':False}


class RankingTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.path=Path(self.tmp.name)/'test.sqlite';self.store=RankingStore(self.path)
        self.source=FixtureSource(Path(self.tmp.name))
        self.hash_patch=patch('backend.ranking_precompute.file_hash',side_effect=lambda p:'fixture:'+str(p))
        self.hash_patch.start();self.addCleanup(self.hash_patch.stop)
        self.report=self.build('r1',['trait:a'],active=True)
        app=FastAPI();app.include_router(router);app.dependency_overrides[get_ranking_store]=lambda:self.store
        self.client=TestClient(app)

    def build(self,release,functions,parent=None,active=False,adapter=None):
        return build(self.path,release,functions,parent=parent,source=self.source,adapter=adapter or FixtureAdapter(),activate_release=active)

    def test_full_universe_statuses_and_ties(self):
        page=self.store.candidates('trait:a');rows={r['gene_id']:r for r in page['items']}
        self.assertEqual(page['total'],6)
        self.assertEqual([rows[g]['status'] for g in GENES],['REFERENCE','SCORED','SCORED','ZERO_SCORE','NO_NETWORK_SUPPORT','UNMAPPED'])
        self.assertEqual((rows[GENES[1]]['rank_min'],rows[GENES[1]]['rank_max']),(1,2))
        self.assertEqual(rows[GENES[3]]['score'],0);self.assertEqual(rows[GENES[3]]['rank_min'],3)
        self.assertIsNone(rows[GENES[4]]['score'])

    def test_paging_sort_filter_preserve_global_rank(self):
        a=self.store.candidates('trait:a',limit=1);b=self.store.candidates('trait:a',limit=1,offset=1)
        self.assertEqual(a['items']+b['items'],self.store.candidates('trait:a',limit=2)['items'])
        row=self.store.candidates('trait:a',chromosome='chr1',start=21,end=28)['items'][0]
        self.assertEqual(row['gene_id'],GENES[2]);self.assertEqual((row['rank_min'],row['rank_max']),(1,2))
        self.assertEqual(self.store.candidates('trait:a',sort='score_asc')['items'][0]['status'],'ZERO_SCORE')

    def test_reverse_v4_v5_and_unmapped_valid_gene(self):
        self.assertEqual(self.store.gene_functions(NATIVE[1])['gene_id'],GENES[1])
        self.assertEqual(self.store.gene_functions(GENES[5])['items'][0]['status'],'UNMAPPED')
        with self.assertRaises(PredictionError):self.store.gene_functions('Zm00001eb999999')

    def test_evidence_is_precomputed(self):
        page=self.store.evidence('trait:a',GENES[1])
        self.assertEqual(page['network_support_total'],1)
        self.assertEqual(page['network_support'][0]['reference_gene_v4'],NATIVE[0])
        self.assertEqual(self.store.evidence('trait:a',GENES[0])['items'][0]['record_id'],'R1')

    def test_export_preserves_all_states(self):
        r=self.client.get('/api/v1/rankings/functions/trait:a/export')
        self.assertEqual(r.status_code,200)
        rows=list(csv.DictReader(StringIO(r.text.lstrip('\ufeff'))))
        self.assertEqual(len(rows),6);self.assertEqual({r['status'] for r in rows},set(self.report['functions'][0]['status_counts']))

    def test_incremental_reuse_and_rollback(self):
        self.build('r2',['trait:b'],parent='r1',active=True)
        self.assertEqual(self.store.functions()['total'],2)
        self.assertEqual(self.store.functions(release_id='r1')['total'],1)
        activate(self.path,'r1');self.assertEqual(self.store.versions()['active_release'],'r1')
        report=self.build('r3',['trait:a'],parent='r2')
        self.assertTrue(report['functions'][0]['reused'])
        with closing(sqlite3.connect(self.path)) as db:self.assertEqual(db.execute('SELECT count(*) FROM runs').fetchone()[0],2)

    def test_no_overwrite_or_implicit_compute(self):
        with self.assertRaises(ValueError):self.build('r1',['trait:a'])
        with patch.object(FixtureEngine,'score',side_effect=AssertionError('GET must not calculate')):
            self.assertEqual(self.client.get('/api/v1/rankings/functions/trait:a/candidates').status_code,200)
            self.assertEqual(self.client.get('/api/v1/rankings/functions/trait:missing/candidates').status_code,404)

    def test_failure_never_activates_partial_release(self):
        with patch.object(FixtureAdapter,'score',side_effect=RuntimeError('injected failure')):
            with self.assertRaises(RuntimeError):self.build('failed',['trait:new'],parent='r1',active=True)
        self.assertEqual(self.store.versions()['active_release'],'r1')
        self.assertNotIn('failed',[r['release_id'] for r in self.store.versions()['items']])

    def test_no_reference_support_is_not_zero_score(self):
        original=self.source.function
        self.source.function=lambda fid:{**original(fid),'_seeds':[{'gene_id_v4':NATIVE[4],'gene_id_v5':GENES[4]}]}
        self.build('noref',['trait:noref'],parent='r1',active=True)
        rows={r['gene_id']:r for r in self.store.candidates('trait:noref')['items']}
        self.assertEqual(rows[GENES[0]]['status'],'NO_REFERENCE_SUPPORT')
        self.assertIsNone(rows[GENES[0]]['score'])
        self.assertEqual(rows[GENES[4]]['status'],'REFERENCE')

    def test_data_version_update_preserves_old_results(self):
        old=self.store.candidates('trait:a')['run_id']
        self.source.manifest={'data_version':'fixture-new'}
        self.build('updated',['trait:a'],parent='r1',active=True)
        self.assertNotEqual(self.store.candidates('trait:a')['run_id'],old)
        self.assertEqual(self.store.candidates('trait:a',release_id='r1')['run_id'],old)
        self.assertEqual(self.store.candidates('trait:a')['data_version'],'fixture-new')

    def test_api_invalid_parameters_and_sql_injection(self):
        url='/api/v1/rankings/functions/trait:a/candidates'
        for params in ({'limit':0},{'offset':-1},{'sort':'DROP TABLE candidates'},{'start':3},
                       {'chromosome':'1','start':10,'end':1}):
            self.assertEqual(self.client.get(url,params=params).status_code,422)
        self.assertEqual(self.client.get('/api/v1/rankings/functions',params={'q':"' OR 1=1 --"}).json()['total'],0)

    def test_readonly_connection(self):
        with self.store.connection() as db:
            with self.assertRaises(sqlite3.OperationalError):db.execute('DELETE FROM candidates')

    def test_missing_database_does_not_create_file(self):
        path=Path(self.tmp.name)/'absent.sqlite'
        with self.assertRaises(PredictionError):RankingStore(path).versions()
        self.assertFalse(path.exists())

    def test_integrity_and_mapping_loss(self):
        with closing(sqlite3.connect(self.path)) as db:
            self.assertEqual(db.execute('PRAGMA integrity_check').fetchone()[0],'ok')
            self.assertEqual(db.execute('PRAGMA foreign_key_check').fetchall(),[])
            self.assertEqual(db.execute('SELECT count(*) FROM mapping_exclusions').fetchone()[0],1)

    def test_qa_combines_sqlite_graph_and_local_sources_without_scoring(self):
        local={'source_key':'local:1','evidence_type':'functional_experiment','text':'fixture fact',
               'source_file':'fixture.csv','source_locator':'row=2','source_url':None,'doi':None,'pmid':None,
               'fields':{},'interpretation_scope':'ENGINEERING_FIXTURE'}
        retrieved={'question':'fixture','function_ids':['trait:a'],'gene_ids':[GENES[1]],'evidence':[local],
                   'evidence_total_before_limit':1,'source_warnings':[],'clarification_options':[]}
        graph=lambda gene,limit:[{'relationship_id':'fixture-link','relationship':'HAS_FUNCTION','labels':['GO'],
                                 'gene':{'gene_id':gene},'target':{'go_id':'GO:0000001'},'link':{'source_id':'fixture'}}]
        qa=IntegratedScientificQA(predictor=self.source,store=self.store,graph_reader=graph)
        with patch.object(ScientificQA,'retrieve',return_value=retrieved),patch.object(FixtureEngine,'score',side_effect=AssertionError('No QA scoring')):
            d=qa.retrieve({'question':'fixture','function_ids':['trait:a'],'max_evidence':6})
        self.assertEqual({r['evidence_type'] for r in d['evidence']},{'computational_prediction','database_annotation','functional_experiment'})
        self.assertEqual(d['authoritative_rankings'][0]['requested_gene_candidates'][0]['gene_id'],GENES[1])
        self.assertEqual(len({r['citation_id'] for r in d['evidence']}),len(d['evidence']))


class QAConfigurationTests(unittest.TestCase):
    def test_remote_llm_requires_explicit_configuration(self):
        qa=IntegratedScientificQA()
        with patch.dict(os.environ,{'MAIZE_QA_LLM_PROVIDER':'compatible','MAIZE_QA_LLM_BASE_URL':'https://models.example/v1',
                                    'MAIZE_QA_LLM_MODEL':'test','MAIZE_QA_LLM_ALLOWED_HOSTS':'models.example','MAIZE_QA_LLM_API_KEY':'fixture-never-used'}):
            self.assertTrue(qa.config()['configured'])
            with patch.dict(os.environ,{'MAIZE_QA_LLM_API_KEY':''}):self.assertFalse(qa.config()['configured'])
            with patch.dict(os.environ,{'MAIZE_QA_LLM_BASE_URL':'http://models.example/v1'}):self.assertFalse(qa.config()['configured'])
        self.assertNotIn('CREATE',GRAPH_QUERY);self.assertNotIn('SET ',GRAPH_QUERY)

    def test_local_configuration_compatible(self):
        qa=IntegratedScientificQA()
        with patch.dict(os.environ,{'MAIZE_QA_LLM_PROVIDER':'local','MAIZE_QA_LLM_BASE_URL':'https://example.com/v1','MAIZE_QA_LLM_MODEL':'test'}):
            self.assertFalse(qa.config()['configured'])

    def test_generated_numeric_rankings_withheld(self):
        qa=IntegratedScientificQA()
        supplied={'generation_used':True,'answer':'候选分数0.98。[S1]','authoritative_rankings':[{'score':0.1}]}
        with patch.object(ScientificQA,'answer',return_value=supplied):
            self.assertEqual(qa.answer({'question':'评分'})['status'],'ANSWER_WITHHELD')


class CustomPredictionTests(unittest.TestCase):
    def setUp(self):
        class Service:
            engine=FixtureEngine()
            coordinates={g:{} for g in GENES}
            v4_coordinates={g:{} for g in NATIVE}
            calls=0
            def predict(self,body):
                self.calls+=1
                return {'prediction_id':None,'status':'fixture','candidates':[]}
        self.service=Service()
        self.service.engine.native=lambda g:g if g.startswith('Zm00001d') else self.service.engine.reverse.get(g)
        app=FastAPI();app.include_router(custom_router);app.dependency_overrides[get_service]=lambda:self.service
        self.client=TestClient(app)

    def test_validation_does_not_score_and_distinguishes_states(self):
        r=self.client.post('/api/v1/custom-predictions/validate',json={'seed_genes':[GENES[0],GENES[4],GENES[5],'Zm00001eb999999']})
        self.assertEqual(r.status_code,200)
        self.assertEqual([x['status'] for x in r.json()['items']],['VALID_REFERENCE','NO_NETWORK_SUPPORT','UNMAPPED','UNKNOWN_GENE'])
        self.assertEqual(self.service.calls,0)

    def test_unknown_reference_rejected_before_scoring(self):
        r=self.client.post('/api/v1/custom-predictions/predict',json={'seed_genes':['Zm00001eb999999']})
        self.assertEqual(r.status_code,422);self.assertEqual(self.service.calls,0)

    def test_live_prediction_explicit_and_region_validated(self):
        r=self.client.post('/api/v1/custom-predictions/predict',json={'seed_genes':[GENES[0],GENES[1]]})
        self.assertEqual(r.status_code,200);self.assertEqual(self.service.calls,1)
        self.assertEqual(r.json()['computation_mode'],'custom_realtime')
        self.assertEqual(self.client.post('/api/v1/custom-predictions/predict',json={'seed_genes':[GENES[0]],
             'region':{'assembly':'B73v5','chromosome':'1','start':20,'end':10}}).status_code,422)


if __name__=='__main__':unittest.main()
