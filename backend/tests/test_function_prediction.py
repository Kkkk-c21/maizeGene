"""Offline API and numerical regression tests; never starts an HTTP server."""
import csv
from io import StringIO
import json
from pathlib import Path
import unittest
import numpy as np
from fastapi import FastAPI
from fastapi.testclient import TestClient
from backend.api_v1_function_prediction import router, PredictionRequest
from backend.function_prediction_service import FunctionPredictionService, get_service, PROJECT

PREFIX='/api/v1/function-prediction'


class FunctionPredictionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.service=FunctionPredictionService()
        app=FastAPI();app.include_router(router)
        app.dependency_overrides[get_service]=lambda:cls.service
        cls.client=TestClient(app)
        cls.trait=next(r for r in cls.service.catalog if r['function_id']=='trait:kernel_development')
        cls.native=next(r['gene_id_v4'] for r in cls.trait['_seeds'] if r['gene_id_v4'] in cls.service.engine.index)
        cls.body={'seed_genes':[cls.native]}
        response=cls.client.post(PREFIX+'/predict',json=cls.body)
        assert response.status_code==200,response.text
        cls.result=response.json();assert cls.result['candidate_count']>0
        cls.pid=cls.result['prediction_id']

    def test_catalog_unique_and_summary_partition(self):
        rows=self.service.catalog
        self.assertEqual(len(rows),len({r['function_id'] for r in rows}))
        response=self.client.get(PREFIX+'/coverage');self.assertEqual(response.status_code,200)
        for group in response.json()['groups']:
            selected=[r for r in rows if group['category']=='ALL' or r['function_kind']==group['category'] or r['function_category']==group['category']]
            self.assertEqual(group['total_functions'],len(selected))
            self.assertEqual(group['rankable'],sum(r['can_rank'] for r in selected))
            self.assertEqual(sum(group['mutually_exclusive_status_counts'].values()),len(selected))

    def test_search_and_explicit_endpoint(self):
        response=self.client.get(PREFIX+'/functions',params={'q':'籽粒','kind':'TRAIT'})
        self.assertEqual(response.status_code,200)
        self.assertIn('trait:kernel_development',{r['function_id'] for r in response.json()['items']})
        self.assertEqual(self.service.resolve(function_id='trait:kernel_development')['original_id'],'kernel_development')
        self.assertNotEqual(self.service.resolve(function_id='trait:days_to_anthesis')['function_id'],
                            self.service.resolve(function_id='trait:flowering_time')['function_id'])

    def test_natural_query_resolves_verified_registry_only(self):
        response=self.client.post(PREFIX+'/predict',json={'query':'籽粒发育'})
        if response.status_code==409:
            self.assertEqual(response.json()['detail']['code'],'AMBIGUOUS_FUNCTION')
        else:
            self.assertEqual(response.status_code,200,response.text)
            self.assertEqual(response.json()['function_id'],'trait:kernel_development')
        response=self.client.post(PREFIX+'/predict',json={'query':'not a registered function 987xyz'})
        self.assertEqual(response.status_code,404)

    def test_published30966_scores_unchanged(self):
        path=PROJECT/'experiments/multi_trait_prediction_v1/tassel_branch_number_INM_v1/inputs'
        with (path/'tbn-traingene-57pos+63neg.txt').open(encoding='utf-8-sig') as f:
            refs=[r[1] for r in csv.reader(f,delimiter='\t') if r[0]=='1']
        with (path/'tbnresult_57pos_weight_1_0.01.txt').open(encoding='utf-8-sig') as f:
            published={r[0]:round(float(r[1])*100) for r in csv.reader(f,delimiter='\t')}
        s=self.service.engine.score(refs)
        expected=np.array([published[g] for g in self.service.engine.nodes])
        np.testing.assert_array_equal(s['q'],expected)
        self.assertEqual(len(expected),30966)

    def test_batched_coverage_counts_equal_exact_frozen_score(self):
        chosen=[]
        for category in ['GO-BP','GO-MF','GO-CC','planned_trait_scope','literature_measured_endpoint']:
            chosen.extend([r for r in self.service.catalog if r['function_category']==category and r['can_rank']][:2])
        e=self.service.engine
        for row in chosen:
            refs=sorted({r['gene_id_v4'] for r in row['_seeds'] if r['gene_id_v4'] in e.index})
            score=e.score(refs)
            expected=sum(score['q'][i]>0 and g not in refs and g in e.forward for i,g in enumerate(e.nodes))
            self.assertEqual(row['positive_sd_candidate_count'],expected,row['function_id'])

    def test_cache_is_written_only_to_new_experiment(self):
        e=self.service.engine
        old=PROJECT/'experiments/qtg_miner_general_function_prediction_v1/cache'
        gene=next(g for g in e.nodes if not (old/f'distance_{g}.npy').exists())
        e.distance(gene)
        self.assertFalse((old/f'distance_{gene}.npy').exists())
        self.assertTrue((self.service.cache/'distances'/f'distance_{gene}.npy').exists())

    def test_score_counts_seed_exclusion_and_ties(self):
        m,a=self.service.stored(self.pid)
        self.assertNotIn(self.native,set(self.service.engine.nodes[a['ix']]))
        q=a['q'][a['ix']]
        self.assertTrue(np.all(q>0));self.assertTrue(np.all(q[:-1]>=q[1:]))
        for j in [0,len(q)//2,len(q)-1]:
            self.assertEqual(a['lo'][j],int((q>q[j]).sum())+1)
            self.assertEqual(a['hi'][j],int((q>=q[j]).sum()))
        for r in self.result['candidates']:
            self.assertAlmostEqual(r['original_score'],r['N1']+.01*r['N2'])
            self.assertFalse(set(r['one_hop_seed_ids_v4'])&set(r['two_hop_seed_ids_v4']))

    def test_pagination_does_not_change_ranks(self):
        a=self.client.get(PREFIX+f'/predictions/{self.pid}',params={'limit':7,'offset':0}).json()
        b=self.client.get(PREFIX+f'/predictions/{self.pid}',params={'limit':7,'offset':7}).json()
        c=self.client.get(PREFIX+f'/predictions/{self.pid}',params={'limit':14}).json()
        self.assertEqual(a['candidates']+b['candidates'],c['candidates'])
        self.assertEqual(a['page']['total'],self.result['candidate_count'])

    def test_batched_explanations_equal_individual_rows(self):
        meta,arrays=self.service.stored(self.pid)
        positions=[0,len(arrays['ix'])//2,len(arrays['ix'])-1]
        batched=self.service.candidate_rows(meta,arrays,positions)
        self.assertEqual(batched,[self.service.candidate(meta,arrays,j) for j in positions])

    def test_all_excluded_seeds_return_insufficient(self):
        response=self.client.post(PREFIX+'/predict',json={**self.body,'exclude_seed_genes':[self.native]})
        self.assertEqual(response.status_code,200)
        self.assertEqual(response.json()['status'],'INSUFFICIENT_REFERENCE_EVIDENCE')
        self.assertIsNone(response.json()['prediction_id'])

    def test_publication_exclusion(self):
        r=next(r for r in self.service.catalog if r['function_kind']=='TRAIT' and len(r['_seeds'])==1 and r['_seeds'][0]['dois'] and r['can_rank'])
        seed=r['_seeds'][0]
        response=self.client.post(PREFIX+'/predict',json={'function_id':r['function_id'],
                     'exclude_publications':['https://doi.org/'+x.upper() for x in seed['dois']]})
        self.assertEqual(response.status_code,200,response.text)
        self.assertEqual(response.json()['status'],'INSUFFICIENT_REFERENCE_EVIDENCE')

    def test_go_evidence_and_strict_references(self):
        r=next(r for r in self.service.catalog if r['function_kind']=='GO' and r['can_rank'])
        response=self.client.get(PREFIX+f"/functions/{r['function_id']}/seeds")
        self.assertEqual(response.status_code,200)
        for seed in response.json()['items']:
            self.assertTrue(seed['references'])
            self.assertFalse({'IEA','IBA','ISS'}&set(seed['evidence_codes']))
        evidence=self.client.get(PREFIX+'/evidence',params={'function_id':r['function_id'],'limit':2})
        self.assertEqual(evidence.status_code,200)
        for x in evidence.json()['items']:
            self.assertIn('source_row',x);self.assertIn('source_file',x)

    def test_mcl_is_a_membership_query_not_a_scoring_model(self):
        response=self.client.get(PREFIX+'/modules',params={'network':'slimio_lowconf','limit':1})
        self.assertEqual(response.status_code,200);module=response.json()['items'][0]
        self.assertFalse(module['can_rank'])
        details=self.client.get(PREFIX+f"/modules/{module['function_id']}")
        self.assertEqual(details.status_code,200);self.assertEqual(details.json()['score_status'],'UNRANKED_MEMBERSHIP_ONLY')
        rejected=self.client.post(PREFIX+'/predict',json={'function_id':module['function_id']})
        self.assertEqual(rejected.status_code,422)

    def test_gene_module_filter(self):
        response=self.client.get(PREFIX+'/modules',params={'gene_id':self.native,'limit':2})
        self.assertEqual(response.status_code,200);self.assertGreater(response.json()['total'],0)

    def test_region_versions_use_real_matching_coordinates(self):
        e=self.service.engine
        chosen=next(r for r in self.result['candidates'] if r['original_gene_id'] in self.service.v4_coordinates)
        for assembly,coords,key in [('B73v5',self.service.coordinates,chosen['gene_id_v5']),
                                    ('AGPv4',self.service.v4_coordinates,chosen['original_gene_id'])]:
            c=coords[key]
            response=self.client.post(PREFIX+'/predict',json={**self.body,'region':{'assembly':assembly,
                'chromosome':c['chromosome'],'start':int(c['start']),'end':int(c['end'])}})
            self.assertEqual(response.status_code,200,response.text)
            items=response.json()['candidates'];r=next(x for x in items if x['gene_id_v5']==chosen['gene_id_v5'])
            self.assertEqual(r['original_score'],chosen['original_score'])
            self.assertEqual(r['global_rank_min'],chosen['global_rank_min'])

    def test_explanation_contains_actual_network_paths(self):
        chosen=self.result['candidates'][0]
        response=self.client.get(PREFIX+f"/predictions/{self.pid}/candidates/{chosen['gene_id_v5']}/evidence")
        self.assertEqual(response.status_code,200,response.text)
        r=response.json();self.assertIn('不能',r['interpretation'])
        e=self.service.engine;g=e.index[chosen['original_gene_id']]
        for path in r['two_hop_paths']:
            for mid in path['example_intermediates_v4']:
                self.assertEqual(e.graph[g,e.index[mid]],1)
                self.assertEqual(e.graph[e.index[mid],e.index[path['seed_v4']]],1)

    def test_export_is_complete_and_keeps_original_scores(self):
        response=self.client.get(PREFIX+f'/predictions/{self.pid}/export')
        self.assertEqual(response.status_code,200,response.text[:200])
        rows=list(csv.DictReader(StringIO(response.text.lstrip('\ufeff'))))
        self.assertEqual(len(rows),self.result['candidate_count'])
        self.assertEqual(len(rows),len({r['gene_id_v5'] for r in rows}))
        for r in rows[:20]:self.assertAlmostEqual(float(r['original_score']),int(r['N1'])+.01*int(r['N2']))

    def test_invalid_requests_and_missing_prediction(self):
        invalid=[{}, {'query':'   '}, {'seed_genes':['not-a-gene']},
                 {**self.body,'query':'籽粒发育'},{**self.body,'weight2':.2},
                 {**self.body,'region':{'assembly':'AGPv3','chromosome':'1','start':1,'end':2}},
                 {**self.body,'region':{'assembly':'B73v5','chromosome':'1','start':2,'end':1}}]
        for body in invalid:
            self.assertEqual(self.client.post(PREFIX+'/predict',json=body).status_code,422,str(body))
        self.assertEqual(self.client.get(PREFIX+'/predictions/'+'0'*64).status_code,404)
        self.assertEqual(self.client.get(PREFIX+'/predictions/not-a-digest').status_code,422)
        self.assertEqual(self.client.get(PREFIX+'/functions',params={'limit':0}).status_code,422)

    def test_router_mounted_in_actual_app_without_startup(self):
        from backend.main import app
        paths=app.openapi()['paths']
        self.assertIn(PREFIX+'/predict',paths)
        self.assertIn(PREFIX+'/coverage',paths)


if __name__=='__main__':
    unittest.main(verbosity=2)
