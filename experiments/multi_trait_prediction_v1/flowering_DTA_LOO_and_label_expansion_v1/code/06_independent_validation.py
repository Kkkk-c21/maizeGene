import os
os.environ['OMP_NUM_THREADS']='4';os.environ['OPENBLAS_NUM_THREADS']='4'
from pathlib import Path
import csv,json,gzip,hashlib,pickle,collections,sys,importlib.metadata
import numpy as np
from scipy import sparse
from scipy.stats import rankdata,hypergeom,fisher_exact
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'flowering_DTA_LOO_and_label_expansion_v1';G=M/'GO_functional_ranking_full_v1/cache';K=M/'kernel_development_INM_v1'
def rd(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def cw(p,r):
 if p.exists():raise FileExistsError(p)
 with p.open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
checks=[]
def ck(n,b,d=''):checks.append({'check':n,'passed':bool(b),'detail':d})
proto=json.loads((O/'config/fixed_protocol.json').read_text(encoding='utf-8'));core=rd(O/'task_A/core_DTA5_frozen.csv');cases=rd(O/'task_A/heldout_gene_ranks_5folds.csv');con=rd(O/'task_A/heldout_network_connections.csv');identity=rd(O/'task_A/common_identity_all25290.csv');base=pickle.load((G/'base.pkl').open('rb'));meta=pickle.load((G/'BP_metadata.pkl').open('rb'));genes=base['genes'];gidx={g:i for i,g in enumerate(genes)};BMA=np.load(O/'task_A/BP_BMA_all44303_by_DTA5.npy');ref={r['gene_id_v5']:i for i,r in enumerate(core)};Pe=sparse.load_npz(G/'BP_propagated.npz')[:,np.flatnonzero(meta['eligible'])].tocsr();elig=np.flatnonzero(meta['eligible']);freq=meta['freq'][elig];ic=meta['IC'][elig];degree=np.asarray(Pe.sum(axis=1)).ravel()
ck('fivefold_only',len(proto['folds'])==5);ck('30case_records',len(cases)==30);ck('one_heldout_eachgene',len({f['heldout_v5'] for f in proto['folds']})==5);ck('common25290unique',len(identity)==len({r['gene_id_v5'] for r in identity})==25290)
A=sparse.load_npz(K/'candidate_ranking_20261125_v1/cache/full_binary_undirected_no_selfloops.npz');nodes=(K/'candidate_ranking_20261125_v1/cache/node_order.txt').read_text(encoding='utf-8-sig').splitlines();ni={g:i for i,g in enumerate(nodes)};ndeg=np.asarray(A.sum(axis=1)).ravel();pairrows=[]
for i,a in enumerate(core):
 for b in core[i+1:]:pairrows.append({'gene1_v4':a['original_gene_id'],'gene2_v4':b['original_gene_id'],'edge_present':bool(A[ni[a['original_gene_id']],ni[b['original_gene_id']]]),'full_lowconf_binary_graph':True})
cw(O/'task_A/core5_pairwise_connections.csv',pairrows);ck('all10seedpairs_noedge',len(pairrows)==10 and not any(x['edge_present'] for x in pairrows));ck('graph_noloops',not A.diagonal().any())
for f in proto['folds']:
 j=f['fold'];train=f['train_v5'];test=f['heldout_v5'];ck(f'fold{j}_4train1test',len(set(train))==4 and test not in train)
 with gzip.open(O/f'task_A/per_fold/fold{j}_all25286_scores.csv.gz','rt',encoding='utf-8') as h:rows=list(csv.DictReader(h))
 ids=[x['gene_id_v5'] for x in rows];ix={g:i for i,g in enumerate(ids)};ii=ix[test];universe={r['gene_id_v5'] for r in identity}-set(train);ck(f'fold{j}_sameuniverse_allmethods',len(ids)==len(set(ids))==25286 and set(ids)==universe);ck(f'fold{j}_all4trainexcluded',not set(train)&set(ids));ck(f'fold{j}_testpresent',test in ix)
 z={m:np.array([float(r[m]) for r in rows]) for m in ['A0','GO-E','GO-S','A2','INM-N','A2+INM-N']};ck(f'fold{j}_allfinite',all(np.isfinite(v).all() for v in z.values()))
 def avg(x):return rankdata(-x,method='average')
 def rr(x):return np.where(x>0,1/(60+avg(x)),0.)
 fn=.5*rr(z['GO-E'])+.5*rr(z['GO-S']);expectedA2=.5/(60+avg(z['A0']))+.5*rr(fn);expectedF=.5/(60+avg(z['A2']))+.5/(60+avg(z['INM-N']));ck(f'fold{j}_A2fixedformula',np.allclose(expectedA2,z['A2'],rtol=1e-13,atol=1e-15));ck(f'fold{j}_fusion50_50',np.allclose(expectedF,z['A2+INM-N'],rtol=1e-13,atol=1e-15));ck(f'fold{j}_savedcontributions',np.allclose(expectedF,np.array([float(r['fusion_A2_contribution'])+float(r['fusion_N_contribution']) for r in rows]),atol=1e-15))
 tr=np.array([gidx[x] for x in train]);support=np.asarray(Pe[tr].sum(axis=0)).ravel();p=hypergeom.sf(support-1,meta['N_background'],freq,4);order=np.argsort(p);q=np.empty(len(p));q[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]);selected=np.flatnonzero((q<=.05)&(support>=2));prof=json.loads((O/f'task_A/per_fold/fold{j}_GO_E_profile.json').read_text(encoding='utf-8'));ck(f'fold{j}_GOEthresholds_unchanged',{meta['terms'][elig[k]] for k in selected}=={r['GO_ID'] for r in prof});ck(f'fold{j}_GOE4seed_support',all(r['training_support']==int(support[np.where(elig==meta['terms'].index(r['GO_ID']))[0][0]]) for r in prof))
 w=np.where((q<=.05)&(support>=2),-np.log10(np.maximum(q,1e-300))*ic,0.);heldrow=Pe[gidx[test]];expectede=float((heldrow@w)[0]/np.sqrt(max(degree[gidx[test]],1))/np.linalg.norm(w)) if np.linalg.norm(w)>0 else 0.;ck(f'fold{j}_GOEheldscore',np.isclose(expectede,z['GO-E'][ii],rtol=1e-12,atol=1e-14))
 if len(selected):
  k=selected[0];b=int(freq[k]);a=int(support[k]);N=int(meta['N_background']);table=[[a,4-a],[b-a,N-b-(4-a)]];ck(f'fold{j}_Fisher_crosscheck',np.isclose(fisher_exact(table,alternative='greater').pvalue,p[k],rtol=1e-10,atol=1e-15))
 expectedS=float(BMA[gidx[test],[ref[x] for x in train]].mean());ck(f'fold{j}_semantic_excludes_owncolumn',np.isclose(expectedS,z['GO-S'][ii],atol=1e-7))
 expectedN=sum(float(A[ni[f['heldout_v4']],ni[t]])/np.sqrt(ndeg[ni[f['heldout_v4']]]*ndeg[ni[t]]) for t in f['train_v4'])/4;ck(f'fold{j}_Nfullgraph4seed',np.isclose(expectedN,z['INM-N'][ii],atol=1e-15));ck(f'fold{j}_Nzerotie_onesharedrank',z['INM-N'][ii]==0)
 for method,v in z.items():
  row=next(r for r in cases if r['fold']==str(j) and r['method']==method);val=v[ii];lo=int((v>val).sum())+1;hi=int((v>=val).sum());ck(f'fold{j}_{method}_rankinterval',int(row['rank_min'])==lo and int(row['rank_max'])==hi)
  for k in [20,50,100,500]:
   ex=max(0.,min(1.,(k-lo+1)/(hi-lo+1)));ck(f'fold{j}_{method}_tiehit{k}',np.isclose(float(row['expected_inclusion@'+str(k)]),ex));ck(f'fold{j}_{method}_guaranteed{k}',(row['Top'+str(k)]=='GUARANTEED')==(hi<=k))
 ck(f'fold{j}_no_unmapped_testdrop',next(r for r in cases if r['fold']==str(j))['test_denominator']=='1')
# Source/ID checks for independent taskB; no ranking information enters these conditions.
B=rd(O/'task_B/DTA_expansion_evidence_registry.csv');ad=[r for r in B if r['strict_v5_DTA_evidence_admitted']=='True'];ck('7new_DTA_admissions',len(ad)==7);ck('7new_uniquev4v5',len({r['original_gene_id'] for r in ad})==len({r['gene_id_v5'] for r in ad})==7);ck('7new_not_old34',all(r['in_original_author34']=='False' for r in ad));ck('7new_network',all(r['in_lowconf_v4']=='True' for r in ad));ck('primary_sources_traceable',all(r['doi']!='NA' and r['pmid']!='NA' and r['source_locator'] for r in ad));ck('rank_notused_B',all(r['selected_using_model_rank']=='False' for r in B));ck('MADS67_notforced',next(r for r in B if r['symbol']=='ZmMADS67/ZMM28')['gene_id_v5']=='NA');ck('CCT10_outside',next(r for r in B if r['symbol']=='ZmCCT10')['in_lowconf_v4']=='False');ck('only2new_harmonized',sum(r['uniform_DTA50_pooling_permitted']=='True' for r in ad)==2)
leak=rd(O/'task_A/GO_leakage_scope_correction.csv');ck('directcurrentGO_IDrisk2',{r['symbol'] for r in leak if r['current_explicit_timing_GO_ids']!='NA'}=={'CONZ1','ZmPRR7'});ck('GO_scope_diagnostics_not_scoring',json.loads((O/'audit/posthoc_leakage_annotation_no_score_change.json').read_text(encoding='utf-8'))['score_rank_keys_unchanged']==30)
after=[]
for r in rd(O/'audit/input_SHA256_before.csv'):
 p=Path(r['path']);now=sha(p);same=now==r['sha256'] and p.stat().st_size==int(r['bytes']);ck('hash:'+str(p),same);after.append({'path':str(p),'sha256_before':r['sha256'],'sha256_after':now,'unchanged':same,'bytes':p.stat().st_size})
cw(O/'audit/input_SHA256_after.csv',after)
failed=[x for x in checks if not x['passed']];out={'status':'PASS' if not failed else 'FAILED','checks':len(checks),'failed_checks':failed,'input_hashes_unchanged':sum(x['unchanged'] for x in after),'scope':'independent implementation/data consistency checks; not independent human source review or scientificvalidation','checks_detail':checks}
(O/'audit/independent_validation.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf-8')
env={'python':sys.version,'CPU_only':True,'packages':{k:importlib.metadata.version(k) for k in ['numpy','scipy','pandas','faiss-cpu']},'no_installation':True,'only5LOO':True}
(O/'audit/environment.json').write_text(json.dumps(env,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:out[k] for k in ['status','checks','failed_checks','input_hashes_unchanged']},ensure_ascii=False));raise SystemExit(0 if not failed else 2)
