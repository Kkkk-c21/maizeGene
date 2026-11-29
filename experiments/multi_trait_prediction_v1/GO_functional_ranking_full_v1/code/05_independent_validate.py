# Independent verification only: no producer imports, no 100-round model rerun.
from pathlib import Path
import sys,csv,json,pickle,hashlib,gzip,math,statistics,collections
import numpy as np
from scipy import sparse
from scipy.stats import hypergeom
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'GO_functional_ranking_full_v1';I=M/'independent_benchmark_preparation_v1';checks={}
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def pk(p):
 with Path(p).open('rb') as f:return pickle.load(f)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(2097152),b''):h.update(b)
 return h.hexdigest()
def ck(k,v):
 if not v:raise AssertionError(k)
 checks[k]='PASS'
def close(x,y):return math.isclose(float(x),float(y),rel_tol=2e-10,abs_tol=2e-12)
def tiedrank(v):
 u,iv,n=np.unique(-np.asarray(v),return_inverse=True,return_counts=True);end=np.cumsum(n);return (end-n/2+.5)[iv]
def rr(v):return np.where(np.asarray(v)>0,1/(60+tiedrank(v)),0.)
def independent_metric(v,t):
 u,iv,n=np.unique(-np.asarray(v),return_inverse=True,return_counts=True);ends=np.cumsum(n);before=ends-n;positive=np.bincount(iv[t],minlength=len(n));cum=np.cumsum(positive);p=positive[iv[t]]
 rec=[float(np.clip((k-before[iv[t]])/n[iv[t]],0,1).mean()) for k in [20,50,100,500,1000]];ap=0.
 for gi in np.flatnonzero(positive):
  m=int(n[gi]);r=int(positive[gi]);b=int(before[gi]);h=int(cum[gi]-r);j=np.arange(1,m+1,dtype=float)
  expected_previous=np.zeros(m) if m==1 else (j-1)*(r-1)/(m-1)
  ap+=r/m*np.sum((h+1+expected_previous)/(b+j))
 return rec,float(ap/len(t))
base=pk(O/'cache/base.pkl');genes=base['genes'];gidx={g:i for i,g in enumerate(genes)};meta=pk(O/'cache/BP_metadata.pkl');prop=sparse.load_npz(O/'cache/BP_propagated.npz');elig=np.flatnonzero(meta['eligible']);pe=prop[:,elig];freq=meta['freq'][elig];ic=meta['IC'][elig];degree=np.asarray(pe.sum(axis=1)).ravel();refidx={g:i for i,g in enumerate(base['refids'])};sim=np.load(O/'cache/BP_gene_to_reference_BMA.npy',mmap_mode='r');protocol=json.loads((O/'config/fixed_protocol.json').read_text());folds=json.loads((O/'config/fixed_splits_with_mapping.json').read_text());per=rd(O/'recall_per_round.csv');summary=rd(O/'recall_comparison_100rounds.csv');positive=rd(O/'evaluation/positive_per_round.csv');hits=rd(O/'independent_positive_hits.csv')
ck('44303_unique_genes',len(genes)==len(set(genes))==44303);ck('200_fixed_folds_1400_metric_rows',len(folds)==200 and len(per)==1400 and len(summary)==14)
ck('all_original_test_records_preserved_in_19600_rows',len(positive)==19600 and len({(x['trait'],x['repeat'],x['method'],x['original_gene_id']) for x in positive})==19600)
ck('fixed_weights_thresholds',protocol['GO_E']['FDR']==.05 and protocol['RRF']['k']==60 and protocol['GO_E']['global_max_gene_frequency_fraction']==.20)
sourcek=json.loads((M/'kernel_development_INM_v1/candidate_ranking_20261125_v1/validation/splits_100.json').read_text());sourcet=json.loads((M/'tassel_branch_number_INM_v1/validation/splits_100.json').read_text());sourcefolds={('kernel',x['repeat']):x for x in sourcek};sourcefolds.update({('TBN',x['repeat']):x for x in sourcet})
lookup={(x['trait'],int(x['repeat']),x['method']):x for x in per};afiles={}
for trait,p in [('kernel',P/'experiments/rag_gene_ranking_v1/rag_gene_ranking_v2/results/A0_A1_all44303.csv'),('TBN',M/'tassel_branch_number_RAG_v1/results/TBN_RAG_A0_A1_all44303.csv')]:
 a={x['gene_id_v5']:x for x in rd(p)};afiles[trait]=(np.array([float(a[g]['A0_score' if trait=='kernel' else 'card_similarity']) for g in genes]),np.array([float(a[g]['A1_score']) for g in genes]))
for f in folds:
 trait=f['trait'];n=f['repeat'];orig=sourcefolds[trait,n];train_orig=orig['train_ids'] if trait=='kernel' else orig['train_positive_ids'];test_orig=orig['test_ids'] if trait=='kernel' else orig['test_positive_ids'];ck(f'original_split_{trait}_{n}',train_orig==f['train_original_ids'] and test_orig==f['test_original_ids'])
 ck(f'fold_mapping_isolation_{trait}_{n}',set(f['train_v5']).isdisjoint(f['test_v5']) and len(f['test_v5'])+len(f['unmapped_test_original'])==len(test_orig) and len(f['train_v5'])+len(f['unmapped_train_original'])==len(train_orig))
 for method in ['A0','A1','GO-E','GO-S','GO-Function','A2','A1_GO_diagnostic']:
  a=lookup[trait,n,method];ck(f'denominator_{trait}_{n}_{method}',int(a['candidate_count'])==44303-len(f['train_v5']) and int(a['mapped_test_denominator'])==len(f['test_v5']) and int(a['original_test_denominator'])==(17 if trait=='kernel' else 11) and int(a['unmapped_test_count'])==len(f['unmapped_test_original']))
 cp=json.loads((O/f'evaluation/{trait}_{n:03d}_checkpoint.json').read_text());ck(f'saved_scores_hash_{trait}_{n}',sha(cp['score_file'])==cp['score_file_SHA256'])
# Numerical scores and metrics independently audited on10 prespecified existing folds.
for trait in ['kernel','TBN']:
 for n in [1,25,50,75,100]:
  f=next(x for x in folds if x['trait']==trait and x['repeat']==n)
  with gzip.open(O/f'per_round/{trait}_{n:03d}_all44303.csv.gz','rt',encoding='utf-8',newline='') as h:data=list(csv.DictReader(h))
  ck(f'all44303_and_train_only_filter_{trait}_{n}',[x['gene_id_v5'] for x in data]==genes and {x['gene_id_v5'] for x in data if x['training_positive_excluded']=='1'}==set(f['train_v5']))
  cand=np.array([i for i,x in enumerate(data) if x['training_positive_excluded']=='0']);loc={genes[i]:j for j,i in enumerate(cand)};test=np.array([loc[g] for g in f['test_v5']]);e=np.array([float(x['GO_E_score_math']) for x in data]);s=np.array([float(x['GO_S_score_math']) for x in data]);train=[gidx[g] for g in f['train_v5'] if meta['present'][gidx[g]]];k=np.asarray(pe[train].sum(axis=0)).ravel();pv=hypergeom.sf(k-1,meta['N_background'],freq,len(train));order=np.argsort(pv);qv=np.empty(len(pv));qv[order]=np.minimum(1,np.minimum.accumulate((pv[order]*len(pv)/np.arange(1,len(pv)+1))[::-1])[::-1]);sel=(qv<=.05)&(k>=2);w=np.where(sel,-np.log10(np.maximum(qv,1e-300))*ic,0.);enorm=np.linalg.norm(w);expected=np.asarray(pe@w).ravel()/np.sqrt(np.maximum(degree,1))/enorm if enorm else np.zeros(44303)
  ck(f'TRAIN_only_enrichment_score_{trait}_{n}',np.allclose(e,expected,rtol=1e-10,atol=1e-12))
  prof=json.loads((O/f'per_round/{trait}_{n:03d}_GO_E_profile.json').read_text());ck(f'BH_profile_selected_terms_{trait}_{n}',{x['GO_ID'] for x in prof}=={meta['terms'][elig[j]] for j in np.flatnonzero(sel)})
  cols=[refidx[g] for g in f['train_v5'] if meta['present'][gidx[g]]];expected_s=np.asarray(sim[:,cols].mean(axis=1),float) if cols else np.zeros(44303);ck(f'TRAIN_only_BMA_columns_{trait}_{n}',np.allclose(s,expected_s,rtol=1e-12,atol=1e-12) and not(set(f['test_v5'])&{base['refids'][j] for j in cols}))
  a0,a1=afiles[trait];fn=.5*rr(e[cand])+.5*rr(s[cand]);a2=.5/(60+tiedrank(a0[cand]))+.5*rr(fn);ad=.5/(60+tiedrank(a1[cand]))+.5*rr(fn)
  ck(f'RRF_ties_and_fixedweights_{trait}_{n}',np.allclose(fn,[float(data[i]['GO_Function_score_eval']) for i in cand],rtol=1e-12) and np.allclose(a2,[float(data[i]['A2_score_eval']) for i in cand],rtol=1e-12) and np.allclose(ad,[float(data[i]['A1_GO_diagnostic_score_eval']) for i in cand],rtol=1e-12))
  arrays={'A0':a0[cand],'A1':a1[cand],'GO-E':e[cand],'GO-S':s[cand],'GO-Function':fn,'A2':a2,'A1_GO_diagnostic':ad}
  for method,vals in arrays.items():
   rr0,ap=independent_metric(vals,test);r=lookup[trait,n,method];ck(f'independent_tie_Recall_AP_{trait}_{n}_{method}',all(close(r['Recall@'+str(k)],v) for k,v in zip([20,50,100,500,1000],rr0)) and close(r['AP'],ap))
# Independently aggregate every stored round, not just sampled score files.
for sr in summary:
 a=[x for x in per if x['trait']==sr['trait'] and x['method']==sr['method']];ck('100_rounds_'+sr['trait']+sr['method'],len(a)==100)
 for metric in ['AP']+['Recall@'+str(k) for k in [20,50,100,500,1000]]:
  v=[float(x[metric]) for x in a];ck('aggregate_'+sr['trait']+sr['method']+metric,close(sr[metric+'_mean'],statistics.mean(v)) and close(sr[metric+'_SD'],statistics.stdev(v)))
 ps=[x for x in positive if x['trait']==sr['trait'] and x['method']==sr['method'] and x['mapping_status']=='STRICT_V5'];unique={x['original_gene_id'] for x in ps if x['Top50_unambiguous']=='1'};ck('unique_Top50_'+sr['trait']+sr['method'],int(sr['Top50_unique_unambiguous'])==len(unique))
for x in hits:
 ps=[a for a in positive if a['trait']==x['trait'] and a['method']==x['method'] and a['original_gene_id']==x['original_gene_id']];mp=[a for a in ps if a['mapping_status']=='STRICT_V5'];ck('frequency_'+x['trait']+x['method']+x['original_gene_id'],int(x['original_test_appearances'])==len(ps) and int(x['mapped_test_appearances'])==len(mp) and (not mp and x['sum_expected_hits@50']=='NA' or mp and close(x['sum_expected_hits@50'],sum(float(a['expected_hit@50']) for a in mp))))
# Coverage and source limitations are explicit, including13 genes losing all resolvable GO.
cov=rd(O/'go_coverage_summary.csv');union=np.logical_or.reduce([pk(O/f'cache/{b}_metadata.pkl')['present'] for b in ['BP','MF','CC']]);ck('GO_actual_coverage30324',int(union.sum())==30324 and next(x for x in cov if x['branch']=='ANY_BP_MF_CC')['genes_with_valid_annotation']=='30324')
lim=json.loads((O/'audit/annotation_limitations.json').read_text());ck('NOT_and_evidence_missing_not_falsely_certified',lim['input_rows_missing_qualifier']==187842 and lim['annotation_evidence_codes_missing'] and lim['NOT_rows_identifiable_and_filtered']==0)
ck('BP_MF_CC_cache_shapes',all(np.load(O/f'cache/{b}_gene_to_reference_BMA.npy',mmap_mode='r').shape==(44303,113) for b in ['BP','MF','CC']))
# Full-seed deliverables have44303 uniqueIDs; all known mapped seeds excluded from final TopK.
for trait,short,nseed in [('kernel','kernel',60),('TBN','tbn',53)]:
 for method in ['go_e','go_s','rag_a2']:
  name=f'{method}_full_ranking_{short}.csv' if method!='rag_a2' else f'rag_a2_{short}_all44303.csv';a=rd(O/name);ck('final_full_'+name,len(a)==44303 and {x['gene_id_v5'] for x in a}==set(genes) and sum(x['known_positive_seed']=='True' for x in a)==nseed)
  if method=='rag_a2':ck('A2_final_finite_'+trait,all(math.isfinite(float(x['A2_score'])) for x in a))
 for k in [20,50,100,500,1000]:
  a=rd(O/f'final_candidates/{short}_A2_Top{k}_novel.csv');ck('TopK_excludes_known_'+trait+str(k),len(a)==k and len({x['gene_id_v5'] for x in a})==k and all(x['known_positive_seed']=='False' for x in a))
# Independent recomputation of all stored paired scalar differences.
paired=rd(O/'evaluation/paired_all_methods_per_round.csv');ck('all_pair_rows4200',len(paired)==4200)
for a in paired:
 x=lookup[a['trait'],int(a['repeat']),a['method']];y=lookup[a['trait'],int(a['repeat']),a['baseline']]
 ck('paired_'+a['trait']+a['repeat']+a['method']+a['baseline'],all(close(a['Recall@'+str(k)+'_difference'],float(x['Recall@'+str(k)])-float(y['Recall@'+str(k)])) for k in [20,50,100,500,1000]) and close(a['AP_difference'],float(x['AP'])-float(y['AP'])))
ck('input_hashes_unchanged',all(sha(a['path'])==a['sha256'] for a in rd(O/'audit/input_hashes_before.csv')))
ck('historical150_baselines_unchanged',all(sha(a['absolute_path'])==a['sha256'] for a in rd(I/'baseline_freeze_manifest.csv')))
for name in ['go_coverage_summary.csv','go_e_full_ranking_kernel.csv','go_s_full_ranking_kernel.csv','go_e_full_ranking_tbn.csv','go_s_full_ranking_tbn.csv','rag_a2_kernel_all44303.csv','rag_a2_tbn_all44303.csv','recall_comparison_100rounds.csv','recall_per_round.csv','independent_positive_hits.csv','go_evidence_diagnostics.csv','GO_full_scale_report_zh.md','task_status.md']:ck('required_'+name,(O/name).stat().st_size>0)
result={'status':'PASS','independent_check_count':len(checks),'checks':checks,'all200folds_denominators_and_score_hashes_verified':True,'independent_numeric_reconstruction_folds_per_trait':[1,25,50,75,100],'all1400_metric_rows_independently_reaggregated':True,'AP_verified_by_direct_expected_position_sum':True,'historical_inputs_unchanged':True,'strict_unknown_function_validation':False,'no_INM_refusion_or_embedding_rebuild':True}
with (O/'audit/final_independent_validation.json').open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
with (O/'audit/code_version_SHA256.json').open('w',encoding='utf-8') as f:json.dump({str(p.relative_to(O)):sha(p) for p in sorted((O/'code').glob('*.py'))},f,ensure_ascii=False,indent=2)
with (O/'audit/output_hashes.json').open('x',encoding='utf-8') as f:json.dump({str(p.relative_to(O)):sha(p) for p in O.rglob('*') if p.is_file() and p.parent.name!='logs' and p.name!='output_hashes.json'},f,ensure_ascii=False,indent=2)
print(json.dumps({k:v for k,v in result.items() if k!='checks'},ensure_ascii=False,indent=2),flush=True)
