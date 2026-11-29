# Independent checker: fresh source algebra and sorted tie groups, no producer imports.
from pathlib import Path
import sys,csv,json,pickle,hashlib,math,gzip,statistics,collections
import numpy as np
from scipy import sparse
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'GO_A2_INM_fusion_validation_v1';G=M/'GO_functional_ranking_full_v1';I=M/'independent_benchmark_preparation_v1';K=M/'kernel_development_INM_v1';T=M/'tassel_branch_number_INM_v1';checks={}
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def pk(p):
 with Path(p).open('rb') as f:return pickle.load(f)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for chunk in iter(lambda:f.read(2097152),b''):h.update(chunk)
 return h.hexdigest()
def ck(k,v):
 if not v:raise AssertionError(k)
 checks[k]='PASS'
def close(a,b):return math.isclose(float(a),float(b),rel_tol=2e-10,abs_tol=2e-12)
def ranks(v):
 u,iv,n=np.unique(-np.asarray(v),return_inverse=True,return_counts=True);ends=np.cumsum(n);return (ends-n/2+.5)[iv]
def independent_metrics(v,test):
 u,iv,n=np.unique(-np.asarray(v),return_inverse=True,return_counts=True);ends=np.cumsum(n);before=ends-n;q=np.bincount(iv[test],minlength=len(n));cum=np.cumsum(q);rec=[float(np.clip((k-before[iv[test]])/n[iv[test]],0,1).mean()) for k in [20,50,100,500,1000]];ap=0.
 for gi in np.flatnonzero(q):
  m=int(n[gi]);p=int(q[gi]);h=int(cum[gi]-p);pos=np.arange(1,m+1,dtype=float);previous=np.zeros(m) if m==1 else (pos-1)*(p-1)/(m-1);ap+=p/m*np.sum((h+1+previous)/(before[gi]+pos))
 return rec,ap/len(test)
b=pk(O/'cache/base.pkl');v5=b['common_v5'];v4=b['common_v4'];ci={g:i for i,g in enumerate(v5)};folds=b['folds'];per=rd(O/'fusion_per_round.csv');summary=rd(O/'fusion_recall_comparison_100rounds.csv');positive=rd(O/'evaluation/positive_per_round.csv');freq=rd(O/'fusion_positive_hits.csv');strata=rd(O/'evaluation/strata_per_round.csv');pairs=rd(O/'evaluation/paired_differences_per_round.csv');dist=rd(O/'evaluation/paired_difference_distribution.csv');methods=['A1','A2','GO-E','INM','A1+INM','A2+INM'];keys=[20,50,100,500,1000]
ck('25289_strict_bijective_common',len(v5)==len(set(v5))==len(set(v4))==25289);ck('200folds_1200metrics_16800originalpositive_rows',len(folds)==200 and len(per)==1200 and len(positive)==16800 and len({(x['trait'],x['repeat'],x['method'],x['gene_id_original']) for x in positive})==16800)
lookup={(r['trait'],int(r['repeat']),r['method']):r for r in per};groups=collections.defaultdict(list)
for r in positive:groups[r['trait'],int(r['repeat']),r['method']].append(r)
N=np.load(O/'cache/kernel_N_all_nodes_100rounds.npy',mmap_mode='r');SD=np.load(O/'cache/TBN_SD_all_nodes_100rounds.npy',mmap_mode='r');nodes=b['node_order'];ni={g:i for i,g in enumerate(nodes)};A=sparse.load_npz(K/'candidate_ranking_20261125_v1/cache/full_binary_undirected_no_selfloops.npz');degree=np.asarray(A.sum(axis=1)).ravel();inv=np.zeros(len(nodes));inv[degree>0]=1/np.sqrt(degree[degree>0])
with (T/'inputs/sd-slimiolow-57tbnposgenes.txt').open(encoding='utf-8-sig',newline='') as h:
 rr=csv.reader(h,delimiter='\t');header=next(rr);dr=list(rr)
D=np.array([x[1:] for x in dr],np.int32);ti={x[0]:j for j,x in enumerate(dr)};tc={g:j for j,g in enumerate(header[1:])};ck('existing_graph_distance_universe',set(nodes)==set(ti) and D.shape==(30966,57) and A.shape==(30966,30966))
for f in folds:
 trait=f['trait'];n=f['repeat'];train=f['train_v5'];test=f['test_v5'];ck(f'train_test_original_and_v5_isolation_{trait}_{n}',set(train).isdisjoint(test) and set(f['train_original_ids']).isdisjoint(f['test_original_ids']) and len(f['train_original_ids'])==(45 if trait=='kernel' else 46) and len(f['test_original_ids'])==(17 if trait=='kernel' else 11))
 cp=json.loads((O/f'evaluation/{trait}_{n:03d}_checkpoint.json').read_text());ck(f'cachehash_{trait}_{n}',sha(cp['score_cache'])==cp['score_cache_SHA256']);z=np.load(cp['score_cache']);cand=z['candidate_common_indices'];candidate_ids={v5[i] for i in cand};ck(f'correct_candidate_no_test_filter_{trait}_{n}',candidate_ids==set(v5)-set(train) and set(test)<=candidate_ids)
 actualnet=(N[b['common_node_indices'],n-1] if trait=='kernel' else SD[b['common_TBN_indices'],n-1])[cand];ck(f'network_original_seed_cache_aligned_{trait}_{n}',np.array_equal(z['INM'],actualnet))
 for method in methods:
  r=lookup[trait,n,method];ps=groups[trait,n,method];mapped=[x for x in ps if x['mapping_status']=='STRICT_1TO1'];unmapped=[x for x in ps if x['mapping_status']!='STRICT_1TO1'];ck(f'denominator_and_NA_{trait}_{n}_{method}',int(r['candidate_count'])==len(cand) and int(r['mapped_test_denominator'])==len(test)==len(mapped) and int(r['original_test_denominator'])==len(f['test_original_ids'])==len(ps) and {x['gene_id_original'] for x in unmapped}==set(f['unmapped_test_original']) and all(x['score']=='NA' and x['expected_hit@50']=='NA' for x in unmapped))
 # Recompute3 source-network columns and all6 score/metric combinations per trait.
 if n in [1,50,100]:
  if trait=='kernel':
   seeds=[ni[g] for g in f['train_original_ids']];expected=inv*np.asarray(A[:,seeds]@inv[seeds]).ravel()/45;ck(f'N_formula_original45_{n}',np.allclose(expected,N[:,n-1],rtol=1e-12,atol=1e-15))
  else:
   dd=D[:,[tc[g] for g in f['train_original_ids']]];expected=(dd==1).sum(axis=1)+.01*(dd==2).sum(axis=1);ck(f'SD_original46_{n}',np.array_equal(expected,SD[:,n-1]))
  mappingloc={v5[i]:j for j,i in enumerate(cand)};testloc=np.array([mappingloc[g] for g in test]);actualA2={};actualE={}
  with gzip.open(G/f'per_round/{trait}_{n:03d}_all44303.csv.gz','rt',encoding='utf-8',newline='') as h:
   for x in csv.DictReader(h):
    if x['gene_id_v5'] in mappingloc:actualA2[x['gene_id_v5']]=float(x['A2_score_eval']);actualE[x['gene_id_v5']]=float(x['GO_E_score_math'])
  ck(f'reused_A2_GO_E_unchanged_{trait}_{n}',np.array_equal(z['A2'],[actualA2[v5[i]] for i in cand]) and np.array_equal(z['GO_E'],[actualE[v5[i]] for i in cand]))
  a2fusion=.5/(60+ranks(z['A2']))+.5/(60+ranks(z['INM']));a1fusion=.5/(60+ranks(z['A1']))+.5/(60+ranks(z['INM']));ck(f'fixed_RRF_true_zero_ties_{trait}_{n}',np.allclose(z['A2_INM'],a2fusion,rtol=1e-12) and np.allclose(z['A1_INM'],a1fusion,rtol=1e-12) and len(set(ranks(z['INM'])[z['INM']==0]))<=1)
  for method,key in [('A1','A1'),('A2','A2'),('GO-E','GO_E'),('INM','INM'),('A1+INM','A1_INM'),('A2+INM','A2_INM')]:
   rec,ap=independent_metrics(z[key],testloc);r=lookup[trait,n,method];ck(f'independent_Recall_AP_{trait}_{n}_{method}',all(close(r['Recall@'+str(k)],v) for k,v in zip(keys,rec)) and close(r['AP'],ap))
# Every stored mean/SD and distinct positive count is reaggregated independently.
for s in summary:
 a=[x for x in per if x['trait']==s['trait'] and x['method']==s['method']];ck('100rounds_'+s['trait']+s['method'],len(a)==100)
 for metric in ['AP']+['Recall@'+str(k) for k in keys]:
  v=[float(x[metric]) for x in a];ck('summary_'+s['trait']+s['method']+metric,close(s[metric+'_mean'],statistics.mean(v)) and close(s[metric+'_SD'],statistics.stdev(v)))
 ps=[x for x in positive if x['trait']==s['trait'] and x['method']==s['method'] and x['Top50_unambiguous']=='1'];ck('Top50_unique_'+s['trait']+s['method'],int(s['Top50_unique_unambiguous'])==len({x['gene_id_original'] for x in ps}))
for r in freq:
 ps=[x for x in positive if x['trait']==r['trait'] and x['method']==r['method'] and x['gene_id_original']==r['gene_id_original']];mp=[x for x in ps if x['mapping_status']=='STRICT_1TO1'];ck('frequency_'+r['trait']+r['method']+r['gene_id_original'],len(ps)==int(r['original_test_appearances']) and len(mp)==int(r['mapped_test_appearances']) and (not mp and r['sum_expected_hits@50']=='NA' or mp and close(r['sum_expected_hits@50'],sum(float(x['expected_hit@50']) for x in mp))))
# DirectGO and BP strata are not treated as leak-free subsets.
for r in strata:
 ps=[x for x in groups[r['trait'],int(r['repeat']),r['method']] if x['mapping_status']=='STRICT_1TO1'];g=r['stratum'];members=[x for x in ps if (g=='DIRECT_TARGET_GO' and x['direct_target_GO']=='True') or (g=='NO_DIRECT_TARGET_GO' and x['direct_target_GO']=='False') or (g=='BP_AVAILABLE' and x['BP_available']=='True') or (g=='BP_MISSING' and x['BP_available']=='False')];n=len(members)
 ck('strata_'+r['trait']+r['repeat']+r['method']+g,int(r['test_denominator'])==n and all((n==0 and r['Recall@'+str(k)]=='NA') or n>0 and close(r['Recall@'+str(k)],sum(float(x['expected_hit@'+str(k)]) for x in members)/n) for k in keys))
ck('600_paired_rows',len(pairs)==600)
for r in pairs:
 x=lookup[r['trait'],int(r['repeat']),'A2+INM'];y=lookup[r['trait'],int(r['repeat']),r['baseline']];ck('paired_'+r['trait']+r['repeat']+r['baseline'],close(r['AP_difference'],float(x['AP'])-float(y['AP'])) and all(close(r['Recall@'+str(k)+'_difference'],float(x['Recall@'+str(k)])-float(y['Recall@'+str(k)])) for k in keys))
for r in dist:
 a=np.array([float(x[r['metric']+'_difference']) for x in pairs if x['trait']==r['trait'] and x['baseline']==r['baseline']]);ck('distribution_'+r['trait']+r['baseline']+r['metric'],close(r['mean_difference'],a.mean()) and close(r['SD'],a.std(ddof=1)) and int(r['rounds_win'])==int((a>1e-12).sum()) and int(r['rounds_tie'])==int((abs(a)<=1e-12).sum()) and int(r['rounds_loss'])==int((a< -1e-12).sum()))
# Final allseed tables use existing fullseed network scores, not heldout metrics.
Kfinal={r['gene_id_original']:r for r in rd(K/'candidate_ranking_20261125_v1/results/kernel_scores_all_network_nodes.csv')};Tfinal={r['gene_id_v4']:r for r in rd(T/'results/TBN_all30966_network_and_LR.csv')}
for trait,p,seedcount in [('kernel',O/'kernel_A2_INM_fusion.csv',60),('TBN',O/'TBN_A2_INM_fusion.csv',53)]:
 rows=rd(p);ck('final_full_common_'+trait,len(rows)==25289 and {x['gene_id_v5'] for x in rows}==set(v5) and sum(x['known_all_seed_positive']=='True' for x in rows)==seedcount);src=Kfinal if trait=='kernel' else Tfinal;field='association_score' if trait=='kernel' else 'original_network_score';ck('final_network_reused_'+trait,all(close(x['INM_original_score'],src[x['gene_id_original']][field]) for x in rows));a2=np.array([float(x['A2_score']) for x in rows]);net=np.array([float(x['INM_original_score']) for x in rows]);expected=.5/(60+ranks(a2))+.5/(60+ranks(net));ck('final_fixed_RRF_'+trait,np.allclose(expected,[float(x['fusion_score']) for x in rows],rtol=1e-12))
 for k in keys:
  a=rd(O/f'final_candidates/{trait if trait=="kernel" else "TBN"}_Top{k}_nonseed.csv');ck('final_TopK_'+trait+str(k),len(a)==len({x['gene_id_v5'] for x in a})==k and all(x['known_all_seed_positive']=='False' for x in a))
audit=json.loads((O/'audit/Top50_distinct_gene_audit.json').read_text());ck('old_A2_four_all_direct_GO',audit['old_full44303_A2_kernel_Top50_count']==4 and audit['old_full44303_A2_kernel_all4_direct_GO'])
for trait in ['kernel','TBN']:
 a=audit['new_same_common_cohort_audit'][trait];ck('unique_new_lost_'+trait,len(a['new_vs_A2'])==2 and len(a['lost_vs_A2'])==1 and a['fusion_unique50']==a['A2_unique50']+1)
ck('all_frozen_inputs_unchanged',all(sha(r['path'])==r['sha256'] for r in rd(O/'audit/input_hashes_before.csv')));ck('additional_final_inputs_unchanged',all(sha(r['path'])==r['sha256'] for r in rd(O/'audit/final_additional_input_hashes.csv')));ck('historical150_baselines_unchanged',all(sha(r['absolute_path'])==r['sha256'] for r in rd(I/'baseline_freeze_manifest.csv')))
for name in ['fusion_recall_comparison_100rounds.csv','fusion_per_round.csv','fusion_positive_hits.csv','kernel_A2_INM_fusion.csv','TBN_A2_INM_fusion.csv','fusion_validation_report_zh.md','task_status.md']:ck('required_'+name,(O/name).stat().st_size>0)
result={'status':'PASS','independent_check_count':len(checks),'checks':checks,'all200fold_candidate_and_mapping_integrity_checked':True,'all1200_metric_rows_independently_reaggregated':True,'source_network_and_direct_score_checks_at_rounds':[1,50,100],'old_inputs_unchanged':True,'strict_unknown_function_validation':False,'no_weights_or_test_set_changed':True}
with (O/'audit/final_independent_validation.json').open('x',encoding='utf-8') as h:json.dump(result,h,ensure_ascii=False,indent=2)
with (O/'audit/code_version_SHA256.json').open('x',encoding='utf-8') as h:json.dump({str(p.relative_to(O)):sha(p) for p in sorted((O/'code').glob('*.py'))},h,ensure_ascii=False,indent=2)
with (O/'audit/output_hashes.json').open('x',encoding='utf-8') as h:json.dump({str(p.relative_to(O)):sha(p) for p in O.rglob('*') if p.is_file() and p.parent.name!='logs' and p.name!='output_hashes.json'},h,ensure_ascii=False,indent=2)
print(json.dumps({k:v for k,v in result.items() if k!='checks'},ensure_ascii=False,indent=2),flush=True)
