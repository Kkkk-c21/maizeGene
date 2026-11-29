import csv,json,hashlib,pickle,collections,math,re
from pathlib import Path
import numpy as np
from scipy import sparse
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'kernel_TBN_evidence_weighted_optimization_v1';K=M/'kernel_development_INM_v1'
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def cw(p,rs):
 rs=list(rs);assert not p.exists(),p
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  keys=list(dict.fromkeys(k for r in rs for k in r));w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rs)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def num(x):
 try:return float(x)
 except (TypeError,ValueError):return None
base=pickle.load((M/'GO_functional_ranking_full_v1/cache/base.pkl').open('rb'));meta=pickle.load((M/'GO_functional_ranking_full_v1/cache/BP_metadata.pkl').open('rb'));gidx={g:i for i,g in enumerate(base['genes'])};old=rd(M/'independent_benchmark_preparation_v1/positive_evidence_registry.csv');oldby={(r['trait'],r['original_gene_id']):r for r in old}
prior=rd(M/'historical_issue_resolution_v1/04_positive_gene_diagnostics.csv');pby=collections.defaultdict(list)
for r in prior:pby[r['trait'],r['gene_id_v4']].append(r)
sources=[('GO_current_44303',None,M/'GO_functional_ranking_full_v1/evaluation/positive_per_round.csv'),('A2_INM_common_25289',None,M/'GO_A2_INM_fusion_validation_v1/evaluation/positive_per_round.csv'),('kernel_N_NF_LR_v3','kernel',K/'kernel_lr_reranking_v3/topk_low_recall_audit_20261125_v1/tables/heldout_gene_ranks_and_evidence_5100.csv'),('kernel_RA_v5','kernel',K/'kernel_twohop_RA_v5/validation/RA_heldout_ranks_1700.csv'),('kernel_LR_PU_v4','kernel',K/'kernel_lr_pu_v4/validation/heldout_ranks.csv'),('TBN_original_SD_LR','TBN',M/'tassel_branch_number_INM_v1/validation/test_positive_ranks.csv')]
harm=np.r_[0.,np.cumsum(1/np.arange(1,50001,dtype=float))];agg=collections.defaultdict(list);used=[];presence=collections.defaultdict(set)
for protocol,forced,path in sources:
 used.append(dict(path=str(path),sha256=sha(path),role=protocol))
 for r in rd(path):
  trait=forced or r['trait'];gene=r.get('gene_id_original',r.get('original_gene_id',r.get('gene_id_v4')));method=r['method'];draw=r.get('draw','0')
  lo=num(r.get('rank_min',r.get('rank_first_tied',r.get('rank',r.get('actual_rank')))));hi=num(r.get('rank_max',r.get('rank_last_tied',r.get('rank',r.get('actual_rank')))))
  rec=dict(repeat=int(r['repeat']),draw=draw,rank_min=lo,rank_max=hi,rank_mid=(lo+hi)/2 if lo is not None and hi is not None else None,source_row=r,source_file=str(path))
  if lo is not None and hi is not None:
   rec['MRR_expected']=(harm[int(hi)]-harm[int(lo)-1])/(hi-lo+1)
  else:rec['MRR_expected']=None
  agg[trait,protocol,method,draw,gene].append(rec);presence[trait,gene].add(int(r['repeat']))
diagnostics=[]
for (trait,protocol,method,draw,gene),rs in sorted(agg.items()):
 orig=oldby.get((trait,gene),{});g=orig.get('gene_id_v5','NA');i=gidx.get(g);mapped=[r for r in rs if r['rank_mid'] is not None];priorrows=pby.get((trait,gene),[]);net=priorrows[0] if priorrows else {};mid=[r['rank_mid'] for r in mapped]
 d=dict(trait=trait,evaluation_protocol=protocol,method=method,PU_draw=draw,gene_id_original=gene,gene_id_v5=g,gene_symbol=orig.get('gene_symbol','NA'),test_appearances=len(rs),evaluable_test_appearances=len(mapped),unmapped_test_appearances=len(rs)-len(mapped),rank_mean=float(np.mean(mid)) if mid else 'NA',rank_median=float(np.median(mid)) if mid else 'NA',rank_min_observed=min((r['rank_min'] for r in mapped),default='NA'),rank_max_observed=max((r['rank_max'] for r in mapped),default='NA'),MRR_expected_mean=float(np.mean([r['MRR_expected'] for r in mapped])) if mapped else 'NA',rank_tie_observation_count=sum(r['rank_min']!=r['rank_max'] for r in mapped),GO_BP_available=bool(meta['present'][i]) if i is not None else 'NA',GO_BP_terminal_count=len(meta['terminal'][i]) if i is not None else 'NA',GO_all_asserted_count=base['all_direct_annotation_counts'][i] if i is not None else 'NA',direct_target_GO=bool(base['targetflags'][trait][i]) if i is not None else 'NA',Embedding_available=i is not None,network_degree=net.get('network_degree','NA'),direct_other_known_positive_count=net.get('direct_other_known_positive_count','NA'),saved_onehop_test_appearances=net.get('onehop_test_appearances','NA'),saved_only_twohop_test_appearances=net.get('only_twohop_test_appearances','NA'),saved_farther_connected_test_appearances=net.get('farther_connected_test_appearances','NA'),saved_unreachable_test_appearances=net.get('unreachable_test_appearances','NA'),function_feature_available=net.get('function_available','NA'),effect_size='NA_NOT_INFERRED_FROM_SCORE',evidence_confidence='requires separate literature registry',source_file=rs[0]['source_file'])
 for k in [50,100,500,1000]:
  # Reaggregate already saved rank records only. No score construction, new split or new Recall trial.
  expected=sum(max(0.,min(1.,(k-r['rank_min']+1)/(r['rank_max']-r['rank_min']+1))) for r in mapped)
  d[f'Top{k}_expected_hit_count']=expected if mapped else 'NA';d[f'Top{k}_unambiguous_hit_count']=sum(r['rank_max']<=k for r in mapped) if mapped else 'NA';d[f'Top{k}_possible_hit_count']=sum(r['rank_min']<=k for r in mapped) if mapped else 'NA'
 neighbors=[num(r['source_row'].get('training_seed_neighbors')) for r in rs];neighbors=[v for v in neighbors if v is not None];d['training_seed_neighbors_mean']=float(np.mean(neighbors)) if neighbors else 'NA_NOT_SAVED_IN_THIS_FILE'
 if not mapped:reason='STRICT_ID_MAPPING_UNRESOLVED_NOT_EVALUABLE'
 elif d['Top50_unambiguous_hit_count']>0:reason='RECOVERED_IN_TOP50_SOME_ROUNDS; not proof of independent prediction'
 else:
  why=[]
  if d['GO_BP_available'] is False:why.append('NO_BP_GO_FOR_GO_CHANNEL')
  if num(d['direct_other_known_positive_count'])==0:why.append('NO_DIRECT_OTHER_KNOWN_SEED_EDGE; N limited')
  if num(d['saved_unreachable_test_appearances']) not in [None,0]:why.append('SOME_TEST_FOLDS_UNREACHABLE_TO_TRAIN_SEEDS')
  if neighbors and max(neighbors)>0:why.append('HAS_DIRECT_TRAIN_SEED_CONNECTION_BUT_HEAD_RANK_LOW')
  if not why:why.append('EVIDENCE_EXISTS_OR_SCOPE_UNCERTAIN; HEAD_RANK_DISCRIMINATION_NOT_ESTABLISHED')
  reason=';'.join(why)
 d['missed_reason_descriptive_not_causal']=reason;diagnostics.append(d)
for t,filename in [('kernel','kernel_missed_positive_diagnosis.csv'),('TBN','TBN_missed_positive_diagnosis.csv')]:cw(O/filename,[r for r in diagnostics if r['trait']==t])
# Preserve upstream per-fold metrics as calculated, and add rank-only MRR and descriptive random enrichment.
metric_sources=[('GO_current_44303',M/'GO_functional_ranking_full_v1/recall_per_round.csv'),('A2_INM_common_25289',M/'GO_A2_INM_fusion_validation_v1/fusion_per_round.csv')]
extended=[]
for protocol,path in metric_sources:
 data=rd(path);group=collections.defaultdict(list)
 for r in data:group[r['trait'],r['method']].append(r)
 for (trait,method),rs in group.items():
  mrr=[r['MRR_expected_mean'] for r in diagnostics if r['trait']==trait and r['method']==method and r['evaluation_protocol']==protocol and isinstance(r['MRR_expected_mean'],float)]
  z=dict(trait=trait,method=method,protocol=protocol,rounds=len(rs),candidate_count_min=min(int(r['candidate_count']) for r in rs),candidate_count_max=max(int(r['candidate_count']) for r in rs),original_test_denominator=int(rs[0]['original_test_denominator']),mapped_test_denominator_min=min(int(r['mapped_test_denominator']) for r in rs),mapped_test_denominator_max=max(int(r['mapped_test_denominator']) for r in rs),MRR_macro_over_unique_evaluable_positive=float(np.mean(mrr)) if mrr else 'NA',AP_mean_from_existing=float(np.mean([float(r['AP']) for r in rs])),scope='current-annotation conditional known-positive retrieval; 100 correlated folds not independent experiments',new_percentile_Recall='NOT_COMPUTED_PER_ADDED_TASK_NO_NEW_RECALL')
  for k in [20,50,100,500,1000]:
   v=[float(r[f'Recall@{k}']) for r in rs];z[f'existing_Recall@{k}_mean']=float(np.mean(v));z[f'existing_Recall@{k}_SD']=float(np.std(v,ddof=1));z[f'EF_random@{k}_mean']=float(np.mean([float(r[f'Recall@{k}'])/(min(k,int(r['candidate_count']))/int(r['candidate_count'])) for r in rs]))
  z['distinct_positive_Top50_unambiguous']=len({r['gene_id_original'] for r in diagnostics if r['trait']==trait and r['method']==method and r['evaluation_protocol']==protocol and num(r['Top50_unambiguous_hit_count']) not in [None,0]});extended.append(z)
cw(O/'historical_metrics_extended.csv',extended)
cw(O/'tables/historical_rank_sources_frozen.csv',used)
# Inventory only relevant historical roots; filenames are metadata, not scientific evidence.
roots=[M/x for x in ['GO_functional_ranking_full_v1','GO_A2_INM_fusion_validation_v1','GO_A2_INM_final_attribution_audit_v1','kernel_development_INM_v1','tassel_branch_number_INM_v1','kernel_rag_inm_fusion_v1','kernel_rag_inm_validation_v1','tassel_branch_number_RAG_v1','tassel_branch_number_RAG_INM_fusion_v1','independent_benchmark_preparation_v1','known_knowledge_retrieval_benchmark_v1','historical_issue_resolution_v1']]
inventory=[]
for root in roots:
 for p in root.rglob('*'):
  if p.is_file() and '__pycache__' not in p.parts:inventory.append(dict(experiment=root.name,path=str(p),bytes=p.stat().st_size,format=p.suffix,role='CODE' if p.suffix=='.py' else ('REPORT' if p.suffix=='.md' else 'INPUT_OR_SAVED_RESULT; content-specific source tables listed separately')))
cw(O/'tables/historical_asset_inventory.csv',inventory)
summary=dict(status='HISTORICAL_READ_ONLY_AGGREGATION_COMPLETE',diagnostic_rows=len(diagnostics),historical_metric_summary_rows=len(extended),rank_records=sum(len(v) for v in agg.values()),historical_files_inventoried=len(inventory),new_model_training=False,new_scores=False,new_splits=False,new_Recall_trials=False,percentile_Recall_not_computed_due_latest_scope=True)
(O/'audit/historical_aggregation_receipt.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps(summary,ensure_ascii=False),flush=True)
