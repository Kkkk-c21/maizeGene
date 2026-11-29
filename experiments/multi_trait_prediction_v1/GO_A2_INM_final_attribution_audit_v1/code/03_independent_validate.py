# Independent read-only source verification. No score/rank/fusion generation.
from pathlib import Path
import csv,json,pickle,hashlib,statistics,math,sys,collections
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'GO_A2_INM_final_attribution_audit_v1';F=M/'GO_A2_INM_fusion_validation_v1';G=M/'GO_functional_ranking_full_v1';I=M/'independent_benchmark_preparation_v1';K=M/'kernel_development_INM_v1';checks={}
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
def close(a,b):return math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-12)
def quant(v,f):
 a=sorted(v);i=(len(a)-1)*f;lo=math.floor(i);hi=math.ceil(i);return a[lo]+(a[hi]-a[lo])*(i-lo)
def output_csv(path,rows):
 if path.exists():
  assert rd(path)==[{k:str(v) for k,v in r.items()} for r in rows], 'Existing audit output differs: '+str(path)
  return
 with path.open('x',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
extra=[F/'cache/base.pkl',F/'fusion_per_round.csv',G/'config/fixed_splits_with_mapping.json',M/'kernel_development_INM_v1/candidate_ranking_20261125_v1/validation/splits_100.json',M/'tassel_branch_number_INM_v1/validation/splits_100.json'];output_csv(O/'audit/additional_input_hashes.csv',[{'path':str(p),'sha256':sha(p),'bytes':p.stat().st_size} for p in extra])
reg=rd(I/'positive_evidence_registry.csv');gb=pk(G/'cache/base.pkl');gidx={g:i for i,g in enumerate(gb['genes'])};bp=pk(G/'cache/BP_metadata.pkl');nb=pk(F/'cache/base.pkl');per=rd(F/'fusion_per_round.csv');peridx={(x['trait'],int(x['repeat']),x['method']):x for x in per};reconcile=rd(O/'candidate_set_reconciliation.csv');difference=rd(O/'tables/candidate_set_gene_differences.csv')
newpaths={'kernel':F/'kernel_A2_INM_fusion.csv','TBN':F/'TBN_A2_INM_fusion.csv'};oldpaths={'kernel':M/'kernel_rag_inm_fusion_v1/results/fusion_main_A50_N50_k60_zero_tied_all25229.csv','TBN':M/'tassel_branch_number_RAG_INM_fusion_v1/results/TBN_RAG_INM_fusion_all_common.csv'};new={};old={};oldseed={};controls={}
for trait in ['kernel','TBN']:
 a=rd(newpaths[trait]);z=rd(oldpaths[trait]);new[trait]={x['gene_id_v5']:x for x in a};old[trait]={x['gene_id_v5']:x for x in z};ns=set(new[trait]);zs=set(old[trait]);known={x['gene_id_v5'] for x in reg if x['trait']==trait and x['strict_v5_mapping']=='YES'};lab=rd(M/('historical_issue_resolution_v1/02_kernel_id_audit.csv' if trait=='kernel' else 'historical_issue_resolution_v1/02_tbn_id_audit.csv'));control={x['strict_v5_ID'] for x in lab if x['label']=='0' and x['strict_mapping_accepted']=='True'};oldseed[trait]=known;controls[trait]=control
 ck('exact_nested_sets_'+trait,len(ns)==len(a)==25289 and len(zs)==len(z)==(25229 if trait=='kernel' else 25177) and zs<=ns and ns-zs==known|control)
 ck('strict_v4v5_pairs_no_change_'+trait,all(new[trait][g]['gene_id_original']==x['gene_id_original' if trait=='kernel' else 'gene_id_v4'] for g,x in old[trait].items()) and len({x['gene_id_original'] for x in a})==25289)
 ck('seed_control_flags_'+trait,all((x['known_all_seed_positive']=='True')==(g in known) and (x['author_weak_control_not_true_negative']=='True')==(g in control) and x['mapping_status']=='strict_reciprocal_one_to_one' for g,x in new[trait].items()))
 ck('gene_difference_ledger_'+trait,{x['gene_id_v5'] for x in difference if x['trait']==trait}==ns-zs)
ck('same_common25289_across_traits',set(new['kernel'])==set(new['TBN']))
# Verify original fold identity, train/test exclusions and denominator without opening/recalculating score caches.
ck('frozen_folds_equal_source',nb['folds']==json.loads((G/'config/fixed_splits_with_mapping.json').read_text()))
origk={x['repeat']:x for x in json.loads((extra[-2]).read_text())};origt={x['repeat']:x for x in json.loads((extra[-1]).read_text())};foldaudit=[]
for f in nb['folds']:
 t=f['trait'];n=f['repeat'];source=(origk if t=='kernel' else origt)[n];tr=source['train_ids' if t=='kernel' else 'train_positive_ids'];te=source['test_ids' if t=='kernel' else 'test_positive_ids'];assert tr==f['train_original_ids'] and te==f['test_original_ids'];cand=set(new[t])-set(f['train_v5']);ok=set(f['test_v5'])<=cand and set(f['train_v5']).isdisjoint(f['test_v5']);same=all(int(peridx[t,n,m]['candidate_count'])==len(cand) and int(peridx[t,n,m]['mapped_test_denominator'])==len(f['test_v5']) for m in ['A1','A2','GO-E','INM','A1+INM','A2+INM']);ck('fold_scope_'+t+str(n),ok and same and len(tr)==(45 if t=='kernel' else 46) and len(te)==(17 if t=='kernel' else 11))
 foldaudit.append({'trait':t,'repeat':n,'original_training_positive':len(tr),'mapped_training_positive':len(f['train_v5']),'original_test_positive':len(te),'mapped_test_positive':len(f['test_v5']),'unmapped_test_original_IDs':';'.join(f['unmapped_test_original']) or 'NA','candidate_count':len(cand),'all_six_methods_same_count':same,'all_mapped_test_IDs_retained':ok})
output_csv(O/'tables/fold_scope_audit.csv',foldaudit)
fs=rd(F/'evaluation/positive_per_round.csv');gs=rd(G/'evaluation/positive_per_round.csv');fi={(r['trait'],int(r['repeat']),r['method'],r['gene_id_original']):r for r in fs};gi={(r['trait'],int(r['repeat']),r['method'],r['original_gene_id']):r for r in gs};detail=rd(O/'changed_positive_rank_rrf_by_round.csv');representatives=rd(O/'changed_positive_representative_rounds.csv');freq=rd(F/'fusion_positive_hits.csv');sets={}
for t in ['kernel','TBN']:
 sets[t]={m:{r['gene_id_original'] for r in freq if r['trait']==t and r['method']==m and r['Top50_unambiguous_rounds']!='NA' and int(r['Top50_unambiguous_rounds'])>0} for m in ['A2','A2+INM']};ck('distinct_new2_lost1_'+t,len(sets[t]['A2+INM']-sets[t]['A2'])==2 and len(sets[t]['A2']-sets[t]['A2+INM'])==1)
ck('138_heldout_gene_round_details',len(detail)==138)
for r in detail:
 t=r['trait'];n=int(r['repeat']);g=r['gene_id_original'];a=fi[t,n,'A2',g];w=fi[t,n,'INM',g];f=fi[t,n,'A2+INM',g];inner=gi[t,n,'A0',g];go=gi[t,n,'GO-Function',g];a0=.5/(60+float(inner['rank_mid']));gc=.5/(60+float(go['rank_mid'])) if float(go['score'])>0 else 0.;ac=.5/(60+float(a['rank_mid']));nc=.5/(60+float(w['rank_mid']));ck('saved_rank_and_RRF_'+t+str(n)+g,close(r['A2_rank_common_tied'],a['rank_mid']) and close(r['INM_rank_common_tied'],w['rank_mid']) and close(r['fusion_rank_common_tied'],f['rank_mid']) and close(ac,r['outer_A2_RRF_contribution']) and close(nc,r['outer_INM_RRF_contribution']) and close(ac+nc,f['score']) and close(a0,r['inner_A2_A0_RRF_contribution']) and close(gc,r['inner_A2_GO_function_RRF_contribution']) and close(a0+gc,a['score']))
 if r['gene_id_original']=='Zm00001d049576':ck('no_BP_no_GO_contribution_'+str(n),r['BP_available']=='False' and float(r['inner_GO_function_score'])==float(r['inner_A2_GO_function_RRF_contribution'])==float(r['inner_GO_function_GO_E_RRF_contribution'])==float(r['inner_GO_function_GO_S_RRF_contribution'])==0)
for r in representatives:
 rows=[x for x in detail if x['trait']==r['trait'] and x['gene_id_original']==r['gene_id_original']];qual=[x for x in rows if (x['fusion_unambiguous_Top50']=='True' and x['A2_unambiguous_Top50']=='False') if r['change_in_distinct_Top50_set']=='new'] if r['change_in_distinct_Top50_set']=='new' else [x for x in rows if x['A2_unambiguous_Top50']=='True' and x['fusion_unambiguous_Top50']=='False'];ck('earliest_representative_'+r['trait']+r['gene_id_original'],int(r['repeat'])==min(int(x['repeat']) for x in qual))
# All six paired distributions independently reconstructed from the already saved 100 scalar differences.
pair=rd(F/'evaluation/paired_differences_per_round.csv')
for r in rd(O/'paired_fusion_vs_A2_audit.csv'):
 v=[float(x[r['metric']+'_difference']) for x in pair if x['trait']==r['trait'] and x['baseline']=='A2'];ck('paired_distribution_'+r['trait']+r['metric'],len(v)==100 and close(r['paired_mean_pp'],100*statistics.mean(v)) and close(r['paired_SD_pp'],100*statistics.stdev(v)) and close(r['empirical_Q025_pp'],100*quant(v,.025)) and close(r['empirical_Q975_pp'],100*quant(v,.975)) and int(r['win_rounds'])==sum(x>1e-12 for x in v) and int(r['tie_rounds'])==sum(abs(x)<=1e-12 for x in v) and int(r['loss_rounds'])==sum(x< -1e-12 for x in v))
# Background features checked from source values; no inference of an unavailable TBN expression layer.
degrees={x['gene_id_original']:int(x['degree_no_selfloops']) for x in rd(K/'candidate_ranking_20261125_v1/results/kernel_scores_all_network_nodes.csv')}
for r in detail:
 i=gidx[r['gene_id_v5']];ck('source_annotation_degree_'+r['trait']+r['repeat']+r['gene_id_original'],int(r['network_degree'])==degrees[r['gene_id_original']] and (r['BP_available']=='True')==bool(bp['present'][i]) and (r['direct_target_GO']=='True')==bool(gb['targetflags'][r['trait']][i]))
# Final head sets use stored original ordering only; they are never used for holdout metrics.
head=rd(O/'final_Top50_attribution.csv');ck('100_final_head_rows',len(head)==100)
for t in ['kernel','TBN']:
 rows=new[t];fhead=sorted((x for x in rows.values() if x['known_all_seed_positive']=='False'),key=lambda x:int(x['display_order_only']))[:50];ours=[r for r in head if r['trait']==t];ck('final_head_IDs_'+t,{r['gene_id_v5'] for r in ours}=={r['gene_id_v5'] for r in fhead})
 for r in ours:
  s=rows[r['gene_id_v5']];ac=.5/(60+float(s['A2_common_rank_tied']));nc=.5/(60+float(s['INM_common_rank_tied']));ck('final_contribution_'+t+r['gene_id_v5'],close(r['outer_A2_RRF_contribution'],ac) and close(r['outer_INM_RRF_contribution'],nc) and close(ac+nc,s['fusion_score']))
 for group in ['COMMON_NONSEED_BACKGROUND','FINAL_FUSION_TOP50']:
  rr=next(x for x in rd(O/'final_head_coverage_degree.csv') if x['trait']==t and x['group']==group);members=fhead if group=='FINAL_FUSION_TOP50' else [x for x in rows.values() if x['known_all_seed_positive']=='False'];ck('head_degree_coverage_'+t+group,int(rr['genes'])==len(members) and close(rr['network_degree_median'],statistics.median(degrees[x['gene_id_original']] for x in members)) and close(rr['BP_available_fraction'],sum(bp['present'][gidx[x['gene_id_v5']]] for x in members)/len(members)))
ck('source_experiment_independent_PASS',json.loads((F/'audit/final_independent_validation.json').read_text())['status']=='PASS');ck('all_input_hashes_unchanged',all(sha(r['path'])==r['sha256'] for r in rd(O/'audit/input_hashes_before.csv')));ck('all_extra_input_hashes_unchanged',all(sha(r['path'])==r['sha256'] for r in rd(O/'audit/additional_input_hashes.csv')))
ck('no_new_score_model_or_embedding_cache',not any(p.suffix.lower() in {'.npz','.npy','.pkl','.faiss','.pt','.joblib'} for p in O.rglob('*') if p.is_file()))
for name in ['attribution_audit_report_zh.md','candidate_set_reconciliation.csv','changed_positive_rank_rrf_by_round.csv','changed_positive_summary.csv','paired_fusion_vs_A2_audit.csv','annotation_degree_strata.csv','final_Top50_attribution.csv','task_status.md']:ck('required_'+name,(O/name).stat().st_size>0)
result={'status':'PASS','check_count':len(checks),'checks':checks,'old_files_unchanged':True,'models_trained':0,'fusion_or_weight_optimization_runs':0,'all200_original_fold_scopes_verified':True,'RRF_algebra_audit_only_not_new_fusion_ranking':True,'no_new_predictive_performance_claim':True}
for name,obj in [('audit/final_independent_validation.json',result),('audit/code_SHA256.json',{str(p.relative_to(O)):sha(p) for p in sorted((O/'code').glob('*.py'))})]:
 with (O/name).open('x',encoding='utf-8') as f:json.dump(obj,f,ensure_ascii=False,indent=2)
with (O/'audit/output_SHA256.json').open('x',encoding='utf-8') as f:json.dump({str(p.relative_to(O)):sha(p) for p in O.rglob('*') if p.is_file() and p.parent.name!='logs' and p.name!='output_SHA256.json'},f,ensure_ascii=False,indent=2)
print(json.dumps({k:v for k,v in result.items() if k!='checks'},ensure_ascii=False,indent=2),flush=True)
