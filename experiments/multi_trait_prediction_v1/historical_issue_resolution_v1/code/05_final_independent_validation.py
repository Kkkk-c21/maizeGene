# Independent final checker: no producer/helper imports; direct source reads and Python sorting.
from pathlib import Path
import csv,json,hashlib,sys,math,collections
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'historical_issue_resolution_v1';R=P/'experiments/rag_gene_ranking_v1';K=M/'kernel_development_INM_v1'
def read(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def tr(v):return str(v).lower()=='true'
checks={}
stage1=json.loads((O/'01_quality_validation.json').read_text(encoding='utf-8'));assert stage1['status']=='PASS';checks['stage1_independent_quality']='PASS'
stage2=json.loads((O/'audit/02_validation.json').read_text(encoding='utf-8'));assert stage2['status']=='PASS' and stage2['original_metrics_match'];checks['stage2_rank_metric_reaggregation']='PASS'
fold=read(O/'tables/02_per_fold_candidate_checks.csv');assert len(fold)==200 and all(tr(r['all_test_positive_retained']) and tr(r['all_test_control_retained']) and int(r['duplicate_IDs'])==0 for r in fold)
ka=read(O/'02_kernel_id_audit.csv');ta=read(O/'02_tbn_id_audit.csv');assert len(ka)==62 and len(ta)==120 and sum(tr(x['strict_mapping_accepted']) for x in ka)==60
assert sum(x['label']=='1' and tr(x['strict_mapping_accepted']) for x in ta)==53 and sum(x['label']=='0' and tr(x['strict_mapping_accepted']) for x in ta)==59
for x in ka+ta:assert not tr(x['original_v4_eval_dropped_for_unmapped']) and not tr(x['in_final_novel_candidate_table'])
checks['stage2_counts_and_no_label_drop']='PASS'
ab=read(O/'tables/03_fixed_ablation_comparison.csv');cov=read(O/'03_coverage_bias.csv');head=read(O/'tables/03_diagnostic_Top100_not_production.csv');diagnostic_checks=0
for trait,apath,fpath in [('kernel',R/'rag_gene_ranking_v2/results/A0_A1_all44303.csv',M/'kernel_rag_inm_fusion_v1/results/fusion_main_A50_N50_k60_zero_tied_all25229.csv'),('TBN',M/'tassel_branch_number_RAG_v1/results/TBN_RAG_A0_A1_all44303.csv',M/'tassel_branch_number_RAG_INM_fusion_v1/results/TBN_RAG_INM_fusion_all_common.csv')]:
 a=read(apath);f=read(fpath);byid={r['gene_id_v5']:r for r in a};common={r['gene_id_v5'] for r in f};assert len(byid)==44303 and len(common)==(25229 if trait=='kernel' else 25177)
 for universe,genes in [('all44303',set(byid)),('strict_common',common)]:
  values={}
  for name in ['existing_A1','card_only','no_expression','no_GO','no_domain']:
   def value(g):
    z=byid[g];s=float(z['A1_score'])
    if name=='card_only':return float(z['card_percentile'])
    if name=='no_expression':return s-.1*float(z['expression_component'])
    if name=='no_GO':return s-.2*float(z['GO_percentile'])
    if name=='no_domain':return s-.2*float(z['domain_percentile'])
    return s
   vals={g:value(g) for g in genes};order=sorted(genes,key=lambda g:(-vals[g],g));values[name]=order
   expected_head=[r for r in head if r['trait']==trait and r['universe']==universe and r['diagnostic_scheme']==name];assert {r['gene_id_v5'] for r in expected_head}==set(order[:100])
   for row in expected_head:assert order[int(row['diagnostic_rank'])-1]==row['gene_id_v5'] and abs(float(row['diagnostic_score'])-vals[row['gene_id_v5']])<1e-15
  values['existing_fusion_readonly']=[r['gene_id_v5'] for r in sorted(f,key=lambda z:int(z['fusion_rank']))] if universe=='strict_common' else []
  for row in [x for x in ab if x['trait']==trait and x['universe']==universe]:
   kk=int(row['K']);overlap=len(set(values['existing_A1'][:kk])&set(values[row['scheme']][:kk]));assert overlap==int(row['overlap_with_existing_A1']);diagnostic_checks+=1
  for row in [x for x in cov if x['trait']==trait and x['universe']==universe]:
   field={'GO':'GO_available','InterPro_Pfam':'domain_available','expression':'expression_available' if trait=='kernel' else 'TBN_expression_available'}[row['field']];k=int(row['K']);selected=values[row['ranking']][:k];n=sum(tr(byid[g][field]) for g in selected);back=sum(tr(byid[g][field]) for g in genes)
   assert n==int(row['top_count']) and back==int(row['background_count']) and len(genes)==int(row['background_total']) and math.isclose(n/k,float(row['top_fraction']),abs_tol=1e-15);diagnostic_checks+=1
checks['stage3_ablation_and_coverage_independently_sorted']='PASS';checks['stage3_checks_count']=diagnostic_checks
policy=read(O/'tables/03_missingness_scoring_policy.csv');assert all(r['missing_score'] in ['0.5','NA'] and not tr(r['implicit_constant_zero_penalty']) for r in policy)
checks['stage3_missingness_semantics']='PASS'
diag=read(O/'04_positive_gene_diagnostics.csv');up=read(M/'prediction_failure_audit_v1/positive_gene_diagnostics.csv');assert len(diag)==len(up)==362
for x,y in zip(diag,up):
 for key in y:
  if key in ['gene_id_v5_strict','function_available','expression_available'] and y[key]=='':assert x[key]=='NA'
  else:assert x[key]==y[key]
freq=read(O/'tables/04_cached_Top50_frequency_LR_RA.csv')
for method in ['LR_PU','RA_twohop']:
 z=[r for r in freq if r['method']==method];assert sum(int(r['Top50_repeats']) for r in z)==5000 and all(1<=int(r['Top50_repeats'])<=100 for r in z)
counts=read(O/'tables/04_unique_recovery_summary.csv');assert {r['method']:int(r['independent_positive_Top50']) for r in counts if r['trait']=='kernel'}=={'N':3,'NF':5,'LR_PU':5,'RA_twohop':2}
assert all(r['gene_IDs']=='Zm00001d033859' and int(r['independent_positive_Top50'])==1 for r in counts if r['trait']=='TBN')
assert all(int(r['other_positive_genes'])==56 and int(r['Top50_display_hits'])==0 for r in read(O/'tables/04_TBN_other56_positive_features.csv'))
checks['stage4_saved_diagnostics_and_head_counts']='PASS'
manifest=json.loads((O/'audit/input_hashes_before.json').read_text(encoding='utf-8'));cached=json.loads((O/'audit/04_cache_input_hashes_before.json').read_text(encoding='utf-8'));assert all(sha(p)==h for p,h in {**manifest,**cached}.items());checks['all_monitored_historical_input_hashes_unchanged']='PASS';checks['monitored_files']=len(set(manifest)|set(cached))
result={'status':'PASS','checker':'independentimplementation, directsourceCSV anddifferentPython-sort aggregator; no producerfunctions/failedcleaner','checks':checks,'no_historical_writes':True,'no_new_model_training_or_inference':True,'no_embedding_or_network_rebuild':True,'strict_fusion_metrics_generated':False,'scientific_validation_blocked_remains_blocked':True}
p=O/'audit/final_independent_validation.json'
with p.open('x',encoding='utf-8') as h:json.dump(result,h,ensure_ascii=False,indent=2)
print(json.dumps(result,ensure_ascii=False,indent=2),flush=True)
