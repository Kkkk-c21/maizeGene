# Independentaudit: noimport ofproducer oritshelpers, ownCSV/Decimal aggregation.
from pathlib import Path
import csv,json,hashlib,math,sys
from decimal import Decimal
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'historical_issue_resolution_v1'
def rows(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def sha(p):
 d=hashlib.sha256()
 with Path(p).open('rb') as h:
  for b in iter(lambda:h.read(4194304),b''):d.update(b)
 return d.hexdigest()
clean=rows(O/'01_cleaned_summary.csv');assert len({r['record_id'] for r in clean})==len(clean)
for r in clean:
 if r['evaluation_status']=='EVALUATED':
  v=Decimal(r['value']);assert v.is_finite()
  if r['unit']=='count':assert v>=0 and v==v.to_integral_value()
 else:assert r['value']=='NA' and r['evaluation_status'] in ['NA','BLOCKED','FAILED']
tri=rows(M/'project_review_20261126/trait_model_comparison.csv');matched=0
for r in clean:
 if r['source_file'].endswith('trait_model_comparison.csv'):
  tokens=dict(t.split('=',1) for t in r['source_key'].split(';'));src=tri[int(tokens['row'])-1][tokens['field']]
  if src:assert Decimal(src)==Decimal(r['value']);matched+=1
  else:assert r['value']=='NA'
# Check numericalmodelmetrics againsttheupstreammetricfiles, not justthelatercomparisonCSV.
upchecks=0
for r in tri:
 path=Path(r['source_result']);available=[k for k in r if k.startswith(('Recall@','AP_')) and r[k]!='']
 if available:
  raw=rows(path);modelrow=next(z for z in raw if z.get('method') in [r['algorithm'],r['algorithm'].removeprefix('v4_')])
  for key in available:
   skey=key
   if key.startswith('AP_') and key not in modelrow:skey=key.replace('AP_','AP_known_positive_retrieval_')
   assert math.isclose(float(r[key]),float(modelrow[skey]),rel_tol=1e-12,abs_tol=1e-15);upchecks+=1
 elif r['labeled_ROC_AUC_mean']:
  with path.open(encoding='utf-8-sig',newline='') as h:
   table=list(csv.reader(h));col=next(i for i in range(len(table[0])) if table[0][i]=='ROC_AUC' and table[1][i]=='mean');z=next(z for z in table[3:] if z[0]==r['algorithm']);assert math.isclose(float(z[col]),float(r['labeled_ROC_AUC_mean']),rel_tol=1e-12);upchecks+=1
func=rows(O/'tables/01_function_metrics_corrected.csv');rawrank=rows(M/'prediction_failure_audit_v1/tables/heldout_rank_and_support_diagnostics.csv')
for r in func:
 if r['method'] in ['RA_twohop','SD_author','LR_L2']:assert r['positive_function_score_appearances']=='NA' and r['function_metric_status']=='NA'
 else:
  sub=[z for z in rawrank if z['trait']==r['trait'] and z['method']==r['method'] and z['hit_display_50']==r['Top50_hit']];calc=sum(z.get('function_score','').strip() not in ['','NA','nan'] and float(z['function_score'])>0 for z in sub);assert int(r['positive_function_score_appearances'])==calc
height=rows(O/'tables/01_plant_height_evidence_corrected.csv');old=rows(M/'plant_height_data_preparation_v1/plant_height_label_inventory.csv');assert len(height)==len(old)==4469
assert sum(bool(r.get('reported_QTL_interval','').strip()) for r in old)==112 and sum(r.get('reported_QTL_interval','').strip()=='-' for r in old)==112
assert all(r['QTL_interval_start']=='NA' and r['QTL_interval_end']=='NA' for r in height)
zeros=[r for r in clean if r['evaluation_status']=='EVALUATED' and Decimal(r['value'])==0];assert any(r['metric']=='verified_QTL_intervals' for r in zeros)
ks=json.loads((M/'kernel_development_INM_v1/candidate_ranking_20261125_v1/validation/splits_100.json').read_text(encoding='utf-8'));ts=json.loads((M/'tassel_branch_number_INM_v1/validation/splits_100.json').read_text(encoding='utf-8'));assert len(ks)==len(ts)==100 and all(len(s['test_ids'])==17 for s in ks) and all(len(s['test_positive_ids'])==11 for s in ts)
hashes=json.loads((O/'audit/input_hashes_before.json').read_text(encoding='utf-8'));assert all(sha(p)==h for p,h in hashes.items())
result={'status':'PASS','independent_validator':'separateimplementation,notproducerfunctions,notoldfailedscript','summary_rows':len(clean),'original_numeric_values_preserved':matched,'upstream_model_metric_checks':upchecks,'real_zero_rows_retained':len(zeros),'missing_blocked_failed_never_zero':True,'functional_counts_independently_reaggregated':True,'QTL_raw_nonempty':112,'QTL_placeholders':112,'verified_QTL_intervals':0,'original_test_counts_unchanged':{'kernel':17,'TBN':11,'repeats':100},'input_hashes_unchanged':True,'checked_inputs':len(hashes),'historical_failed_script_rerun':False}
p=O/'01_quality_validation.json'
with p.open('x',encoding='utf-8') as h:json.dump(result,h,ensure_ascii=False,indent=2)
print(json.dumps(result,ensure_ascii=False,indent=2),flush=True)
