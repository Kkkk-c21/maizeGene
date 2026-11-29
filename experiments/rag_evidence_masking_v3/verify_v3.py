"""Independent output checks and explicit held-out reference overlap reconciliation."""
import csv,json,re,time
from pathlib import Path
from hashlib import file_digest
from collections import Counter,defaultdict
import math
O=Path(__file__).resolve().parent;V=O.parent/'rag_multitrait_optimization_v2'
def read(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f)
def write(p,rows):
 rows=list(rows);cols=list(dict.fromkeys(k for r in rows for k in r))
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,cols);w.writeheader();w.writerows(rows)
def main():
 start=time.perf_counter()
 folds=json.loads((V/'frozen_protocol_folds.json').read_text(encoding='utf-8'));tests={g for f in folds for g in f['test']}
 labels=list(read(V.parent/'maize_multitrait_v0_3/gene_trait_functional_labels.csv'))
 refs=defaultdict(set);years={}
 for r in labels:
  for name,pat,prefix in [('doi',r'10\.\d+/[^\s;|,]+','doi:'),('pmid',r'\b\d{5,10}\b','pmid:')]:
   refs[r['trait_id'],r['gene_id_v5']].update(prefix+x.lower() for x in re.findall(pat,r[name]))
 evidence={};count=Counter()
 for r in read(O/'evidence_provenance_audit.csv'):
  count[r['evidence_type']]+=1
  if r['gene_id_v5'] in tests:evidence[r['evidence_id']]=r
 admissions=[];overlap=0
 for r in read(O/'evidence_admission_by_fold.csv'):
  r['label_reference_overlap']='NA';r['source_publication']='NA'
  r['source_reported_year']='NA';r['time_vs_first_functional_discovery']='NA'
  if r['record_scope']=='heldout_gene_evidence':
   e=evidence[r['evidence_id']];pub=e['source_publication'];key=(r['target_trait'],r['gene_id_v5'])
   canonical=pub.lower().replace('pmid:','pmid:') if pub.startswith('PMID:') else 'doi:'+pub.lower() if pub.startswith('10.') else ''
   r['source_publication']=pub
   if canonical:
    r['label_reference_overlap']='YES' if canonical in refs[key] else 'NO_EXACT_MATCH_FOUND_NOT_PROOF_OF_INDEPENDENCE'
   year=re.findall(r'\((19\d{2}|20\d{2})\)',e['evidence_text'])
   if year:r['source_reported_year']=year[-1]
   if r['label_reference_overlap']=='YES':
    overlap+=1;r['admission_status']='NOT_ADMITTED'
    r['admission_reason']='Exact heldout-label original reference matches evidence source; must mask even if text is mechanistic.'
  admissions.append(r)
 write(O/'evidence_admission_by_fold.csv',admissions)
 fields=('group','cohort','space','trait','fold','method')
 rows=list(read(O/'per_fold_metrics.csv'))
 idx={tuple(r[k] for k in fields):r for r in rows};assert len(rows)==len(idx)
 sums=defaultdict(lambda:Counter())
 bounds=list(read(O/'positive_rank_bounds.csv'));seen=set()
 for r in bounds:
  key=tuple(r[k] for k in fields)
  assert (key,r['gene_id_v5']) not in seen;seen.add((key,r['gene_id_v5']))
  assert key in idx
  if r['rank_min']=='NA':continue
  lo,hi=int(r['rank_min']),int(r['rank_max'])
  assert 1<=lo<=hi<=int(idx[key]['candidate_scores'])
  for k in (50,100,500,1000):sums[key][k]+=max(0,min(k,hi)-lo+1)/(hi-lo+1)
 for key,r in idx.items():
  if r['group'] in ('E1','E2','E3','E4','E5'):
   assert r['status']=='NA' and not any(r.get(f'Recall@{k}','') not in ('','NA') for k in (50,100,500,1000))
  elif r['status']=='COMPUTED':
   assert int(r['positive_scored'])<=int(r['test_in_space'])<=int(r['test_n'])
   for k in (50,100,500,1000):
    assert math.isclose(sums[key][k]/int(r['test_n']),float(r[f'Recall@{k}']),rel_tol=1e-11,abs_tol=1e-13)
 for r in read(O/'input_hashes_before.csv'):
  with Path(r['path']).open('rb') as f:assert file_digest(f,'sha256').hexdigest()==r['sha256']
 receipt=json.loads((O/'independent_verification.json').read_text(encoding='utf-8'))
 receipt.update(independent_output_verifier='verify_v3.py',unique_metric_keys=len(idx),positive_rank_records=len(bounds),
   independently_reconciled_expected_hits=True,exact_label_reference_overlap_records=overlap,evidence_counts=dict(count),
   audit_scope='all V2 archived card facts and actual baseline source facts, not a new full literature extraction')
 with Path(__file__).open('rb') as f:receipt['verifier_sha256']=file_digest(f,'sha256').hexdigest()
 (O/'independent_verification.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
 costs=list(read(O/'computational_cost.csv'));costs.append(dict(step='independent_output_verification',seconds=time.perf_counter()-start))
 write(O/'computational_cost.csv',costs)
 report=O/'rag_evidence_masking_report_zh.md'
 report.write_text(report.read_text(encoding='utf-8')+f'\n\n独立输出校验通过。核对{len(idx)}个指标主键、{len(bounds)}条阳性排名区间及所有期望TopK命中。对留出基因逐条证据与已登记标签DOI/PMID比对，发现{overlap}条同源论文重合记录并显式屏蔽。无精确匹配不等于来源独立。未审校发现日期与间接引用链仍为NA。\n',encoding='utf-8')
 print('INDEPENDENT PASS',len(idx),'metrics',len(bounds),'ranks','exact reference overlap',overlap,'evidence',sum(count.values()),flush=True)
if __name__=='__main__':main()
