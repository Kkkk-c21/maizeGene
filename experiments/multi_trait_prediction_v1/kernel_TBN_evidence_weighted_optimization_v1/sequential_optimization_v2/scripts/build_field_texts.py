from __future__ import annotations
import json,traceback
from pathlib import Path
import pandas as pd
ROOT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1\sequential_optimization_v2')
SRC=ROOT/'inputs'/'embedding_texts_common25289_eval_scope.jsonl'; OUT=ROOT/'inputs'/'field_texts_common25289.jsonl'
FIELDS=['function_description','GO_terms','expression_records']
def clean(x):
 if x is None:return ''
 if isinstance(x,list):return '; '.join(' '.join(str(z).split()) for z in x if str(z).strip())
 return ' '.join(str(x).split())
def main():
 if OUT.exists():raise FileExistsError(OUT)
 ids=set(); cov={k:0 for k in FIELDS}; n=0
 with SRC.open(encoding='utf-8') as inp,OUT.open('x',encoding='utf-8') as out:
  for line in inp:
   r=json.loads(line); gid=r['gene_id_v5']
   if gid in ids:raise ValueError('duplicate '+gid)
   ids.add(gid); row={'gene_id_v5':gid}
   for k in FIELDS:
    val=clean(r.get(k));row[k]=val;row[k+'_present']=bool(val);cov[k]+=bool(val)
   out.write(json.dumps(row,ensure_ascii=False)+'\n');n+=1
 rows=[{'field':k,'covered_genes':v,'total_genes':n,'coverage_fraction':v/n,'missing_genes':n-v} for k,v in cov.items()]
 pd.DataFrame(rows).to_csv(ROOT/'results'/'field_coverage.csv',index=False,encoding='utf-8-sig')
 print({'rows':n,'unique_ids':len(ids),'coverage':cov,'output_bytes':OUT.stat().st_size})
if __name__=='__main__':
 try:main()
 except Exception:traceback.print_exc();raise
