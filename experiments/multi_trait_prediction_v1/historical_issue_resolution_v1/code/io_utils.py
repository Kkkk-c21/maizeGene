from pathlib import Path
import csv,json,sys,hashlib,math
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';K=M/'kernel_development_INM_v1';R=P/'experiments/rag_gene_ranking_v1';O=M/'historical_issue_resolution_v1'
def read(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(p,rows,fields=None):
 rows=list(rows);fields=fields or (list(rows[0]) if rows else []);from io import StringIO
 s=StringIO(newline='');w=csv.DictWriter(s,fieldnames=fields,extrasaction='raise');w.writeheader();w.writerows(rows);put(p,s.getvalue())
def put(p,s):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);b=s if isinstance(s,bytes) else s.encode('utf-8')
 if p.exists():
  if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
 else:
  with p.open('xb') as f:f.write(b)
def js(p,x):put(p,json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False))
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def truth(v):return str(v).lower()=='true'
