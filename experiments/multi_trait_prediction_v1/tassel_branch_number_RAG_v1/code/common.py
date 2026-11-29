from pathlib import Path
import sys,json,hashlib,ast,re
import numpy as np,pandas as pd
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';K=M/'kernel_development_INM_v1';R=P/'experiments/rag_gene_ranking_v1'
def put(p,s):
 p.parent.mkdir(parents=True,exist_ok=True);b=s if isinstance(s,bytes) else s.encode('utf-8')
 if p.exists():
  if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
 else:
  with p.open('xb') as h:h.write(b)
def clean(x):
 if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
 if isinstance(x,(list,tuple,np.ndarray)):return [clean(v) for v in x]
 if isinstance(x,np.generic):x=x.item()
 if isinstance(x,float) and not np.isfinite(x):return None
 return x
def js(p,x):put(p,json.dumps(clean(x),ensure_ascii=False,indent=2,allow_nan=False))
def csv(p,x):put(p,x.to_csv(index=False,float_format='%.17g'))
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def card_reader():
 t=ast.parse((R/'corrected_identity_v1/code/rag_gene_ranking_v1_run.py').read_text(encoding='utf-8-sig'));n={'json':json}
 exec(compile(ast.Module(body=[x for x in t.body if isinstance(x,ast.FunctionDef) and x.name=='existing_documents'],type_ignores=[]),'existing_card_reader','exec'),n)
 return n['existing_documents'](Path(r'D:\cyq\1\plant-kg-audit-baseline-20260812\PlantKG-data\maizegdb\embeddings\graphrag_index.json'))
