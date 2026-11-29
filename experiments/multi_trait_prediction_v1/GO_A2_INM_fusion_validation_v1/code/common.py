import os
os.environ['OPENBLAS_NUM_THREADS']='4';os.environ['OMP_NUM_THREADS']='4'
from pathlib import Path
import sys,csv,json,pickle,math,hashlib,gzip,ast
from io import StringIO
import numpy as np
from scipy import sparse
from scipy.stats import rankdata
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'GO_A2_INM_fusion_validation_v1';G=M/'GO_functional_ranking_full_v1';I=M/'independent_benchmark_preparation_v1';K=M/'kernel_development_INM_v1';T=M/'tassel_branch_number_INM_v1'
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def put(p,b):
 p=Path(p);b=b.encode('utf-8') if isinstance(b,str) else b;p.parent.mkdir(parents=True,exist_ok=True)
 if p.exists():
  if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
 else:p.write_bytes(b)
def js(p,a):put(p,json.dumps(a,ensure_ascii=False,indent=2,allow_nan=False))
def cw(p,a):
 a=list(a);s=StringIO(newline='');w=csv.DictWriter(s,fieldnames=list(a[0]));w.writeheader();w.writerows(a);put(p,s.getvalue())
def load(p):
 with Path(p).open('rb') as f:return pickle.load(f)
def dump(p,a):put(p,pickle.dumps(a,protocol=4))
def avg_rank(v):return rankdata(-np.asarray(v),method='average')
def rrf(a,b):return .5/(60+avg_rank(a))+.5/(60+avg_rank(b))
# Reuse exactly the previously asserted pure tie-metric function, never execute any old pipeline.
st=ast.parse((G/'code/common.py').read_text(encoding='utf-8-sig'));metricdef=next(x for x in st.body if isinstance(x,ast.FunctionDef) and x.name=='metrics');scope={'np':np};exec(compile(ast.Module(body=[metricdef],type_ignores=[]),'audited_GO_metrics','exec'),scope);metrics=scope['metrics']
KS=[20,50,100,500,1000];METHODS=['A1','A2','GO-E','INM','A1+INM','A2+INM']
