from pathlib import Path
import sys,csv,json,hashlib,pickle,math,gzip
from io import StringIO
import numpy as np
from scipy import sparse
from scipy.stats import rankdata
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'GO_functional_ranking_full_v1';I=M/'independent_benchmark_preparation_v1';D=Path(r'D:\cyq\1\plant-kg-audit-baseline-20260812\PlantKG-data')
BRANCHES={'BP':'biological_process','MF':'molecular_function','CC':'cellular_component'}
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def put(p,b):
 p=Path(p);b=b.encode('utf-8') if isinstance(b,str) else b;p.parent.mkdir(parents=True,exist_ok=True)
 if p.exists():
  if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
 else:p.write_bytes(b)
def js(p,a):put(p,json.dumps(a,ensure_ascii=False,indent=2,allow_nan=False))
def cw(p,a):
 a=list(a);s=StringIO(newline='');w=csv.DictWriter(s,fieldnames=list(a[0]));w.writeheader();w.writerows(a);put(p,s.getvalue())
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def dump(p,a):put(p,pickle.dumps(a,protocol=4))
def load(p):
 with Path(p).open('rb') as f:return pickle.load(f)
def avg_rank(scores):return rankdata(-np.asarray(scores),method='average')
def rr(scores,k=60):
 z=np.asarray(scores);return np.where(z>0,1/(k+avg_rank(z)),0.)
def metrics(scores,test_local,ks=(20,50,100,500,1000)):
 z=np.asarray(scores,dtype=np.float64);n=len(z);t=np.asarray(test_local,dtype=int);assert len(set(t))==len(t)>0
 order=np.argsort(-z,kind='stable');sz=z[order];starts=np.r_[0,np.flatnonzero(sz[1:]!=sz[:-1])+1];ends=np.r_[starts[1:],n];sizes=ends-starts
 group=np.empty(n,dtype=np.int32);group[order]=np.repeat(np.arange(len(starts)),sizes);g=group[t];lo=starts[g]+1;hi=ends[g]
 probs=np.clip((np.asarray(ks)[:,None]-starts[g][None,:])/sizes[g][None,:],0.,1.)
 y=np.zeros(n,dtype=np.int32);y[t]=1;r=np.add.reduceat(y[order],starts);preceding=np.r_[0,np.cumsum(r)[:-1]];h=np.r_[0.,np.cumsum(1/np.arange(1,n+1,dtype=float))]
 ap=0.;grouped=0.
 for b,m,q,hits in zip(starts,sizes,r,preceding):
  if q==0:continue
  if m==1:contrib=(hits+1)/(b+1)
  else:
   slope=(q-1)/(m-1);contrib=q/m*((hits+1-slope*(b+1))*(h[b+m]-h[b])+slope*m)
  ap+=contrib;grouped+=q*(hits+q)/(b+m)
 return {'recalls':probs.sum(axis=1)/len(t),'expected_hits':probs.sum(axis=1),'AP':ap/len(t),'AP_threshold_grouped':grouped/len(t),'hit_probs':probs,'rank_min':lo,'rank_max':hi,'rank_mid':(lo+hi)/2}
