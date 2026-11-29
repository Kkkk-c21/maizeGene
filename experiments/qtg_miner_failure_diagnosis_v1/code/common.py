"""Small shared readers and unchanged SD score/rank helpers for six diagnostics."""
import csv,json,sys,hashlib,math
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import dijkstra
from scipy.stats import rankdata
O=Path(__file__).resolve().parents[1];P=Path(r'D:\cyq\maizeGene');E=P/'experiments';H=E/'multi_trait_prediction_v1';OLD=E/'qtg_miner_general_function_prediction_v1';MN=E/'maizenetome_function_prediction_reproduction_v1';T=H/'tassel_branch_number_INM_v1';V=E/'maize_multitrait_v0_3';STAGE=H/'kernel_TBN_evidence_weighted_optimization_v1'
CUTS=[('50',50),('100',100),('500',500),('1000',1000)]+[(f'{p}pct',p/100) for p in [1,5,10,20,30]]
INPUTS={}
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def track(p,role='input'):
 p=Path(p);INPUTS[str(p)]={'path':str(p),'role':role,'bytes':p.stat().st_size,'sha256':sha(p)};return p
def read(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(name,rows):
 rows=list(rows);cols=list(dict.fromkeys(k for r in rows for k in r))
 with (O/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,cols);w.writeheader()
  for r in rows:w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else 'NA' if v is None else v for k,v in r.items()})
def js(name,x):(O/name).write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def load(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def native_labels():
 with track(T/'inputs/tbn-traingene-57pos+63neg.txt','author labels').open(encoding='utf-8-sig') as f:return {r[1]:int(r[0]) for r in csv.reader(f,delimiter='\t')}
class Engine:
 def __init__(self,layer='low'):
  self.layer=layer;self.mapping=load(track(MN/'cache/strict_identity.json','strict v4-v5 mapping'))['v4_to_v5'];self.reverse={v:k for k,v in self.mapping.items()}
  if layer=='low':
   base=H/'kernel_development_INM_v1/candidate_ranking_20261125_v1/cache'
   self.nodes=np.array(track(base/'node_order.txt','lowconf node order').read_text(encoding='utf-8-sig').splitlines());self.graph=sparse.load_npz(track(base/'full_binary_undirected_no_selfloops.npz','lowconf full topology')).tocsr()
  else:
   p=track(MN/'cache/slimio_highconf.npz','original highconf edge cache');z=np.load(p,allow_pickle=False);self.nodes=z['nodes'].astype(str)
   cache=O/'cache/high_binary.npz'
   if cache.exists():self.graph=sparse.load_npz(cache).tocsr()
   else:
    u=z['u'];v=z['v'];self.graph=sparse.coo_matrix((np.ones(2*len(u),np.uint8),(np.r_[u,v],np.r_[v,u])),shape=(len(self.nodes),len(self.nodes))).tocsr();self.graph.data[:]=1;self.graph.setdiag(0);self.graph.eliminate_zeros();sparse.save_npz(cache,self.graph)
  self.index={g:i for i,g in enumerate(self.nodes)};self.degree=np.diff(self.graph.indptr);self.cache={}
 def distance(self,g):
  if g not in self.index:return None
  if g not in self.cache:
   old=OLD/'cache'/f'distance_{g}.npy';p=O/'cache'/f'{self.layer}_distance_{g}.npy'
   if self.layer=='low' and old.exists():a=np.load(old,allow_pickle=False)
   elif p.exists():a=np.load(p,allow_pickle=False)
   else:
    a=dijkstra(self.graph,directed=False,unweighted=True,indices=self.index[g],limit=2);a=np.where(np.isfinite(a),a,3).astype(np.uint8);np.save(p,a)
   assert a.shape==(len(self.nodes),) and a[self.index[g]]==0;self.cache[g]=a
  return self.cache[g]
 def score(self,seeds):
  covered=sorted(set(seeds)&self.index.keys())
  if not covered:return None
  d=np.stack([self.distance(g) for g in covered]);n1=(d==1).sum(axis=0);n2=(d==2).sum(axis=0)
  return {'N1':n1,'N2':n2,'q':100*n1+n2,'covered':covered,'requested':sorted(set(seeds))}
 def project(self,score,ids,namespace='v5'):
  native=[self.reverse.get(g) for g in ids] if namespace=='v5' else ids;ix=np.array([self.index.get(g,-1) for g in native]);mask=ix>=0
  q=np.full(len(ids),-1,dtype=np.int32);a=q.copy();b=q.copy();q[mask]=score['q'][ix[mask]];a[mask]=score['N1'][ix[mask]];b[mask]=score['N2'][ix[mask]]
  return q,a,b,ix

def metrics(ids,q,test,den=None,rank_zero=False):
 ids=np.asarray(ids);q=np.asarray(q);den=len(test) if den is None else den;ix={g:i for i,g in enumerate(ids)}
 assert len(ix)==len(ids) and len(set(test))==len(test) and den>=len(test)
 keep=q>=0 if rank_zero else q>0;values=np.sort(q[keep]);n=len(ids);m=len(values);rows=[];hits={k:0. for k,v in CUTS};sure={k:0 for k,v in CUTS};may={k:0 for k,v in CUTS};rr=0
 harmonic=np.r_[0.,np.cumsum(1/np.arange(1,m+1))]
 for g in test:
  i=ix.get(g);val=None if i is None or q[i]<0 else int(q[i]);lo=hi=None
  if i is not None and keep[i]:lo=m-int(np.searchsorted(values,q[i],side='right'))+1;hi=m-int(np.searchsorted(values,q[i],side='left'));rr+=(harmonic[hi]-harmonic[lo-1])/(hi-lo+1)
  row={'gene':g,'score':None if val is None else val/100,'rank_min':lo,'rank_max':hi,'tie_count':None if lo is None else hi-lo+1,'strictly_greater':None if lo is None else lo-1,'rank_percentile_min':None if lo is None else lo/n,'rank_percentile_max':None if hi is None else hi/n}
  for label,k in CUTS:
   budget=max(1,math.floor(k*n)) if isinstance(k,float) else k;prob=0. if lo is None else min(1.,max(0.,(budget-lo+1)/(hi-lo+1)))
   hits[label]+=prob;sure[label]+=lo is not None and hi<=budget;may[label]+=lo is not None and lo<=budget;row['expected_hit@'+label]=prob
  rows.append(row)
 present=sum(g in ix for g in test);supported=sum(g in ix and q[ix[g]]>0 for g in test);covered=sum(g in ix and q[ix[g]]>=0 for g in test)
 out={'candidate_count':n,'rankable_count':m,'positive_score_candidates':int((q>0).sum()),'covered_candidates':int((q>=0).sum()),'test_denominator':den,'test_in_space':present,'test_covered':covered,'test_supported':supported,'candidate_recall':supported/den if den else None,'coverage_upper_bound':covered/den if den else None,'MRR':rr/den if den else None}
 for label,k in CUTS:
  budget=max(1,math.floor(k*n)) if isinstance(k,float) else k;actual=min(budget,m);random=actual/n*present/den if n and den else 0.
  out['Recall@'+label]=hits[label]/den if den else None;out['definite@'+label]=sure[label];out['possible@'+label]=may[label];out['random@'+label]=random;out['enrichment@'+label]=(hits[label]/den/random) if random and den else None
 return out,rows

def old_folds():
 f=load(track(E/'rag_multitrait_optimization_v2/frozen_protocol_folds.json','frozen174 folds'))
 meta=read(track(OLD/'per_fold_metrics.csv','existing121 fold metrics'));valid={(r['cohort'],r['trait'],r['fold']) for r in meta if r['status']=='COMPUTED' and r['space']=='full_v5'}
 return f,valid
def fold_score(f):
 key=hashlib.sha256(json.dumps(f,sort_keys=True).encode()).hexdigest()[:20];p=track(OLD/'cache'/f'fold_{key}.npz','saved SD fold vector');z=np.load(p,allow_pickle=False)
 return {'N1':z['N1'],'N2':z['N2'],'q':z['q'],'covered':z['seeds'].tolist(),'requested':z['seeds'].tolist()}
