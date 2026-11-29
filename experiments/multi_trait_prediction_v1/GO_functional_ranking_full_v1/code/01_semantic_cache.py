import os
os.environ['OPENBLAS_NUM_THREADS']='4';os.environ['OMP_NUM_THREADS']='4'
from common import *
import gc,time,itertools
base=load(O/'cache/base.pkl');genes=base['genes'];refs=base['refids'];gidx={g:i for i,g in enumerate(genes)};refrows=[gidx[g] for g in refs];checks=[]
# Exact expected AP/Recall under ties, compared to enumeration of all5! orders.
toy=metrics(np.ones(5),[0,2],ks=(1,2,3));brute=[]
for order in itertools.permutations(range(5)):
 y=np.array([i in {0,2} for i in order]);brute.append(float((np.cumsum(y)/(np.arange(5)+1))[y].sum()/2))
assert np.isclose(toy['AP'],np.mean(brute),atol=1e-12) and np.allclose(toy['recalls'],[.2,.4,.6]);checks.append({'assertion':'tieAP_5factorial_enumeration_and_expectedRecall','status':'PASS'})
for branch in BRANCHES:
 start=time.time();data=load(O/f'cache/{branch}_metadata.pkl');A=sparse.load_npz(O/f'cache/{branch}_terminal.npz');n=len(data['terms']);rterms=sorted({t for i in refrows for t in data['terminal'][i]});rcol={t:j for j,t in enumerate(rterms)};u=len(rterms)
 est=4*(n*u+44303*u+44303*113*3);assert est<=536870912,f'{branch} estimated temp {est} exceeds fixed512MiB cap'
 print('CACHE_START',branch,'terms',n,'needed_ref_terms',u,'temp_est_MB',round(est/1e6),flush=True)
 ar=[];ac=[]
 for i,anc in enumerate(data['ancestors']):ar.extend([i]*len(anc));ac.extend(anc)
 inv=sparse.csc_matrix((np.ones(len(ar),np.uint8),(ar,ac)),shape=(n,n));S=np.zeros((n,u),np.float32)
 for j,b in enumerate(rterms):
  for p in sorted(data['ancestors'][b],key=lambda x:data['IC'][x]):S[inv.indices[inv.indptr[p]:inv.indptr[p+1]],j]=data['IC'][p]
 # Independent set-intersection checks against the cached Resnik algorithm.
 rng=np.random.default_rng(20261126)
 for _ in range(30):
  a=int(rng.integers(n));j=int(rng.integers(u));b=rterms[j];v=max((data['IC'][p] for p in data['ancestors'][a]&data['ancestors'][b]),default=0.)
  assert np.isclose(S[a,j],v,rtol=1e-6,atol=1e-7)
 nz=np.flatnonzero(np.diff(A.indptr));starts=A.indptr[nz];R=np.zeros((44303,u),np.float32)
 for j in range(u):R[nz,j]=np.maximum.reduceat(S[A.indices,j],starts)
 Q=np.zeros((u,len(refs)),np.float32);usable=[]
 for j,i in enumerate(refrows):
  ts=data['terminal'][i];usable.append(bool(ts))
  if ts:Q[[rcol[t] for t in ts],j]=1/len(ts)
 sim=R@Q;counts=np.maximum(data['gene_annotation_count'],1)
 for j,i in enumerate(refrows):
  ts=data['terminal'][i]
  if ts:sim[:,j]+=(A@S[:,[rcol[t] for t in ts]].max(axis=1))/counts
 sim*=.5
 for j,i in enumerate(refrows):
  ts=data['terminal'][i]
  if ts:
   assert np.isclose(sim[i,j],np.mean(data['IC'][ts]),rtol=2e-6,atol=2e-6)
 # Gene-pair BMA brute force on a few annotation-bearing pairs.
 for j in range(0,len(refs),17):
  b=data['terminal'][refrows[j]]
  if not b:continue
  for i in [refrows[j],int(nz[len(nz)//3])]:
   a=data['terminal'][i]
   if not a:continue
   pair=np.array([[max((data['IC'][p] for p in data['ancestors'][x]&data['ancestors'][y]),default=0.) for y in b] for x in a])
   brute=.5*(pair.max(axis=1).mean()+pair.max(axis=0).mean());assert np.isclose(sim[i,j],brute,rtol=3e-6,atol=3e-6)
 assert sim.shape==(44303,113) and np.isfinite(sim).all() and np.all(sim>=0)
 np.save(O/f'cache/{branch}_gene_to_reference_BMA.npy',sim,allow_pickle=False);np.save(O/f'cache/{branch}_needed_term_Resnik.npy',S,allow_pickle=False);dump(O/f'cache/{branch}_semantic_index.pkl',{'reference_terms':rterms,'reference_term_columns':rcol,'reference_genes':refs,'reference_branch_available':usable})
 checks.append({'assertion':branch+'_MICA_set_intersection_30checks_selfBMA_and_bruteforce_geneBMA','status':'PASS','temporary_estimated_bytes':est,'seconds':round(time.time()-start,3),'reference_terms':u})
 print('CACHE_OK',branch,'seconds',round(time.time()-start,2),flush=True)
 del R,Q,sim,S,A,data,inv;gc.collect()
js(O/'audit/algorithm_correctness_assertions.json',{'status':'PASS','checks':checks,'no_44303_square_matrix':True,'CPU_threads':4});print('ALL_ASSERTIONS_PASSED',flush=True)
