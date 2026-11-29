import os,sys,json,csv,pickle,time,shutil
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='4';os.environ['OMP_NUM_THREADS']='4';sys.dont_write_bytecode=True
import numpy as np
from scipy import sparse
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';S=M/'kernel_TBN_evidence_weighted_optimization_v1';O=S/'ranking_optimization_v1';OLD=S/'execution_20261127_v1';G=M/'GO_functional_ranking_full_v1';K=M/'kernel_development_INM_v1/candidate_ranking_20261125_v1'
def rd(p):return list(csv.DictReader(Path(p).open(encoding='utf-8-sig',newline='')))
def js(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
assert (O/'config/predeclared_protocol.json').exists(),'Freeze settings first'
assert not (O/'audit/network_complete.json').exists(),'Do not repeat completed PPR calculations'
nodes=(K/'cache/node_order.txt').read_text().splitlines();ni={g:i for i,g in enumerate(nodes)};A=sparse.load_npz(K/'cache/full_binary_undirected_no_selfloops.npz');degree=np.asarray(A.sum(axis=1)).ravel();inv=np.divide(1.,degree,out=np.zeros_like(degree),where=degree>0);PT=(sparse.diags(inv)@A).T.tocsr();dangling=degree==0
folds=json.loads((G/'config/fixed_splits_with_mapping.json').read_text());pool=json.loads((OLD/'config/pools.json').read_text());b=pickle.load((G/'cache/base.pkl').open('rb'));identity=rd(M/'GO_A2_INM_fusion_validation_v1/audit/strict_common_identity.csv');rev={r['gene_id_v5']:r['gene_id_original'] for r in identity};oldgenes={t:sorted({r['original_gene_id'] for r in b['registry'] if r['trait']==t}) for t in ['kernel','TBN']};newgenes={t:sorted({rev[g] for g in pool[t]}-set(oldgenes[t])) for t in ['kernel','TBN']};assert [len(newgenes[t]) for t in ['kernel','TBN']]==[3,8]
assert not any(degree[ni[g]]==0 for gs in oldgenes.values() for g in gs);assert not any(degree[ni[g]]==0 for gs in newgenes.values() for g in gs)
def ppr(S):
 X=S.copy();start=time.time()
 for it in range(1,201):
  new=.85*PT.dot(X)+.15*S
  if dangling.any():new+=.85*S*X[dangling].sum(axis=0)
  delta=np.abs(new-X).sum(axis=0);X=new
  if delta.max()<1e-9:
   assert np.isfinite(X).all() and (X>=0).all() and np.allclose(X.sum(axis=0),1,atol=1e-9);assert not X[dangling].any()
   return X,dict(iterations=it,L1_delta_max=float(delta.max()),seconds=time.time()-start,personalization_on_isolates=0)
 raise RuntimeError('Fixed PPR failed to converge in200 iterations; do not change alpha/tolerance')
def aggregate_extra(t):
 path=O/f'cache/{t}_extra_functional_PPR.npy'
 if path.exists():return np.load(path)
 seeds=np.zeros((len(nodes),1));seeds[[ni[g] for g in newgenes[t]],0]=1/len(newgenes[t]);z,diag=ppr(seeds);np.save(path,z[:,0]);js(O/f'logs/{t}_extra_PPR.json',diag);return z[:,0]
status=[]
for t in ['kernel','TBN']:
 try:
  extra=aggregate_extra(t)
  if t=='kernel':
   sourcefolds=json.loads((K/'validation/splits_100.json').read_text());assert all(set(f['train_original_ids'])==set(sourcefolds[f['repeat']-1]['train_ids']) for f in folds if f['trait']==t)
   old=np.column_stack([np.load(K/f'scores/ppr_batch_{j:02d}.npz')['scores'] for j in range(10)])
   assert old.shape==(30966,100);new=(45*old+3*extra[:,None])/48
  else:
   # Only57 single-reference columns are new; every100 split is an exact linear combination.
   parts=[]
   for start in range(0,len(oldgenes[t]),10):
    path=O/f'cache/TBN_old_reference_basis_{start//10:02d}.npy';batch=oldgenes[t][start:start+10]
    if path.exists():z=np.load(path)
    else:
     seed=np.zeros((len(nodes),len(batch)));seed[[ni[g] for g in batch],np.arange(len(batch))]=1;z,diag=ppr(seed);np.save(path,z);js(O/f'logs/TBN_basis_{start//10:02d}.json',dict(**diag,original_seed_ids=batch));print('PPR_BASIS',start+len(batch),'of57',flush=True)
    parts.append(z)
   basis=np.column_stack(parts);assert basis.shape==(30966,57);col={g:i for i,g in enumerate(oldgenes[t])};old=np.zeros((30966,100));new=old.copy()
   for f in [f for f in folds if f['trait']==t]:
    j=f['repeat']-1;train=f['train_original_ids'];old[:,j]=basis[:,[col[g] for g in train]].mean(axis=1);new[:,j]=(len(train)*old[:,j]+8*extra)/(len(train)+8)
   js(O/'config/TBN_PPR_basis_columns.json',oldgenes[t])
  # Independently test the fixed point residual for every reconstructed M1U fold.
  residuals=[]
  for start in range(0,100,10):
   fs=[f for f in folds if f['trait']==t][start:start+10];seed=np.zeros((len(nodes),len(fs)))
   for j,f in enumerate(fs):
    ss=sorted(set(f['train_original_ids'])|set(newgenes[t]));assert not set(ss)&set(f['test_original_ids']);seed[[ni[g] for g in ss],j]=1/len(ss)
   z=new[:,start:start+len(fs)];res=np.abs(z-(.85*PT@z+.15*seed)).sum(axis=0);assert res.max()<1e-9;residuals.extend(res.tolist())
  np.save(O/f'cache/{t}_M0_PPR_all_nodes_100rounds.npy',old);np.save(O/f'cache/{t}_M1U_PPR_all_nodes_100rounds.npy',new);js(O/f'audit/{t}_PPR_reconstruction.json',dict(status='PASS',old_original_seed_count=45 if t=='kernel' else 46,new_functional_count=len(newgenes[t]),folds=100,max_fixed_point_L1_residual=max(residuals),kernel_historical_PPR_reused=t=='kernel',no_isolate_seed_mass=True))
  # All-seed exploration reuses old/basis averaging, no separate propagation.
  if t=='TBN':full=(57*basis.mean(axis=1)+8*extra)/65
  else:
   # Existing old all62 PPR cache may be absent; one new vector required for a distinct final seed set.
   ss=np.zeros((len(nodes),1));ss[[ni[g] for g in oldgenes[t]+newgenes[t]],0]=1/(len(oldgenes[t])+len(newgenes[t]));z,diag=ppr(ss);full=z[:,0];js(O/'logs/kernel_full65_PPR.json',diag)
  np.save(O/f'cache/{t}_M1U_PPR_all_seed.npy',full);status.append(dict(trait=t,status='COMPLETE'))
 except Exception as e:
  status.append(dict(trait=t,status='BLOCKED',error=repr(e)));print('NETWORK_SUBTASK_BLOCKED',t,repr(e),flush=True)
np.save(O/'cache/network_degree.npy',degree);shutil.copyfile(__file__,O/'code/ranking_opt_network.py');js(O/'audit/network_complete.json',dict(status=status,graph_nodes=len(nodes),graph_edges=A.nnz//2,isolated_nodes=int(dangling.sum()),same_fixed_parameters=True));print('NETWORK_COMPLETE',status,flush=True)
