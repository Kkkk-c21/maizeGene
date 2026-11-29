from __future__ import annotations
import hashlib, json, traceback
from pathlib import Path
import numpy as np, pandas as pd

ROOT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1')
OUT=ROOT/'overnight_optimization_v1'
ORDER=ROOT/'execution_20261127_v1'/'rankings'/'common_gene_identity_order.csv'
SPLITS=ROOT/'execution_20261127_v1'/'config'/'historical_splits_unchanged.json'
KERNEL_DIR=ROOT/'execution_20261127_v1'/'rankings'
TBN_DIR=ROOT/'weak_seed_execution_20261127_v2'/'rankings'
TOPKS=(50,100,500,1000); SALT='MaizeGene-overnight-fixed-budget-v1'

def tie_key(trait,repeat,route,gid):
 return hashlib.sha256(f'{SALT}|{trait}|{repeat}|{route}|{gid}'.encode()).hexdigest()

def order_ids(ids,scores,trait,repeat,route):
 return sorted(range(len(ids)),key=lambda i:(-float(scores[i]),tie_key(trait,repeat,route,ids[i])))

def balanced_union(ids,a_order,n_order,k):
 chosen=[]; seen=set(); qa=k//2; qn=k-qa
 for order,q in ((a_order,qa),(n_order,qn)):
  for ix in order[:q]:
   g=ids[ix]
   if g not in seen: seen.add(g); chosen.append(g)
 pointers=[qa,qn]; orders=[a_order,n_order]; turn=0
 while len(chosen)<k:
  route=turn%2; turn+=1
  order=orders[route]
  while pointers[route]<len(order) and ids[order[pointers[route]]] in seen: pointers[route]+=1
  if pointers[route]>=len(order):
   other=1-route
   while pointers[other]<len(orders[other]) and ids[orders[other][pointers[other]]] in seen: pointers[other]+=1
   if pointers[other]>=len(orders[other]): break
   route=other; order=orders[route]
  ix=order[pointers[route]]; pointers[route]+=1; g=ids[ix]
  if g not in seen: seen.add(g); chosen.append(g)
 return chosen[:k]

def main():
 ids_df=pd.read_csv(ORDER,dtype=str).reset_index(drop=True); full_ids=ids_df.gene_id_v5.tolist()
 splits=json.loads(SPLITS.read_text(encoding='utf-8')); rows=[]; top_rows=[]
 for sp in splits:
  trait=sp['trait']; rep=int(sp['repeat']); fn=(KERNEL_DIR/f'kernel_{rep:03d}_complete_common_scores.npz') if trait=='kernel' else (TBN_DIR/f'TBN_{rep:03d}_complete_common_scores.npz')
  z=np.load(fn,allow_pickle=False); ci=z['candidate_common_indices'].astype(int); ids=[full_ids[i] for i in ci]
  if trait=='kernel': pfx='M1U_diagnostic';
  else: pfx='M1U'
  a=np.asarray(z[pfx+'_A2'],float); n=np.asarray(z[pfx+'_INM'],float); rrf=np.asarray(z[pfx+'_Fusion'],float)
  if not (len(ids)==len(a)==len(n)==len(rrf)): raise ValueError(f'length mismatch {trait} {rep}')
  pos=set(sp['test_v5']); mapped=len(pos); pos=pos.intersection(ids); denom=len(pos)
  ao=order_ids(ids,a,trait,rep,'A2'); no=order_ids(ids,n,trait,rep,'INM'); ro=order_ids(ids,rrf,trait,rep,'RRF')
  orders={'A2':ao,'INM_N_or_SD':no,'RRF_50_50':ro,'balanced_union_50_50_budget':None}
  for k in TOPKS:
   orders['balanced_union_50_50_budget']=None
   candidate_sets={
    'A2':{ids[i] for i in ao[:k]},
    'INM_N_or_SD':{ids[i] for i in no[:k]},
    'RRF_50_50':{ids[i] for i in ro[:k]},
    'balanced_union_50_50_budget':set(balanced_union(ids,ao,no,k)),
   }
   for method,gs in candidate_sets.items():
    if len(gs)!=k: raise ValueError(f'budget mismatch {trait} {rep} {method} {k}: {len(gs)}')
    hits=len(gs & pos); rows.append({'trait':trait,'repeat':rep,'method':method,'K':k,'test_positive_mapped':mapped,'test_positive_in_candidate_space':denom,'hits':hits,'recall':hits/denom if denom else np.nan,'candidate_count':len(ids),'tie_policy':'SHA256 truth-blind tie resolution'})
    if method=='balanced_union_50_50_budget':
     for rank,gid in enumerate(balanced_union(ids,ao,no,k),1): top_rows.append({'trait':trait,'repeat':rep,'K':k,'rank_within_shortlist':rank,'gene_id_v5':gid,'is_test_positive':gid in pos})
  if rep%20==0: print(f'{trait} repeat {rep}: candidates={len(ids)} eval_pos={denom}/{mapped}')
 per=pd.DataFrame(rows); per.to_csv(OUT/'results'/'fixed_budget_fusion_per_round.csv',index=False,encoding='utf-8-sig')
 pd.DataFrame(top_rows).to_csv(OUT/'results'/'fixed_budget_balanced_union_topk.csv',index=False,encoding='utf-8-sig')
 summary=per.groupby(['trait','method','K']).agg(rounds=('repeat','nunique'),mean_recall=('recall','mean'),sd_recall=('recall','std'),mean_hits=('hits','mean'),positive_hits_any=('hits',lambda s:int((s>0).sum())),mean_candidate_count=('candidate_count','mean')).reset_index()
 summary.to_csv(OUT/'results'/'fixed_budget_fusion_summary.csv',index=False,encoding='utf-8-sig')
 print(summary.to_string(index=False))
 print('per_round_rows',len(per),'top_rows',len(top_rows),'output',OUT/'results')
if __name__=='__main__':
 try: main()
 except Exception: traceback.print_exc(); raise
