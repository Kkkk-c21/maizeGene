from __future__ import annotations
import json, traceback
from pathlib import Path
import numpy as np, pandas as pd

BASE=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1')
ROOT=BASE/'sequential_optimization_v2'; ORDER=BASE/'execution_20261127_v1'/'rankings'/'common_gene_identity_order.csv'
SPLITS=BASE/'execution_20261127_v1'/'config'/'historical_splits_unchanged.json'
KD=BASE/'execution_20261127_v1'/'rankings'; TD=BASE/'weak_seed_execution_20261127_v2'/'rankings'
KVALS=[50,100,500,1000]

def metric(scores, labels, k):
 order=np.argsort(-scores,kind='mergesort'); ss=scores[order]; yy=labels[order].astype(np.float64)
 total=float(yy.sum()); above=0; hits=0.0; threshold=0
 i=0
 while i<len(ss):
  j=i+1
  while j<len(ss) and ss[j]==ss[i]: j+=1
  size=j-i; ph=float(yy[i:j].sum()); slots=max(0,min(size,k-i))
  if slots: hits += ph*slots/size
  if i<k<=j: threshold=size
  above=j; i=j
 return hits, (hits/total if total else np.nan), threshold

def ranks(scores,labels):
 order=np.argsort(-scores,kind='mergesort'); ss=scores[order]; yy=labels[order].astype(bool); result={}; above=0; i=0
 while i<len(ss):
  j=i+1
  while j<len(ss) and ss[j]==ss[i]:j+=1
  meanrank=above+(j-i+1)/2
  for idx in order[i:j]:
   if labels[idx]: result[idx]=(float(meanrank),float(meanrank/len(scores)),int(above),int(j-i))
  above=j;i=j
 return result

def main():
 corpus=ROOT/'inputs'/'embedding_texts_common25289_eval_scope.jsonl'
 ids=np.load(ROOT/'embeddings'/'minilm_full_eval_scope_ids.npy',allow_pickle=False).astype(str)
 e0=np.load(ROOT/'embeddings'/'minilm_full_eval_scope_e0.npy',mmap_mode='r');e2=np.load(ROOT/'embeddings'/'minilm_full_eval_scope_e2.npy',mmap_mode='r')
 q=np.load(ROOT/'embeddings'/'minilm_direct_trait_queries.npy',allow_pickle=False)
 if len(ids)!=25289 or len(set(ids))!=len(ids) or e0.shape!=(len(ids),384) or e2.shape!=(len(ids),384) or q.shape!=(2,384):raise ValueError('embedding dimension/ID validation failed')
 if not np.isfinite(e0).all() or not np.isfinite(e2).all():raise ValueError('non-finite vectors')
 norm0=np.linalg.norm(e0,axis=1);norm2=np.linalg.norm(e2,axis=1)
 if not np.allclose(norm0,1,atol=1e-4) or not np.allclose(norm2,1,atol=1e-4):raise ValueError('vectors not L2 normalized')
 order_df=pd.read_csv(ORDER,dtype=str); common=order_df.gene_id_v5.tolist()
 if len(common)!=len(set(common)) or set(common)!=set(ids):raise ValueError('corpus IDs do not exactly match common evaluation order')
 vecidx={g:i for i,g in enumerate(ids)}; splits=json.loads(SPLITS.read_text(encoding='utf-8'))
 per=[]; posrows=[]
 for sp in splits:
  trait=sp['trait'];rep=int(sp['repeat']); kdir=KD if trait=='kernel' else TD
  f=kdir/(f'kernel_{rep:03d}_complete_common_scores.npz' if trait=='kernel' else f'TBN_{rep:03d}_complete_common_scores.npz')
  z=np.load(f,allow_pickle=False); ci=z['candidate_common_indices'].astype(int); cand=[common[i] for i in ci]
  if len(cand)!=len(set(cand)) or not set(cand).issubset(vecidx):raise ValueError(f'candidate IDs invalid in {trait}/{rep}')
  cix=np.fromiter((vecidx[g] for g in cand),dtype=np.int64,count=len(cand)); pos=set(sp['test_v5']); labels=np.fromiter((g in pos for g in cand),dtype=bool,count=len(cand)); denom=len(pos)
  if int(labels.sum())>denom:raise ValueError('candidate test labels exceed mapped denominator')
  methods={
   'E1_baseline_text_MiniLM':e0[cix]@q[0 if trait=='kernel' else 1],
   'E3_structured_text_MiniLM':e2[cix]@q[0 if trait=='kernel' else 1],
  }
  apfx='M1U_diagnostic' if trait=='kernel' else 'M1U'
  methods['A2_cached_baseline']=np.asarray(z[apfx+'_A2'],dtype=np.float64)
  methods['Random_expectation']=None
  for name,scores in methods.items():
   if name=='Random_expectation':
    for k in KVALS: per.append({'trait':trait,'repeat':rep,'method':name,'K':k,'candidate_count':len(cand),'mapped_test_denominator':denom,'candidate_test_positive_count':int(labels.sum()),'expected_hits':denom*k/len(cand),'recall':k/len(cand),'boundary_tie_size':0,'status':'random_expected'})
    continue
   scores=np.asarray(scores,dtype=np.float64)
   if scores.shape!=(len(cand),) or not np.isfinite(scores).all():raise ValueError(f'bad score vector {trait}/{rep}/{name}')
   for k in KVALS:
    hits,rec,ties=metric(scores,labels,k)
    per.append({'trait':trait,'repeat':rep,'method':name,'K':k,'candidate_count':len(cand),'mapped_test_denominator':denom,'candidate_test_positive_count':int(labels.sum()),'expected_hits':hits,'recall':hits/denom if denom else np.nan,'boundary_tie_size':ties,'status':'evaluated_expected_tie'})
   rankmap=ranks(scores,labels)
   for j,g in enumerate(cand):
    if g not in pos: continue
    if j in rankmap:
     r,pct,above,ties=rankmap[j]; prob50=max(0,min(ties,50-above))/ties; prob100=max(0,min(ties,100-above))/ties; prob500=max(0,min(ties,500-above))/ties; prob1000=max(0,min(ties,1000-above))/ties
     posrows.append({'trait':trait,'repeat':rep,'method':name,'gene_id_v5':g,'candidate_present':True,'score':scores[j],'expected_rank':r,'rank_percentile':pct,'expected_top50_probability':prob50,'expected_top100_probability':prob100,'expected_top500_probability':prob500,'expected_top1000_probability':prob1000,'tie_group_size':ties})
    else: posrows.append({'trait':trait,'repeat':rep,'method':name,'gene_id_v5':g,'candidate_present':False,'score':np.nan,'expected_rank':np.nan,'rank_percentile':np.nan,'expected_top50_probability':0,'expected_top100_probability':0,'expected_top500_probability':0,'expected_top1000_probability':0,'tie_group_size':0})
   for g in pos-set(cand): posrows.append({'trait':trait,'repeat':rep,'method':name,'gene_id_v5':g,'candidate_present':False,'score':np.nan,'expected_rank':np.nan,'rank_percentile':np.nan,'expected_top50_probability':0,'expected_top100_probability':0,'expected_top500_probability':0,'expected_top1000_probability':0,'tie_group_size':0})
  if rep%20==0: print(f'{trait} repeat {rep}: candidates={len(cand)} mapped_test={denom}, present={int(labels.sum())}',flush=True)
 perdf=pd.DataFrame(per); posdf=pd.DataFrame(posrows)
 perdf.to_csv(ROOT/'results'/'embedding_per_round.csv',index=False,encoding='utf-8-sig')
 posdf.to_csv(ROOT/'results'/'embedding_positive_ranks.csv',index=False,encoding='utf-8-sig')
 summary=perdf.groupby(['trait','method','K']).agg(rounds=('repeat','nunique'),mean_recall=('recall','mean'),sd_recall=('recall','std'),mean_hits=('expected_hits','mean'),mean_test_denominator=('mapped_test_denominator','mean'),mean_candidate_count=('candidate_count','mean')).reset_index()
 # distinct positives with nonzero expected inclusion probability across any repeat
 unique=[]
 for (trait,method),g in posdf.groupby(['trait','method']):
  for k,col in [(50,'expected_top50_probability'),(100,'expected_top100_probability'),(500,'expected_top500_probability'),(1000,'expected_top1000_probability')]:
   t=g[g[col]>0]; unique.append({'trait':trait,'method':method,'K':k,'distinct_positive_ids_with_nonzero_expected_hit':t.gene_id_v5.nunique(),'positive_id_repeat_records':len(t)})
 unique=pd.DataFrame(unique)
 summary=summary.merge(unique,on=['trait','method','K'],how='left')
 summary['status']='EVALUATED'; summary['reason']='conditional known-positive recovery; repeated historical splits' 
 # paired comparisons E3-E1 and both vs current cached A2
 pairs=[]
 for trait in ['kernel','TBN']:
  for k in KVALS:
   w=perdf[(perdf.trait==trait)&(perdf.K==k)].pivot(index='repeat',columns='method',values='recall')
   for comp,a,b in [('E3_vs_E1','E3_structured_text_MiniLM','E1_baseline_text_MiniLM'),('E1_vs_A2','E1_baseline_text_MiniLM','A2_cached_baseline'),('E3_vs_A2','E3_structured_text_MiniLM','A2_cached_baseline')]:
    d=w[a]-w[b];pairs.append({'trait':trait,'comparison':comp,'K':k,'rounds':len(d),'mean_difference':d.mean(),'sd_difference':d.std(),'wins':int((d>0).sum()),'ties':int((d==0).sum()),'losses':int((d<0).sum())})
 pd.DataFrame(pairs).to_csv(ROOT/'results'/'embedding_paired_differences.csv',index=False,encoding='utf-8-sig')
 # The Gemma arms cannot be evaluated: old partial corpus excluded kernel labels; corrected corpus is not encoded.
 rows=[]
 for trait in ['kernel','TBN']:
  for method in ['E0_baseline_text_EmbeddingGemma','E2_structured_text_EmbeddingGemma']:
   for k in KVALS: rows.append({'trait':trait,'method':method,'K':k,'mean_recall':np.nan,'sd_recall':np.nan,'status':'BLOCKED','reason':'No complete embeddings for corrected 25,289-row evaluation corpus; old partial vectors use incorrect 25,229 scope'})
 blocked=pd.DataFrame(rows); blocked.to_csv(ROOT/'results'/'embedding_gemma_blocked_arms.csv',index=False,encoding='utf-8-sig')
 summary=pd.concat([summary,blocked.assign(rounds=0,mean_hits=np.nan,mean_test_denominator=np.nan,mean_candidate_count=np.nan,distinct_positive_ids_with_nonzero_expected_hit=np.nan,positive_id_repeat_records=np.nan,status='BLOCKED')],ignore_index=True,sort=False)
 summary.to_csv(ROOT/'results'/'embedding_2x2_comparison.csv',index=False,encoding='utf-8-sig')
 print(summary[summary.K.isin([50,100,500,1000])].to_string(index=False))
 print(pd.DataFrame(pairs).to_string(index=False))
 print('positive_rank_rows',len(posdf),'unique-key-duplicates',int(posdf.duplicated(['trait','repeat','method','gene_id_v5']).sum()))
if __name__=='__main__':
 try: main()
 except Exception: traceback.print_exc(); raise



