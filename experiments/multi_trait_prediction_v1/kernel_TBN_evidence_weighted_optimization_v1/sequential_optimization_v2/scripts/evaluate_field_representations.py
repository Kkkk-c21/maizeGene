from __future__ import annotations
import json,traceback
from pathlib import Path
import numpy as np,pandas as pd
BASE=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1');ROOT=BASE/'sequential_optimization_v2'
ORDER=BASE/'execution_20261127_v1'/'rankings'/'common_gene_identity_order.csv';SPLITS=BASE/'execution_20261127_v1'/'config'/'historical_splits_unchanged.json';KD=BASE/'execution_20261127_v1'/'rankings';TD=BASE/'weak_seed_execution_20261127_v2'/'rankings';KS=[50,100,500,1000]
FIELDS=['function_description','GO_terms','expression_records']

def calculate(scores,labels,k):
 order=np.argsort(-scores,kind='mergesort');x=scores[order];y=labels[order].astype(float);above=0;hits=0.;tie=0;i=0
 while i<len(x):
  j=i+1
  while j<len(x) and x[j]==x[i]:j+=1
  n=j-i; slots=max(0,min(n,k-i));hits+=float(y[i:j].sum())*slots/n
  if i<k<=j:tie=n
  above=j;i=j
 return hits,hits/max(1,int(labels.sum())),tie

def make_ranks(scores,labels):
 order=np.argsort(-scores,kind='mergesort');x=scores[order];y=labels[order].astype(bool);out={};above=0;i=0
 while i<len(x):
  j=i+1
  while j<len(x) and x[j]==x[i]:j+=1
  mean=above+(j-i+1)/2
  for ix in order[i:j]:
   if labels[ix]:out[ix]=(float(mean),float(mean/len(x)),above,j-i)
  above=j;i=j
 return out

def main():
 ids=np.load(ROOT/'embeddings'/'minilm_full_eval_scope_ids.npy',allow_pickle=False).astype(str);ix={g:i for i,g in enumerate(ids)}
 q=np.load(ROOT/'embeddings'/'field_full_queries.npy',allow_pickle=False)
 base0=np.load(ROOT/'embeddings'/'minilm_full_eval_scope_e0.npy',mmap_mode='r');base2=np.load(ROOT/'embeddings'/'minilm_full_eval_scope_e2.npy',mmap_mode='r')
 mask=np.load(ROOT/'embeddings'/'field_full_mask.npy',mmap_mode='r');fvec={f:np.load(ROOT/'embeddings'/f'field_full_{f}.npy',mmap_mode='r') for f in FIELDS}
 if len(ids)!=25289 or q.shape!=(2,384) or mask.shape!=(len(ids),3):raise ValueError('shape error')
 orderdf=pd.read_csv(ORDER,dtype=str);common=orderdf.gene_id_v5.tolist()
 if set(ids)!=set(common) or len(set(ids))!=len(ids):raise ValueError('ID space mismatch')
 # Precompute one score vector per field/query; missing values stay NaN.
 trait_q={t:i for i,t in enumerate(['kernel','TBN'])}
 scores_all={'F0_full_text_E1':np.stack([base0@q[0],base0@q[1]],axis=1),'F0_structured_E3':np.stack([base2@q[0],base2@q[1]],axis=1)}
 for j,f in enumerate(FIELDS):
  sc=np.stack([fvec[f]@q[0],fvec[f]@q[1]],axis=1).astype(np.float32); sc[~np.asarray(mask[:,j])]=np.nan;scores_all['F1_'+f]=sc
 stack=np.stack([scores_all['F1_'+f] for f in FIELDS],axis=0)
 scores_all['F2_equal_mean_available']=np.nanmean(stack,axis=0).astype(np.float32)
 scores_all['F3_max_available_field']=np.nanmax(stack,axis=0).astype(np.float32)
 splits=json.loads(SPLITS.read_text(encoding='utf-8'));per=[];prs=[]
 for sp in splits:
  t=sp['trait'];ti=trait_q[t];rep=int(sp['repeat']);directory=KD if t=='kernel' else TD
  file=directory/(f'kernel_{rep:03d}_complete_common_scores.npz' if t=='kernel' else f'TBN_{rep:03d}_complete_common_scores.npz');z=np.load(file,allow_pickle=False)
  cand=[common[i] for i in z['candidate_common_indices'].astype(int)];cix=np.fromiter((ix[g] for g in cand),dtype=int,count=len(cand));pos=set(sp['test_v5']);labels=np.array([g in pos for g in cand],bool);den=len(pos)
  methods={n:arr[cix,ti] for n,arr in scores_all.items()}
  for f in FIELDS: methods['F1_'+f]=scores_all['F1_'+f][cix,ti]
  # unscored remains NaN in evidence arrays; rank it as one tied unscored group after all measured scores
  methods['F2_equal_mean_available']=scores_all['F2_equal_mean_available'][cix,ti]
  methods['F3_max_available_field']=scores_all['F3_max_available_field'][cix,ti]
  ap='M1U_diagnostic' if t=='kernel' else 'M1U';methods['A2_cached_baseline']=np.asarray(z[ap+'_A2'],dtype=float)
  for name,raw in methods.items():
   raw=np.asarray(raw,dtype=float);scored=np.isfinite(raw);metric_scores=np.where(scored,raw,-np.inf)
   for k in KS:
    hits,rec,tie=calculate(metric_scores,labels,k);per.append({'trait':t,'repeat':rep,'method':name,'K':k,'candidate_count':len(cand),'mapped_test_denominator':den,'candidate_positive_count':int(labels.sum()),'scored_candidate_count':int(scored.sum()),'expected_hits':hits,'recall':hits/den if den else np.nan,'tie_group_at_K':tie,'status':'evaluated; missing fields form tied unscored group at bottom'})
   rmap=make_ranks(metric_scores,labels)
   for j,g in enumerate(cand):
    if g not in pos:continue
    if j in rmap:
     rank,pct,above,ts=rmap[j]
     prob={k:max(0,min(ts,k-above))/ts for k in [50,100,500,1000]}
     prs.append({'trait':t,'repeat':rep,'method':name,'gene_id_v5':g,'candidate_present':True,'feature_present':bool(scored[j]),'score':raw[j] if scored[j] else np.nan,'expected_rank':rank,'rank_percentile':pct,'expected_top50_probability':prob[50],'expected_top100_probability':prob[100],'expected_top500_probability':prob[500],'expected_top1000_probability':prob[1000],'tie_group_size':ts})
    else:prs.append({'trait':t,'repeat':rep,'method':name,'gene_id_v5':g,'candidate_present':False,'feature_present':False,'score':np.nan,'expected_rank':np.nan,'rank_percentile':np.nan,'expected_top50_probability':0,'expected_top100_probability':0,'expected_top500_probability':0,'expected_top1000_probability':0,'tie_group_size':0})
  for g in pos-set(cand):
   for name in methods:prs.append({'trait':t,'repeat':rep,'method':name,'gene_id_v5':g,'candidate_present':False,'feature_present':False,'score':np.nan,'expected_rank':np.nan,'rank_percentile':np.nan,'expected_top50_probability':0,'expected_top100_probability':0,'expected_top500_probability':0,'expected_top1000_probability':0,'tie_group_size':0})
  if rep%20==0:print(f'{t} repeat {rep}',flush=True)
 per=pd.DataFrame(per);pr=pd.DataFrame(prs)
 per.to_csv(ROOT/'results'/'field_representation_per_round.csv',index=False,encoding='utf-8-sig');pr.to_csv(ROOT/'results'/'field_representation_positive_ranks.csv',index=False,encoding='utf-8-sig')
 summary=per.groupby(['trait','method','K']).agg(rounds=('repeat','nunique'),mean_recall=('recall','mean'),sd_recall=('recall','std'),mean_hits=('expected_hits','mean'),mean_scored_candidates=('scored_candidate_count','mean'),mean_candidates=('candidate_count','mean')).reset_index()
 unique=[]
 for (t,m),g in pr.groupby(['trait','method']):
  for k in KS:
   h=g[g[f'expected_top{k}_probability']>0];unique.append({'trait':t,'method':m,'K':k,'distinct_positive_ids_with_nonzero_expected_hit':h.gene_id_v5.nunique()})
 summary=summary.merge(pd.DataFrame(unique),on=['trait','method','K'],how='left');summary.to_csv(ROOT/'results'/'field_representation_comparison.csv',index=False,encoding='utf-8-sig')
 dif=[]
 for t in ['kernel','TBN']:
  for k in KS:
   x=per[(per.trait==t)&(per.K==k)].pivot(index='repeat',columns='method',values='recall')
   for name,ref in [('F0_full_text_E1','A2_cached_baseline'),('F0_structured_E3','A2_cached_baseline'),('F2_equal_mean_available','F0_full_text_E1'),('F3_max_available_field','F0_full_text_E1'),*[(f'F1_{f}','F0_full_text_E1') for f in FIELDS]]:
    d=x[name]-x[ref];dif.append({'trait':t,'method':name,'reference':ref,'K':k,'mean_diff':d.mean(),'sd_diff':d.std(),'wins':int((d>0).sum()),'ties':int((d==0).sum()),'losses':int((d<0).sum())})
 pd.DataFrame(dif).to_csv(ROOT/'results'/'field_representation_paired_differences.csv',index=False,encoding='utf-8-sig')
 print(summary[summary.K.isin([50,100,500,1000])].to_string(index=False));print(pd.DataFrame(dif).to_string(index=False));print('positive rows',len(pr),'dup',pr.duplicated(['trait','repeat','method','gene_id_v5']).sum())
if __name__=='__main__':
 try:main()
 except Exception:traceback.print_exc();raise

