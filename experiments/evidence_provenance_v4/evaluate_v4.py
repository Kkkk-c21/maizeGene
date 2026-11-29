"""Frozen all-gene E1/E5 evaluation, using V2 seeds, queries, pooling and network."""
import json,sys,time
from pathlib import Path
from collections import defaultdict,Counter
from statistics import mean
from hashlib import sha256
import numpy as np
O=Path(__file__).resolve().parent;V=O.parent/'rag_multitrait_optimization_v2'
sys.path.insert(0,str(V))
from prepare_v2 import read,json_in,old,sha
from evaluate_v2 import Corpus,Network,cutstats,fuse
from prepare_v4 import save,js
KS=(50,100,500,1000)
NAMES={'semantic_S7':'S7','S11':'S11','improved_semantic_INM_RRF':'S7_INM_RRF','S11_semantic_INM_RRF':'S11_INM_RRF','INM_only':'INM'}
def chosen(r):return r['method'] in NAMES and ((r['method']=='S11')==(r['stage']=='chunk'))
def summarize(rows):
 groups=defaultdict(list)
 for r in rows:groups[tuple(r[k] for k in ('group','cohort','space','method','trait'))].append(r)
 tiers={r['trait']:r['evaluation_tier'] for r in read(V/'trait_eligibility.csv')};per=[]
 for key,rr in sorted(groups.items()):
  done=[r for r in rr if r['status']=='COMPUTED']
  per.append(dict(zip(('group','cohort','space','method','trait'),key))|dict(tier=tiers[key[-1]],folds_scored=len(done),test_n=sum(int(r['test_n']) for r in done),
   MRR=mean(float(r['MRR']) for r in done) if done else None,rr_sum=sum(float(r['expected_rr_sum']) for r in done),
   **{f'R@{k}':mean(float(r[f'Recall@{k}']) for r in done) if done else None for k in KS},
   **{f'hits@{k}':sum(float(r[f'expected_hits@{k}']) for r in done) for k in KS},
   **{f'definite@{k}':len(set().union(*(set(r[f'definite_ids@{k}'].split('|'))-{''} for r in done))) for k in KS}))
 save('per_trait_metrics.csv',per);agg=defaultdict(list)
 for r in per:
  for tier in ('all','single_positive' if r['tier']=='single_positive_semantic' else 'multiple_positive'):
   agg[tuple(r[k] for k in ('group','cohort','space','method'))+(tier,)].append(r)
 macro=[]
 for key,rr in sorted(agg.items()):
  v=[r for r in rr if r['folds_scored']];n=sum(r['test_n'] for r in v)
  macro.append(dict(zip(('group','cohort','space','method','stratum'),key))|dict(traits=len(v),folds=sum(r['folds_scored'] for r in v),test_appearances=n,
   macro_MRR=mean(r['MRR'] for r in v) if v else None,micro_MRR=sum(r['rr_sum'] for r in v)/n if n else None,
   **{f'macro_R@{k}':mean(r[f'R@{k}'] for r in v) if v else None for k in KS},
   **{f'micro_R@{k}':sum(r[f'hits@{k}'] for r in v)/n if n else None for k in KS},
   **{f'distinct_definite@{k}':sum(r[f'definite@{k}'] for r in v) if v else None for k in KS}))
 save('macro_micro_metrics.csv',macro);save('evidence_group_comparison.csv',macro)
 return macro
def main():
 start=time.perf_counter();folds=json_in(V/'frozen_protocol_folds.json')
 assert json_in(O/'encoding_receipt.json')['status']=='PASS'
 c=Corpus(folds);ids=c.genes;lookup=c.index;extra=json_in(O/'admitted_GO_texts.json')
 sv=np.load(O/'semantic_vectors.npy',mmap_mode='r');sx={s:i for i,s in enumerate(json_in(O/'new_semantic_texts.json'))}
 cv=np.load(O/'context_vectors.npy',mmap_mode='r');cx={tuple(t):i for i,t in enumerate(json_in(O/'context_texts.json'))}
 oldcv=np.load(V/'S11_context_vectors.npy',mmap_mode='r');oldcx={tuple(t):i for i,t in enumerate(json_in(V/'S11_contexts.json'))}
 cross={r['gene_id_v5']:r['gene_id_original'] for r in read(old.COMMON)};common=np.isin(ids,list(cross));network=Network(cross)
 available=np.array([g in extra for g in ids]);spec=[]
 for mask in (False,True):
  oldtext=[tuple(x['text'] for x in r['strict'] if not(mask and x['source']=='expression')) for r in c.rows]
  newtext=[t+((extra[g]['text'],) if g in extra else ()) for g,t in zip(ids,oldtext)]
  spec.append((np.array([oldcx.get(t,-1) for t in oldtext]),np.array([cx.get(t,-1) for t in newtext])))
 prior=[r for r in read(V/'per_fold_metrics.csv') if chosen(r)]
 metrics=[r|dict(group='E0' if r['mode']=='strict' else 'E6',method=NAMES[r['method']]) for r in prior]
 expected={(r['cohort'],r['space'],r['trait'],r['fold'],NAMES[r['method']]):r for r in prior if r['mode']=='strict'}
 positives=[r|dict(group='E0' if r['mode']=='strict' else 'E6',method=NAMES[r['method']]) for r in read(V/'positive_rank_bounds.csv') if chosen(r)]
 grouped=defaultdict(list)
 for f in folds:grouped[f['trait']].append(f)
 samples=[];arrays={};baseline_checks=0;stats=[];sample_counts=Counter()
 for trait,fs in grouped.items():
  q=c.vectors[c.codes[c.queries[trait]['Q0'][0]]];scores_new=sv@q;scores_context=cv@q;scores_oldctx=oldcv@q
  em,legacy=c.cosines(c.queries[trait]['Q0'][0])
  semantics={}
  for mask in {f['mask_expr'] for f in fs}:
   b=c.score('S7','strict',mask,em,legacy,'Mean');n=c.plans['strict',mask,'S7'][2]
   a=np.array([scores_new[sx[extra[g]['relation_text']]] if g in extra else 0 for g in ids])
   e=np.divide(np.nan_to_num(b)*n+a,n+available,out=np.full(len(n),np.nan),where=(n+available)>0)
   oldi,newi=spec[int(mask)]
   semantics[mask]={'S7':(b,e),'S11':(np.where(oldi>=0,scores_oldctx[np.maximum(oldi,0)],np.nan),np.where(newi>=0,scores_context[np.maximum(newi,0)],np.nan))}
  for f in fs:
   mask=f['mask_expr'];base=common.copy() if f['base']=='historical_inm_common' else np.ones(len(ids),bool)
   base[[lookup[g] for g in f['train']]]=False
   assert sha256('\n'.join(sorted(ids[base])).encode()).hexdigest()==f['candidate_hash']
   shared=base&common&np.isfinite(semantics[mask]['S7'][0])
   train=[g for g in f['train'] if g in cross];legal=bool(train) and not f['inm_source_overlap']
   net=np.full(len(ids),np.nan)
   if legal:net[base&common]=network.score(trait,train,f['test'],ids[base&common])
   for sp,sel in (('frozen_full',base),('shared_scored',shared)):
    ix=ids[sel];ns=net[sel]
    for name in ('S7','S11','INM','S7_INM_RRF','S11_INM_RRF'):
     if name=='INM':oldscore=newscore=ns if legal else None
     else:
      pure=name.split('_')[0];oldscore,newscore=[x[sel] for x in semantics[mask][pure]]
      if name.endswith('RRF'):
       oldscore,newscore=(fuse(oldscore,ns),fuse(newscore,ns)) if legal else (None,None)
     meta=dict(cohort=f['cohort'],space=sp,trait=trait,fold=f['fold'],method=name)
     original=expected[f['cohort'],sp,trait,f['fold'],name]
     if oldscore is None:assert original['status']=='NA'
     else:
      check,_=cutstats(oldscore,ix,f['test'],f['original_n'])
      for k in KS:assert np.isclose(check[f'Recall@{k}'],float(original[f'Recall@{k}']),atol=1e-12),(meta,k)
      assert np.isclose(check['MRR'],float(original['MRR']),atol=1e-11);baseline_checks+=1
     for group in ('E1','E5'):
      if newscore is None:
       metrics.append(meta|dict(group=group,status='NA',reason='No admissible network seed',test_n=f['original_n']));continue
      row,bounds=cutstats(newscore,ix,f['test'],f['original_n'])
      metrics.append(meta|dict(group=group,status='COMPUTED',reason='',**row))
      positives.extend(meta|dict(group=group,gene_id_v5=g,rank_min=lo,rank_max=hi) for g,lo,hi in bounds)
      if group=='E1' and len(samples)<24 and sample_counts[name]<4:
       j=len(samples);samples.append(meta|dict(group=group,index=j,test=f['test'],original_n=f['original_n']))
       arrays[f'{j}_genes']=ix;arrays[f'{j}_scores']=newscore;sample_counts[name]+=1
   stats.append(dict(trait=trait,cohort=f['cohort'],fold=f['fold'],E1_GO_genes_in_candidates=int((base&available).sum()),candidate_n=int(base.sum()),heldout_covered=sum(g in extra for g in f['test']),test_n=f['original_n'],
       admission_scope='InterPro-to-MF exact rule; no target phenotype or paper transfer',time_independence='NA'))
  if len(stats)%10==0:print('FOLDS_DONE',len(stats),'E0_checks',baseline_checks,flush=True)
 save('evidence_admission_statistics.csv',stats)
 for group in ('E2','E3','E4'):
  metrics += [{k:r[k] for k in ('cohort','space','trait','fold','method','test_n')}|dict(group=group,status='NA',reason='No independently reviewed source-qualified gene mechanism or ortholog/pathway functional claim') for r in metrics if r['group']=='E0']
 save('per_fold_metrics.csv',metrics);save('positive_rank_bounds.csv',positives)
 macros=summarize(metrics)
 baseidx={(r['cohort'],r['space'],r['trait'],r['fold'],r['method']):r for r in metrics if r['group']=='E0'}
 pairs=[]
 for r in metrics:
  if r['group'] not in ('E1','E5') or r['status']!='COMPUTED':continue
  b=baseidx[r['cohort'],r['space'],r['trait'],r['fold'],r['method']]
  assert r['candidates']==int(b['candidates']) and r['test_n']==int(b['test_n'])
  for k in KS:
   delta=r[f'Recall@{k}']-float(b[f'Recall@{k}'])
   pairs.append({k:r[k] for k in ('group','cohort','space','trait','fold','method')}|dict(metric=f'Recall@{k}',delta=delta,outcome='win' if delta>1e-12 else 'loss' if delta< -1e-12 else 'tie'))
 save('paired_fold_comparison.csv',pairs)
 save('coverage_statistics.csv',[{k:r[k] for k in ('group','cohort','space','trait','fold','method','status')}|{k:r.get(k,'NA') for k in ('candidates','candidate_scores','score_coverage','test_n','test_in_space','positive_scored')} for r in metrics])
 np.savez_compressed(O/'verification_samples.npz',**arrays);js('verification_samples.json',samples)
 save('computational_cost.csv',[dict(step='incremental_encoding',**json_in(O/'encoding_receipt.json')),dict(step='frozen_all_gene_evaluation',seconds=time.perf_counter()-start,folds=len(folds),E0_score_recomputations=baseline_checks)])
 js('evaluation_checkpoint.json',dict(stage='COMPLETE',folds=len(folds),E0_recomputed=baseline_checks,metrics=len(metrics),groups='E0,E1,E5,E6 computed; E2,E3,E4 NA'))
 print('COMPLETE',len(metrics),'E0 exact checks',baseline_checks,flush=True)
if __name__=='__main__':main()
