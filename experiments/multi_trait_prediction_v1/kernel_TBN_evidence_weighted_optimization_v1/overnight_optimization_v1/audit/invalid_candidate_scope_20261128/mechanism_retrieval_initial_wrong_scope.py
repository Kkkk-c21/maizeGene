from __future__ import annotations
import argparse,csv,hashlib,json,time,urllib.request
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata
ROOT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1\overnight_optimization_v1')
PROJECT=Path(r'D:\cyq\maizeGene')
RAG=PROJECT/'experiments/rag_gene_ranking_v1'
BASE=PROJECT/'experiments/multi_trait_prediction_v1/kernel_TBN_evidence_weighted_optimization_v1'
GO=PROJECT/'experiments/multi_trait_prediction_v1/GO_functional_ranking_full_v1'
URL='http://127.0.0.1:18086/v1/embeddings'

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def embed(texts):
 body=json.dumps({'input':texts,'model':'embeddinggemma-300m'}).encode()
 req=urllib.request.Request(URL,data=body,headers={'Content-Type':'application/json'},method='POST')
 with urllib.request.urlopen(req,timeout=120) as r:d=json.load(r)['data']
 d=sorted(d,key=lambda z:z.get('index',0)); x=np.asarray([z['embedding'] for z in d],dtype=np.float32)
 if x.shape!=(len(texts),768) or not np.isfinite(x).all():raise ValueError(f'invalid query vectors {x.shape}')
 x/=np.maximum(np.linalg.norm(x,axis=1,keepdims=True),1e-12)
 return x
def expected_hits(score,ids,test,k):
 order=np.argsort(-score,kind='mergesort'); pos=set(test); hit=0.0; prev=None; g=[]; position=1
 for ix in order:
  val=float(score[ix])
  if prev is not None and val!=prev:
   n=len(g)
   if position>k:break
   take=min(n,max(0,k-position+1));hit+=sum(ids[j] in pos for j in g)*(take/n)
   position+=n;g=[]
  g.append(ix);prev=val
 if g:
  n=len(g)
  if position<=k:
   take=min(n,max(0,k-position+1));hit+=sum(ids[j] in pos for j in g)*(take/n)
 return hit

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--reuse-query-cache',action='store_true');a=ap.parse_args()
 proto=json.loads((BASE/'ranking_optimization_v1/config/predeclared_protocol.json').read_text(encoding='utf-8'))
 qtext={'kernel':['maize kernel development and seed development']+proto['queries']['kernel'],'TBN':['maize tassel branch number']+proto['queries']['TBN']}
 ordered=[]
 for t in ['kernel','TBN']:
  for i,q in enumerate(qtext[t]):ordered.append((t,i,q))
 cache=ROOT/'embeddings'/'fixed_mechanism_query_vectors.npz'
 if a.reuse_query_cache and cache.exists():
  z=np.load(cache,allow_pickle=False);qvec=z['vectors'];stored=json.loads(str(z['metadata'].item()))
  if stored['queries']!=[q for _,_,q in ordered]:raise ValueError('query cache text mismatch')
 else:
  qvec=embed([q for _,_,q in ordered]);np.savez_compressed(cache,vectors=qvec,metadata=np.asarray(json.dumps({'model':'EmbeddingGemma-300m Q8_0','query_encoder':'local llama.cpp mean pooling, raw query, L2 normalize','queries':[q for _,_,q in ordered],'source_config':str(BASE/'ranking_optimization_v1/config/predeclared_protocol.json')})))
 ids=np.load(PROJECT/'embeddings/maize-gene-emb-768-full/maize_gene_ids.txt',allow_pickle=True) if False else [x.strip() for x in (PROJECT/'embeddings/maize-gene-emb-768-full/maize_gene_ids.txt').open(encoding='utf-8')]
 matrix=np.load(PROJECT/'embeddings/maize-gene-emb-768-full/maize_gene_emb.npy',mmap_mode='r')
 if matrix.shape!=(44303,768) or len(ids)!=44303 or len(set(ids))!=44303:raise ValueError('gene embedding row/ID integrity failure')
 idx={g:i for i,g in enumerate(ids)}
 common=pd.read_csv(RAG/'rag_gene_ranking_v2/results/RAG_A0_A1_INM_common25229_identity_only.csv',usecols=['gene_id_v5','mapping_status'])
 candidates=common.gene_id_v5.astype(str).tolist()
 if len(candidates)!=25229 or len(set(candidates))!=len(candidates) or any(g not in idx for g in candidates):raise ValueError('strict common candidate ID gate failed')
 cidx=np.asarray([idx[g] for g in candidates]); cv=np.asarray(matrix[cidx],dtype=np.float32)
 norms=np.linalg.norm(cv,axis=1,keepdims=True); cv=cv/np.maximum(norms,1e-12)
 qlookup={(t,i):qvec[k] for k,(t,i,_) in enumerate(ordered)}
 raw={}; ranks={}
 for trait in ['kernel','TBN']:
  qlist=qtext[trait]; sc=np.stack([cv@qlookup[(trait,i)] for i in range(len(qlist))],axis=1)
  rk=np.stack([rankdata(-sc[:,j],method='average') for j in range(sc.shape[1])],axis=1)
  raw[trait]=sc;ranks[trait]=rk
  p=1-(rk-1)/len(candidates)
  direct=p[:,0];mech=p[:,1:]
  method_scores={'Direct_query_A0_reproduction':sc[:,0],'M2_trait_primary_75_25':0.75*direct+0.25*mech.mean(axis=1),'M3_equal_mechanism_rank_consensus':mech.mean(axis=1)}
  for j in range(1,len(qlist)):method_scores[f'Mechanism_query_{j}']=sc[:,j]
  outrows=[]
  for i,g in enumerate(candidates):
   outrows.append({'trait':trait,'gene_id_v5':g,'direct_query_similarity':float(sc[i,0]),'direct_query_rank':float(rk[i,0]),'mechanism_scores_json':json.dumps([float(x) for x in sc[i,1:]]),'mechanism_ranks_json':json.dumps([float(x) for x in rk[i,1:]]),'M2_trait_primary_score':float(method_scores['M2_trait_primary_75_25'][i]),'M3_equal_mechanism_score':float(method_scores['M3_equal_mechanism_rank_consensus'][i]),'mapping_status':'strict_reciprocal_one_to_one'})
  pd.DataFrame(outrows).to_csv(ROOT/'results'/f'{trait}_mechanism_retrieval_scores.csv',index=False)
  # per-fold expected tie-aware Recall on one fixed candidate set; denominator is all mapped test_v5 labels
  splits=json.loads((GO/'config/fixed_splits_with_mapping.json').read_text(encoding='utf-8'))
  per=[]; positive=[]; K=[50,100,500,1000]
  for fold in [x for x in splits if x['trait']==trait]:
   train=set(fold['train_v5']); tests=list(dict.fromkeys(fold['test_v5'])); cand_mask=np.asarray([g not in train for g in candidates]); fold_ids=[g for g,m in zip(candidates,cand_mask) if m]
   test_in=[g for g in tests if g in set(fold_ids)]; mapped_den=len(tests); original_den=int(fold['original_test_denominator'])
   for method,score_all in method_scores.items():
    s=np.asarray(score_all)[cand_mask]; hits={k:expected_hits(s,fold_ids,test_in,k) for k in K}
    row={'trait':trait,'repeat':fold['repeat'],'method':method,'candidate_count':len(fold_ids),'original_test_denominator':original_den,'mapped_test_denominator':mapped_den,'mapped_test_in_candidate':len(test_in),'test_missing_from_common':mapped_den-len(test_in),'coverage_limited_recall_ceiling':len(test_in)/original_den if original_den else 'NA'}
    for k in K:row[f'expected_hits_{k}']=hits[k];row[f'Recall_mapped_{k}']=hits[k]/mapped_den if mapped_den else 'NA';row[f'Recall_original_{k}']=hits[k]/original_den if original_den else 'NA'
    per.append(row)
    # Positive-level tie intervals and expected selection at K for audit
    order=np.argsort(-s,kind='mergesort');sorted_scores=s[order];rank_min=np.empty(len(s),float);rank_max=np.empty(len(s),float);a0=0
    while a0<len(s):
     b=a0+1
     while b<len(s) and sorted_scores[b]==sorted_scores[a0]:b+=1
     rank_min[order[a0:b]]=a0+1;rank_max[order[a0:b]]=b;a0=b
    ix={g:i for i,g in enumerate(fold_ids)}
    for g in tests:
     rec={'trait':trait,'repeat':fold['repeat'],'method':method,'gene_id_v5':g,'in_common_candidate':g in ix,'rank_min':rank_min[ix[g]] if g in ix else 'NA','rank_max':rank_max[ix[g]] if g in ix else 'NA'}
     for k in K:
      if g not in ix or rank_min[ix[g]]>k:pr=0.0
      elif rank_max[ix[g]]<=k:pr=1.0
      else:pr=(k-rank_min[ix[g]]+1)/(rank_max[ix[g]]-rank_min[ix[g]]+1)
      rec[f'expected_hit_{k}']=pr
     positive.append(rec)
  pd.DataFrame(per).to_csv(ROOT/'results'/f'{trait}_mechanism_retrieval_per_round.csv',index=False)
  pd.DataFrame(positive).to_csv(ROOT/'results'/f'{trait}_mechanism_retrieval_positive_ranks.csv',index=False)
 summary=[]
 for f in ['kernel','TBN']:
  d=pd.read_csv(ROOT/'results'/f'{f}_mechanism_retrieval_per_round.csv')
  for method,g in d.groupby('method'):
   r={'trait':f,'method':method,'rounds':g.repeat.nunique(),'candidate_min':int(g.candidate_count.min()),'candidate_max':int(g.candidate_count.max()),'original_denominator_min':int(g.original_test_denominator.min()),'mapped_denominator_min':int(g.mapped_test_denominator.min()),'candidate_test_coverage_min':float(g.mapped_test_in_candidate.min()),'candidate_test_coverage_max':float(g.mapped_test_in_candidate.max())}
   for k in [50,100,500,1000]:r[f'Recall_mapped_{k}_mean']=g[f'Recall_mapped_{k}'].mean();r[f'Recall_mapped_{k}_sd']=g[f'Recall_mapped_{k}'].std(ddof=1)
   summary.append(r)
 pd.DataFrame(summary).to_csv(ROOT/'results/mechanism_retrieval_method_comparison.csv',index=False)
 meta={'model':'EmbeddingGemma-300m Q8_0','gene_vector_source':str(PROJECT/'embeddings/maize-gene-emb-768-full/maize_gene_emb.npy'),'gene_vector_sha256':sha(PROJECT/'embeddings/maize-gene-emb-768-full/maize_gene_emb.npy'),'gene_vector_text_limit':'original vector source text unavailable; this analysis reuses existing compatible 44,303 gene vectors and does not claim reconstructed A0 text','candidate_space':'25,229 strictly reciprocal v4-v5 mapped RAG-INM common genes','splits':str(GO/'config/fixed_splits_with_mapping.json'),'queries':qtext,'M2_rule':'fixed 0.75 direct-query percentile + 0.25 mean mechanism-query percentile; ranks normalized within 25,229 candidate set before fold-specific training exclusion and reranking','M3_rule':'equal mean of independent mechanism-query rank percentiles, no trait query contribution','tie_rule':'expected-hit tie groups; no gene-ID breaking for selection','evidence_limit':'old static gene vectors may encode target knowledge; this is conditional known-knowledge retrieval/developmental evaluation, not independent unknown-function prediction','inputs':{str(p):{'sha256':sha(p),'bytes':p.stat().st_size} for p in [PROJECT/'embeddings/maize-gene-emb-768-full/maize_gene_emb.npy',PROJECT/'embeddings/maize-gene-emb-768-full/maize_gene_ids.txt',RAG/'rag_gene_ranking_v2/results/RAG_A0_A1_INM_common25229_identity_only.csv',GO/'config/fixed_splits_with_mapping.json',BASE/'ranking_optimization_v1/config/predeclared_protocol.json']}}
 (ROOT/'audit/mechanism_retrieval_manifest.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
 print('SUCCESS',json.dumps({'candidate_count':len(candidates),'query_count':len(ordered),'rows_metrics':sum(100*len(qtext[t]) for t in qtext),'summary':str(ROOT/'results/mechanism_retrieval_method_comparison.csv')},ensure_ascii=False))
if __name__=='__main__':main()
