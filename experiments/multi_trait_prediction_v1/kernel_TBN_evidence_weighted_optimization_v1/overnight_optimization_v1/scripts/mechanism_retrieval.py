from __future__ import annotations
import hashlib,json,time,urllib.request
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata
ROOT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1\overnight_optimization_v1')
PROJECT=Path(r'D:\cyq\maizeGene'); BASE=PROJECT/'experiments/multi_trait_prediction_v1/kernel_TBN_evidence_weighted_optimization_v1'
EXEC=BASE/'execution_20261127_v1'; WEAK=BASE/'weak_seed_execution_20261127_v2'; RAG=PROJECT/'experiments/rag_gene_ranking_v1'; GO=PROJECT/'experiments/multi_trait_prediction_v1/GO_functional_ranking_full_v1'
URL='http://127.0.0.1:18086/v1/embeddings'; KVALS=[50,100,500,1000]
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def embed(texts):
 body=json.dumps({'input':texts,'model':'embeddinggemma-300m'}).encode();req=urllib.request.Request(URL,data=body,headers={'Content-Type':'application/json'},method='POST')
 with urllib.request.urlopen(req,timeout=120) as r:d=json.load(r)['data']
 d=sorted(d,key=lambda z:z.get('index',0));x=np.asarray([z['embedding'] for z in d],dtype=np.float32)
 if x.shape!=(len(texts),768) or not np.isfinite(x).all():raise ValueError(f'invalid query vectors {x.shape}')
 x/=np.maximum(np.linalg.norm(x,axis=1,keepdims=True),1e-12);return x
def expected_hits(score,ids,test,k):
 order=np.argsort(-score,kind='mergesort');pos=set(test);hit=0.0;position=1;i=0
 while i<len(order) and position<=k:
  j=i+1
  while j<len(order) and score[order[j]]==score[order[i]]:j+=1
  n=j-i;take=min(n,k-position+1);hits=sum(ids[x] in pos for x in order[i:j]);hit+=hits*take/n;position+=n;i=j
 return hit
def tie_ranks(score):
 order=np.argsort(-score,kind='mergesort');rmin=np.empty(len(score),float);rmax=np.empty(len(score),float);i=0
 while i<len(order):
  j=i+1
  while j<len(order) and score[order[j]]==score[order[i]]:j+=1
  rmin[order[i:j]]=i+1;rmax[order[i:j]]=j;i=j
 return rmin,rmax
def main():
 protocol=json.loads((BASE/'ranking_optimization_v1/config/predeclared_protocol.json').read_text(encoding='utf-8'))
 qtext={'kernel':['maize kernel development and seed development']+protocol['queries']['kernel'],'TBN':['maize tassel branch number']+protocol['queries']['TBN']}
 ordered=[(t,i,q) for t in ['kernel','TBN'] for i,q in enumerate(qtext[t])]
 qcache=ROOT/'embeddings/fixed_mechanism_query_vectors.npz';z=np.load(qcache,allow_pickle=False);qvec=z['vectors'];qmeta=json.loads(str(z['metadata'].item()))
 if qmeta['queries']!=[q for _,_,q in ordered]:raise ValueError('query cache text mismatch')
 gene_order_path=EXEC/'rankings/common_gene_identity_order.csv';gene_order=pd.read_csv(gene_order_path)
 if len(gene_order)!=25289 or gene_order.gene_id_v5.duplicated().any():raise ValueError('historical common gene ID order failed integrity gate')
 universe=gene_order.gene_id_v5.astype(str).tolist();uidx={g:i for i,g in enumerate(universe)}
 raw_ids=[x.strip() for x in (PROJECT/'embeddings/maize-gene-emb-768-full/maize_gene_ids.txt').open(encoding='utf-8')]
 vectors=np.load(PROJECT/'embeddings/maize-gene-emb-768-full/maize_gene_emb.npy',mmap_mode='r')
 if vectors.shape!=(44303,768) or len(raw_ids)!=44303 or len(set(raw_ids))!=44303:raise ValueError('gene vector/sidecar integrity gate failed')
 vidx={g:i for i,g in enumerate(raw_ids)}
 if any(g not in vidx for g in universe):raise ValueError('historical common gene missing from embedding sidecar')
 cidx=np.asarray([vidx[g] for g in universe],dtype=np.int32);cv=np.asarray(vectors[cidx],dtype=np.float32);cv/=np.maximum(np.linalg.norm(cv,axis=1,keepdims=True),1e-12)
 qlookup={(t,i):qvec[j] for j,(t,i,_) in enumerate(ordered)}
 raw_scores={t:np.stack([cv@qlookup[(t,i)] for i in range(len(qtext[t]))],axis=1) for t in ['kernel','TBN']}
 # save all common-space query similarities, useful for exact later reranking without model calls
 full=[]
 for i,g in enumerate(universe):
  row={'gene_id_v5':g,'mapping_status':gene_order.iloc[i]['strict_mapping_status']}
  for trait in ['kernel','TBN']:
   for qi in range(len(qtext[trait])):row[f'{trait}_q{qi}_cosine']=float(raw_scores[trait][i,qi])
  full.append(row)
 pd.DataFrame(full).to_csv(ROOT/'results/mechanism_query_similarity_common_space.csv',index=False)
 split_path=EXEC/'config/historical_splits_unchanged.json';splits=json.loads(split_path.read_text(encoding='utf-8'))
 if len(splits)!=200:raise ValueError(f'expected 200 frozen splits, got {len(splits)}')
 per=[];posrows=[];query_meta=[]
 for trait in ['kernel','TBN']:
  scoremat=raw_scores[trait];mech_n=len(qtext[trait])-1
  cache_dir=EXEC/'rankings' if trait=='kernel' else WEAK/'rankings'
  for fold in [s for s in splits if s['trait']==trait]:
   rn=int(fold['repeat']);cache=cache_dir/f'{trait}_{rn:03d}_complete_common_scores.npz'
   if not cache.exists():raise FileNotFoundError(f'no per-fold candidate cache: {cache}')
   with np.load(cache,allow_pickle=False) as zz:candidx=zz['candidate_common_indices'].astype(np.int64)
   if candidx.ndim!=1 or len(candidx)!=len(set(candidx.tolist())) or (candidx<0).any() or (candidx>=len(universe)).any():raise ValueError(f'invalid candidate indices {trait}/{rn}')
   cids=[universe[i] for i in candidx];train=set(fold['train_v5']);test=list(dict.fromkeys(fold['test_v5']))
   if train.intersection(cids):raise ValueError(f'train seed leaked into candidate set {trait}/{rn}')
   candidate_test=[g for g in test if g in set(cids)];mden=len(test);oden=int(fold['original_test_denominator'])
   scores=scoremat[candidx,:]
   # Candidate ranks are recomputed inside each exact per-round candidate set after train seeds are removed by the author's cached indices.
   qrank=np.stack([rankdata(-scores[:,j],method='average') for j in range(scores.shape[1])],axis=1)
   percentile=1-(qrank-1)/len(cids)
   methods={'Trait_only_query':scores[:,0], 'M2_trait_primary_75_25':0.75*percentile[:,0]+0.25*percentile[:,1:].mean(axis=1), 'M3_equal_mechanism_rank_consensus':percentile[:,1:].mean(axis=1)}
   for j in range(1,len(qtext[trait])):methods[f'Mechanism_query_{j}']=scores[:,j]
   for meth,sc in methods.items():
    hits={k:expected_hits(sc,cids,candidate_test,k) for k in KVALS}
    row={'trait':trait,'repeat':rn,'method':meth,'candidate_count':len(cids),'original_test_denominator':oden,'mapped_test_denominator':mden,'mapped_test_in_candidate':len(candidate_test),'mapped_test_missing_from_candidate':mden-len(candidate_test),'original_test_missing_from_candidate':oden-len(candidate_test),'coverage_limited_recall_ceiling_original':len(candidate_test)/oden if oden else 'NA','candidate_index_cache':str(cache)}
    for k in KVALS:row[f'expected_hits_{k}']=hits[k];row[f'Recall_mapped_{k}']=hits[k]/mden if mden else 'NA';row[f'Recall_original_{k}']=hits[k]/oden if oden else 'NA'
    per.append(row)
    rmin,rmax=tie_ranks(sc);idx_map={g:i for i,g in enumerate(cids)}
    for g in test:
     ix=idx_map.get(g);rec={'trait':trait,'repeat':rn,'method':meth,'gene_id_v5':g,'candidate_present':ix is not None,'rank_min':rmin[ix] if ix is not None else 'NA','rank_max':rmax[ix] if ix is not None else 'NA'}
     for k in KVALS:
      rec[f'expected_hit_{k}']=0 if ix is None or rmin[ix]>k else (1 if rmax[ix]<=k else (k-rmin[ix]+1)/(rmax[ix]-rmin[ix]+1))
     posrows.append(rec)
   query_meta.append({'trait':trait,'repeat':rn,'candidate_count':len(cids),'mapped_test':mden,'candidate_test':len(candidate_test),'cache':str(cache),'cache_sha256':sha(cache)})
 perdf=pd.DataFrame(per);posdf=pd.DataFrame(posrows)
 perdf.to_csv(ROOT/'results/mechanism_retrieval_per_round.csv',index=False);posdf.to_csv(ROOT/'results/mechanism_retrieval_positive_ranks.csv',index=False)
 summary=[]
 for (trait,method),g in perdf.groupby(['trait','method']):
  r={'source':'new_retrieval_experiment','trait':trait,'method':method,'rounds':g.repeat.nunique(),'candidate_min':int(g.candidate_count.min()),'candidate_max':int(g.candidate_count.max()),'original_denominator_min':int(g.original_test_denominator.min()),'mapped_denominator_min':int(g.mapped_test_denominator.min()),'candidate_test_coverage_min':int(g.mapped_test_in_candidate.min()),'candidate_test_coverage_max':int(g.mapped_test_in_candidate.max()),'candidate_scope':'exact per-round candidate_common_indices'}
  for k in KVALS:r[f'Recall_mapped_{k}_mean']=g[f'Recall_mapped_{k}'].mean();r[f'Recall_mapped_{k}_sd']=g[f'Recall_mapped_{k}'].std(ddof=1);r[f'Recall_original_{k}_mean']=g[f'Recall_original_{k}'].mean()
  summary.append(r)
 # Historical baselines are included for context only: candidate scope is similar but not exact and legacy ranks are not recomputed.
 hist=pd.read_csv(BASE/'ranking_optimization_v1/results/method_comparison.csv')
 for _,x in hist.iterrows():
  r={'source':'reused_historical_summary_not_paired','trait':x['trait'],'method':x['method'],'rounds':x['rounds'],'candidate_min':x['candidate_min'],'candidate_max':x['candidate_max'],'original_denominator_min':x['mapped_denominator_min'],'mapped_denominator_min':x['mapped_denominator_min'],'candidate_test_coverage_min':'NA','candidate_test_coverage_max':'NA','candidate_scope':'historical report scope; do not compare as exact same per-fold candidate list'}
  for k in [50,100,500,1000]:r[f'Recall_mapped_{k}_mean']=x[f'R{k}_mean'];r[f'Recall_mapped_{k}_sd']=x[f'R{k}_SD'];r[f'Recall_original_{k}_mean']='NA'
  summary.append(r)
 pd.DataFrame(summary).to_csv(ROOT/'results/method_comparison.csv',index=False)
 # Paired per-round differences only among methods sharing the exact fold candidate set.
 pairs=[]
 for (trait,rn),g in perdf.groupby(['trait','repeat']):
  by={r['method']:r for r in g.to_dict('records')}
  for alt in ['M2_trait_primary_75_25','M3_equal_mechanism_rank_consensus']:
   for k in KVALS:
    a=by[alt][f'Recall_mapped_{k}'];b=by['Trait_only_query'][f'Recall_mapped_{k}'];pairs.append({'trait':trait,'repeat':rn,'comparison':f'{alt}_vs_Trait_only_query','metric':f'Recall@{k}','difference':a-b,'wins':int(a>b),'ties':int(a==b),'losses':int(a<b)})
 pd.DataFrame(pairs).to_csv(ROOT/'results/paired_recall_differences.csv',index=False)
 # Per-gene rank distribution over actual heldout appearances; average ranks respect score ties.
 gd=posdf[posdf.candidate_present.astype(bool)].copy();gd['rank_mid']=(gd.rank_min.astype(float)+gd.rank_max.astype(float))/2
 genes=[]
 for (trait,gene,method),g in gd.groupby(['trait','gene_id_v5','method']):
  x={'trait':trait,'gene_id_v5':gene,'method':method,'heldout_appearances_with_valid_rank':g.repeat.nunique(),'best_rank':g.rank_min.astype(float).min(),'median_rank':g.rank_mid.median(),'worst_rank':g.rank_max.astype(float).max()}
  for k in KVALS:x[f'heldout_rounds_Top{k}']=int((g[f'expected_hit_{k}']>0).sum());x[f'fraction_heldout_rounds_Top{k}']=float(g[f'expected_hit_{k}'].mean())
  genes.append(x)
 pd.DataFrame(genes).to_csv(ROOT/'results/gene_level_rank_changes.csv',index=False)
 meta={'experiment':'predeclared direct-query vs trait-primary mechanism retrieval','candidate_order':str(gene_order_path),'candidate_order_rows':len(universe),'fold_candidate_indices':'exact existing per-repeat NPZ candidate_common_indices; kernel from execution_20261127_v1, TBN from weak_seed_execution_20261127_v2; train seeds already excluded in these index arrays','splits':str(split_path),'embedding_model':'EmbeddingGemma-300m Q8_0, reused 44,303 existing gene vectors; no new gene-vector encoding','gene_vector_sha256':sha(PROJECT/'embeddings/maize-gene-emb-768-full/maize_gene_emb.npy'),'gene_id_sidecar_sha256':sha(PROJECT/'embeddings/maize-gene-emb-768-full/maize_gene_ids.txt'),'query_cache':str(qcache),'query_cache_sha256':sha(qcache),'query_configuration':qtext,'M2':'75% direct-query candidate percentile + 25% mean mechanism-query candidate percentile; ranks calculated separately within exact per-fold candidate set','M3':'equal mean of independent mechanism-query candidate percentiles within exact per-fold candidate set','tie_policy':'expected Recall for boundary ties; average ranks for positive diagnostics; no ID-order tie break','evaluation_scope':'conditional known-positive recovery under current embedding knowledge; gene-card vectors may encode target-function knowledge','historical_comparison':'included as context with explicit scope mismatch; no paired claim against historical methods', 'per_fold_candidate_validation':{'n_folds':len(query_meta),'all_test_positive_coverage_counts':query_meta},'inputs':{str(p):{'bytes':p.stat().st_size,'sha256':sha(p)} for p in [gene_order_path,split_path,EXEC/'rankings/kernel_001_complete_common_scores.npz',WEAK/'rankings/TBN_001_complete_common_scores.npz',PROJECT/'embeddings/maize-gene-emb-768-full/maize_gene_emb.npy',PROJECT/'embeddings/maize-gene-emb-768-full/maize_gene_ids.txt',BASE/'ranking_optimization_v1/config/predeclared_protocol.json']}}
 (ROOT/'audit/mechanism_retrieval_manifest.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
 print('SUCCESS',json.dumps({'folds':len(query_meta),'candidate_order':len(universe),'per_round_rows':len(perdf),'positive_rank_rows':len(posdf),'summary':str(ROOT/'results/method_comparison.csv')},ensure_ascii=False))
if __name__=='__main__':main()
