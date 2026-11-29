"""Evaluate the frozen ablations on every candidate, using the historic GO and INM rules."""

from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from statistics import mean
import json
import time

import numpy as np
from scipy.stats import rankdata, spearmanr

from prepare_v2 import OUT, PRIOR, STRATEGIES, AGGREGATIONS, QKEYS, arms, json_in, json_out, old, read, sha, write
from fixed_branches import GOC, NET, GOBranch, Network

CUTS=(50,100,500,1000)
MODES=('strict','full')
SPACES=('frozen_full','shared_scored')
ANCHOR='S7'
ABS=-1
LEG=-2


def batches(items, keys):
    result=defaultdict(list)
    for row in items:result[tuple(row[k] for k in keys)].append(row)
    return result


def safe_mean(vals):
    xs=[v for v in vals if v is not None and np.isfinite(v)]
    return mean(xs) if xs else None


class Corpus:
    def __init__(self,folds):
        self.rows=[json.loads(line) for line in (OUT/'gene_chunk_recipes.jsonl').open(encoding='utf-8')]
        self.genes=np.array([r['gene'] for r in self.rows]);self.index={g:i for i,g in enumerate(self.genes)}
        assert len(self.index)==44303 and all(r['row']==i for i,r in enumerate(self.rows))
        self.features={key:np.array([r['card_stats'][key] for r in self.rows]) for key in ('length','PMIDs','evidence_ids')}
        self.lex=json_in(OUT/'encoding_vocabulary.json'); self.vectors=np.load(OUT/'vectors.npy',mmap_mode='r',allow_pickle=False)
        assert self.vectors.shape==(len(self.lex),768)
        assert json_in(OUT/'encode_receipt.json')['encoding_vocabulary_sha256']==sha(OUT/'encoding_vocabulary.json')
        self.codes={s:i for i,s in enumerate(self.lex)}
        self.legacy=np.asarray(np.load(old.EMB/'maize_gene_emb.npy',mmap_mode='r',allow_pickle=False));assert self.legacy.shape==(44303,768)
        self.legacy_norm=np.linalg.norm(self.legacy,axis=1);assert self.legacy_norm.min()>0
        self.queries=json_in(OUT/'query_provenance.json')['queries']
        self.plans={}
        all_sources={}
        start=time.perf_counter()
        modes=[('strict',False),('full',False)]
        if any(f['mask_expr'] for f in folds):modes.append(('strict',True))
        for mode,mask in modes:
            per=[arms(r,mode,mask) for r in self.rows]
            for scheme in STRATEGIES:
                chunks=[x[scheme] for x in per]; counts=np.array([len(s) for s in chunks],dtype=np.int16)
                width=int(counts.max()); idx=np.full((len(self.genes),width),ABS,dtype=np.int32); src=np.full((len(self.genes),width),-1,dtype=np.int8)
                for i,b in enumerate(chunks):
                    for j,(text,source) in enumerate(b):
                        idx[i,j]=LEG if text=='@LEGACY' else self.codes[text]
                        src[i,j]=all_sources.setdefault(source,len(all_sources))
                self.plans[mode,mask,scheme]=(idx,src,counts)
        print('RECIPE MATRIX',round(time.perf_counter()-start,1),'seconds',flush=True)

    def cosines(self,query):
        q=self.vectors[self.codes[query]]
        return self.vectors@q,(self.legacy@q)/self.legacy_norm

    def score(self,scheme,mode,mask,emb,leg,agg):
        idx,src,count=self.plans[mode,mask,scheme]
        val=np.where(idx>=0,emb[np.maximum(idx,0)],np.nan)
        val=np.where(idx==LEG,leg[:,None],val)
        missing=count==0
        if scheme=='S12':
            kept=[]
            for source in np.unique(src[src>=0]):
                kept.append(np.max(np.where(src==source,val,-np.inf),axis=1))
            values=np.sort(np.stack(kept,axis=1),axis=1)[:,-3:]
            valid=np.isfinite(values)
            total=np.where(valid,values,0.).sum(axis=1);n=valid.sum(axis=1)
            return np.divide(total,n,out=np.full(len(n),np.nan),where=n>0)
        if agg=='Mean':
            score=np.divide(np.nansum(val,axis=1,dtype=float),count,out=np.full(len(count),np.nan),where=~missing)
        elif agg in ('Top3 Mean','Max','Background Correction'):
            vals=np.where(np.isfinite(val),val,-np.inf)
            peak=vals.max(axis=1);peak[missing]=np.nan
            if agg=='Top3 Mean':
                top=np.sort(vals,axis=1)[:,-3:]
                score=np.divide(np.where(np.isfinite(top),top,0.).sum(axis=1,dtype=float),np.minimum(count,3),out=np.full(len(count),np.nan),where=~missing)
            else:
                score=peak.astype(float)
                if agg=='Background Correction':
                    center=np.nanmean(peak);near=np.minimum(count,8)
                    for n in np.unique(near[near>0]):
                        selected=near==n
                        if selected.sum()>=20:
                            score[selected]-=float(np.mean(peak[selected]))-center
        elif agg=='Softmax Pooling':
            maxes=np.max(np.where(np.isfinite(val),val,-np.inf),axis=1);maxes[missing]=0
            w=np.where(np.isfinite(val),np.exp((val-maxes[:,None])/.1),0.)
            score=np.divide((w*np.nan_to_num(val)).sum(axis=1,dtype=float),w.sum(axis=1),out=np.full(len(count),np.nan),where=~missing)
        else:
            assert agg=='Source-balanced Pooling'
            accum=np.zeros(len(count)); k=np.zeros(len(count),dtype=int)
            for source in np.unique(src[src>=0]):
                mask=src==source; n=mask.sum(axis=1)
                accum+=np.divide(np.where(mask,val,0.).sum(axis=1,dtype=float),n,out=np.zeros(len(n)),where=n>0)
                k+=(n>0)
            score=np.divide(accum,k,out=np.full(len(k),np.nan),where=k>0)
        assert np.array_equal(np.isfinite(score),~missing)
        return score


def protocol_scores(c,trait,mode,mask):
    variants=c.queries[trait];vectors={q:c.cosines(q) for q in dict.fromkeys(t for z in variants.values() for t in z)}
    if 'Q0' not in variants:return {}
    base=vectors[variants['Q0'][0]]
    rows={}
    for strategy in STRATEGIES:
        rows['chunk',strategy]=c.score(strategy,mode,mask,*base,'Mean')
    for agg in AGGREGATIONS:
        rows['aggregation',agg]=rows['chunk',ANCHOR] if agg=='Mean' else c.score(ANCHOR,mode,mask,*base,agg)
    for q,qs in variants.items():
        rows['query',q]=rows['chunk',ANCHOR] if q=='Q0' else np.mean(np.stack([c.score(ANCHOR,mode,mask,*vectors[t],'Mean') for t in qs]),axis=0)
    return rows


def go_rr(x,positive=False):
    valid=np.isfinite(x); r=np.full(len(x),np.nan)
    r[valid]=rankdata(-x[valid],method='average')
    return np.where(valid&((x>0) if positive else True),1/(60+r),0.)


def fuse(a,b,zero_b=False):
    signal=np.isfinite(a)|(np.isfinite(b)&((b>0) if zero_b else True))
    return np.where(signal,.5*go_rr(a)+.5*go_rr(b,positive=zero_b),np.nan)


def cutstats(score,genes,test,original,sidx=None):
    if sidx is None:
        sidx={g:i for i,g in enumerate(genes)}
    finite=np.isfinite(score);pool=np.sort(score[finite]); h=np.r_[0.,np.cumsum(1/np.arange(1,len(pool)+1))]
    rs={k:0. for k in CUTS};hit={k:[] for k in CUTS};mrr=0.;observed=covered=0;rows=[]
    for g in test:
        i=sidx.get(g);covered+=i is not None
        ok=i is not None and finite[i];lo=hi=None
        if ok:
            observed+=1;v=score[i];lo=1+len(pool)-np.searchsorted(pool,v,side='right');hi=len(pool)-np.searchsorted(pool,v,side='left')
            mrr+=(h[hi]-h[lo-1])/(hi-lo+1)
            for k in CUTS:
                rs[k]+=max(0,min(k,hi)-lo+1)/(hi-lo+1)
                if hi<=k:hit[k].append(g)
        rows.append((g,lo,hi))
    return (dict(candidates=len(genes),candidate_scores=int(finite.sum()),score_coverage=float(finite.mean()),test_n=original,test_in_space=covered,
              positive_scored=observed,positive_score_coverage=observed/original,expected_rr_sum=mrr,MRR=mrr/original,
              **{f'expected_hits@{k}':rs[k] for k in CUTS},**{f'Recall@{k}':rs[k]/original for k in CUTS},
              **{f'Recall_space@{k}':rs[k]/covered if covered else None for k in CUTS},**{f'definite_ids@{k}':'|'.join(hit[k]) for k in CUTS}),rows)


def safe_corr(a,b):
    mask=np.isfinite(a)&np.isfinite(b);x=a[mask];y=b[mask]
    return float(spearmanr(x,y).statistic) if len(x)>2 and np.ptp(x)>0 and np.ptp(y)>0 else None


def previous_tie_audit():
    out=[]
    pri={(r['trait'],r['split']):r for r in read(PRIOR/'split_provenance_audit.csv')}
    folds={(r['trait'],r['split']):r for r in json_in(PRIOR/'frozen_folds.json')}
    for key,r in pri.items():
        with np.load(r['full_score_file'],allow_pickle=False) as oldz:
            genes=oldz['gene_id_v5'];raw=oldz['raw_INM'];a=lambda s,part: oldz[f'full_evidence_retrieval__frozen_full_candidates__{s}__{part}']
            base=a('S0','semantic_GO_INM');a0=a('S0','semantic');idx={g:i for i,g in enumerate(genes)}
            test=folds[key]['test'];den=folds[key]['original_test_n']; original,pos=cutstats(base,genes,test,den)
            for arm in ('S2','S4','S5'):
                y=a(arm,'semantic_GO_INM');calc,hits=cutstats(y,genes,test,den)
                exact=np.allclose(y,fuse(a(arm,'semantic_GO'),raw),rtol=0,atol=1e-15)
                assert exact
                out.append(dict(trait=key[0],fold=key[1],scheme=arm,semantic_scores_changed=np.count_nonzero(a0!=a(arm,'semantic')),
                                fused_scores_changed=np.count_nonzero(base!=y),semantic_rrf_verified=True,
                                positive_rank_bounds_changed=sum(p!=q for p,q in zip(pos,hits)),identical_Recall_allK=all(calc[f'Recall@{k}']==original[f'Recall@{k}'] for k in CUTS)))
    write('prior_fusion_identical_metric_audit.csv',out)
    return out


def summarize(metrics):
    keys=('cohort','mode','space','stage','method','trait');per=[]
    for key,group in sorted(batches(metrics,keys).items()):
        done=[r for r in group if r['status']=='COMPUTED'];meta=dict(zip(keys,key))
        per.append(meta|dict(folds_total=len(group),folds_evaluated=len(done),test_appearances=sum(r['test_n'] for r in done),
          _rr=sum(r['expected_rr_sum'] for r in done),MRR=safe_mean([r['MRR'] for r in done]),
          mean_score_coverage=safe_mean([r['score_coverage'] for r in done]),positive_score_coverage=safe_mean([r['positive_score_coverage'] for r in done]),
          **{f'Recall@{k}':safe_mean([r[f'Recall@{k}'] for r in done]) for k in CUTS},
          **{f'recall_within_space@{k}':safe_mean([r[f'Recall_space@{k}'] for r in done]) for k in CUTS},
          **{f'expected_hits@{k}':sum(r[f'expected_hits@{k}'] for r in done) for k in CUTS},
          **{f'definite_distinct@{k}':len(set().union(*(set(r[f'definite_ids@{k}'].split('|'))-{''} for r in done))) if done else None for k in CUTS},
          AUROC='NA',AUPRC='NA',classification_scope='unlabeled candidates; functionally verified negatives absent'))
    write('per_trait_metrics.csv',[{k:v for k,v in r.items() if k!='_rr'} for r in per])
    macros=[]
    for key,rows in sorted(batches(per,keys[:-1]).items()):
        total=sum(r['test_appearances'] for r in rows)
        macros.append(dict(zip(keys,key))|dict(traits_total=len(rows),traits_scored=sum(r['folds_evaluated']>0 for r in rows),
              folds_evaluated=sum(r['folds_evaluated'] for r in rows),test_appearances=total,
              macro_MRR=safe_mean([r['MRR'] for r in rows]),micro_MRR=sum(r['_rr'] for r in rows)/total if total else None,
              macro_scoring_coverage=safe_mean([r['mean_score_coverage'] for r in rows]),
              **{f'macro_R@{k}':safe_mean([r[f'Recall@{k}'] for r in rows]) for k in CUTS},
              **{f'micro_R@{k}':sum(r[f'expected_hits@{k}'] for r in rows)/total if total else None for k in CUTS},
              **{f'macro_recall_within_space@{k}':safe_mean([r[f'recall_within_space@{k}'] for r in rows]) for k in CUTS},
              **{f'unique_trait_gene_definite@{k}':sum(r[f'definite_distinct@{k}'] or 0 for r in rows) if total else None for k in CUTS},
              AUROC='NA',AUPRC='NA'))
    write('macro_micro_metrics.csv',macros)
    baselines={'chunk':'S0_original','aggregation':'Mean','query':'Q0','model':'semantic_S0'}
    basekeys=('cohort','mode','space','stage','trait','fold')
    old_scores={tuple(r[k] for k in basekeys):r for r in metrics if r['status']=='COMPUTED' and r['method']==baselines[r['stage']]}
    paired=defaultdict(list)
    for row in metrics:
        if row['status']!='COMPUTED':continue
        key=tuple(row[k] for k in basekeys)
        base=old_scores.get(key)
        fusion_baselines={'improved_semantic_INM_RRF':'semantic_S0_INM_RRF','improved_A2_INM_RRF':'A2_INM_RRF',
                          'S11_semantic_INM_RRF':'semantic_S0_INM_RRF','S11_A2_INM_RRF':'A2_INM_RRF'}
        if row['stage']=='model' and row['method'] in fusion_baselines:
            preferred=fusion_baselines[row['method']]
            base=additional_models.get((key,preferred))
        if base is None:continue
        assert row['test_n']==base['test_n'] and row['candidates']==base['candidates']
        group=tuple(row[k] for k in keys[:-1])
        for item in [*(f'Recall@{k}' for k in CUTS),'MRR']:
            paired[group+(item,base['method'])].append(row[item]-base[item])
    for phase in ('chunk','aggregation','query','model'):
        rows=[]
        for row in macros:
            if row['stage']!=phase:continue
            meta=dict(row);prefix=tuple(row[k] for k in keys[:-1]);p=[(p,vals) for p,vals in paired.items() if p[:-2]==prefix]
            meta['paired_reference']='|'.join(sorted({p[-1] for p,_ in p}))
            for p,vals in p:
                metric=p[-2];meta[f'{metric}_paired_delta']=mean(vals);meta[f'{metric}_wins']=sum(x>1e-12 for x in vals)
                meta[f'{metric}_ties']=sum(abs(x)<=1e-12 for x in vals);meta[f'{metric}_losses']=sum(x< -1e-12 for x in vals)
            rows.append(meta)
        name={'chunk':'chunking','aggregation':'aggregation','query':'query','model':'model'}[phase]
        write(name+'_comparison.csv',rows)


additional_models={}


def run():
    started=time.perf_counter(); folds=json_in(OUT/'frozen_protocol_folds.json')
    assert len(folds)>=32 and len({(f['trait'],f['cohort'],f['fold']) for f in folds})==len(folds)
    prior=previous_tie_audit();assert len(prior)==96
    c=Corpus(folds); cross={r['gene_id_v5']:r['gene_id_original'] for r in read(old.COMMON)}
    backbone_paths=[NET/'node_order.txt',NET/'full_binary_undirected_no_selfloops.npz',GOC/'base.pkl',GOC/'BP_metadata.pkl',GOC/'BP_terminal.npz',GOC/'BP_propagated.npz',GOC/'BP_gene_to_reference_BMA.npy']
    hs={str(p):sha(p) for p in backbone_paths}; network=Network(cross)
    go=GOBranch(set().union(*(set(f['train']) for f in folds)))
    common_mask=np.isin(c.genes,list(cross)); shared_struct=common_mask&np.isfinite(c.plans['strict',False,'S0_original'][2])&(c.plans['strict',False,'S0_original'][2]>0)
    result=[];positive=[];bias=[];coverage=[];samples=[];ranksets=defaultdict(dict);query_cost=0.;copycheck=0;partitions=batches(folds,('trait',));score_counter=0
    all_traits=list(c.queries)
    for tn,trait in enumerate(all_traits,1):
        group=partitions.get((trait,),[])
        for mode in MODES:
            clock=time.perf_counter(); arrays=protocol_scores(c,trait,mode,False);query_cost+=time.perf_counter()-clock
            if not arrays:continue
            if any(f['mask_expr'] for f in group) and mode=='strict': filtered=protocol_scores(c,trait,mode,True)
            else:filtered=arrays
            for (stage,method),v in arrays.items():
                coverage.append(dict(trait=trait,condition=mode,stage=stage,method=method,gene_n=len(v),scored=int(np.isfinite(v).sum()),
                      full_genome_coverage=float(np.isfinite(v).mean()),evaluation_folds=len(group)))
                if stage in ('chunk','aggregation') and group:
                    cut=method if stage=='chunk' else ANCHOR
                    n=c.plans[mode,False,cut][2].astype(float)
                    bias.append(dict(trait=trait,condition=mode,stage=stage,method=method,finite_n=int(np.isfinite(v).sum()),
                            rho_chunk_count=safe_corr(n,v),rho_original_card_chars=safe_corr(c.features['length'],v),
                            rho_archived_PMID_title_count=safe_corr(c.features['PMIDs'],v),rho_card_evidence_id_count_proxy=safe_corr(c.features['evidence_ids'],v)))
            if group:
                for m in ('Q0','Q4'):
                    if ('query',m) in arrays:
                        ranksets[mode,m][trait]=rankdata(arrays['query',m][shared_struct],method='average')
            for fold in group:
                selected=filtered if fold['mask_expr'] else arrays
                base=common_mask.copy() if fold['base']=='historical_inm_common' else np.ones(len(c.genes),dtype=bool)
                base[[c.index[g] for g in fold['train']]]=False
                assert sha256('\n'.join(sorted(c.genes[base])).encode()).hexdigest()==fold['candidate_hash']
                assert set(fold['test']).issubset(c.genes[base]) and set(fold['test']).isdisjoint(fold['train'])
                train_inm=[g for g in fold['train'] if g in cross]
                net=np.full(len(c.genes),np.nan); go_e=np.full(len(c.genes),np.nan);go_s=go_e.copy()
                eligible=bool(train_inm) and not(mode=='strict' and fold['inm_source_overlap'])
                if eligible:
                    ix=base&common_mask;net[ix]=network.score(trait,train_inm,fold['test'],c.genes[ix])
                if mode=='full' and fold['train']:
                    e,s,n=go.score(fold['train'],fold['test'],c.genes[base]);go_e[base]=e;go_s[base]=s
                common=base&common_mask&np.isfinite(filtered['chunk','S0_original'] if mode=='strict' and fold['mask_expr'] else c.plans['strict',False,'S0_original'][2])
                if mode=='strict' and fold['mask_expr']:
                    pass  # finite masked arrays above determine the shared support
                else: common &= c.plans['strict',False,'S0_original'][2]>0
                for sp,mask in zip(SPACES,(base,common)):
                    ids=c.genes[mask];lookup={g:i for i,g in enumerate(ids)}
                    ns=net[mask];semantic0=selected['chunk','S0_original'][mask];improved=selected['chunk',ANCHOR][mask]
                    gfn=.5*go_rr(go_e[mask],True)+.5*go_rr(go_s[mask],True) if mode=='full' and fold['train'] else None
                    scores={x:y[mask] for x,y in selected.items()}; models={'semantic_S0':semantic0,'semantic_S7':improved,'INM_only':ns if eligible else None,
                           'semantic_S0_INM_RRF':fuse(semantic0,ns) if eligible else None,'improved_semantic_INM_RRF':fuse(improved,ns) if eligible else None}
                    a2=fuse(semantic0,gfn,True) if gfn is not None else None
                    improved_a2=fuse(improved,gfn,True) if gfn is not None else None
                    models.update(GO_only=gfn,A2=a2,A2_INM_RRF=fuse(a2,ns) if a2 is not None and eligible else None,
                                  improved_A2_INM_RRF=fuse(improved_a2,ns) if improved_a2 is not None and eligible else None)
                    scores.update({('model',k):v for k,v in models.items()})
                    for query in QKEYS:scores.setdefault(('query',query),None)
                    scores['chunk','S11']=None
                    scores['chunk','S0_original_spans_unweighted']=None
                    for (stage,method),v in scores.items():
                        meta=dict(cohort=fold['cohort'],mode=mode,space=sp,stage=stage,method=method,trait=trait,fold=fold['fold'])
                        if v is None:
                            reason=('GO masked or no reference labels' if stage=='model' and method in ('GO_only','A2','A2_INM_RRF','improved_A2_INM_RRF') else 'no admissible network seed'
                              if stage=='model' else 'no registered context for query' if stage=='query' else 'token-span pilot only' if method=='S11' else 'exact historical spans not saved')
                            result.append(meta|dict(status='NA',reason=reason,test_n=fold['original_n']));continue
                        stats,ranks=cutstats(v,ids,fold['test'],fold['original_n'],lookup);score_counter+=1
                        rec=meta|dict(status='COMPUTED',reason='',**stats);result.append(rec)
                        if stage=='model':
                            group_key=tuple(rec[k] for k in ('cohort','mode','space','stage','trait','fold'));additional_models[group_key,method]=rec
                        positive.extend(meta|dict(gene_id_v5=g,rank_min=lo,rank_max=hi) for g,lo,hi in ranks)
                        if len(samples)<20 and stage=='model' and method in ('semantic_S0','improved_semantic_INM_RRF'):
                            samples.append((meta,ids.copy(),v.copy(),list(fold['test']),fold['original_n']))
                copycheck+=1
        if tn%10==0 or tn==len(all_traits):print('SCORED TRAITS',tn,'/',len(all_traits),'evaluations',score_counter,flush=True)
    assert copycheck==2*len(folds) and result
    write('per_fold_metrics.csv',result);write('positive_rank_bounds.csv',positive);write('coverage_statistics.csv',coverage);write('bias_analysis.csv',bias)
    summarize(result)
    corr=[]
    for (mode,q),data in ranksets.items():
        ids=sorted(data);X=np.stack([data[t] for t in ids]);C=np.corrcoef(X)
        for i,t in enumerate(ids):
            for j in range(i):
                if np.isfinite(C[i,j]):corr.append(dict(condition=mode,query=q,trait_a=ids[j],trait_b=t,rank_spearman=C[i,j],candidate_space=int(shared_struct.sum())))
    write('cross_trait_rank_correlations.csv',corr)
    arrays={}
    for i,(meta,ids,v,test,d) in enumerate(samples):
        arrays[f'{i}_genes']=ids;arrays[f'{i}_scores']=v
    np.savez_compressed(OUT/'verification_score_samples.npz',**arrays)
    json_out('verification_samples.json',[dict(index=i,**meta,test=test,original_n=d) for i,(meta,ids,v,test,d) in enumerate(samples)])
    write('additional_scoring_input_hashes.csv',[dict(path=p,sha256=h) for p,h in hs.items()])
    tfile=OUT/'encode_receipt.json';timeinfo=json_in(tfile)
    write('computational_cost.csv',[dict(step='document_and_query_encoding',seconds=timeinfo['wall_seconds'],units=timeinfo['new_vectors'],reused=timeinfo['exact_vectors_reused'],bytes=timeinfo['vector_storage_bytes']),
         dict(step='all_gene_semantic_retrieval',seconds=query_cost,units=len(all_traits)*2,reused='fixed vocabulary GEMMA',bytes=None),
         dict(step='frozen_evaluation_including_GO_INM',seconds=time.perf_counter()-started,units=score_counter,reused='unchanged graph',bytes=None)])
    json_out('evaluation_receipt.json',dict(folds=len(folds),evaluated_traits=len(partitions),comparison_rows=score_counter,
              unavailable_arms=sum(r['status']=='NA' for r in result),go_new_seed_columns=len(go.extra),model_fits=0,network_rebuilds=0,maizenet=False,
              prior_fusion_audit_rows=len(prior),prior_fusion_exact_equal_recall=sum(r['identical_Recall_allK'] for r in prior),rank_cutoffs=CUTS))


if __name__=='__main__':run()
