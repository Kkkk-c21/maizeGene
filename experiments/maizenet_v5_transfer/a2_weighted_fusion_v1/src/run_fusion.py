"""Fixed numerical score fusion on immutable, candidate-identical fold archives."""
from pathlib import Path
from collections import defaultdict
import csv
import hashlib
import json
import time
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata

ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/'results'
AUDIT=ROOT/'audit'
CACHE=ROOT/'cache'
PROJECT=Path('D:/cyq/maizeGene')
PRIOR=PROJECT/'experiments/maizenet_v5_transfer'
FORMAL=PROJECT/'experiments/rag_chunking_ablation_v1/formal_evaluation_v1'
KS=(50,100,500,1000)
WEIGHTS=(100,90,70,50,0)
MSTATES={0:'direct_evidence',1:'no_network_coverage',2:'no_direct_connection',3:'no_valid_seed'}

def rd(p,**kw): return pd.read_csv(p,encoding='utf-8-sig',keep_default_na=False,low_memory=False,**kw)
def sha(p):
    with Path(p).open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def sig(ids): return hashlib.sha256('\n'.join(sorted(ids)).encode()).hexdigest()
def js(p,obj): Path(p).write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
def save(name,rows):
    data=rows if isinstance(rows,pd.DataFrame) else pd.DataFrame(rows)
    data.to_csv(RES/name,index=False,encoding='utf-8-sig',na_rep='NA')
    print('SAVED',name,len(data),flush=True)
    return data

def normalize(x):
    x=np.asarray(x,dtype=float); good=np.isfinite(x); out=np.full(len(x),np.nan)
    if not good.any(): return out,dict(finite_n=0,min=None,max=None,constant=False)
    low=float(x[good].min()); high=float(x[good].max())
    out[good]=(x[good]-low)/(high-low) if high>low else 0.
    assert np.isfinite(out[good]).all() and (out[good]>=0).all() and (out[good]<=1).all()
    return out,dict(finite_n=int(good.sum()),min=low,max=high,constant=high==low)

def weighted(a,m,weight,policy):
    aa=weight/100.; mm=1-aa
    if weight==100: return a.copy(),np.isfinite(a)
    ag=np.isfinite(a); mg=np.isfinite(m)
    out=np.full(len(a),np.nan)
    if policy=='missing_aware':
        both=ag&mg; out[both]=aa*a[both]+mm*m[both]
        out[ag&~mg]=a[ag&~mg]
        out[mg&~ag]=m[mg&~ag]
        support=ag|mg
    elif policy=='missing_zero':
        support=(ag & (aa>0)) | (mg & (mm>0))
        # A completely absent positively weighted branch is not a model that
        # ranks every unknown gene in an artificial all-zero tie.
        if support.any():
            out=aa*np.where(ag,a,0.)+mm*np.where(mg,m,0.)
    else: raise ValueError(policy)
    return out,support

def measure(scores,genes,tests,original_n):
    scores=np.asarray(scores,dtype=float);genes=np.asarray(genes);test=set(tests)
    good=np.isfinite(scores); valid=scores[good]; count=len(valid)
    low=np.zeros(len(scores),int); high=low.copy()
    low[good]=rankdata(-valid,method='min').astype(int)
    high[good]=rankdata(-valid,method='max').astype(int)
    ordered=np.flatnonzero(good)
    ordered=ordered[np.lexsort((genes[ordered],-scores[ordered]))]
    ordinal=np.zeros(len(scores),int);ordinal[ordered]=np.arange(1,count+1)
    positive=np.isin(genes,list(test)); n_space=int(positive.sum())
    harmonic=np.r_[0.,np.cumsum(1/np.arange(1,count+1))]
    pidx=np.flatnonzero(positive&good)
    rr=((harmonic[high[pidx]]-harmonic[low[pidx]-1])/(high[pidx]-low[pidx]+1)).sum()
    row=dict(candidate_count=len(genes),original_positive_count=original_n,in_space_positive_count=n_space,
        scored_candidate_count=count,scored_positive_count=len(pidx),algebraic_score_coverage=count/len(genes),
        positive_score_coverage_original=len(pidx)/original_n,
        MRR_original=float(rr/original_n),MRR_in_space=float(rr/n_space) if n_space else np.nan,
        deterministic_MRR_original=float(np.sum(1/ordinal[pidx])/original_n))
    details=[]
    for i in np.flatnonzero(positive):
        details.append(dict(gene_id_v5=genes[i],score=float(scores[i]) if good[i] else np.nan,
            rank_min=low[i] if good[i] else np.nan,rank_max=high[i] if good[i] else np.nan,
            deterministic_rank=ordinal[i] if good[i] else np.nan))
    for k in KS:
        expected=np.clip((k-low[pidx]+1)/(high[pidx]-low[pidx]+1),0,1).sum()
        definite=int(np.sum(high[pidx]<=k));possible=int(np.sum(low[pidx]<=k))
        actual=int(np.sum(ordinal[pidx]<=k))
        row.update({f'Recall@{k}_original':float(expected/original_n),
                    f'Recall@{k}_in_space':float(expected/n_space) if n_space else np.nan,
                    f'expected_hits@{k}':float(expected),f'actual_hits@{k}':actual,
                    f'definite_hits@{k}':definite,f'possible_hits@{k}':possible,
                    f'deterministic_Recall@{k}_original':actual/original_n})
        for detail,i in zip(details,np.flatnonzero(positive)):
            detail[f'actual_hit@{k}']=int(good[i] and ordinal[i]<=k)
            detail[f'definite_hit@{k}']=int(good[i] and high[i]<=k)
            detail[f'possible_hit@{k}']=int(good[i] and low[i]<=k)
    if not count:
        for key in list(row):
            if key.startswith(('Recall','MRR','deterministic_MRR','deterministic_Recall')):
                row[key]=np.nan
    return row,details,ordered

def complement(a,m,genes,tests):
    _,_,ao=measure(a,genes,tests,len(tests));_,_,mo=measure(m,genes,tests,len(tests))
    tests=set(tests);out=[]
    for k in KS:
        at=set(genes[ao[:k]]);mt=set(genes[mo[:k]])
        ah=at&tests;mh=mt&tests; shared=at&mt; union=at|mt
        out.append(dict(K=k,A_top_n=len(at),M_top_n=len(mt),candidate_intersection=len(shared),
            candidate_union=len(union),candidate_Jaccard=len(shared)/len(union) if union else np.nan,
            A_positive_hits=len(ah),M_positive_hits=len(mh),positive_hit_intersection=len(ah&mh),
            A_only_positive_hits=len(ah-mh),M_only_positive_hits=len(mh-ah),
            A_positive_ids='|'.join(sorted(ah)),M_positive_ids='|'.join(sorted(mh)),
            shared_positive_ids='|'.join(sorted(ah&mh)),A_only_positive_ids='|'.join(sorted(ah-mh)),
            M_only_positive_ids='|'.join(sorted(mh-ah))))
    return out

class FrozenNetwork:
    def __init__(self):
        self.paths=[PRIOR/'results/native_graph.npz',PRIOR/'results/native_nodes.txt',PRIOR/'results/native_to_v5.csv']
        self.graph=sparse.load_npz(self.paths[0]).tocsr()
        self.names=self.paths[1].read_text(encoding='utf-8-sig').split();self.index={g:i for i,g in enumerate(self.names)}
        mapping=rd(self.paths[2]); strict=mapping[mapping.gene_id_v5.ne('')]
        self.v5={r.gene_id_v5:self.index[r.gene_id_original] for r in strict.itertuples()}
        assert len(self.v5)==19499 and self.graph.shape==(26624,26624)
        self.initial_hash=sha(self.paths[0])
    def score(self,genes,seeds):
        native=sorted(set(seeds)); at=np.array([self.v5.get(g,-1) for g in genes])
        state=np.full(len(genes),3 if not native else 1,np.uint8)
        out=np.full(len(genes),np.nan)
        if not native: return out,state
        si=[self.index[g] for g in native]
        values=np.asarray(self.graph[:,si].sum(axis=1)).ravel()
        supported=np.asarray(self.graph[:,si].getnnz(axis=1)).ravel()>0
        inside=at>=0; state[inside]=2
        accepted=inside.copy();accepted[inside]=supported[at[inside]]
        assert not set(si)&set(at[inside]), 'Frozen candidates must exclude every training seed'
        state[accepted]=0;out[accepted]=values[at[accepted]]
        assert (out[accepted]>0).all()
        return out,state

def read_history(manifest):
    """Manifest definitions were independently audited, not inferred from names."""
    data=json.loads(Path(manifest).read_text(encoding='utf-8'))
    rows=data['folds_data']
    for f in rows:
        path=Path(f['archive_path']);assert sha(path)==f['archive_sha256']
        if f['archive_format']=='npz':
            identity=rd(f['candidate_base_path']);base=identity.gene_id_v5.to_numpy()
            with np.load(path,allow_pickle=False) as z:
                genes=base[z[f['candidate_indices_key']]]
                a=z[f['score_fields']['A2']].copy();rrf=z[f['score_fields']['A2_INM_RRF']].copy()
        else:
            d=rd(path);genes=d.gene_id_v5.to_numpy()
            a=d[f['score_fields']['A2']].astype(float).to_numpy()
            rrf=d[f['score_fields']['A2_INM_RRF']].astype(float).to_numpy()
        yield dict(uid=f['fold_id'],family='legacy_conditional_holdout',benchmark_id=f['benchmark_id'],
            trait=f['trait_id'],split=f['split_id'],genes=genes,tests=f['test_v5'],original_n=f['original_test_denominator'],
            train=f['train_v5'],native_seeds=f['maizenet_native_seed_ids'],candidate_sha=f['candidate_ids_sha256_sorted_lf'],
            archive_path=str(path),archive_sha=f['archive_sha256'],
            variants=[dict(track='historical_full_evidence_retrieval',branch='A2_legacy',a=a,rrf=rrf,rrf_name='A2_INM_RRF_cached')])

def read_formal(manifest):
    rows=json.loads(Path(manifest).read_text(encoding='utf-8'))
    for f in rows:
        path=Path(f['score_path']);assert sha(path)==f['score_sha256']
        with np.load(path,allow_pickle=False) as z:
            genes=z[f['candidate_array_key']].copy()
            variants=[]
            for track,branch,key,rfkey,rfname in [
                ('historical_full_evidence_retrieval','A2_S2_full',f['fullA2key'],f['full_A2_INM_RRF_key'],'A2_S2full_INM_RRF_cached'),
                ('direct_answer_masked_prediction','S2_masked',f['maskedS2key'],f['masked_S2_INM_RRF_key'],'S2_masked_INM_RRF_cached')]:
                if key is None or key not in z: continue
                variants.append(dict(track=track,branch=branch,a=z[key].copy(),rrf=z[rfkey].copy() if rfkey and rfkey in z else None,rrf_name=rfname))
        yield dict(uid=f'formal_{f["fold_index"]:02d}',family='source_grouped_7traits',benchmark_id=f['benchmark_id'],
            trait=f['trait'],split=f['split'],genes=genes,tests=f['test_v5'],original_n=f['original_test_n'],
            train=f['train_v5'],native_seeds=f['train_maizenet_strict_v3'],candidate_sha=f['candidate_sha256'],
            archive_path=str(path),archive_sha=f['score_sha256'],variants=variants)

def summarize(metrics,positives,overlaps):
    df=pd.DataFrame(metrics);pos=pd.DataFrame(positives);comp=pd.DataFrame(overlaps)
    keys=['family','track','branch','trait','method','policy','weight_A','weight_M']
    quantities=['MRR_original','MRR_in_space','deterministic_MRR_original','algebraic_score_coverage',
        'active_evidence_coverage','positive_score_coverage_original','M_evidence_coverage','A_evidence_coverage']
    quantities += [f'{prefix}@{k}{suffix}' for k in KS for prefix,suffix in [
        ('Recall','_original'),('Recall','_in_space'),('deterministic_Recall','_original'),('expected_hits',''),('actual_hits',''),('definite_hits',''),('possible_hits','')]]
    mean=df.groupby(keys,dropna=False)[quantities].mean().reset_index()
    counts=df.groupby(keys,dropna=False).size().reset_index(name='folds')
    mean=mean.merge(counts,on=keys)
    distinct=[]
    for group,d in pos.groupby(keys,dropna=False):
        r=dict(zip(keys,group))
        for k in KS:
            for kind in ('actual','definite','possible'):
                r[f'distinct_{kind}_positive_hits@{k}']=d.loc[d[f'{kind}_hit@{k}'].eq(1),'gene_id_v5'].nunique()
        distinct.append(r)
    if distinct: mean=mean.merge(pd.DataFrame(distinct),on=keys,how='left')
    save('trait_summary.csv',mean)
    macrokeys=[k for k in keys if k!='trait']
    macro=mean.groupby(macrokeys,dropna=False)[quantities].mean().reset_index()
    macro=macro.merge(mean.groupby(macrokeys,dropna=False).trait.nunique().reset_index(name='trait_count'),on=macrokeys)
    save('macro_summary.csv',macro)
    comparisons=[]
    compare_metrics=['MRR_original']+[f'Recall@{k}_original' for k in KS]+[f'actual_hits@{k}' for k in KS]
    for group,d in df.groupby(['family','track','branch','trait','split'],dropna=False):
        a=d[d.method.eq('A_only')].iloc[0]
        r=d[d.method.eq('cached_INM_RRF')]
        for _,x in d[d.method.eq('weighted')].iterrows():
            for base_name,b in [('A_only',a),('cached_INM_RRF',r.iloc[0] if len(r) else None)]:
                if b is None: continue
                for metric in compare_metrics:
                    delta=x[metric]-b[metric]
                    comparisons.append({**dict(zip(['family','track','branch','trait','split'],group)),
                        'policy':x.policy,'weight_A':x.weight_A,'weight_M':x.weight_M,'baseline':base_name,'metric':metric,
                        'difference':delta,'direction':'NA' if pd.isna(delta) else 'improved' if delta>1e-12 else 'decreased' if delta< -1e-12 else 'tied'})
    pairs=save('paired_fold_differences.csv',comparisons)
    pk=['family','track','branch','trait','policy','weight_A','weight_M','baseline','metric']
    ps=pairs.groupby(pk,dropna=False).agg(folds=('direction','size'),mean_difference=('difference','mean'),
        improved=('direction',lambda x:int(x.eq('improved').sum())),tied=('direction',lambda x:int(x.eq('tied').sum())),
        decreased=('direction',lambda x:int(x.eq('decreased').sum())),unavailable=('direction',lambda x:int(x.eq('NA').sum()))).reset_index()
    save('paired_trait_summary.csv',ps)
    pooled=ps.groupby([k for k in pk if k!='trait'],dropna=False)[['folds','improved','tied','decreased','unavailable']].sum().reset_index()
    save('paired_pooled_fold_counts.csv',pooled)
    ck=['family','track','branch','trait','K']
    cq=['A_top_n','M_top_n','candidate_intersection','candidate_union','candidate_Jaccard','A_positive_hits','M_positive_hits','positive_hit_intersection','A_only_positive_hits','M_only_positive_hits']
    co=comp.groupby(ck)[cq].mean().reset_index()
    unions=[]
    for group,d in comp.groupby(ck):
        item=dict(zip(ck,group))
        for field in ['A_positive_ids','M_positive_ids','shared_positive_ids','A_only_positive_ids','M_only_positive_ids']:
            ids=set().union(*(set(str(v).split('|'))-{'','nan'} for v in d[field]))
            item['distinct_'+field]=len(ids);item['distinct_'+field+'_list']='|'.join(sorted(ids))
        unions.append(item)
    co=co.merge(pd.DataFrame(unions),on=ck)
    save('complementarity_trait_summary.csv',co)
    save('complementarity_macro_summary.csv',co.groupby(['family','track','branch','K'])[cq].mean().reset_index())

def run():
    start=time.monotonic();net=FrozenNetwork()
    manifests=[ROOT/'config/history_manifest.json',ROOT/'config/formal_fold_manifest.json']
    folds=list(read_history(manifests[0]))+list(read_formal(manifests[1]))
    metrics=[];positives=[];overlaps=[];audit=[];normal=[];inputs=set(net.paths+manifests+[ROOT/'config/protocol.json',Path(__file__)])
    prior=rd(PRIOR/'results/history/historical_fold_metrics.csv')
    old=prior[(prior.protocol=='matched_historical_train')&(prior.candidate_space=='frozen_K2_abstain')&(prior.method=='MaizeNet')]
    checks=0
    for i,f in enumerate(folds,1):
        genes=np.asarray(f['genes'],dtype=str);tests=f['tests'];train=f['train']
        assert len(genes)==len(set(genes)) and sig(genes)==f['candidate_sha']
        assert set(train).isdisjoint(tests) and set(train).isdisjoint(genes)
        assert len(tests)<=f['original_n']
        m,state=net.score(genes,f['native_seeds']);mn,mmeta=normalize(m)
        normal.append(dict(uid=f['uid'],family=f['family'],trait=f['trait'],branch='MaizeNet',**mmeta))
        base=dict(uid=f['uid'],family=f['family'],benchmark_id=f['benchmark_id'],trait=f['trait'],split=f['split'],
            candidate_sha256=f['candidate_sha'],input_train_count=len(train),effective_M_seeds=len(f['native_seeds']))
        ametric,_,_=measure(m,genes,tests,f['original_n'])
        if f['uid'].startswith(('kernel_','TBN_')):
            code,repeat=f['uid'].split('_');trait='kernel_development' if code=='kernel' else 'tassel_branch_number'
            ref=old[(old.trait_id==trait)&(old.repeat.astype(int)==int(repeat))].iloc[0]
            assert np.isclose(ametric['algebraic_score_coverage'],float(ref.prediction_coverage),atol=1e-13,rtol=0)
            for k in KS:
                assert np.isclose(ametric[f'Recall@{k}_in_space'],float(ref[f'Recall@{k}']),atol=1e-13,rtol=0)
            checks+=1
        cached=dict(gene_id_v5=genes,MaizeNet_raw=m,MaizeNet_normalized=mn,MaizeNet_state=state,
            test_mask=np.isin(genes,tests),effective_native_seed_ids=np.array(f['native_seeds']))
        for variant in f['variants']:
            a=variant['a'];an,meta=normalize(a);track=variant['track'];branch=variant['branch']
            assert len(a)==len(m)
            normal.append(dict(uid=f['uid'],family=f['family'],trait=f['trait'],branch=branch,**meta))
            cached[branch+'_raw']=a;cached[branch+'_normalized']=an
            b={**base,'track':track,'branch':branch}
            for r in complement(a,m,genes,tests): overlaps.append({**b,**r})
            methods=[('A_only','baseline',100,a,np.isfinite(a)),('MaizeNet_only','evidence_abstain',0,m,np.isfinite(m))]
            if variant['rrf'] is not None:
                methods.append(('cached_INM_RRF',variant['rrf_name'],-1,variant['rrf'],np.isfinite(variant['rrf'])))
                cached[branch+'_cached_INM_RRF']=variant['rrf']
            for weight in WEIGHTS:
                for policy in ('missing_aware','missing_zero'):
                    fused,support=weighted(an,mn,weight,policy)
                    if weight==100:
                        assert np.array_equal(fused,an,equal_nan=True)
                    if policy=='missing_aware':
                        assert np.array_equal(fused[np.isfinite(an)&~np.isfinite(mn)],an[np.isfinite(an)&~np.isfinite(mn)],equal_nan=True)
                    methods.append(('weighted',policy,weight,fused,support))
            for name,policy,weight,score,support in methods:
                r,p,_=measure(score,genes,tests,f['original_n'])
                method_meta={**b,'method':name,'policy':policy,'weight_A':weight,'weight_M':100-weight if weight>=0 else -1}
                r.update(active_evidence_coverage=float(support.mean()),M_evidence_coverage=float(np.isfinite(m).mean()),A_evidence_coverage=float(np.isfinite(a).mean()))
                metrics.append({**method_meta,**r})
                for positive in p:
                    positive.update(method_meta)
                    positive['M_missing_state']=MSTATES[int(state[np.flatnonzero(genes==positive['gene_id_v5'])[0]])]
                    positives.append(positive)
        np.savez_compressed(CACHE/(f['uid']+'.npz'),**cached)
        audit.append({**base,'archive_path':f['archive_path'],'archive_sha256':f['archive_sha'],'test_seed_overlap':0,
            'effective_seed_v3_ids':'|'.join(f['native_seeds']),
            **{name:int(np.sum(state==code)) for code,name in MSTATES.items()},'candidate_count':len(genes),
            'candidate_hash_verified':True,'graph_rebuilt':False,'model_trained':False})
        inputs.add(Path(f['archive_path']))
        if i%20==0 or i==len(folds): print('FUSED',i,'/',len(folds),'elapsed',round(time.monotonic()-start,1),flush=True)
    assert checks==200,checks
    assert sha(net.paths[0])==net.initial_hash
    save('fold_metrics.csv',metrics);save('heldout_gene_ranks_and_hits.csv',positives)
    save('complementarity_per_fold.csv',overlaps);save('fold_audit.csv',audit);save('minmax_parameters.csv',normal)
    summarize(metrics,positives,overlaps)
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(inputs)]).to_csv(AUDIT/'input_manifest.csv',index=False,encoding='utf-8-sig')
    js(AUDIT/'run_receipt.json',dict(status='COMPLETED',frozen_folds=len(folds),prior_MaizeNet_folds_exactly_recovered=checks,
        metric_rows=len(metrics),graph_sha256_unchanged=net.initial_hash,graph_rebuilt=False,model_trained=False,
        normalization_did_not_use_test_labels=True,weights_A=list(WEIGHTS),runtime_seconds=time.monotonic()-start))

if __name__=='__main__':run()
