"""Check stored arithmetic independently using score comparisons and searches."""
from pathlib import Path
import csv
import hashlib
import json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/'results'

def read(p):return pd.read_csv(p,encoding='utf-8-sig',keep_default_na=False,low_memory=False)
def numeric(v):return float(v) if str(v) not in ('','NA','nan') else np.nan
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def vector(cache,meta):
    a=cache[meta.branch+'_raw'];m=cache['MaizeNet_raw']
    if meta.method=='A_only':return a
    if meta.method=='MaizeNet_only':return m
    if meta.method=='cached_INM_RRF':return cache[meta.branch+'_cached_INM_RRF']
    a=cache[meta.branch+'_normalized'];m=cache['MaizeNet_normalized'];w=int(meta.weight_A)/100
    if w==1:return a
    ag=np.isfinite(a);mg=np.isfinite(m)
    if meta.policy=='missing_aware':
        result=w*np.nan_to_num(a,nan=0.)+(1-w)*np.nan_to_num(m,nan=0.)
        result[ag&~mg]=a[ag&~mg];result[mg&~ag]=m[mg&~ag];result[~ag&~mg]=np.nan
        return result
    active=(ag&(w>0))|(mg&((1-w)>0))
    return (w*np.nan_to_num(a,nan=0.)+(1-w)*np.nan_to_num(m,nan=0.)) if active.any() else np.full(len(a),np.nan)

def main():
    metrics=read(RES/'fold_metrics.csv');details=read(RES/'heldout_gene_ranks_and_hits.csv')
    audit=read(RES/'fold_audit.csv')
    assert len(audit)==237 and audit.test_seed_overlap.astype(int).eq(0).all()
    assert not audit.graph_rebuilt.astype(str).str.lower().eq('true').any()
    assert set(metrics.weight_A.astype(int))=={-1,0,50,70,90,100}
    strict=metrics[metrics.track.eq('direct_answer_masked_prediction')]
    assert set(strict.branch)=={'S2_masked'} and not strict.policy.str.contains('A2').any()
    assert strict.trait.nunique()==7 and strict.uid.nunique()==32
    count=0;robust=[];perfold=[]
    formal=read(Path('D:/cyq/maizeGene/experiments/rag_chunking_ablation_v1/formal_evaluation_v1/per_split_metrics.csv'))
    expected_baseline=0
    for uid,d in metrics.groupby('uid',sort=False):
        with np.load(ROOT/'cache'/f'{uid}.npz',allow_pickle=False) as z:
            cache={k:z[k].copy() for k in z.files}
        genes=cache['gene_id_v5'];tests=set(genes[cache['test_mask']]);lookup={g:i for i,g in enumerate(genes)}
        signed=hashlib.sha256('\n'.join(sorted(genes)).encode()).hexdigest()
        assert signed==d.candidate_sha256.iloc[0]
        assert np.array_equal(np.isfinite(cache['MaizeNet_raw']),cache['MaizeNet_state']==0)
        missing=cache['MaizeNet_state']!=0
        assert np.isnan(cache['MaizeNet_raw'][missing]).all()
        for branch in d.branch.unique():
            raw=cache[branch+'_raw']; norm=cache[branch+'_normalized'];valid=np.isfinite(raw)
            expected=(raw[valid]-raw[valid].min())/np.ptp(raw[valid]) if np.ptp(raw[valid])>0 else np.zeros(valid.sum())
            np.testing.assert_array_equal(norm[valid],expected)
        for r in d.itertuples():
            score=vector(cache,r);valid=np.isfinite(score);sv=np.sort(score[valid]);n=len(sv)
            positives=np.array([lookup[g] for g in tests if valid[lookup[g]]],int)
            val=score[positives]
            lo=n-np.searchsorted(sv,val,side='right')+1
            hi=n-np.searchsorted(sv,val,side='left')
            hn=np.r_[0,np.cumsum(1/np.arange(1,n+1))]
            reciprocal=np.sum((hn[hi]-hn[lo-1])/(hi-lo+1))
            orig=int(r.original_positive_count)
            actual_order=np.flatnonzero(valid);actual_order=actual_order[np.lexsort((genes[actual_order],-score[actual_order]))]
            for k in (50,100,500,1000):
                exp=float(np.clip((k-lo+1)/(hi-lo+1),0,1).sum())
                # CSV names containing @ are not valid namedtuple attributes.
                source=d.loc[(d['method']==r.method)&(d['policy']==r.policy)&(d['branch']==r.branch)&(d['weight_A']==r.weight_A)&(d['track']==r.track)].iloc[0]
                assert abs(exp-numeric(source[f'expected_hits@{k}']))<2e-12
                actual=len(set(genes[actual_order[:k]])&tests)
                assert actual==int(source[f'actual_hits@{k}'])
                if n:assert abs(exp/orig-numeric(source[f'Recall@{k}_original']))<2e-12
            if n:assert abs(reciprocal/orig-numeric(r.MRR_original))<2e-12
            assert abs(valid.mean()-numeric(r.algebraic_score_coverage))<2e-12
            if r.method=='weighted' and int(r.weight_A)==100:
                base=d[(d.branch==r.branch)&(d.track==r.track)&(d.method=='A_only')].iloc[0]
                assert abs(numeric(base.MRR_original)-numeric(r.MRR_original))<2e-12
                for k in (50,100,500,1000):assert abs(numeric(base[f'Recall@{k}_original'])-numeric(source[f'Recall@{k}_original']))<2e-12
            if uid.startswith('formal') and r.method in ('A_only','cached_INM_RRF'):
                cond='masked_prediction' if r.branch=='S2_masked' else 'full_evidence_retrieval'
                branch=('semantic' if r.method=='A_only' else 'semantic+INM') if r.branch=='S2_masked' else ('semantic+GO' if r.method=='A_only' else 'semantic+GO+INM')
                ref=formal[(formal.condition==cond)&(formal.space=='frozen_full_candidates')&(formal.strategy=='S2')&(formal.trait==r.trait)&(formal['split']==r.split)&(formal.branch==branch)].iloc[0]
                assert abs(numeric(ref.MRR_original)-numeric(r.MRR_original))<2e-12
                for k in (50,100,500,1000): assert abs(numeric(ref[f'Recall@{k}_original'])-numeric(source[f'Recall@{k}_original']))<2e-12
                expected_baseline+=1
            count+=1
        # A tie-robust unique hit must be definite in one branch and not even
        # possible in the other, not merely depend on alphabetical display.
        for branch in d.branch.unique():
            a=cache[branch+'_raw'];m=cache['MaizeNet_raw']; asv=np.sort(a[np.isfinite(a)]);msv=np.sort(m[np.isfinite(m)])
            for k in (50,100,500,1000):
                ade=set();apo=set();mde=set();mpo=set()
                for g in tests:
                    idx=lookup[g]
                    for values,s,defs,poss in [(asv,a[idx],ade,apo),(msv,m[idx],mde,mpo)]:
                        if not np.isfinite(s):continue
                        low=len(values)-np.searchsorted(values,s,'right')+1;high=len(values)-np.searchsorted(values,s,'left')
                        if high<=k:defs.add(g)
                        if low<=k:poss.add(g)
                meta=d[d.branch==branch].iloc[0]
                robust.append(dict(uid=uid,family=meta.family,track=meta.track,branch=branch,trait=meta.trait,split=meta.split,K=k,
                    robust_A_only_positive_hits=len(ade-mpo),robust_M_only_positive_hits=len(mde-apo),
                    robust_A_only_ids='|'.join(sorted(ade-mpo)),robust_M_only_ids='|'.join(sorted(mde-apo))))
    assert count==len(metrics) and expected_baseline==128
    robust=pd.DataFrame(robust);robust.to_csv(RES/'complementarity_tie_robust_per_fold.csv',index=False,encoding='utf-8-sig')
    keys=['family','track','branch','trait','K'];rs=robust.groupby(keys)[['robust_A_only_positive_hits','robust_M_only_positive_hits']].mean().reset_index()
    rs.to_csv(RES/'complementarity_tie_robust_summary.csv',index=False,encoding='utf-8-sig')
    result=dict(status='PASS',verified_fold_method_rows=count,verified_frozen_folds=len(audit),
        formal_cached_baseline_metric_rows_exactly_matched=expected_baseline,strict_S2_folds=32,strict_traits=7,
        no_GO_in_strict=True,all_A100_endpoints_match_baseline=True,all_minmax_and_fusion_arithmetic_checked=True,
        all_actual_hit_counts_independently_checked=True,MRR_exact_tie_expectation_checked=True,
        all_original_M_missing_scores_remain_NA=True)
    (ROOT/'audit/verification.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result,indent=2))

if __name__=='__main__': main()
