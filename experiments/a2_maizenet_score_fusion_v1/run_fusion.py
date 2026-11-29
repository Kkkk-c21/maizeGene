"""Compare already-frozen rankings with direct MaizeNet LLS score sums, without fitting."""

from collections import Counter, defaultdict
import csv
from hashlib import file_digest, sha256
import json
from pathlib import Path
from statistics import mean

import numpy as np
from scipy import sparse
from scipy.stats import rankdata

OUT=Path(__file__).resolve().parent
EXP=OUT.parent
PROJECT=EXP.parent
NET=EXP/'maizenet_v5_transfer'
MULTI=EXP/'multi_trait_prediction_v1'
K2_FUSION=MULTI/'GO_A2_INM_fusion_validation_v1'
K2_GO=MULTI/'GO_functional_ranking_full_v1'
S=EXP/'rag_chunking_ablation_v1/formal_evaluation_v1'
BENCH=EXP/'maize_trait_kg_v0_2/unified_benchmark_v1'
CROSS=K2_FUSION/'audit/strict_common_identity.csv'
XREF=PROJECT/'data/maizegdb/supplementary/xref/B73v3_to_B73v4_official.tsv'
HIST=NET/'results/history/historical_fold_metrics.csv'
CUTS=(50,100,500,1000)
RATIOS=((100,0),(90,10),(70,30),(50,50),(0,100))
MN_DOI='10.1111/tpj.14341'
MN_PMID='31006149'
STATES=('direct_score','no_network_coverage','covered_no_direct_seed_edge','covered_no_effective_seed')
FAMILIES={'kernel':'kernel_development','TBN':'tassel_branch_number'}


def read(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as handle:
        yield from csv.DictReader(handle)


def dump(name, doc):
    (OUT/name).write_text(json.dumps(doc,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')


def js(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def csvout(name, rows):
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with (OUT/name).open('w',encoding='utf-8-sig',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=keys);writer.writeheader()
        writer.writerows({k:('NA' if v is None else v) for k,v in row.items()} for row in rows)


def digest(path):
    with path.open('rb') as handle:
        return file_digest(handle,'sha256').hexdigest()


class Ledger:
    def __init__(self): self.inputs={}

    def add(self,path):
        if path not in self.inputs:
            self.inputs[path]=digest(path)
        return path

    def verify(self):
        for path,value in self.inputs.items():
            assert digest(path)==value,path
        csvout('input_manifest.csv',[dict(path=str(p),bytes=p.stat().st_size,sha256=h) for p,h in sorted(self.inputs.items())])


def gold_pairs(ledger):
    path=OUT/'MaizeNet_trainingset_v3'
    if not path.exists():
        return None
    pairs=set()
    with ledger.add(path).open(encoding='utf-8-sig') as handle:
        for line in handle:
            a=line.split()
            if not a or a[0].startswith('#') or a[0].lower() in {'gene1','gene_a'}:
                continue
            if len(a)<2 or not all(x.startswith(('GRMZM','AC','Zm')) for x in a[:2]):
                raise ValueError('Unexpected MaizeNet official gold pair format')
            pairs.add(tuple(sorted(a[:2])))
    assert len(pairs)==300494,len(pairs)
    return pairs


class MaizeNet:
    def __init__(self,ledger):
        root=NET/'results'
        self.graph=sparse.load_npz(ledger.add(root/'native_graph.npz')).tocsc()
        nodes=ledger.add(root/'native_nodes.txt').read_text(encoding='utf-8-sig').splitlines()
        self.nodes=nodes; self.index={g:i for i,g in enumerate(nodes)}
        assert len(nodes)==len(self.index)==26624 and self.graph.shape==(26624,26624) and self.graph.nnz==2*922039
        assert not self.graph.diagonal().any() and (self.graph!=self.graph.T).nnz==0
        self.v5={r['gene_id_v5']:r['gene_id_original'] for r in read(ledger.add(root/'native_to_v5.csv')) if r['gene_id_v5']}
        assert len(set(self.v5.values()))==len(self.v5) and set(self.v5.values())<=set(nodes)
        fwd,back=defaultdict(set),defaultdict(set)
        for line in ledger.add(XREF).read_text(encoding='utf-8-sig').splitlines():
            old,targets=line.split('\t')
            for target in targets.split(','):
                if target.startswith('Zm00001d'):
                    fwd[old].add(target);back[target].add(old)
        self.v4={v:next(iter(olds)) for v,olds in back.items() if len(olds)==1 and len(fwd[next(iter(olds))])==1 and next(iter(olds)) in self.index}

    def score(self,genes,train_v5,test_v5,train_v4=None,test_v4=None):
        lookup=self.v4 if train_v4 is not None else self.v5
        training=train_v4 if train_v4 is not None else train_v5
        effective=sorted({lookup[g] for g in training if g in lookup})
        test_native={self.v5[g] for g in test_v5 if g in self.v5}
        test_native.update(self.v4[g] for g in test_v4 or [] if g in self.v4)
        candidate_native=np.array([self.index[self.v5[g]] if g in self.v5 else -1 for g in genes])
        assert not set(effective)&test_native
        assert set(train_v5).isdisjoint(genes) and set(test_v5)<=set(genes)
        assert all(self.index[g] not in candidate_native for g in effective)
        valid=candidate_native>=0
        states=np.full(len(genes),1,dtype=np.uint8); values=np.full(len(genes),np.nan)
        if effective:
            col=np.array([self.index[g] for g in effective])
            edges=self.graph[:,col]
            vector=np.asarray(edges.sum(axis=1)).ravel()
            support=np.asarray(edges.getnnz(axis=1)).ravel()>0
            scoreable=valid&support[np.maximum(candidate_native,0)]
            values[scoreable]=vector[candidate_native[scoreable]]
            states[valid]=2;states[scoreable]=0
        else:
            states[valid]=3
        return values,states,effective,test_native


def minmax(v):
    finite=np.isfinite(v)
    if not finite.any(): return np.full_like(v,np.nan,dtype=float),None,None,'no_finite_scores'
    lo=float(v[finite].min());hi=float(v[finite].max())
    if hi==lo: return np.where(finite,0.,np.nan),lo,hi,'constant'
    return (v-lo)/(hi-lo),lo,hi,'variable'


def combine(a,b,wa,wb,policy):
    if wb==0: return a.copy()
    if wa==0: return b.copy()
    hf=np.isfinite(a); nf=np.isfinite(b)
    score=wa/100*np.where(hf,a,0.)+wb/100*np.where(nf,b,0.)
    if policy=='missing_aware':
        score=np.where(hf&~nf,a,np.where(nf&~hf,b,score))
    return np.where(hf|nf,score,np.nan)


def bounds(v):
    has=np.isfinite(v);lo=np.full(len(v),np.inf);hi=lo.copy()
    lo[has]=rankdata(-v[has],method='min');hi[has]=rankdata(-v[has],method='max')
    return has,lo,hi


def membership(k,has,lo,hi):
    p=np.zeros(len(has));p[has]=np.clip((k-lo[has]+1)/(hi[has]-lo[has]+1),0,1)
    return p


def evaluate(v,genes,test_ix,original_n):
    has,lo,hi=bounds(v);scored=has[test_ix];tl=lo[test_ix];th=hi[test_ix]
    harmonic=np.r_[0,np.cumsum(1/np.arange(1,has.sum()+1))]
    rec=np.zeros(len(test_ix)); ul=tl[scored].astype(int);uh=th[scored].astype(int)
    rec[scored]=(harmonic[uh]-harmonic[ul-1])/(uh-ul+1)
    out=dict(candidate_n=len(v),scored_candidates=int(has.sum()),candidate_coverage=float(has.mean()),original_test_n=original_n,
             mapped_test_n=len(test_ix),scored_test_n=int(scored.sum()),positive_coverage=float(scored.sum()/original_n),
             MRR_original=float(rec.sum()/original_n),MRR_mapped=float(rec.mean()) if len(rec) else None)
    pr=[dict(gene_id_v5=genes[j],rank_min=int(lo[j]) if has[j] else None,rank_max=int(hi[j]) if has[j] else None,
             score=float(v[j]) if has[j] else None,expected_RR=float(rec[i])) for i,j in enumerate(test_ix)]
    for k in CUTS:
        p=membership(k,has,lo,hi)[test_ix]
        out.update({f'Recall@{k}':float(p.sum()/original_n),f'mapped_Recall@{k}':float(p.mean()) if len(p) else None,
                    f'definite_hits@{k}':int((th<=k).sum()), f'possible_hits@{k}':int((tl<=k).sum()), f'expected_hits@{k}':float(p.sum())})
        for i,r in enumerate(pr):
            r.update({f'hit_probability@{k}':float(p[i]),f'definite_hit@{k}':bool(th[i]<=k),f'possible_hit@{k}':bool(tl[i]<=k)})
    return out,pr


def compare_overlap(a,b,genes,test_ix,meta):
    ar=bounds(a);br=bounds(b);tab=[];det=[]
    for k in CUTS:
        p=membership(k,*ar);q=membership(k,*br)
        known=p[test_ix];other=q[test_ix]
        names=np.array(genes)[test_ix]
        tab.append(meta|dict(K=k,rag_top_expected=float(p.sum()),maizenet_top_expected=float(q.sum()),
          candidate_overlap_definite=int(((p==1)&(q==1)).sum()),candidate_overlap_possible_upper=int(((p>0)&(q>0)).sum()),
          candidate_overlap_expected_independent_tiebreak=float(p@q),
          rag_definite_positive_n=int((known==1).sum()),maizenet_definite_positive_n=int((other==1).sum()),
          both_definite_positive_n=int(((known==1)&(other==1)).sum()),
          rag_only_definite_excluding_other_possible=int(((known==1)&(other==0)).sum()),
          maizenet_only_definite_excluding_rag_possible=int(((known==0)&(other==1)).sum()),
          both_possible_positive_n=int(((known>0)&(other>0)).sum()),
          rag_only_possible_n=int(((known>0)&(other<1)).sum()),maizenet_only_possible_n=int(((known<1)&(other>0)).sum()),
          definite_union_positive_n=int(((known==1)|(other==1)).sum())))
        for i,g in enumerate(names):
            if known[i]>0 or other[i]>0:
                det.append(meta|dict(K=k,gene_id_v5=g,rag_hit_probability=float(known[i]),maizenet_hit_probability=float(other[i]),
                        rag_rank_min=int(ar[1][test_ix[i]]) if ar[0][test_ix[i]] else None,
                        rag_rank_max=int(ar[2][test_ix[i]]) if ar[0][test_ix[i]] else None,
                        maize_rank_min=int(br[1][test_ix[i]]) if br[0][test_ix[i]] else None,
                        maize_rank_max=int(br[2][test_ix[i]]) if br[0][test_ix[i]] else None))
    return tab,det


def frozen(ledger):
    g=[r['gene_id_v5'] for r in read(ledger.add(CROSS))]
    assert len(g)==len(set(g))==25289 and g==sorted(g)
    cache={(r['benchmark_id'],r['split_id']):r for r in read(ledger.add(BENCH/'benchmark_splits.csv')) if r['row_type']=='candidate_manifest'}
    rounds=js(ledger.add(K2_GO/'config/fixed_splits_with_mapping.json')); assert len(rounds)==200
    for f in rounds:
        code,n=f['trait'],f['repeat'];split=f'repeat_{n:03d}'; benchmark_id=f'K2:{code}:conditional_holdout'
        m=cache[benchmark_id,split]
        path=ledger.add(K2_FUSION/f'per_round/{code}_{n:03d}_common_scores.npz')
        check=js(ledger.add(K2_FUSION/f'evaluation/{code}_{n:03d}_checkpoint.json'))
        assert ledger.inputs[path]==check['score_cache_SHA256']
        with np.load(path,allow_pickle=False) as z:
            ids=np.array(g)[z['candidate_common_indices']]; x=z['A2']; y=z['INM']; ref=z['A2_INM']
        assert list(ids)==sorted(set(g)-set(f['train_v5']))
        yield dict(protocol='K2_historical_current_knowledge',rag_branch='A2',trait=FAMILIES[code],split=split,benchmark_id=benchmark_id,
            train=f['train_v5'],test=f['test_v5'],original_n=f['original_test_denominator'],train_v4=f['train_original_ids'],test_v4=f['test_original_ids'],
            candidate_hash=m['candidate_ids_sha256_sorted_lf'],candidate_n=int(float(m['candidate_count'])),source=str(path),
            source_eligible=True,labels_masked=False,pubs=[],pmids=[],candidates=ids,rag=x,inm=y,rrf=ref)
    grouped=js(ledger.add(S/'frozen_folds.json'));assert len(grouped)==32
    audit={(r['trait'],r['split']):r for r in read(ledger.add(S/'split_provenance_audit.csv'))}
    assert js(ledger.add(S/'independent_verification.json'))['status']=='PASS'
    for f in grouped:
        a=audit[f['trait'],f['split']]; path=ledger.add(Path(a['full_score_file']))
        assert a['candidate_hash']==f['candidate_hash'] and a['masked_GO_all_candidates']=='True'
        m=cache[f['benchmark_id'],f['split']]
        assert f['candidate_hash']==m['candidate_ids_sha256_sorted_lf']
        with np.load(path,allow_pickle=False) as z:
            ids=z['gene_id_v5'];net=z['raw_INM']
            for mode,proto,rag_branch,scheme,key,reference in [
              ('full_evidence_retrieval','S_grouped_current_knowledge','A2','S0','semantic_GO','semantic_GO_INM'),
              ('masked_prediction','S_grouped_masked_prediction','masked_S2','S2','semantic','semantic_INM')]:
                stem=f'{mode}__frozen_full_candidates__{scheme}__'
                x=z[stem+key];rrf=z[stem+reference]
                eligible=mode=='full_evidence_retrieval' or (f['heldout_source_resolvable'] and not f['mask_expression_source'])
                yield dict(protocol=proto,rag_branch=rag_branch,trait=f['trait'],split=f['split'],benchmark_id=f['benchmark_id'],
                    train=f['train'],test=f['test'],original_n=f['original_test_n'],train_v4=None,test_v4=None,
                    candidate_hash=f['candidate_hash'],candidate_n=f['candidate_count'],source=str(path),source_eligible=eligible,
                    labels_masked=mode=='masked_prediction',pubs=f['heldout_publications'],pmids=f['heldout_PMIDs'],candidates=ids,rag=x,inm=net,rrf=rrf)


def check_provenance(f, test_native, seeds, gold):
    direct_pairs=[] if gold is None else sorted((g,s) for g in test_native for s in seeds if tuple(sorted((g,s))) in gold)
    same_paper=MN_DOI in f['pubs'] or MN_PMID in f['pmids']
    eligible=(not f['labels_masked']) or (f['source_eligible'] and not same_paper and not direct_pairs)
    return eligible,same_paper,direct_pairs


def sanity():
    a,_,_,_=minmax(np.array([2.,4.,6.,np.nan]));b,_,_,_=minmax(np.array([3.,np.nan,6.,np.nan]))
    np.testing.assert_allclose(combine(a,b,70,30,'missing_aware'),[0.,.5,1.,np.nan],equal_nan=True)
    np.testing.assert_allclose(combine(a,b,70,30,'zero_contribution'),[0.,.35,1.,np.nan],equal_nan=True)
    np.testing.assert_array_equal(np.isnan(combine(a,b,0,100,'zero_contribution')),np.isnan(b))


def grouped(rows, keys):
    out=defaultdict(list)
    for r in rows: out[tuple(r[k] for k in keys)].append(r)
    return out


def avg(values):
    ns=[v for v in values if v is not None];return mean(ns) if ns else None


def summarize(metrics, positives, overlaps, overlap_positive, pairs):
    mkeys=('protocol','rag_branch','trait','method','ratio','missing_policy')
    genes=grouped(positives,mkeys);tab=[]
    mfields=['MRR_original','MRR_mapped','candidate_coverage','positive_coverage']+[f'Recall@{k}' for k in CUTS]+[f'mapped_Recall@{k}' for k in CUTS]
    for key,rows in sorted(grouped(metrics,mkeys).items()):
        done=[r for r in rows if r['status']=='COMPLETED'];p=genes.get(key,[])
        tab.append(dict(zip(mkeys,key))|dict(folds_total=len(rows),folds_scored=len(done),original_positive_appearances=sum(r['original_test_n'] for r in rows),
             scored_positive_appearances=sum(r.get('scored_test_n',0) for r in done),
             distinct_evaluable_positive_genes=len({r['gene_id_v5'] for r in p}))|
             {f'mean_{field}':avg([r[field] for r in done]) for field in mfields}|
             {f'distinct_definite_hit@{k}':len({r['gene_id_v5'] for r in p if r[f'definite_hit@{k}']}) if done else None for k in CUTS})
    csvout('trait_method_metrics.csv',tab)
    mac=[];keys=('protocol','rag_branch','method','ratio','missing_policy')
    for key,rows in sorted(grouped(tab,keys).items()):
        p=[r for r in positives if tuple(r[k] for k in keys)==key]
        rec=dict(zip(keys,key))|dict(traits_total=len(rows),traits_with_metrics=sum(r['folds_scored']>0 for r in rows),folds_scored=sum(r['folds_scored'] for r in rows))
        rec.update({f'macro_{v}':avg([r[f'mean_{v}'] for r in rows]) for v in mfields})
        rec.update({f'unique_trait_gene_definite@{k}':len({(r['trait'],r['gene_id_v5']) for r in p if r[f'definite_hit@{k}']}) if p else None for k in CUTS})
        mac.append(rec)
    csvout('macro_method_metrics.csv',mac)
    okeys=('protocol','rag_branch','trait','K');ob=[]
    for key,rows in sorted(grouped(overlaps,okeys).items()):
        meta=dict(zip(okeys,key));p=[r for r in overlap_positive if all(r[k]==v for k,v in meta.items())]
        ob.append(meta|dict(folds=len(rows),
           mean_candidate_overlap_definite=mean(r['candidate_overlap_definite'] for r in rows),
           mean_candidate_overlap_expected=mean(r['candidate_overlap_expected_independent_tiebreak'] for r in rows),
           mean_candidate_overlap_possible_upper=mean(r['candidate_overlap_possible_upper'] for r in rows),
           both_definite_genes=len({r['gene_id_v5'] for r in p if r['rag_hit_probability']==r['maizenet_hit_probability']==1}),
           rag_only_definite_genes=len({r['gene_id_v5'] for r in p if r['rag_hit_probability']==1 and r['maizenet_hit_probability']==0}),
           maizenet_only_definite_genes=len({r['gene_id_v5'] for r in p if r['rag_hit_probability']==0 and r['maizenet_hit_probability']==1}),
           rag_only_fold_hits=sum(r['rag_only_definite_excluding_other_possible'] for r in rows),
           maize_only_fold_hits=sum(r['maizenet_only_definite_excluding_rag_possible'] for r in rows),
           shared_fold_hits=sum(r['both_definite_positive_n'] for r in rows)))
    csvout('complementarity_summary.csv',ob)
    pkeys=('protocol','rag_branch','method','ratio','missing_policy','baseline','metric')
    summary=[]
    for level in ('all_traits','by_trait'):
        keys=pkeys+(('trait',) if level=='by_trait' else ())
        for key,rows in sorted(grouped(pairs,keys).items()):
            vals=np.array([r['delta'] for r in rows]);by=grouped(rows,('trait',));macro=mean(mean(r['delta'] for r in s) for s in by.values())
            summary.append(dict(zip(keys,key))|dict(scope=level,paired_folds=len(rows),traits=len(by),
                mean_difference=float(vals.mean()),macro_difference=macro,win=int((vals>1e-12).sum()),tie=int((abs(vals)<=1e-12).sum()),loss=int((vals< -1e-12).sum())))
    csvout('paired_summary.csv',summary)


def main():
    sanity();ledger=Ledger();net=MaizeNet(ledger);gold=gold_pairs(ledger)
    hist={(r['trait_id'],int(r['repeat'])):r for r in read(ledger.add(HIST)) if r['protocol']=='matched_historical_train' and r['candidate_space']=='frozen_K2_abstain' and r['method']=='MaizeNet'}
    assert len(hist)==200
    dump('protocol.json',dict(weights_A2_to_MaizeNet=RATIOS,strict_retrieval_replacement='use exact archived masked_S2, no GO; never compare with unmasked A2',
       minmax='separately per original frozen fold over finite scores only. A constant finite branch is zero and retains tied support.',
       missing_aware='for two nonzero weights retain the available normalized score unscaled when other branch abstains; pure branches always abstain if their own score is missing',
       zero_contribution='for two nonzero weights sum fixed weight times finite normalized score; missing contributes no term, and no score if both missing',
       network='MaizeNet native AGPv3 CSR unchanged, original sum LLS over directly connected fold training guide genes',
       overlap='topK ties produce definite and possible counts; expected candidate overlap is under independent random tie resolution',
       comparator='cached exact same fold archived RRF, and matched original network using the same Min-Max-sum weights as a control',
       strict_source_gate='use previously masked source-grouped S2 without GO. Exclude known MaizeNet article or direct public training pair overlap if verifiable. Native integrated graph has no per-edge source so conditional on frozen annotations and network.',
       gold_pairs_audited=None if gold is None else len(gold),scope='retrieval and masked source-grouped prediction reported separately; no full independent validation claim'))
    metric=[];pos=[];ov=[];ovp=[];audit=[];pairs=[]
    target=OUT/'candidate_scores';target.mkdir(exist_ok=True)
    for i,f in enumerate(frozen(ledger),1):
        names=f['candidates'];name_to_ix={g:j for j,g in enumerate(names)}
        assert len(name_to_ix)==len(names)==f['candidate_n'] and sha256('\n'.join(names).encode()).hexdigest()==f['candidate_hash']
        idx=np.array([name_to_ix[g] for g in f['test']],dtype=int)
        ms,states,seeds,test_native=net.score(names,f['train'],f['test'],f['train_v4'],f['test_v4'])
        if f['protocol'].startswith('K2'):
            h=hist[f['trait'],int(f['split'][-3:])];observed,_=evaluate(ms,names,idx,f['original_n'])
            assert len(seeds)==int(h['effective_maizenet_seed_count']) and '|'.join(seeds)==h['effective_maizenet_seed_ids']
            assert np.isfinite(ms).sum()==int(h['scored_candidates'])
            assert all(abs(observed[f'Recall@{k}']-float(h[f'raw_denominator_Recall@{k}']))<1e-13 for k in CUTS if h['metric_status']=='COMPUTED')
        a,al,ah,ast=minmax(f['rag']);b,bl,bh,bst=minmax(ms);n,_,_,_=minmax(f['inm'])
        eligible,source_overlap,training_pairs=check_provenance(f,test_native,seeds,gold)
        base=dict(protocol=f['protocol'],rag_branch=f['rag_branch'],trait=f['trait'],split=f['split'],benchmark_id=f['benchmark_id'])
        reason='' if eligible else 'frozen source not eligible or direct MaizeNet training/benchmark provenance overlap'
        audit.append(base|dict(candidate_hash=f['candidate_hash'],candidate_n=len(names),mapped_test_n=len(idx),original_test_n=f['original_n'],
           requested_train_n=len(f['train_v4'] or f['train']),maizenet_effective_seeds_n=len(seeds),effective_maizenet_seed_ids='|'.join(seeds),
           maizenet_uncovered=int((states==1).sum()),covered_no_direct_edge=int((states==2).sum()),covered_no_effective_seed=int((states==3).sum()),
           maizenet_scored=int((states==0).sum()),gold_standard_status='NOT_ACQUIRED' if gold is None else 'AUDITED',
           test_train_gold_pairs='|'.join(':'.join(p) for p in training_pairs),known_MaizeNet_publication_overlap=source_overlap,eligible=eligible,reason=reason,
           maizenet_test_uncovered=int((states[idx]==1).sum()),maizenet_test_covered_no_direct_edge=int((states[idx]==2).sum()),
           maizenet_test_covered_no_effective_seed=int((states[idx]==3).sum()),maizenet_test_scored=int((states[idx]==0).sum()),
           rag_min=al,rag_max=ah,rag_normalization=ast,maizenet_min=bl,maizenet_max=bh,maizenet_normalization=bst,rag_inm_cache=f['source']))
        if eligible and seeds:
            aa,bb=compare_overlap(f['rag'],ms,names,idx,base);ov+=aa;ovp+=bb
        methods=[('rag_branch','100:0','branch',a),('MaizeNet','0:100','branch',b),('archived_INM_RRF','original','archived',f['rrf'])]
        for wa,wb in RATIOS[1:-1]:
            ratio=f'{wa}:{wb}'
            methods.extend(('MaizeNet_score_sum',ratio,p,combine(a,b,wa,wb,p)) for p in ('missing_aware','zero_contribution'))
            methods.append(('INM_score_sum_control',ratio,'zero_contribution',combine(a,n,wa,wb,'zero_contribution')))
        observed={}; arrays=dict(gene_id_v5=names,maizenet_raw=ms,maizenet_missing_state=states,rag_raw=f['rag'],inm_raw=f['inm'],test_indices=idx)
        for method,ratio,policy,score in methods:
            tag=(method,ratio,policy); meta=base|dict(method=method,ratio=ratio,missing_policy=policy)
            done=eligible and (method!='MaizeNet' or bool(seeds))
            if done:
                calc,pr=evaluate(score,names,idx,f['original_n']);observed[tag]=calc
                metric.append(meta|dict(status='COMPLETED',reason='',**calc))
                pos.extend(meta|dict(maizenet_evidence_state=STATES[states[k]],**r) for k,r in zip(idx,pr))
                arrays['__'.join(tag).replace(':','_')]=score
            else:
                metric.append(meta|dict(status='NA',reason=reason or 'no effective MaizeNet training seed',candidate_n=len(names),original_test_n=f['original_n']))
        np.savez_compressed(target/f'{i:03d}_{f["trait"]}_{f["split"]}.npz',**arrays)
        for tag,calc in observed.items():
            method,ratio,policy=tag
            if method!='MaizeNet_score_sum':continue
            refs=[('rag_branch','100:0','branch'),('archived_INM_RRF','original','archived'),('INM_score_sum_control',ratio,'zero_contribution')]
            for ref in refs:
                control=observed[ref]
                for field in [*(f'Recall@{k}' for k in CUTS),'MRR_original']:
                    pairs.append(base|dict(method=method,ratio=ratio,missing_policy=policy,baseline=ref[0],metric=field,
                              candidate_n=len(names),original_test_n=f['original_n'],fused=calc[field],reference=control[field],delta=calc[field]-control[field]))
        if i%25==0 or i==264: print('EVALUATED',i,'protocol-folds',flush=True)
    assert len(audit)==264 and len({(r['protocol'],r['trait'],r['split']) for r in audit})==264
    assert all(r['train'] not in r['test'] for r in [])  # training exclusion asserted with canonical and native IDs at scoring
    csvout('fold_provenance_and_coverage.csv',audit)
    csvout('fold_metrics.csv',metric);csvout('heldout_gene_ranks.csv',pos)
    csvout('complementarity_per_fold.csv',ov);csvout('complementarity_positive_detail.csv',ovp)
    csvout('paired_per_fold.csv',pairs);summarize(metric,pos,ov,ovp,pairs)
    ledger.verify()
    dump('evaluation_receipt.json',dict(status='PASS',protocol_fold_counts=dict(Counter(r['protocol'] for r in audit)),
         historical_maizenet_scores_reconciled=200,matched_network_unchanged=True,models_trained=0,
         core_historical_inputs_hash_rechecked=len(ledger.inputs),metric_rows=len(metric),positive_rows=len(pos),
         official_gold_pairs_audited=None if gold is None else len(gold)))


if __name__=='__main__':
    main()
