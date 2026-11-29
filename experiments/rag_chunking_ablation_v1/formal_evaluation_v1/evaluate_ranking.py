"""Run all frozen folds with source-masked and complete-evidence retrieval kept separate."""

from collections import defaultdict
import json
from hashlib import sha256
from pathlib import Path
from statistics import mean
import time

import numpy as np
from scipy.stats import rankdata

from build_cards import OUT, SCHEMES, old, read_csv, sha, write_csv, write_json
from fixed_branches import GOC, NET, GOBranch, Network, methods


CUTS=(50,100,500,1000)
BRANCHES=('semantic','semantic+INM','semantic+GO','semantic+GO+INM')
MODES=('masked_prediction','full_evidence_retrieval')
SPACES=('frozen_full_candidates','common_scorable')


def read_json(name):
    return json.loads((OUT/name).read_text(encoding='utf-8'))


def profile_scores(cosine, assignment, counts):
    values=np.where(assignment>=0,cosine[np.maximum(assignment,0)],0.)
    return np.divide(values.sum(axis=1,dtype=np.float64),counts,out=np.full(len(counts),np.nan),where=counts>0),values.sum(axis=1,dtype=np.float64)


class Corpus:
    def __init__(self):
        with (OUT/'source_maskable_gene_cards.jsonl').open(encoding='utf-8') as handle:
            cards=[json.loads(x) for x in handle]
        self.ids=np.array([r['gene_id_v5'] for r in cards]);self.pos={g:i for i,g in enumerate(self.ids)}
        assert len(self.pos)==len(cards)==25289 and np.array_equal(np.sort(self.ids),self.ids)
        progress=read_json('encoder_progress.json');text_path=OUT/'encoding_texts.json';texts=read_json(text_path.name)
        assert progress['total']==progress['done']==len(texts) and progress['text_sha256']==sha(text_path)
        self.vectors=np.load(OUT/'chunk_vectors.npy',mmap_mode='r',allow_pickle=False)
        assert self.vectors.shape==(len(texts),768) and np.allclose(np.linalg.norm(self.vectors,axis=1),1,atol=1e-5)
        lookup={text:i for i,text in enumerate(texts)}
        self.arm_index={}; self.arm_count={}
        options=['variants','variants_without_expression'] if any(f['mask_expression_source'] for f in read_json('frozen_folds.json')) else ['variants']
        for variant in options:
            for scheme in SCHEMES:
                lists=[r[variant][scheme] for r in cards]; n=np.array([len(x) for x in lists]); width=int(n.max())
                indexes=np.full((len(cards),width),-1,dtype=int)
                for i,segs in enumerate(lists):
                    indexes[i,:n[i]]=[lookup[t] for t in segs]
                self.arm_index[variant,scheme]=indexes;self.arm_count[variant,scheme]=n
        ids=(old.EMB/'maize_gene_ids.txt').read_text(encoding='utf-8-sig').splitlines()
        by_gene={g:i for i,g in enumerate(ids)}
        pool=np.load(old.EMB/'maize_gene_emb.npy',mmap_mode='r',allow_pickle=False)
        self.legacy=np.array(pool[[by_gene[g] for g in self.ids]],dtype=np.float32)
        self.legacy/=np.linalg.norm(self.legacy,axis=1)[:,None]
        with np.load(OUT/'query_vectors.npz',allow_pickle=False) as queries:
            self.query={k:queries[k]/np.linalg.norm(queries[k]) for k in queries.files}
        assert len(self.query)==7
        self.result={}

    def score(self, trait, mode, without_expression=False):
        variant='variants_without_expression' if without_expression else 'variants'
        key=trait,mode,variant
        if key not in self.result:
            chunk_cos=self.vectors@self.query[trait]
            context_cos=self.legacy@self.query[trait] if mode=='full_evidence_retrieval' else None
            scores={}
            for scheme in SCHEMES:
                n=self.arm_count[variant,scheme]
                avg,total=profile_scores(chunk_cos,self.arm_index[variant,scheme],n)
                scores[scheme]=avg if context_cos is None else (total+context_cos)/(n+1)
            self.result[key]=scores
        return self.result[key]


def measure(score, genes, tests, original):
    pos={g:i for i,g in enumerate(genes)}
    available=np.isfinite(score)
    vals=score[available];rank_min=np.zeros(len(genes),dtype=int);rank_max=rank_min.copy()
    rank_min[available]=rankdata(-vals,method='min').astype(int);rank_max[available]=rankdata(-vals,method='max').astype(int)
    harmonic=np.zeros(len(vals)+1);harmonic[1:]=np.cumsum(1/np.arange(1,len(vals)+1))
    out={};per=[];seen_n=sum(g in pos for g in tests)
    for g in tests:
        i=pos.get(g)
        state='scored' if i is not None and available[i] else 'absent_from_common_space' if i is None else 'candidate_unscored'
        lo,hi=(rank_min[i],rank_max[i]) if state=='scored' else (0,0)
        detail=dict(gene_id_v5=g,score_status=state,score=float(score[i]) if lo else None,
                    rank_min=int(lo) if lo else None,rank_max=int(hi) if lo else None,
                    expected_reciprocal_rank=float(harmonic[hi]-harmonic[lo-1])/(hi-lo+1) if lo else 0.)
        for k in CUTS:
            detail[f'expected_hit@{k}']=max(0,min(k,hi)-lo+1)/(hi-lo+1) if lo else 0.
            detail[f'definite_hit@{k}']=int(0<hi<=k)
            detail[f'possible_hit@{k}']=int(0<lo<=k)
        per.append(detail)
    tested_scored=sum(r['score_status']=='scored' for r in per)
    out.update(candidate_n=len(genes),scored_candidate_n=len(vals),score_coverage=len(vals)/len(genes) if len(genes) else None,
               original_test_n=original,covered_test_n=seen_n,scored_test_n=tested_scored,positive_coverage=tested_scored/original,
               candidate_positive_coverage=seen_n/original)
    total_rr=sum(r['expected_reciprocal_rank'] for r in per)
    out['MRR_original']=total_rr/original
    out['MRR_in_space']=total_rr/seen_n if seen_n else None
    for k in CUTS:
        total=sum(r[f'expected_hit@{k}'] for r in per)
        out[f'Recall@{k}_original']=total/original
        out[f'Recall@{k}_in_space']=total/seen_n if seen_n else None
        out[f'expected_hits@{k}']=total
        out[f'definite_hits@{k}']=sum(r[f'definite_hit@{k}'] for r in per)
        out[f'possible_hits@{k}']=sum(r[f'possible_hit@{k}'] for r in per)
    return out,per


def sanity_scores():
    a,b=measure(np.array([3.,2.,2.,np.nan]),['a','b','c','d'],['b','d','e'],3)
    assert a['scored_test_n']==1 and a['covered_test_n']==2
    assert abs(a['MRR_original']-(.5+1/3)/6)<1e-15
    assert b[0]['rank_min']==2 and b[0]['rank_max']==3 and b[2]['score_status']=='absent_from_common_space'
    assert all(abs(a[f'Recall@{k}_original']-1/3)<1e-15 for k in CUTS)


def check_historical_net(fold, genes, network, reference):
    expected_method='INM-SD' if fold['trait']=='tassel_branch_number' else 'INM-N'
    key=(fold['benchmark_id'],fold['split'],expected_method)
    prev=reference[key]
    metrics,_=measure(network,genes,fold['test'],fold['original_test_n'])
    for k in CUTS:
        assert abs(float(prev[f'Recall@{k}'])-metrics[f'Recall@{k}_in_space'])<1e-12,(key,k)
    assert abs(float(prev['MRR'])-metrics['MRR_in_space'])<1e-12,key


def fold_stat_keys():
    hits=[f'Recall@{k}_{d}' for k in CUTS for d in ('original','in_space')]
    return ['MRR_original','MRR_in_space','score_coverage','positive_coverage','candidate_positive_coverage']+hits


def metric_mean(rows, metric):
    keep=[r[metric] for r in rows if r.get(metric) is not None]
    return mean(keep) if keep else None


def summaries(metrics, positives):
    labels=('condition','space','strategy','branch','trait')
    groups=defaultdict(list);p_groups=defaultdict(list)
    for row in metrics: groups[tuple(row[k] for k in labels)].append(row)
    for row in positives: p_groups[tuple(row[k] for k in labels)].append(row)
    rows=[]
    for group, values in sorted(groups.items()):
        done=[r for r in values if r['status']=='COMPLETED']
        found=p_groups[group]
        stats={f'Mean_{metric}':metric_mean(done,metric) for metric in fold_stat_keys()}
        hits={f'distinct_{mark}_genes@{k}':len({r['gene_id_v5'] for r in found if r[f'{mark}_hit@{k}']}) if done else None for k in CUTS for mark in ('definite','possible')}
        rows.append(dict(zip(labels,group))|dict(folds_planned=len(values),folds_scored=len(done),
                    folds_with_tests_in_space=sum(r['covered_test_n']>0 for r in done),
                    test_appearances=sum(r['original_test_n'] for r in values),
                    reachable_test_appearances=sum(r['covered_test_n'] for r in done),
                    scored_test_appearances=sum(r['scored_test_n'] for r in done),
                    distinct_test_ids=len({r['gene_id_v5'] for r in found}) if done else None,
                    candidate_n_min=min((r['candidate_n'] for r in done),default=None),
                    candidate_n_max=max((r['candidate_n'] for r in done),default=None),**stats,**hits))
    macro=[];levels=defaultdict(list)
    for row in rows: levels[tuple(row[k] for k in labels[:4])].append(row)
    for group,values in sorted(levels.items()):
        m={f'Macro_{k}':metric_mean(values,f'Mean_{k}') for k in fold_stat_keys()}
        macro.append(dict(zip(labels[:4],group))|dict(traits_planned=len(values),traits_scored=sum(r['folds_scored']>0 for r in values),
            traits_with_tests_in_space=sum(r['folds_with_tests_in_space']>0 for r in values),folds_scored=sum(r['folds_scored'] for r in values),**m))
    write_csv('trait_metrics.csv',rows)
    write_csv('macro_metrics.csv',macro)


def paired_metrics(metrics):
    keys=('condition','space','trait','split','branch')
    baseline={tuple(r[k] for k in keys):r for r in metrics if r['strategy']=='S0' and r['status']=='COMPLETED'}
    pairs=[]
    for r in metrics:
        k=tuple(r[x] for x in keys)
        if r['strategy'] not in ('S2','S4','S5') or r['status']!='COMPLETED' or k not in baseline:
            continue
        b=baseline[k]
        assert (r['candidate_n'],r['original_test_n'],r['covered_test_n'])==(b['candidate_n'],b['original_test_n'],b['covered_test_n'])
        quantities=['MRR_original','MRR_in_space']+[f'Recall@{i}_{d}' for i in CUTS for d in ('original','in_space')]
        for metric in quantities:
            if r[metric] is not None and b[metric] is not None:
                value=r[metric]-b[metric]
                pairs.append(dict(zip(keys,k))|dict(strategy=r['strategy'],metric=metric,baseline=b[metric],alternative=r[metric],difference=value))
    write_csv('paired_vs_s0.csv',pairs)
    aggregates=defaultdict(list)
    by0=('condition','space','trait','branch','strategy','metric')
    for r in pairs: aggregates[tuple(r[k] for k in by0)].append(r['difference'])
    rows=[]
    for group,arr in sorted(aggregates.items()):
        a=np.array(arr); rows.append(dict(zip(by0,group))|dict(folds=len(arr),mean_delta=float(a.mean()),median_delta=float(np.median(a)),
                wins=int((a>1e-12).sum()),ties=int((abs(a)<=1e-12).sum()),losses=int((a<-1e-12).sum())))
    write_csv('paired_vs_s0_summary.csv',rows)


def run():
    sanity_scores(); start=time.perf_counter()
    folds=read_json('frozen_folds.json'); assert len(folds)==32
    corpus=Corpus(); crosswalk={r['gene_id_v5']:r['gene_id_original'] for r in read_csv(old.COMMON)}
    reference_file=old.EXP/'maize_trait_kg_v0_2/unified_model_evaluation_v1/grouped_benchmark_comparison.csv'
    reference={(r['benchmark_id'],r['split_id'],r['method']):r for r in read_csv(reference_file) if r['row_type']=='split' or (r['split_id']!='NA' and r['method'] in ('INM-SD','INM-N'))}
    files=[reference_file,NET/'full_binary_undirected_no_selfloops.npz',NET/'node_order.txt',GOC/'base.pkl',GOC/'BP_metadata.pkl',
           GOC/'BP_propagated.npz',GOC/'BP_terminal.npz',GOC/'BP_gene_to_reference_BMA.npy']
    historical_inputs={path:sha(path) for path in files}
    graph=Network(crosswalk); ontology=GOBranch(set().union(*(set(f['train']) for f in folds)))
    target=OUT/'candidate_scores';target.mkdir(exist_ok=True)
    per=[];all_metrics=[];audits=[]
    for index,f in enumerate(folds,1):
        genes=np.array(sorted(crosswalk.keys()-set(f['train'])))
        assert len(genes)==f['candidate_count'] and sha256('\n'.join(genes).encode()).hexdigest()==f['candidate_hash']
        assert set(f['test'])<=set(genes)
        at=np.array([corpus.pos[g] for g in genes]);inm=graph.score(f['trait'],f['train'],f['test'],genes)
        check_historical_net(f,genes,inm,reference)
        e,s,go_selected=ontology.score(f['train'],f['test'],genes)
        sm=corpus.score(f['trait'],'masked_prediction',f['mask_expression_source'])
        sf=corpus.score(f['trait'],'full_evidence_retrieval')
        sm={k:sm[k][at] for k in SCHEMES};sf={k:sf[k][at] for k in SCHEMES}
        shared=np.isfinite(inm)&np.logical_and.reduce([np.isfinite(sm[k])&np.isfinite(sf[k]) for k in SCHEMES])
        assert len(genes)>1000 and shared.sum()>1000
        arrays=dict(gene_id_v5=genes,mask_common_scorable=shared,raw_INM=inm,raw_GO_E_retrieval_only=e,raw_GO_S_retrieval_only=s)
        for mode,semantic in zip(MODES,(sm,sf)):
            for space,mask in zip(SPACES,(np.ones(len(genes),bool),shared)):
                ids=genes[mask];net=inm[mask] if mode!='masked_prediction' or not f['known_network_publication_overlap'] else np.full(len(ids),np.nan)
                for scheme in SCHEMES:
                    go=(e[mask],s[mask]) if mode=='full_evidence_retrieval' else None
                    sc=methods(semantic[scheme][mask],net,go)
                    for branch in BRANCHES:
                        meta=dict(condition=mode,space=space,trait=f['trait'],split=f['split'],strategy=scheme,branch=branch)
                        status='COMPLETED'; reason=''
                        if mode=='masked_prediction':
                            if branch in ('semantic+GO','semantic+GO+INM'):
                                status,reason='NA', 'GO and its annotation provenance excluded in strict prediction'
                            elif not f['heldout_source_resolvable']:
                                status,reason='NA', 'Held-out source could not be resolved'
                            elif branch=='semantic+INM' and f['known_network_publication_overlap']:
                                status,reason='NA', 'Held-out article overlaps the fixed INM data source'
                        if status=='COMPLETED':
                            metrics,rows=measure(sc[branch],ids,f['test'],f['original_test_n'])
                            all_metrics.append(meta|dict(status=status,reason=reason,**metrics))
                            per.extend(meta|x for x in rows)
                            arrays[f'{mode}__{space}__{scheme}__{branch.replace("+","_")}']=sc[branch]
                        else:
                            all_metrics.append(meta|dict(status=status,reason=reason,original_test_n=f['original_test_n']))
        out=target/f'{index:02d}_{f["trait"]}_{f["split"]}.npz'
        np.savez_compressed(out,**arrays)
        audits.append(dict(trait=f['trait'],split=f['split'],benchmark_id=f['benchmark_id'],candidate_count=len(genes),candidate_hash=f['candidate_hash'],
             test_genes_n=len(f['test']),tested_in_common=sum(g in ids for g in f['test']),train_genes_n=len(f['train']),
             candidate_conformity='EXACT',source_group_overlap=False,network_seed_overlap=False,known_inm_holdout_source_overlap=f['known_network_publication_overlap'],
             heldout_publications='|'.join(f['heldout_publications']),heldout_PMIDs='|'.join(f['heldout_PMIDs']),
             masked_GO_all_candidates=True,masked_legacy_card_all_candidates=True,masked_expression_source=f['mask_expression_source'],
             expression_source='GSE199932 measured B73 developmental transcriptome',original_INM_recall_and_MRR_match=True,GOE_selected_full_retrieval=go_selected,
             GO_S_new_reference_columns=len(ontology.extra),full_score_file=str(out),common_scored_count=int(shared.sum())))
        print('SCORED',index,'of 32',f['trait'],f['split'],'full',len(genes),'shared',int(shared.sum()),flush=True)
    # Skipped rows share the same schema, with blank cells signifying unavailable metrics.
    cols=list(dict.fromkeys(k for row in all_metrics for k in row))
    write_csv('per_split_metrics.csv',[{k:r.get(k) for k in cols} for r in all_metrics]);write_csv('heldout_gene_ranks.csv',per)
    write_csv('split_provenance_audit.csv',audits)
    summaries(all_metrics,per); paired_metrics(all_metrics)
    assert len(all_metrics)==32*2*2*4*4
    assert len({tuple(r[k] for k in ('condition','space','trait','split','strategy','branch')) for r in all_metrics})==len(all_metrics)
    for p,digest in historical_inputs.items(): assert sha(p)==digest
    cards_in=list(read_csv(OUT/'card_source_manifest.csv'))
    for row in cards_in: assert sha(Path(row['path']))==row['sha256']
    write_csv('scoring_source_manifest.csv',[dict(path=str(p),sha256=digest) for p,digest in historical_inputs.items()])
    write_json('evaluation_completed.json',dict(status='PASS',frozen_folds=len(folds),traits=len(corpus.query),
        candidate_tables=len(audits),per_split_metric_schema_rows=len(all_metrics),performed_evaluations=sum(r['status']=='COMPLETED' for r in all_metrics),
        grouped_historical_INM_metrics_match_folds=len(audits),source_files_verified=len(historical_inputs)+len(cards_in),
        network_graph_weights_changed=False,GO_method_changed=False,encoder_parameters_optimized_on_holdout=False,wall_seconds=time.perf_counter()-start))


if __name__=='__main__':
    run()
