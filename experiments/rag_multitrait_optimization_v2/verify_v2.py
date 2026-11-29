"""Read the frozen inputs and independently check the V2 result tables."""

from collections import defaultdict
from hashlib import sha256
from math import isclose
from pathlib import Path
import json

import numpy as np

from prepare_v2 import OUT, PRIOR, V3, old, read, json_in, json_out, refs, sha
from encode_v2 import MODEL, MODEL_HASH

KEY = ('cohort', 'mode', 'space', 'stage', 'trait', 'fold', 'method')
KS = (50, 100, 500, 1000)


def index(row):
    return tuple(row[k] for k in KEY)


def near(x, y):
    assert isclose(float(x), float(y), rel_tol=1e-11, abs_tol=1e-12), (x, y)


def verify_raw_scores(metrics, prefix):
    samples=json_in(OUT/f'{prefix}verification_samples.json')
    with np.load(OUT/f'{prefix}verification_score_samples.npz',allow_pickle=False) as score_arrays:
        for s in samples:
            row=metrics[index(s)]
            ids=score_arrays[f'{s["index"]}_genes']; scores=score_arrays[f'{s["index"]}_scores']
            observed=defaultdict(float);rr=0.
            for g in s['test']:
                match=np.flatnonzero(ids==g)
                if not len(match) or not np.isfinite(scores[match[0]]):continue
                v=scores[match[0]]
                lo=1+np.count_nonzero(scores>v);hi=np.count_nonzero(scores>=v)
                for cut in KS:
                    observed[cut]+=len(range(lo,min(cut,hi)+1))/(hi-lo+1)
                rr+=sum(1./i for i in range(lo,hi+1))/(hi-lo+1)
            for cut in KS:
                near(row[f'Recall@{cut}'],observed[cut]/s['original_n'])
            near(row['MRR'],rr/s['original_n'])
    return len(samples)


def main():
    manifest = list(read(OUT/'input_manifest.csv')) + list(read(OUT/'additional_scoring_input_hashes.csv'))
    for r in manifest:
        p = Path(r['path'])
        assert sha(p) == r['sha256'], str(p)
        if r.get('size'):
            assert p.stat().st_size == int(r['size']), str(p)
    assert sha(MODEL) == MODEL_HASH
    gene_path = old.EMB/'maize_gene_ids.txt'
    genes = set(gene_path.read_text(encoding='utf-8-sig').splitlines())
    common = {r['gene_id_v5'] for r in read(old.COMMON)}
    assert len(genes) == 44303 and len(common) == 25289 and common <= genes
    old_folds = {(r['trait'], r['split']): r for r in json_in(PRIOR/'frozen_folds.json')}
    folds = json_in(OUT/'frozen_protocol_folds.json')
    labels = {(r['trait_id'],r['gene_id_v5']): r for r in read(V3/'gene_trait_functional_labels.csv')}
    old_count = 0
    for f in folds:
        train, test = set(f['train']), set(f['test'])
        assert not train & test
        pool = (common if f['base'] == 'historical_inm_common' else genes) - train
        assert test <= pool and f['original_n'] >= len(test)
        assert sha256('\n'.join(sorted(pool)).encode()).hexdigest() == f['candidate_hash']
        if f['cohort']=='historical_frozen_7':
            was = old_folds[f['trait'],f['fold']]
            assert f['candidate_hash'] == was['candidate_hash'] and f['train'] == was['train'] and f['test'] == was['test']
            assert f['original_n']==was['original_test_n']
            old_count += 1
        else:
            assert f['original_n']==len(test)
            for col in ('sources','observation_groups'):
                def values(group):
                    rr = [labels[f['trait'],g] for g in group]
                    if col=='sources':
                        return set().union(*(refs(r) for r in rr))
                    return set().union(*(set(r['source_groups'].replace('|',';').split(';'))-{'','NA','None','nan'} for r in rr))
                assert not values(train) & values(test), (f['trait'],f['fold'],col)
    assert old_count == 32
    recipe_ids = set()
    for line in (OUT/'gene_chunk_recipes.jsonl').open(encoding='utf-8'):
        r = json.loads(line)
        assert all(x['source'] in ('domain','expression') and x['locator'] for x in r['strict']), r['gene']
        assert r['gene'] not in recipe_ids
        recipe_ids.add(r['gene'])
    assert recipe_ids == genes
    metrics = {}
    method_denoms = {}
    unavailable = 0
    grouped = defaultdict(list)
    for row in read(OUT/'per_fold_metrics.csv'):
        k = index(row)
        assert k not in metrics, k
        metrics[k] = row
        if row['status']=='NA':
            unavailable+=1
            assert row['reason']
            continue
        assert row['status']=='COMPUTED'
        assert not(row['mode']=='strict' and row['method'] in ('GO_only','A2','A2_INM_RRF','improved_A2_INM_RRF','S11_A2_INM_RRF'))
        den = tuple(int(row[x]) for x in ('candidates','test_n','test_in_space'))
        assert den[2]<=den[1] and int(row['positive_scored'])<=den[2]
        assert 0<=int(row['candidate_scores'])<=den[0]
        paired_key = tuple(row[x] for x in ('cohort','mode','space','trait','fold'))
        assert method_denoms.setdefault(paired_key,den)==den, (paired_key,den)
        for limit in KS:
            near(row[f'Recall@{limit}'],float(row[f'expected_hits@{limit}'])/den[1])
        grouped[tuple(row[x] for x in ('cohort','mode','space','stage','method'))].append(row)
    pkeys=set()
    known_hits=defaultdict(lambda: defaultdict(float))
    for row in read(OUT/'positive_rank_bounds.csv'):
        k=index(row);g=row['gene_id_v5']
        assert k in metrics and (k,g) not in pkeys
        pkeys.add((k,g))
        if row['rank_min']=='NA':
            assert row['rank_max']=='NA'
            continue
        lo,hi=int(row['rank_min']),int(row['rank_max'])
        assert 1<=lo<=hi<=int(metrics[k]['candidate_scores'])
        for cut in KS:
            known_hits[k][cut]+=max(0,min(hi,cut)-lo+1)/(hi-lo+1)
    for k,row in metrics.items():
        if row['status']=='COMPUTED':
            for cut in KS:
                near(row[f'expected_hits@{cut}'],known_hits[k][cut])
    for row in read(OUT/'macro_micro_metrics.csv'):
        assert row['AUROC']==row['AUPRC']=='NA'
        k=tuple(row[x] for x in ('cohort','mode','space','stage','method'))
        sample=grouped[k]
        assert len(sample)==int(row['folds_evaluated'])
        if sample:
            for cut in KS:
                near(row[f'micro_R@{cut}'],sum(float(x[f'expected_hits@{cut}']) for x in sample)/sum(int(x['test_n']) for x in sample))
    sampled=verify_raw_scores(metrics,'')
    audit=list(read(OUT/'prior_fusion_identical_metric_audit.csv'))
    assert len(audit)==96 and all(r['semantic_rrf_verified']=='True' and int(r['fused_scores_changed'])>0 for r in audit)
    if (OUT/'S11_receipt.json').exists():
        late=json_in(OUT/'S11_receipt.json')
        assert late['contexts_sha256']==sha(OUT/'S11_contexts.json') and late['model_sha256']==MODEL_HASH
        assert sum(k[-1]=='S11' and r['status']=='COMPUTED' for k,r in metrics.items())==4*len(folds)
        sampled+=verify_raw_scores(metrics,'S11_')
    expected=('trait_eligibility.csv','trait_seed_statistics.csv','chunking_comparison.csv',
        'aggregation_comparison.csv','query_comparison.csv','model_comparison.csv','per_trait_metrics.csv',
        'macro_micro_metrics.csv','coverage_statistics.csv','bias_analysis.csv','computational_cost.csv')
    assert all((OUT/name).stat().st_size>0 for name in expected)
    json_out('independent_verification.json',dict(status='PASS',historical_inputs_hash_verified=len(manifest),
         model_sha256=MODEL_HASH,genes=len(genes),strict_INM_identity=len(common),evaluated_traits=len({f['trait'] for f in folds}),
         historical_folds=old_count,new_folds=len(folds)-old_count,disjoint_split_candidate_hashes=len(folds),
         per_fold_records=len(metrics),unavailable=unavailable,positive_rank_records=len(pkeys),
         sample_raw_score_recomputations=sampled,legacy_fusion_exact_score_recomputations=len(audit),
         direct_label_and_GO_removed_from_strict_bank=True,code_sha256={p.name:sha(p) for p in OUT.glob('*.py')},
         method_note='Verification checks traceable rules, not untraceable upstream publication or model pretraining leakage'))
    print('PASS inputs',len(manifest),'folds',len(folds),'metrics',len(metrics),'positive ranks',len(pkeys),'raw samples',sampled,flush=True)


if __name__=='__main__':main()
