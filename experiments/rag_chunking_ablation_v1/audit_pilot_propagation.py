"""Propagate changed semantic scores through frozen GO and INM on the pilot only."""

from collections import defaultdict
import csv
import gzip
from hashlib import file_digest, sha256
from statistics import mean

import numpy as np
from scipy.stats import rankdata

from prepare_ablation import COMMON, DTA, FAMILIES, FUSION, GO, OUT, SCHEMES, read_csv, read_json, write_csv, write_json
from run_pilot import AGGS, rank_profile


def rr(scores, *, gated=False):
    result = 1.0 / (60 + rankdata(-scores))
    return np.where(scores > 0, result, 0.0) if gated else result


def stages(semantic, go_function, inm):
    a2 = .5 * rr(semantic) + .5 * rr(go_function, gated=True)
    return {'semantic':semantic, 'A2':a2, 'A2+INM':.5*rr(a2)+.5*rr(inm)}


def context(pilot_ids):
    common_ids=[r['gene_id_v5'] for r in read_csv(COMMON)]
    folds=read_json(GO/'config/fixed_splits_with_mapping.json')
    for fold in folds:
        trait, i=fold['trait'],fold['repeat']
        assert set(fold['test_v5']).isdisjoint(pilot_ids)
        source=FUSION/f'per_round/{trait}_{i:03d}_common_scores.npz'
        with np.load(source,allow_pickle=False) as arr:
            net={common_ids[index]:score for index,score in zip(arr['candidate_common_indices'],arr['INM']) if common_ids[index] in pilot_ids}
        assert set(net).isdisjoint(fold['train_v5'])
        go_source=GO/f'per_round/{trait}_{i:03d}_all44303.csv.gz'
        go={}
        with gzip.open(go_source,'rt',encoding='utf-8-sig',newline='') as handle:
            for row in csv.DictReader(handle):
                gene=row['gene_id_v5']
                if gene in net:
                    assert row['training_positive_excluded']=='0'
                    go[gene]=float(row['GO_Function_score_eval'])
        assert go.keys()==net.keys()
        yield FAMILIES[trait],i,go,net
    dta_tests={r['heldout_v5'] for r in read_csv(DTA/'task_A/heldout_gene_ranks_5folds.csv')}
    assert dta_tests.isdisjoint(pilot_ids)
    for i in range(1,6):
        source=DTA/f'task_A/per_fold/fold{i}_all25286_scores.csv.gz'
        with gzip.open(source,'rt',encoding='utf-8-sig',newline='') as handle:
            data=list(csv.DictReader(handle))
        col=lambda name: np.array([float(r[name]) for r in data])
        function=.5*rr(col('GO-E'),gated=True)+.5*rr(col('GO-S'),gated=True)
        net_values=col('INM-N')
        recovered=stages(col('A0'),function,net_values)
        assert np.allclose(recovered['A2'],col('A2'),rtol=0,atol=1e-15)
        assert np.allclose(recovered['A2+INM'],col('A2+INM-N'),rtol=0,atol=1e-15)
        net={r['gene_id_v5']:net_values[j] for j,r in enumerate(data) if r['gene_id_v5'] in pilot_ids}
        go={r['gene_id_v5']:function[j] for j,r in enumerate(data) if r['gene_id_v5'] in pilot_ids}
        yield 'days_to_anthesis',i,go,net


def run():
    plan=read_json(OUT/'pilot_plan_and_chunks.json')
    ids={r['gene_id_v5'] for r in plan['pilot']}
    hashes=sorted({text for p in plan['pilot'] for k in SCHEMES for text in p['chunks'][k]})
    with np.load(OUT/'pilot_embeddinggemma_cache.npz',allow_pickle=False) as cached:
        assert cached['text_hashes'].tolist()==[sha256(text.encode()).hexdigest() for text in hashes]
    records={(r['trait'],r['strategy'],r['gene_id_v5']):r for r in read_csv(OUT/'pilot_chunk_gene_scores.csv')}
    results=[]
    seen=set()
    for trait,i,gof,net in context(ids):
        seen.add((trait,i))
        for scheme in SCHEMES:
            matched=[g for g in sorted(gof) if int(records[trait,scheme,g]['chunks']) > 0]
            rows=[records[trait,scheme,g] for g in matched]
            scoped_go=np.array([gof[g] for g in matched]); scoped_net=np.array([net[g] for g in matched])
            baseline=stages(np.array([float(r['S0_archived_cosine']) for r in rows]),scoped_go,scoped_net)
            for agg in AGGS:
                inter=stages(np.array([float(r[agg]) for r in rows]),scoped_go,scoped_net)
                for branch in baseline:
                    results.append(dict(trait=trait,split=i,branch=branch,strategy=scheme,aggregation=agg,
                        historical_split_pilot_genes_in_common_n=len(gof),
                        evaluation_scope='technical_non_test_matched_pilot; fixed upstream GO/INM values; pilot-only reranked',
                        **rank_profile(baseline[branch],inter[branch])))
    assert len(seen)==205 and len(results)==205*len(SCHEMES)*len(AGGS)*3
    write_csv('pilot_a2_and_fusion_rank_sensitivity_per_fold.csv',results)
    groups=defaultdict(list)
    for row in results:
        groups[tuple(row[k] for k in ('trait','branch','strategy','aggregation'))].append(row)
    summary=[]
    for (trait,branch,scheme,agg),rows in sorted(groups.items()):
        corr=[r['rank_spearman'] for r in rows if r['rank_spearman'] is not None]
        change=[r['mean_absolute_rank_change'] for r in rows if r['mean_absolute_rank_change'] is not None]
        summary.append(dict(trait=trait,branch=branch,strategy=scheme,aggregation=agg,folds=len(rows),
              n_pilot_genes_min=min(r['matched_candidates_n'] for r in rows),n_pilot_genes_max=max(r['matched_candidates_n'] for r in rows),
              mean_rank_spearman_vs_S0=mean(corr) if corr else None,
              mean_absolute_rank_change_vs_S0=mean(change) if change else None,
              mean_unambiguous_top5_intersection_vs_S0=mean(r['unambiguous_top5_intersection'] for r in rows),
              recall_status='NA_technical_non_test_diagnostic'))
    write_csv('pilot_a2_and_fusion_rank_sensitivity.csv',summary)
    manifest=list(read_csv(OUT/'source_manifest.csv'))
    for row in manifest:
        with open(row['path'],'rb') as handle:
            assert file_digest(handle,'sha256').hexdigest()==row['sha256']
    historical=list(read_csv(OUT/'historical_recall_per_split.csv'))
    assert len(historical)==615 and len({(r['trait'],r['branch'],r['split_id']) for r in historical})==615
    assert all(r['Recall@50']=='NA' for r in read_csv(OUT/'strict_prediction_eligibility.csv'))
    write_json('validation_receipt.json',dict(status='PASS',input_hashes_rechecked=len(manifest),
        historical_metrics_rows=len(historical),pilot_fold_count=len(seen),pilot_rank_comparisons=len(results),
        pilot_chunk_cache_matches_plan=True,strict_prediction_runs=0))
    print('Fixed-fold pilot rank diagnostics:',len(results),'from',len(seen),'folds; input hashes verified:',len(manifest),flush=True)


if __name__=='__main__':
    run()
