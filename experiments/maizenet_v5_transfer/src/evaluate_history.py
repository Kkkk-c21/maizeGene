"""Evaluate MaizeNet callbacks against immutable historical K2 score archives.

No model fitting, graph editing, or writes to historical inputs occur here.
Callback signature: scorer(seed_v5, seed_original_v4, trait_id, repeat) ->
dict with ``scores`` (mapping V5 ID to finite score or NaN), optionally
``effective_seed_count`` and ``excluded_seed_count``. Missing evidence MUST be
NaN/absent, not 0. Callback calculates on the original MaizeNet graph.
"""

from pathlib import Path
import csv
import hashlib
import json
import math
import numpy as np
from scipy.stats import rankdata


KS = (50, 100, 500, 1000)
TRAITS = {'kernel': 'kernel_development', 'TBN': 'tassel_branch_number'}


def read_csv(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle))


def truth(value):
    return str(value).lower() in ('true', '1', 'yes')


def write_csv(path, rows):
    if not rows:
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with Path(path).open('w', encoding='utf-8-sig', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def file_sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def measure(scores, ids, positive_ids, original_denominator=None):
    """Expected random tie-break recall; abstentions have no ranks.

    AUROC is observed-positive versus unlabelled, on finite scored candidates
    only. Its denominator and coverage are returned explicitly. No negatives
    are asserted to be biologically verified. Unscored positives count as misses
    in fixed-denominator Recall and have no contribution to conditional AUROC.
    """
    scores = np.asarray(scores, dtype=float)
    ids = np.asarray(ids)
    labels = np.isin(ids, list(positive_ids))
    finite = np.isfinite(scores)
    observed = np.sort(scores[finite])
    positive_scores = scores[finite & labels]
    pos_total = int(labels.sum())
    pos_scored = len(positive_scores)
    record = dict(candidate_count=len(ids), positive_count=pos_total,
                  scored_candidates=int(finite.sum()), scored_positive=pos_scored,
                  prediction_coverage=float(finite.mean()) if len(ids) else math.nan,
                  positive_coverage=pos_scored / pos_total if pos_total else math.nan)
    lo = len(observed) - np.searchsorted(observed, positive_scores, side='right') + 1
    hi = len(observed) - np.searchsorted(observed, positive_scores, side='left')
    for k in KS:
        expected = np.clip((k - lo + 1) / (hi - lo + 1), 0, 1).sum()
        record[f'Recall@{k}'] = float(expected / pos_total) if pos_total else math.nan
        record[f'raw_denominator_Recall@{k}'] = (float(expected / original_denominator)
                                               if original_denominator else math.nan)
    neg_scored = int((finite & ~labels).sum())
    record['AUROC_positive_n'] = pos_scored
    record['AUROC_unlabelled_n'] = neg_scored
    if pos_scored and neg_scored:
        ranks = rankdata(scores[finite], method='average')
        u = ranks[labels[finite]].sum() - pos_scored * (pos_scored + 1) / 2
        record['AUROC'] = float(u / (pos_scored * neg_scored))
    else:
        record['AUROC'] = math.nan
    record['metric_status'] = ('NO_SCORABLE_EVIDENCE' if not finite.any() else
                               'NO_TEST_POSITIVES_IN_SPACE' if not pos_total else 'COMPUTED')
    return record


def evaluate_history(project, out, scorer, production_seeds=None, covered_v5=None):
    """Compare all methods on identical frozen candidates and shared subsets.

    The main matched-historical mode uses precisely original historical training
    IDs, including original IDs lacking V5 transfer. The original training label
    list must NOT be silently replaced by globally approved production seeds.
    Optional production_seeds is a trait->V5-ID list. This second mode is labelled
    seed_mismatch, and is not a same-training-set head-to-head comparison.

    Spaces:
      frozen_K2: original 25289-minus-training candidate set, immutable hash checked.
      shared_network_covered: structural MaizeNet mapped nodes within frozen_K2.
      shared_scored_evidence: finite MaizeNet candidates; every method restricted
        to exactly this subset; label-independent but evidence-conditional.
    """
    project, out = Path(project), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    multi = project / 'experiments/multi_trait_prediction_v1'
    fusion = multi / 'GO_A2_INM_fusion_validation_v1'
    bench = project / 'experiments/maize_trait_kg_v0_2/unified_benchmark_v1'
    kernel = multi / 'kernel_development_INM_v1/candidate_ranking_20261125_v1'
    identities = read_csv(fusion / 'audit/strict_common_identity.csv')
    common = np.array([r['gene_id_v5'] for r in identities])
    original = np.array([r['gene_id_original'] for r in identities])
    assert len(common) == 25289 and list(common) == sorted(common)
    manifests = {(r['benchmark_id'], r['split_id']): r for r in read_csv(bench/'benchmark_splits.csv')
                 if r['row_type'] == 'candidate_manifest'}
    folds = json.loads((multi/'GO_functional_ranking_full_v1/config/fixed_splits_with_mapping.json').read_text(encoding='utf-8-sig'))
    assert len(folds) == 200
    ppr_folds = {r['repeat']: r for r in json.loads((kernel/'validation/splits_100.json').read_text(encoding='utf-8-sig'))}
    ppr_order = (kernel/'cache/node_order.txt').read_text(encoding='utf-8-sig').split()
    ppr_lookup = {g: i for i, g in enumerate(ppr_order)}
    common_to_ppr = np.array([ppr_lookup[g] for g in original])
    ppr_batches = {}
    inputs = {fusion/'audit/strict_common_identity.csv', bench/'benchmark_splits.csv',
              bench/'benchmark_labels.csv', kernel/'validation/splits_100.json',
              kernel/'cache/node_order.txt',
              multi/'GO_functional_ranking_full_v1/config/fixed_splits_with_mapping.json'}
    audit, rows = [], []
    covered_v5 = set(covered_v5) if covered_v5 is not None else None
    for fold in folds:
        code, repeat = fold['trait'], int(fold['repeat'])
        trait = TRAITS[code]
        train = set(fold['train_v5'])
        test = set(fold['test_v5'])
        assert train.isdisjoint(test)
        cand_idx = np.flatnonzero(~np.isin(common, list(train)))
        candidates = common[cand_idx]
        manifest = manifests[f'K2:{code}:conditional_holdout', f'repeat_{repeat:03d}']
        digest = hashlib.sha256('\n'.join(sorted(candidates)).encode()).hexdigest()
        assert digest == manifest['candidate_ids_sha256_sorted_lf'], (code, repeat, digest)
        assert len(candidates) == int(float(manifest['candidate_count']))
        score_path = fusion/f'per_round/{code}_{repeat:03d}_common_scores.npz'
        checkpoint = fusion/f'evaluation/{code}_{repeat:03d}_checkpoint.json'
        check = json.loads(checkpoint.read_text(encoding='utf-8-sig'))
        assert file_sha256(score_path) == check['score_cache_SHA256'], (code, repeat, 'score cache hash mismatch')
        inputs.update((score_path, checkpoint))
        with np.load(score_path, allow_pickle=False) as cache:
            np.testing.assert_array_equal(cand_idx, cache['candidate_common_indices'])
            baselines = {m: cache[m].copy() for m in ('A2', 'INM')}
        ppr_status = 'NOT_AVAILABLE_FOR_TRAIT'
        if code == 'kernel':
            assert set(ppr_folds[repeat]['train_ids']) == set(fold['train_original_ids'])
            assert set(ppr_folds[repeat]['test_ids']) == set(fold['test_original_ids'])
            batch = (repeat-1)//10
            if batch not in ppr_batches:
                ppr_path = kernel/f'scores/ppr_batch_{batch:02d}.npz'
                inputs.add(ppr_path)
                with np.load(ppr_path, allow_pickle=False) as cache:
                    ppr_batches[batch] = cache['scores'].copy()
            baselines['PPR'] = ppr_batches[batch][common_to_ppr[cand_idx], (repeat-1)%10]
            ppr_status = 'CACHED_SAME_ORIGINAL_TRAIN_IDS'
        modes = [('matched_historical_train', fold['train_v5'], fold['train_original_ids'])]
        if production_seeds is not None:
            seeds = list(production_seeds.get(trait, []))
            assert set(seeds).isdisjoint(test), (trait, repeat, 'global seed overlaps test')
            modes.append(('global_safe_seed_mismatch', seeds, []))
        for protocol, seeds_v5, seeds_raw in modes:
            result = scorer(seeds_v5, seeds_raw, trait, repeat)
            vector = np.array([result['scores'].get(g, math.nan) for g in candidates], dtype=float)
            assert set(seeds_v5).isdisjoint(test)
            methods = {'MaizeNet': vector, **baselines}
            spaces = {'frozen_K2_abstain': np.ones(len(candidates), dtype=bool),
                      'shared_scored_evidence': np.isfinite(vector)}
            if covered_v5 is not None:
                spaces['shared_network_covered'] = (np.isin(candidates, list(covered_v5)) &
                                                     ~np.isin(candidates, seeds_v5))
            for space, mask in spaces.items():
                cand_sub = candidates[mask]
                candidate_hash = hashlib.sha256('\n'.join(sorted(cand_sub)).encode()).hexdigest()
                for method, scores in methods.items():
                    evaluation_scores = scores[mask].copy()
                    policy = 'finite_evidence_only_abstention'
                    row = dict(trait_id=trait, repeat=repeat, protocol=protocol,
                               candidate_space=space, method=method,
                               candidate_ids_sha256_sorted_lf=candidate_hash,
                               original_test_count=fold['original_test_denominator'],
                               frozen_mapped_test_count=len(test),
                               input_seed_v5_count=len(seeds_v5), input_seed_original_count=len(seeds_raw),
                               effective_maizenet_seed_count=result.get('effective_seed_count', ''),
                               effective_maizenet_seed_ids=result.get('effective_seed_ids', ''),
                               metric_score_policy=policy,
                               direct_evidence_candidate_coverage=float(np.isfinite(vector[mask]).mean()) if mask.any() else math.nan,
                               ppr_status=ppr_status,
                               comparison_caveat=('historical_baselines_use_different_seeds' if protocol.startswith('global')
                                                  else 'same_labels_different_network_seed_coverage'))
                    row.update(measure(evaluation_scores, cand_sub, test, fold['original_test_denominator']))
                    if method == 'MaizeNet' and result.get('effective_seed_count', 0) == 0:
                        row['metric_status'] = 'NO_VALID_SEEDS'
                        for field in ('AUROC', *(f'Recall@{k}' for k in KS),
                                      *(f'raw_denominator_Recall@{k}' for k in KS)):
                            row[field] = math.nan
                    rows.append(row)
            audit.append(dict(trait_id=trait, repeat=repeat, protocol=protocol,
                              frozen_candidate_sha256=digest, frozen_candidate_hash_verified=True,
                              test_seed_overlap=0, ppr_status=ppr_status))
        if repeat % 20 == 0:
            print('HISTORY_EVALUATED', code, repeat, flush=True)
    write_csv(out/'historical_fold_metrics.csv', rows)
    write_csv(out/'historical_fold_audit.csv', audit)
    groups = {}
    for row in rows:
        key = tuple(row[k] for k in ('trait_id','protocol','candidate_space','method'))
        groups.setdefault(key, []).append(row)
    summary = []
    for key, group in groups.items():
        rec = dict(zip(('trait_id','protocol','candidate_space','method'), key), folds=len(group))
        for field in ('candidate_count','positive_count','scored_candidates','scored_positive',
                      'direct_evidence_candidate_coverage','effective_maizenet_seed_count',
                      'prediction_coverage','positive_coverage','AUROC',
                      *(f'Recall@{k}' for k in KS), *(f'raw_denominator_Recall@{k}' for k in KS)):
            vals = np.array([r[field] for r in group], dtype=float)
            valid = vals[np.isfinite(vals)]
            rec[field+'_mean'] = float(valid.mean()) if len(valid) else math.nan
            rec[field+'_valid_folds'] = len(valid)
        summary.append(rec)
    write_csv(out/'historical_summary_metrics.csv', summary)
    write_csv(out/'historical_input_manifest.csv', [dict(path=str(p.resolve()), bytes=p.stat().st_size,
                                                       sha256=file_sha256(p)) for p in sorted(inputs)])
    return rows, summary
