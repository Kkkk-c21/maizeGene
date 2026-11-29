"""Separate corpus additions from segmentation and reconcile the exact archival baseline."""

from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from statistics import mean

import numpy as np

from prepare_v2 import OUT, PRIOR, V3, arms, json_in, old, read, sha, write
from evaluate_v2 import CUTS, Corpus, cutstats


def evidence_and_website():
    registry_root = old.EXP/'gene_trait_v1/multi_trait_v0_3'
    registry = registry_root/'ranking_registry.json'
    enabled = {r['trait_id']: r for r in json_in(registry)}
    paths = {registry,registry_root/'query.py', V3/'gene_trait_evidence.csv'}
    local = {}
    for trait,r in enabled.items():
        p=registry_root.parent/r['manifest']; version=json_in(p)
        assert len(set(version['train_gene_ids']))==r['seed_count']
        paths.add(p)
        local[trait]=r
    rows=[]
    for r in read(OUT/'trait_seed_statistics.csv'):
        key=r['trait']; site=local.get(key)
        rows.append(r | dict(local_api_frozen_seed_count=site['seed_count'] if site else 0,
            local_api_exact_trait_key=key if site else 'NA',
            local_api_manifest=str(registry_root.parent/site['manifest']) if site else 'NA',
            local_api_seed_status='frozen registered ranking' if site else 'no exact endpoint key in local ranking registry'))
    for key,site in local.items():
        if not any(r['trait']==key for r in rows):
            rows.append(dict(trait=key, local_api_frozen_seed_count=site['seed_count'],local_api_exact_trait_key=key,
                local_api_manifest=str(registry_root.parent/site['manifest']),
                local_api_seed_status='frozen site GWAS estimator; endpoint not merged with plant_height or plant_height_mature'))
    write('trait_seed_statistics.csv',rows)
    unresolved=[]
    for row in read(V3/'gene_trait_evidence.csv'):
        if row['explicit_maize_functional_positive']=='True' and row['mapping_status']=='unresolved_or_not_strict':
            unresolved.append({k:row[k] for k in ('trait_id','gene_id_original','gene_id_v5','gene_symbol','doi','pmid','source_locator','mapping_status','verification_status')})
    if unresolved:
        write('unresolved_explicit_functional_records.csv',unresolved)
    checks={r['path']:r['sha256'] for r in read(OUT/'additional_scoring_input_hashes.csv')}
    checks.update({str(p):sha(p) for p in paths})
    metadata=list(read(PRIOR/'split_provenance_audit.csv'))
    checks[str(PRIOR/'split_provenance_audit.csv')]=sha(PRIOR/'split_provenance_audit.csv')
    for row in metadata:
        p=Path(row['full_score_file'])
        checks[str(p)]=sha(p)
    write('additional_scoring_input_hashes.csv',[dict(path=p,sha256=h) for p,h in sorted(checks.items())])
    return metadata


def prior_scores(folds, metadata):
    known={(f['trait'],f['fold']): f for f in folds if f['cohort']=='historical_frozen_7'}
    rows=[]
    for r in metadata:
        f=known[r['trait'],r['split']]
        with np.load(r['full_score_file'],allow_pickle=False) as a:
            keys={'V1_archived_S0':'semantic','V1_archived_A2':'semantic_GO','V1_archived_A2_INM_RRF':'semantic_GO_INM'}
            genes=a['gene_id_v5']
            assert sha256('\n'.join(sorted(genes)).encode()).hexdigest()==f['candidate_hash']
            for name,key in keys.items():
                v=a[f'full_evidence_retrieval__frozen_full_candidates__S0__{key}']
                stats,_=cutstats(v,genes,f['test'],f['original_n'])
                rows.append(dict(trait=r['trait'],fold=r['split'],method=name,source=r['full_score_file'],**stats))
    write('prior_archived_baseline_by_fold.csv',rows)


def without_added_answers(folds):
    """Remove explicit V3 label/GWAS statements from compact children only."""
    c=Corpus(folds)
    for row in c.rows:
        row['extra']=[x for x in row['extra'] if x['source'] not in ('experimental_label','genetic_association')]
    methods=('S0_mean','S7','S12')
    source_names={}
    for s in methods:
        chunks=[arms(row,'full')[s] for row in c.rows]
        counts=np.array([len(z) for z in chunks])
        idx=np.full((len(counts),int(counts.max())),-1,dtype=np.int32); src=np.full(idx.shape,-1,dtype=np.int8)
        for i,items in enumerate(chunks):
            for j,(txt,source) in enumerate(items):
                idx[i,j]= -2 if txt=='@LEGACY' else c.codes[txt]
                src[i,j]=source_names.setdefault(source,len(source_names))
        c.plans['full',False,s]=(idx,src,counts)
    groups=defaultdict(list)
    for f in folds:groups[f['trait']].append(f)
    common=np.isin(c.genes,[r['gene_id_v5'] for r in read(old.COMMON)])
    base={(r['cohort'],r['trait'],r['fold'],r['method']):r for r in read(OUT/'per_fold_metrics.csv') if
          r['stage']=='chunk' and r['mode']=='full' and r['space']=='frozen_full' and r['method'] in methods}
    rows=[]
    for trait,fs in groups.items():
        emb,legacy=c.cosines(c.queries[trait]['Q0'][0])
        cache={s:c.score(s,'full',False,emb,legacy,'Mean') for s in methods}
        for f in fs:
            mask=common.copy() if f['base']=='historical_inm_common' else np.ones(len(common),bool)
            mask[[c.index[g] for g in f['train']]]=False
            assert sha256('\n'.join(sorted(c.genes[mask])).encode()).hexdigest()==f['candidate_hash']
            for s in methods:
                row,_=cutstats(cache[s][mask],c.genes[mask],f['test'],f['original_n'])
                compare=base[f['cohort'],trait,f['fold'],s]
                rows.append(dict(cohort=f['cohort'],trait=trait,fold=f['fold'],method=s,**row,
                    **{f'delta_without_V3_assertions@{k}':row[f'Recall@{k}']-float(compare[f'Recall@{k}']) for k in CUTS}))
    write('full_retrieval_without_added_v3_assertions.csv',rows)
    for cohort in ('historical_frozen_7','v03_source_grouped_exploratory'):
        for s in methods:
            sel=[r for r in rows if r['cohort']==cohort and r['method']==s]
            print(cohort,s,'removal delta',*[round(mean(r[f'delta_without_V3_assertions@{k}'] for r in sel),6) for k in CUTS],flush=True)


if __name__=='__main__':
    folds=json_in(OUT/'frozen_protocol_folds.json')
    prior_scores(folds,evidence_and_website())
    without_added_answers(folds)
