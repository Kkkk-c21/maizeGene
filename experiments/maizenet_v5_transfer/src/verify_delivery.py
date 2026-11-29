"""Independent checks against raw network rows and delivered evidence tables."""
from pathlib import Path
from collections import defaultdict
import csv
import hashlib
import json
import gzip
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/'results'

def read(p, **kw):
    return pd.read_csv(p, encoding='utf-8-sig',keep_default_na=False,**kw)

def verify():
    traits=read(RES/'trait_seed_and_coverage.csv')
    seeds=read(RES/'global_seeds.csv')
    accepted=seeds[seeds.in_network.eq(True)]
    requested=set(accepted.gene_id_original)
    raw_edges={}
    direct=defaultdict(list)
    h=hashlib.sha256()
    with (ROOT/'sources/MaizeNet_AGPv3_final.nw').open('rb') as f:
        for line in f:
            h.update(line)
            a,b,w=line.decode().split(); w=float(w)
            if a in requested:
                direct[a].append((b,w)); raw_edges[(a,b)]=w
            if b in requested:
                direct[b].append((a,w)); raw_edges[(b,a)]=w
    integrity=json.loads((ROOT/'audit/network_integrity.json').read_text())
    assert h.hexdigest()==integrity['sha256']
    mapping=read(RES/'native_to_v5.csv',dtype=str)
    strict=mapping[mapping.gene_id_v5.ne('')]
    v3v5=dict(zip(strict.gene_id_original,strict.gene_id_v5))
    assert len(strict)==19499 and strict.gene_id_v5.is_unique
    total=0; checked_edges=0;scored_total=0
    for row in traits.itertuples():
        p=read(RES/'predictions_v5'/f'{row.trait_id}.csv.gz',dtype=str)
        assert len(p)==44303 and p.gene_id_v5.is_unique
        total+=len(p)
        sc=p[p.status.eq('scored')]
        assert len(sc)==int(row.v5_scored_candidates)
        scored_total+=len(sc)
        un=p[~p.status.eq('scored')]
        assert un.raw_score_lls_sum.eq('NA').all() and un.candidate_rank_native.eq('NA').all()
        t=accepted[accepted.trait_id.eq(row.trait_id)]
        assert len(t)==int(row.effective_network_seeds)
        expect=defaultdict(float)
        for s in t.gene_id_original:
            for target,w in direct[s]:
                if target in v3v5 and v3v5[target] not in set(t.gene_id_v5):
                    expect[v3v5[target]]+=w
        assert set(sc.gene_id_v5)==set(expect)
        for r in sc.itertuples():
            assert abs(float(r.raw_score_lls_sum)-expect[r.gene_id_v5])<1e-10
            seed_list=r.associated_seed_original.split('|')
            weights=[float(x) for x in r.direct_seed_edge_lls.split('|')]
            assert len(seed_list)==int(r.direct_seed_edges)==len(weights)
            for s,w in zip(seed_list,weights):
                assert raw_edges[s,r.gene_id_original]==w
                checked_edges+=1
        evidence=read(RES/'network_evidence'/f'{row.trait_id}.csv.gz')
        assert len(evidence)==sum(int(x) for x in sc.direct_seed_edges)
        if len(evidence):
            sums=evidence.groupby('gene_id_v5').integrated_edge_lls.sum()
            for g,score in sums.items():
                assert abs(score-expect[g])<1e-10
    assert len(traits)==24
    assert total==24*44303 and scored_total==940
    history=read(RES/'history/historical_fold_metrics.csv')
    audit=read(RES/'history/historical_fold_audit.csv')
    assert len(audit)==400 and audit.test_seed_overlap.astype(int).eq(0).all()
    assert audit.frozen_candidate_hash_verified.astype(str).str.lower().eq('true').all()
    for _,g in history.groupby(['trait_id','repeat','protocol','candidate_space']):
        assert g.candidate_ids_sha256_sorted_lf.nunique()==1
        assert g.candidate_count.nunique()==1
    shared=history[history.candidate_space.eq('shared_scored_evidence')]
    assert np.allclose(shared.prediction_coverage.astype(float),1)
    checks=dict(status='PASS',prediction_rows=total,scored_gene_trait_pairs=scored_total,
        independently_verified_direct_seed_edges=checked_edges,traits=24,strict_v5_nodes=len(strict),
        frozen_protocol_fold_audits=len(audit),test_seed_overlap=0,
        shared_candidate_hashes_identical_between_methods=True,
        missing_scores_and_ranks_never_filled=True,
        seed_neighbor_sums_verified_directly_from_original_network=True)
    (ROOT/'audit/delivery_verification.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
    print(json.dumps(checks,indent=2))

if __name__=='__main__': verify()
