"""Measure chunk costs and ranking effects on a fixed sample with no test genes."""

import json
from hashlib import file_digest, sha256
from math import comb
import os
from pathlib import Path
import socket
import subprocess
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

import numpy as np
from scipy.stats import rankdata, spearmanr

from prepare_ablation import EMB, OUT, RAG, SCHEMES, read_csv, read_json, write_csv, write_json


MODEL = EMB / 'embeddinggemma-300m-qat-Q8_0.gguf'
MODEL_HASH = '6fa0c02a9c302be6f977521d399b4de3a46310a4f2621ee0063747881b673f67'
SERVER = RAG / 'runtime/llama-server.exe'
AGGS = ('max', 'mean', 'top3_mean')
BASELINE = 'S0_archive'


def unit(vectors):
    vectors = np.asarray(vectors, dtype=np.float32)
    norms = np.linalg.norm(vectors, axis=-1, keepdims=True)
    assert (norms > 0).all() and np.isfinite(vectors).all()
    return vectors / norms


def request(url, texts):
    payload = json.dumps({'model':'embeddinggemma-300m','input':texts}, ensure_ascii=False).encode()
    req = Request(url+'/v1/embeddings', data=payload, headers={'Content-Type':'application/json'})
    with urlopen(req, timeout=90) as response:
        obj=json.load(response)
    values=sorted(obj['data'],key=lambda x:x['index'])
    assert [r['index'] for r in values]==list(range(len(texts)))
    out=unit([r['embedding'] for r in values]); assert out.shape==(len(texts),768)
    return out, obj.get('usage',{}).get('prompt_tokens')


def encode(texts):
    with MODEL.open('rb') as f:
        assert file_digest(f,'sha256').hexdigest() == MODEL_HASH
    with socket.socket() as sock:
        sock.bind(('127.0.0.1',0)); port=sock.getsockname()[1]
    url=f'http://127.0.0.1:{port}'
    command=[str(SERVER),'-m',str(MODEL),'--embedding','--pooling','mean','--host','127.0.0.1','--port',str(port),
             '--alias','embeddinggemma-300m','--threads','4','--parallel','1','--ctx-size','2048',
             '--batch-size','2048','--ubatch-size','2048','--gpu-layers','0','--no-warmup']
    timings=[]; parts=[]; started=time.perf_counter()
    with (OUT/'encoder_stdout.log').open('wb') as so, (OUT/'encoder_stderr.log').open('wb') as se:
        proc=subprocess.Popen(command, stdout=so, stderr=se, cwd=OUT, creationflags=subprocess.CREATE_NO_WINDOW)
        try:
            for _ in range(30):
                if proc.poll() is not None:
                    raise RuntimeError(f'Local owned llama-server exited {proc.returncode}; see encoder_stderr.log')
                try:
                    with urlopen(url+'/health',timeout=2) as reply:
                        json.load(reply)
                    break
                except (URLError, TimeoutError):
                    time.sleep(.5)
            else:
                raise TimeoutError('Local embedding server did not become ready')
            ready=time.perf_counter()
            for offset in range(0,len(texts),4):
                batch=texts[offset:offset+4]
                t0=time.perf_counter()
                try:
                    vectors,tokens=request(url,batch)
                except HTTPError as exc:
                    raise RuntimeError(f'Local encoder batch {offset}: {exc.code} {exc.read(2000).decode(errors="replace")}') from exc
                timings.append(dict(offset=offset,texts=len(batch),chars=sum(map(len,batch)),tokens=tokens,seconds=time.perf_counter()-t0))
                parts.append(vectors)
                if offset % 32 == 0:
                    print('Pilot unique texts encoded:', offset + len(batch), '/', len(texts), flush=True)
        finally:
            if proc.poll() is None:
                proc.terminate()
                try:
                    proc.wait(timeout=8)
                except subprocess.TimeoutExpired:
                    proc.kill(); proc.wait(timeout=8)
    vectors=np.concatenate(parts,axis=0)
    receipt=dict(model_sha256=MODEL_HASH, args=command, model_startup_seconds=ready-started,
                 encoder_loop_seconds=sum(r['seconds'] for r in timings), server_stopped=proc.poll() is not None,
                 unique_texts=len(texts), total_chars=sum(map(len,texts)), max_chars=max(map(len,texts)), batches=timings)
    np.savez_compressed(OUT/'pilot_embeddinggemma_cache.npz',vectors=vectors, text_hashes=[sha256(x.encode()).hexdigest() for x in texts])
    write_json('encoder_receipt.json',receipt)
    return vectors, receipt


def summarize(scores):
    if scores.size == 0:
        return dict(max=None,mean=None,top3_mean=None,expected_max_three=None)
    values=np.sort(scores)
    m=len(values)
    # Uniform sampling without replacement. The maximum at sorted position i has C(i,2) subsets.
    max3=sum(comb(i,2)*float(values[i]) for i in range(2,m))/comb(m,3) if m>=3 else None
    return dict(max=float(values[-1]),mean=float(values.mean()),top3_mean=float(values[-3:].mean()),expected_max_three=max3)


def correlation(x,y):
    if len(x)<3 or len(set(x))<2 or len(set(y))<2:
        return None
    return float(spearmanr(x,y).statistic)


def rank_profile(x,y):
    a,b=np.asarray(x),np.asarray(y)
    ax,bx=rankdata(-a),rankdata(-b)
    k=min(5,len(a))
    # Whole tie blocks only, no ID tie break.
    intersect=int(((rankdata(-a,method='max')<=k)&(rankdata(-b,method='max')<=k)).sum())
    return dict(matched_candidates_n=len(a),rank_spearman=correlation(list(a),list(b)),
                mean_absolute_rank_change=float(np.abs(ax-bx).mean()) if len(a) else None,unambiguous_top5_intersection=intersect)


def run():
    plan=read_json(OUT/'pilot_plan_and_chunks.json')
    pilot=plan['pilot']
    assert len(pilot)==32 and len({p['gene_id_v5'] for p in pilot})==32
    texts=sorted({text for row in pilot for arm in SCHEMES for text in row['chunks'][arm]})
    assert texts and sum(len(row['chunks']['S5']) for row in pilot) > 40
    embeddings, receipt=encode(texts)
    key={t:i for i,t in enumerate(texts)}
    queries={trait:unit(np.load(path,allow_pickle=False).reshape(768)) for trait,path in plan['query_paths'].items()}
    archived=unit(np.load(EMB/'maize_gene_emb.npy',mmap_mode='r',allow_pickle=False)[[r['embedding_row'] for r in pilot]])
    rows, ablations, bias=[],[],[]
    for trait,q in queries.items():
        text_cos=embeddings@q
        original=archived@q
        scores_by_genes={}
        for i,row in enumerate(pilot):
            gene=row['gene_id_v5']
            arms=dict(row['chunks'])
            for exclude in ('S1','S2','S3','S4'):
                arms[f'S5_exclude_{exclude}']=list(dict.fromkeys(t for a in ('S1','S2','S3','S4') if a!=exclude for t in arms[a]))
            for arm,ch in arms.items():
                x=summarize(np.array([text_cos[key[t]] for t in ch],dtype=float))
                entry=dict(trait=trait,gene_id_v5=gene,strategy=arm,original_card_length=row['card_chars'],chunks=len(ch),
                          S0_archived_cosine=float(original[i]),**x)
                rows.append(entry); scores_by_genes[gene,arm]=entry
        for arm in SCHEMES:
            group=[r for r in rows if r['trait']==trait and r['strategy']==arm and r['chunks']>0]
            for agg in AGGS:
                available_3=[r for r in group if r['chunks']>=3]
                bias.append(dict(trait=trait,strategy=arm,aggregation=agg,covered_genes_n=len(group),all_genes_n=len(pilot),
                   covered_at_least_three_chunks_n=len(available_3),rho_score_vs_chunk_count=correlation([r[agg] for r in group],[r['chunks'] for r in group]),
                   same_gene_mean_full_max_minus_expected_max_of_three=float(np.mean([r['max']-r['expected_max_three'] for r in available_3])) if agg=='max' and available_3 else None,
                   **rank_profile([r[agg] for r in group],[r['S0_archived_cosine'] for r in group])))
        for a,b,pair in [(a,'S5_same_evidence_joined','different_or_overlapping_evidence') for a in ('S1','S2','S3','S4')]+[
                         ('S5','S5_same_evidence_joined','same_evidence_split_vs_joined'),
                         *(('S5',f'S5_exclude_{part}',f'evidence_ablation_without_{part}') for part in ('S1','S2','S3','S4'))]:
            for agg in AGGS:
                left,right=[],[]
                for row in pilot:
                    index=row['gene_id_v5']
                    xa,xb=(scores_by_genes[index,arm][agg] for arm in (a,b))
                    if xa is not None and xb is not None:
                        left.append(xa); right.append(xb)
                ablations.append(dict(trait=trait,left_strategy=a,right_strategy=b,aggregation=agg,comparison=pair,**rank_profile(left,right)))
    write_csv('pilot_chunk_gene_scores.csv',rows)
    write_csv('pilot_chunk_count_bias.csv',bias)
    write_csv('pilot_evidence_and_segmentation_ablation.csv',ablations)
    universe={r['strategy']:r for r in read_csv(OUT/'chunk_coverage_and_workload.csv')}
    cost=[]
    for arm in SCHEMES:
        arm_texts={t for p in pilot for t in p['chunks'][arm]}
        cost.append(dict(strategy=arm,pilot_genes_n=len(pilot),pilot_scored_genes_n=sum(bool(p['chunks'][arm]) for p in pilot),
                         pilot_total_chunk_slots=sum(len(p['chunks'][arm]) for p in pilot),pilot_unique_chunk_texts=len(arm_texts),
                         full_corpus_unique_input_texts=universe[arm]['unique_texts'], full_corpus_embedding_cache_bytes=universe[arm]['deduplicated_float32_bytes'],
                         measured_shared_pilot_encoder_wall_seconds=receipt['encoder_loop_seconds'],
                         measured_throughput_shared_unique_texts_per_second=len(texts)/receipt['encoder_loop_seconds'],
                         projected_equal_throughput_encode_hours=int(universe[arm]['unique_texts'])*receipt['encoder_loop_seconds']/len(texts)/3600,
                         scope='shared-pilot cost; projections assume identical length and throughput; no full encoding'))
    write_csv('pilot_computational_cost.csv',cost)
    print('Pilot completed, terms=',len(texts),'queries=',len(queries),'encoder seconds=',round(receipt['encoder_loop_seconds'],2),'rows=',len(rows),flush=True)


if __name__=='__main__':
    run()
