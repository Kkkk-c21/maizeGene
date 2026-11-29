"""Reproduce MaizeNet's direct sum of LLS; transfer only reciprocal official IDs."""
from pathlib import Path
from collections import defaultdict, Counter
import argparse
import csv
import gzip
import hashlib
import json
import re
import sys
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
PROJECT = Path('D:/cyq/maizeGene')
V03 = PROJECT / 'experiments/maize_multitrait_v0_3'
XREF = PROJECT / 'data/maizegdb/supplementary/xref'
RES = ROOT / 'results'
AUDIT = ROOT / 'audit'
NETWORK = ROOT / 'sources/MaizeNet_AGPv3_final.nw'
URL = 'https://www.inetbio.org/maizenet/networks/MaizeNet_AGPv3_final.nw'
CELLULOSE = '''GRMZM2G378836 GRMZM2G037413 GRMZM2G055795 GRMZM2G349834 GRMZM2G445905 GRMZM2G082580 GRMZM2G177631 GRMZM2G113137 GRMZM2G025231 GRMZM2G028353 GRMZM2G142898 GRMZM2G002523 GRMZM2G027723 GRMZM2G112336 GRMZM2G039454 GRMZM2G104092 GRMZM2G111642 GRMZM2G018241 GRMZM2G424832 GRMZM2G150404'''.split()

def read(p):
    return pd.read_csv(p, dtype=str, keep_default_na=False, encoding='utf-8-sig')

def sha(p):
    with Path(p).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def yes(x):
    return str(x).lower() in ('true', '1', 'yes')

def save(name, rows, **kw):
    df = rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows)
    df.to_csv(RES / name, index=False, na_rep='NA', encoding='utf-8-sig', **kw)
    print('SAVED', name, len(df), flush=True)
    return df

def json_out(name, value):
    (AUDIT/name).write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding='utf-8')

def table(path):
    forward, backward = defaultdict(set), defaultdict(set)
    with path.open(encoding='utf-8-sig') as f:
        for fields in csv.reader(f, delimiter='\t'):
            if len(fields) != 2:
                raise ValueError(('Unexpected mapping columns', fields))
            a, raw = fields
            for b in raw.split(','):
                b = b.strip()
                if a and b and b != 'NA':
                    forward[a].add(b)
                    backward[b].add(a)
    strict = {a: next(iter(bs)) for a, bs in forward.items()
              if len(bs) == 1 and len(backward[next(iter(bs))]) == 1}
    return forward, backward, strict

def mappings(registry, nodes):
    f34, b34, s34 = table(XREF/'B73v3_to_B73v4_official.tsv')
    f45, b45, s45 = table(XREF/'B73v4_to_B73v5_official.tsv')
    prior = read(PROJECT/'collaboration/MaizeGene_24Traits_Prediction_Base_v1/data/id_mapping/legacy_identity_lookup_audited.csv')
    conflicts = {r.input_term for r in prior.itertuples() if 'reciprocal' in r.mapping_rule
                 and r.input_term in s45 and s45[r.input_term] != r.gene_id_v5}
    valid = set(registry.gene_id_v5)
    chain = {a:s45[b] for a,b in s34.items() if b in s45 and b not in conflicts and s45[b] in valid}
    assert len(chain) == len(set(chain.values())), 'strict chain must be globally one-to-one'
    rows = []
    for a in sorted(set(f34) | set(nodes)):
        bs = f34.get(a,set())
        possible5 = set().union(*(f45.get(b,set()) for b in bs))
        if a in chain:
            status = 'strict_official_reciprocal_chain'
        elif not bs:
            status = 'no_official_v3_to_v4'
        elif a not in s34:
            status = 'ambiguous_v3_v4_no_transfer'
        elif s34[a] in conflicts:
            status = 'conflicting_audited_v4_v5_no_transfer'
        elif s34[a] not in s45:
            status = 'ambiguous_or_missing_v4_v5_no_transfer'
        else:
            status = 'target_absent_v5_registry'
        rows.append(dict(gene_id_original=a, gene_id_v4=s34.get(a,''),gene_id_v5=chain.get(a,''),
                         in_network=a in nodes,mapping_status=status,v4_candidates='|'.join(sorted(bs)),
                         v5_candidates='|'.join(sorted(possible5))))
    df=save('official_v3_v5_mapping_audit.csv',rows)
    save('native_to_v5.csv',df[df.in_network])
    mapped = {a:chain[a] for a in nodes if a in chain}
    json_out('mapping_summary.json',dict(rule='each full official table has one source and one target globally; chain both; reject prior reciprocal conflicts; target must be in V5 registry',
        network_nodes=len(nodes),network_strict_mapped_v3=len(mapped),unique_v5=len(set(mapped.values())),
        fraction_of_network_nodes=len(mapped)/len(nodes),v5_registry_genes=len(registry),fraction_of_v5_registry=len(mapped)/len(registry),
        official_reference_strict_chain_count=len(chain),mapping_status_counts=Counter(df.loc[df.in_network,'mapping_status'])))
    return chain, mapped

def load_graph():
    frame=pd.read_csv(NETWORK, sep='\t',header=None,names=['a','b','lls'],dtype={'a':str,'b':str,'lls':float},float_precision='round_trip')
    assert frame.notna().all().all()
    assert np.isfinite(frame.lls).all() and (frame.lls>0).all()
    assert not (frame.a==frame.b).any()
    pairs = pd.MultiIndex.from_arrays([np.minimum(frame.a,frame.b),np.maximum(frame.a,frame.b)])
    assert not pairs.duplicated().any(), 'Do not double-count undirected edges'
    nodes=sorted(set(frame.a)|set(frame.b))
    assert len(nodes)==26624 and len(frame)==922039, (len(nodes),len(frame))
    index={g:i for i,g in enumerate(nodes)}
    a=frame.a.map(index).to_numpy(); b=frame.b.map(index).to_numpy()
    graph=sparse.coo_matrix((np.r_[frame.lls,frame.lls],(np.r_[a,b],np.r_[b,a])),shape=(len(nodes),len(nodes))).tocsr()
    assert graph.nnz==2*len(frame) and not graph.diagonal().any() and (graph!=graph.T).nnz==0
    sparse.save_npz(RES/'native_graph.npz',graph)
    (RES/'native_nodes.txt').write_text('\n'.join(nodes)+'\n',encoding='utf-8')
    json_out('network_integrity.json',dict(bytes=NETWORK.stat().st_size,sha256=sha(NETWORK),nodes=len(nodes),undirected_edges=len(frame),
        self_loops=0,duplicate_undirected_edges=0,weight_min=float(frame.lls.min()),weight_max=float(frame.lls.max()),
        semantics='integrated LLS of co-function; no component-level support field in distributed file',source=URL))
    return nodes,index,graph

def bounds(scores, mask):
    low=np.full(len(scores),np.nan); high=low.copy(); mid=low.copy()
    x=scores[mask]; order=np.sort(x)
    low[mask]=len(x)-np.searchsorted(order,x,side='right')+1
    high[mask]=len(x)-np.searchsorted(order,x,side='left')
    mid[mask]=(low[mask]+high[mask])/2
    return low,high,mid

def cellulose(nodes,index,graph,mapped):
    seeds=[index[g] for g in CELLULOSE if g in index]
    score=np.asarray(graph[:,seeds].sum(axis=1)).ravel()
    truth=np.zeros(len(nodes),bool); truth[seeds]=True
    auc=roc_auc_score(truth,score)
    fold_auc=[]
    for held in seeds:
        fold=score-graph[:,held].toarray().ravel()
        allowed=~truth; allowed[held]=True
        y=np.zeros(allowed.sum(),bool); y[np.flatnonzero(np.flatnonzero(allowed)==held)]=True
        fold_auc.append(roc_auc_score(y,fold[allowed]))
    mask=(~truth)&(score>0); lo,hi,mid=bounds(score,mask)
    order=sorted(np.flatnonzero(mask),key=lambda i:(-score[i],nodes[i]))
    rows=[]
    for i in order:
        row=graph[i,seeds].toarray().ravel(); hits=np.flatnonzero(row>0)
        rows.append(dict(gene_id_original=nodes[i],gene_id_v5=mapped.get(nodes[i],''),raw_score_lls_sum=score[i],
            candidate_rank=lo[i],candidate_midrank=mid[i],rank_min=lo[i],rank_max=hi[i],associated_seeds='|'.join(nodes[seeds[j]] for j in hits),
            direct_seed_neighbors=len(hits),edge_lls='|'.join(format(row[j],'.17g') for j in hits)))
    save('cellulose_candidates.csv',rows)
    save('cellulose_seed_audit.csv',[dict(gene_id_original=g,in_network=g in index,gene_id_v5=mapped.get(g,'')) for g in CELLULOSE])
    target=index['GRMZM2G110735']; target_neighbors=int((graph[target,seeds].toarray()>0).sum())
    result=dict(input_guides=20,in_network_guides=len(seeds),network_nodes=len(nodes),author_AUROC=.8729,
        reproduced_AUROC_network_guides_vs_other_network_nodes=float(auc),
        mean_LOO_fold_AUROC_one_positive_vs_other_network_nodes=float(np.mean(fold_auc)),
        author_target_gene='GRMZM2G110735',author_target_rank=4,observed_target_rank=float(mid[target]),
        author_target_seed_neighbors=9,observed_target_seed_neighbors=target_neighbors,
        auroc_matches_to_reported_precision=round(float(auc),4)==.8729,
        target_rank_and_neighbors_match=float(mid[target])==4 and target_neighbors==9,
        author_top30_cellwall_count=7,author_top30_enrichment=23,author_top30_p_value=2.24e-8,
        top30_annotation_reproduction='NOT_REPRODUCED: original cell-wall annotation universe and enrichment background not yet supplied',
        auc_protocol_note='global LOOCV score vector: each guide scored without self; no self-loops; all non-guides scored with complete guide set. Also expose mean per-fold AUC separately; neither is silently substituted.')
    json_out('cellulose_reproduction.json',result)
    print('CELLULOSE',json.dumps(result),flush=True)

def production(registry,nodes,index,graph,chain,mapped):
    traits=read(V03/'trait_registry.csv'); traits=traits[traits.planned_24.map(yes)]
    assert len(traits)==24 and traits.trait_id.is_unique
    labels=read(V03/'gene_trait_functional_labels.csv')
    global_labels=labels[labels.approved_training_global.map(yes)]
    held=set(registry.loc[registry.global_holdout_gene_or_connected_publication_member.map(yes),'gene_id_v5'])
    assert not set(global_labels.gene_id_v5)&held
    inverse={v:k for k,v in chain.items()}
    source_by_v5={v:k for k,v in mapped.items()}
    v5_order=registry.gene_id_v5.tolist()
    lookup={g:i for i,g in enumerate(v5_order)}
    seed_audit=[];summary=[]
    pred=RES/'predictions_v5'; pred.mkdir(exist_ok=True)
    evidence=RES/'network_evidence'; evidence.mkdir(exist_ok=True)
    for trait in traits.itertuples():
        records=global_labels[global_labels.trait_id.eq(trait.trait_id)]
        eligible=sorted(set(records.gene_id_v5)); valid=[inverse[g] for g in eligible if g in inverse and inverse[g] in index]
        for r in records.itertuples():
            old=inverse.get(r.gene_id_v5,''); ingraph=old in index
            seed_audit.append(dict(trait_id=trait.trait_id,gene_id_v5=r.gene_id_v5,gene_id_original=old,
                in_network=ingraph,approved_training_global=True,evidence_ids=r.evidence_ids,training_evidence_ids=r.training_evidence_ids,
                doi=r.doi,source_groups=r.source_groups,status='effective_seed' if ingraph else 'no_strict_native_mapping' if not old else 'seed_absent_network'))
        si=[index[g] for g in valid]
        scores=np.asarray(graph[:,si].sum(axis=1)).ravel() if si else np.zeros(len(nodes))
        candidate=(scores>0); candidate[si]=False
        lo,hi,rank=bounds(scores,candidate)
        transferable=candidate & np.array([g in mapped for g in nodes])
        vlo,vhi,vrank=bounds(scores,transferable)
        output=[]; edges=[]
        for v5 in v5_order:
            old=source_by_v5.get(v5,''); i=index[old] if old else None
            raw=cr=cl=ch=mr=None; assoc=[]; native_assoc=[]; llss=[]
            if not valid: status='no_effective_seed'
            elif v5 in eligible: status='seed_not_candidate'
            elif i is None: status='no_strict_network_mapping'
            elif scores[i]<=0: status='no_direct_seed_edge'
            else:
                status='scored';raw=float(scores[i]);cr=lo[i];cl=lo[i];ch=hi[i];mr=vlo[i]
                row=graph[i,si].toarray().ravel()
                for j in np.flatnonzero(row>0):
                    seed=valid[j]; seed5=chain[seed]; weight=float(row[j]);assoc.append(seed5);native_assoc.append(seed);llss.append(format(weight,'.17g'))
                    edges.append(dict(trait_id=trait.trait_id,gene_id_v5=v5,gene_id_original=old,seed_v5=seed5,seed_original=seed,
                        integrated_edge_lls=weight,edge_type='undirected_cofunctional',evidence_source='MaizeNet_AGPv3_final.nw',
                        component_evidence='not_available_in_integrated_download'))
                assert np.isclose(sum(float(x) for x in llss),raw,rtol=1e-13)
            output.append(dict(trait_id=trait.trait_id,gene_id_v5=v5,gene_id_original=old,status=status,
                strict_network_mapped=bool(old),mapping_status='strict_official_reciprocal_chain' if old else 'no_strict_native_network_identity',
                raw_score_lls_sum=raw,candidate_rank_native=cr,rank_min_native=cl,rank_max_native=ch,candidate_rank_v5=mr,
                associated_seed_v5='|'.join(assoc),associated_seed_original='|'.join(native_assoc),direct_seed_edge_lls='|'.join(llss),
                direct_seed_edges=len(assoc),effective_seed_count=len(valid)))
        df=pd.DataFrame(output)
        df.to_csv(pred/f'{trait.trait_id}.csv.gz',index=False,na_rep='NA',encoding='utf-8-sig',compression='gzip')
        pd.DataFrame(edges,columns=['trait_id','gene_id_v5','gene_id_original','seed_v5','seed_original','integrated_edge_lls','edge_type','evidence_source','component_evidence']).to_csv(evidence/f'{trait.trait_id}.csv.gz',index=False,encoding='utf-8-sig',compression='gzip')
        # Keep full native predictions, including genes that cannot be safely transferred.
        native=pd.DataFrame(dict(gene_id_original=nodes,gene_id_v5=[mapped.get(g,'') for g in nodes],raw_score_lls_sum=np.where(candidate,scores,np.nan),candidate_rank=lo,candidate_midrank=rank,
            status=['seed_not_candidate' if i in set(si) else 'scored' if candidate[i] else 'no_effective_seed' if not si else 'no_direct_seed_edge' for i in range(len(nodes))]))
        native.to_csv(pred/f'{trait.trait_id}_native.csv.gz',index=False,na_rep='NA',compression='gzip')
        scored=int(df.status.eq('scored').sum()); denominator=len(registry)-len(eligible)
        summary.append(dict(trait_id=trait.trait_id,trait_name_zh=trait.trait_name_zh,eligible_global_v5_seeds=len(eligible),
            strictly_mappable_seeds=sum(g in inverse for g in eligible),effective_network_seeds=len(valid),effective_seed_v3='|'.join(valid),
            effective_seed_v5='|'.join(chain[g] for g in valid),native_scored_candidates=int(candidate.sum()),v5_scored_candidates=scored,
            v5_nonseed_candidate_count=denominator,prediction_coverage_all_nonseed_v5=scored/denominator,
            prediction_coverage_strict_network_nonseed=scored/(len(mapped)-len(valid)),
            status='scored' if valid else 'no_effective_seed',seed_scope='exact_trait_id_only; approved_training_global; no semantic edge pooling'))
        print('TRAIT',trait.trait_id,len(valid),scored,flush=True)
    save('global_seeds.csv',pd.DataFrame(seed_audit,columns=['trait_id','gene_id_v5','gene_id_original','in_network','approved_training_global','evidence_ids','training_evidence_ids','doi','source_groups','status']))
    save('trait_seed_and_coverage.csv',summary)

def main():
    RES.mkdir(exist_ok=True); AUDIT.mkdir(exist_ok=True)
    registry=read(V03/'gene_registry.csv'); assert len(registry)==44303 and registry.gene_id_v5.is_unique
    nodes,index,graph=load_graph()
    chain,mapped=mappings(registry,set(nodes))
    cellulose(nodes,index,graph,mapped)
    production(registry,nodes,index,graph,chain,mapped)
    inputs=[NETWORK,XREF/'B73v3_to_B73v4_official.tsv',XREF/'B73v4_to_B73v5_official.tsv',V03/'gene_registry.csv',V03/'trait_registry.csv',V03/'gene_trait_functional_labels.csv',Path(__file__)]
    pd.DataFrame([dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in inputs]).to_csv(AUDIT/'input_manifest.csv',index=False)
    json_out('run_protocol.json',dict(method='raw direct sum of integrated LLS to all effective guide genes',parameters='none',
        scoring_space='complete original RefGen_v3 network',transfer='after scoring; strictly reciprocal official v3-v4-v5 chain',
        missing_rule='no effective seeds, ambiguous/unmapped identity, no direct seed edge: NA score and rank',
        rank_rule='descending raw sum; competition rank (minimum tie rank) as on official server; min/max tie bounds retained; native rank excludes seeds; V5 rank additionally restricts transferable candidates',
        trait_endpoint_rule='exact trait_id only; no semantic pooling',site_modified=False))

if __name__=='__main__':
    main()
