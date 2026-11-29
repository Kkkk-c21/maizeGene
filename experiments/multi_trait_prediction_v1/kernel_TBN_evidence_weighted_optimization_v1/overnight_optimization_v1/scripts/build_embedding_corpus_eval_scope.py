from __future__ import annotations
import argparse, csv, hashlib, json
from pathlib import Path
import pandas as pd

PROJECT = Path(r'D:\cyq\maizeGene')
OUT = PROJECT / 'experiments/multi_trait_prediction_v1/kernel_TBN_evidence_weighted_optimization_v1/overnight_optimization_v1'
RAG = PROJECT / 'experiments/rag_gene_ranking_v1'
SOURCES = {
    'gene_nodes': PROJECT/'data/maizegdb/core/nodes_gene.csv',
    'go_nodes': PROJECT/'data/maizegdb/core/nodes_go.csv',
    'gene_go_edges': PROJECT/'data/maizegdb/relationships/edges_gene_go.csv',
    'domain_entries': RAG/'evidence_enrichment_v2/evidence/gene_domain_entries_deduplicated.csv',
    'expression_edges': PROJECT/'data/maizegdb/supplementary/expression/edges_gene_expression.csv',
    'expression_nodes': PROJECT/'data/maizegdb/supplementary/expression/nodes_expression.csv',
    'common_candidate_table': PROJECT/'experiments/multi_trait_prediction_v1/kernel_TBN_evidence_weighted_optimization_v1/execution_20261127_v1/rankings/common_gene_identity_order.csv',
    'embedding_model': PROJECT/'embeddings/maize-gene-emb-768-full/embeddinggemma-300m-qat-Q8_0.gguf',
}

def sha256(p: Path) -> str:
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''): h.update(b)
    return h.hexdigest()

def clean(v) -> str:
    if pd.isna(v): return ''
    return ' '.join(str(v).replace('\r',' ').replace('\n',' ').split())

def safe_write(path: Path, content: str):
    if path.exists(): raise FileExistsError(f'refuse overwrite: {path}')
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('x',encoding='utf-8',newline='') as f: f.write(content)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--limit',type=int,default=0,help='deterministic first-N IDs for pilot')
    ap.add_argument('--name',default='embedding_texts_common25289_eval_scope.jsonl')
    a=ap.parse_args()
    missing=[str(p) for p in SOURCES.values() if not p.exists()]
    if missing: raise FileNotFoundError('missing source files: '+repr(missing))
    ids_df=pd.read_csv(SOURCES['common_candidate_table'],usecols=['gene_id_v5','strict_mapping_status'])
    if ids_df.gene_id_v5.duplicated().any(): raise ValueError('duplicate strict common v5 ID')
    ids=sorted(ids_df.gene_id_v5.astype(str).tolist())
    if a.limit: ids=ids[:a.limit]
    idset=set(ids)
    genes=pd.read_csv(SOURCES['gene_nodes'],low_memory=False)
    genes=genes[genes.gene_id.astype(str).isin(idset)].copy()
    if genes.gene_id.duplicated().any(): raise ValueError('duplicate gene node IDs')
    go_edges=pd.read_csv(SOURCES['gene_go_edges'],usecols=['start_id','end_id'])
    go_nodes=pd.read_csv(SOURCES['go_nodes'],usecols=['id','name'])
    go_edges=go_edges[go_edges.start_id.astype(str).isin(idset)].merge(go_nodes,left_on='end_id',right_on='id',how='left')
    go_by={g:sorted({clean(x) for x in q.name if clean(x)}) for g,q in go_edges.groupby('start_id',sort=False)}
    domains=pd.read_csv(SOURCES['domain_entries'],usecols=['gene_id_v5','domain_id','annotation_name','protein_domain_description'])
    domains=domains[domains.gene_id_v5.astype(str).isin(idset)]
    domain_by={g:sorted({clean((x.domain_id+' '+x.annotation_name+' '+x.protein_domain_description).strip()) for x in q.itertuples(index=False) if clean(x.domain_id+' '+x.annotation_name+' '+x.protein_domain_description)}) for g,q in domains.groupby('gene_id_v5',sort=False)}
    expr_edges=pd.read_csv(SOURCES['expression_edges'],usecols=['start_id','end_id','value'])
    expr_edges=expr_edges[expr_edges.start_id.astype(str).isin(idset)]
    expr_nodes=pd.read_csv(SOURCES['expression_nodes'],usecols=['id','name'])
    expr_edges=expr_edges.merge(expr_nodes,left_on='end_id',right_on='id',how='left')
    expr_by={g:sorted({f'{clean(x.name)}: {clean(x.value)}' for x in q.itertuples(index=False) if clean(x.name) and clean(x.value)}) for g,q in expr_edges.groupby('start_id',sort=False)}
    lookup=genes.set_index('gene_id').to_dict('index')
    out=OUT/'inputs'/a.name
    rows=[]
    with out.open('x',encoding='utf-8',newline='') as f:
        for gene in ids:
            g=lookup.get(gene,{})
            sym=clean(g.get('symbol')); alias=clean(g.get('aliases')); desc=clean(g.get('function_description'))
            go=go_by.get(gene,[]); dom=domain_by.get(gene,[]); expr=expr_by.get(gene,[])
            components=[x for x in [sym,alias,desc,'; '.join(go),'; '.join(dom),'; '.join(expr)] if x]
            # E0 and E2 contain identical source facts; only section labels/order differ.
            e0='. '.join(components)
            e2=' '.join(x for x in [f'Gene name: {sym}' if sym else '', f'Aliases: {alias}' if alias else '', f'Functional annotation: {desc}' if desc else '', f'GO annotations: {"; ".join(go)}' if go else '', f'Protein domains: {"; ".join(dom)}' if dom else '', f'Expression records (source-stored values; unit not inferred): {"; ".join(expr)}' if expr else ''] if x)
            rec={'gene_id_v5':gene,'mapping_status':'strict_reciprocal_one_to_one','source_release':clean(g.get('dataset_release_id')),'symbol':sym,'aliases':alias,'function_description':desc,'GO_terms':go,'domain_entries':dom,'expression_records':expr,'E0_plain_text':e0,'E2_structured_text':e2,'coverage':{'symbol':bool(sym),'aliases':bool(alias),'function_description':bool(desc),'GO':bool(go),'domain':bool(dom),'expression':bool(expr)},'A0_original_serialized_input':'not_recoverable_from_local_files'}
            f.write(json.dumps(rec,ensure_ascii=False)+'\n')
            rows.append(rec)
    meta={'script':'build_embedding_corpus.py','n_rows':len(rows),'n_unique_ids':len({r['gene_id_v5'] for r in rows}),'scope':'strict common v5 evaluation order including held-out positives; exact per-fold candidates are subsets' if not a.limit else f'deterministic first {a.limit} strict common v5 IDs technical pilot','text_fields':['gene symbol','aliases','function_description','GO node names','InterPro/Pfam domain IDs and descriptions','expression organ labels with source-stored values'],'expression_unit':'not inferred; source expression edge has value but no unit field','literature_titles_included':False,'target_labels_included':False,'E0_definition':'unlabelled concatenation of same locally sourced fields; new reproducible baseline, not historical A0 input','E2_definition':'field-labelled text from the exact same facts and sources as E0','source_files':{k:{'path':str(p),'bytes':p.stat().st_size,'sha256':sha256(p)} for k,p in SOURCES.items() if k!='embedding_model'},'model_file':{'path':str(SOURCES['embedding_model']),'bytes':SOURCES['embedding_model'].stat().st_size,'sha256':sha256(SOURCES['embedding_model'])},'coverage_totals':{field:sum(bool(r['coverage'][field]) for r in rows) for field in ['symbol','aliases','function_description','GO','domain','expression']},'output':str(out),'output_sha256':sha256(out)}
    mpath=OUT/'audit'/f'{Path(a.name).stem}_manifest.json'
    safe_write(mpath,json.dumps(meta,ensure_ascii=False,indent=2))
    print(json.dumps({'rows':len(rows),'unique_ids':meta['n_unique_ids'],'coverage':meta['coverage_totals'],'output':str(out),'manifest':str(mpath)},ensure_ascii=False))
if __name__=='__main__': main()

