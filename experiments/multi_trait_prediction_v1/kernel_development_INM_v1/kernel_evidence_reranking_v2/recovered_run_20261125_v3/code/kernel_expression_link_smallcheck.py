from pathlib import Path
import pandas as pd,json,csv
P=Path(r'D:\cyq\maizeGene')
B=P/'experiments/multi_trait_prediction_v1/kernel_development_INM_v1'
O=B/'kernel_evidence_reranking_v2/recovered_run_20261125_v3'
(O/'audit').mkdir(parents=True,exist_ok=True)
g='Zm00001d016207';v='Zm00001eb238960'
m=pd.read_csv(B/'final_MaizeMine_mapping_20261125_v1/tables/kernel_all_candidates_MaizeMine_final.csv',keep_default_na=False)
mr=m[m.gene_id_original.eq(g)].iloc[0]
assert mr.gene_id_b73v5==v and mr.mapping_status=='strict_reciprocal_one_to_one'
e=pd.read_csv(P/'data/maizegdb/supplementary/expression/edges_gene_expression.csv')
x=e[e.start_id.eq(v)].copy();ids=set(x.evidence_id);rows=[]
with (P/'data/maizegdb/supplementary/evidence/nodes_evidence.source.csv').open(encoding='utf-8-sig',newline='') as h:
    for r in csv.DictReader(h):
        if r['id'] in ids:rows.append(r)
ledger=pd.DataFrame(rows);joined=x.merge(ledger[['id','original_record_id']],left_on='evidence_id',right_on='id',how='left',validate='one_to_one',indicator=True)
assert len(x)==23 and joined['_merge'].eq('both').all()
assert joined.original_record_id.isna().all()
tissue=pd.read_csv(P/'data/maizegdb/supplementary/expression/nodes_expression.csv')
assert tissue.id.nunique()==23 and set(x.end_id)<=set(tissue.id)
# A naturally incomplete source gene verifies that absent tissue cells remain NaN.
counts=e.groupby('start_id').size();partial=counts[counts<23].index[0]
px=e[e.start_id.eq(partial)].pivot(index='start_id',columns='end_id',values='value').reindex(columns=sorted(tissue.id))
assert px.shape[1]==23 and int(px.isna().sum(axis=1).iloc[0])==23-int(counts[partial])
joined.to_csv(O/'audit/failed_gene_trace.csv',index=False)
result={'failed_gene_v4':g,'strict_v5':v,'expression_rows':len(x),'matched_evidence_rows':len(joined),'optional_original_v4_metadata_missing_rows':int(joined.original_record_id.isna().sum()),'old_filter_kept_rows':0,'new_exact_v5_link_kept_rows':23,'global_tissue_schema':23,'partial_gene_id':partial,'partial_gene_observed_tissues':int(counts[partial]),'partial_gene_missing_tissues':int(px.isna().sum(axis=1).iloc[0]),'missing_kept_as_NaN':True,'no_ID_fuzzy_matching':True}
(O/'audit/smallcheck.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result,indent=2))
