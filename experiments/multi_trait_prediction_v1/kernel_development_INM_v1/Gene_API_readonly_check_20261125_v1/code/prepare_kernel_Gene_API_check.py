from pathlib import Path
import json,hashlib
import pandas as pd
ROOT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_development_INM_v1')
SOURCE=ROOT/'final_MaizeMine_mapping_20261125_v1/tables/MaizeGene_kernel_nonzero_candidates_v5_final.csv'
OUT=ROOT/'Gene_API_readonly_check_20261125_v1'
OUT.mkdir(parents=True,exist_ok=True)
def put(p,data):
    p.parent.mkdir(parents=True,exist_ok=True);data=data.encode('utf-8') if isinstance(data,str) else data
    if p.exists():
        if p.read_bytes()!=data:raise RuntimeError('Refuse overwrite '+str(p))
    else:p.write_bytes(data)
d=pd.read_csv(SOURCE,float_precision='round_trip')
assert len(d)==6869 and d.gene_id_b73v5.is_unique and d.gene_id_b73v5.str.fullmatch(r'Zm00001eb\d{6}').all()
assert (d.association_score>0).all() and not d.is_known_seed.any()
prepared=pd.DataFrame({'gene_id':d.gene_id_b73v5,'gene_id_b73v5':d.gene_id_b73v5,'gene_id_v4':d.gene_id_v4,'network_association_score':d.association_score,'rank_original_candidates':d.rank_original_candidates,'rank_v5_mapped_candidates':d.rank_v5_mapped_candidates,'method_name':d.method_name,'prediction_source':'INM_GSE199932_slimio_lowconf_degree_normalized_neighbor','mapping_source':d.mapping_source,'mapping_source_sha256':d.mapping_source_sha256,'source_paper':'https://doi.org/10.1038/s41588-022-01262-1'})
put(OUT/'prepared_6869_candidates_NOT_DB_VERIFIED.csv',prepared.to_csv(index=False,float_format='%.17g'))
put(OUT/'gene_ids_for_API_check.csv',prepared[['gene_id']].to_csv(index=False))
status={'state':'AWAITING_CONFIRMED_SERVER_GENE_API_ADDRESS','total_unique_gene_ids':6869,'queried':0,'database_found':None,'database_missing':None,'query_errors':None,'unqueried':6869,'existing_local_documented_endpoint':'http://127.0.0.1:8000/genes/{gene_id}','server_endpoint_confirmed':False,'input_path':str(SOURCE),'input_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),'prepared_table_is_not_database_verified':True,'final_API_ready_table_generated':False,'no_network_scoring_or_mapping_repeated':True,'remote_file_operations':[],'remote_path_constraint_if_later_used':'/root/yuQ/ only','no_Neo4j_website_or_flowering_modifications':True}
put(OUT/'API_check_pending.json',json.dumps(status,indent=2,ensure_ascii=False))
put(OUT/'code/prepare_kernel_Gene_API_check.py',Path(__file__).read_bytes())
print(json.dumps({'prepared_ids':6869,'state':status['state'],'file':str(OUT/'gene_ids_for_API_check.csv')},indent=2))
