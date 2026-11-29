from pathlib import Path
import csv,json,re,collections
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'flowering_DTA_LOO_and_label_expansion_v1';R=P/'experiments/rag_gene_ranking_v1/corrected_identity_v1/audit'
def rd(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def cw(p,rs):
 if p.exists():raise FileExistsError(p)
 with p.open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
doikeys={'10.1111/nph.15512','10.1111/nph.16772','10.1111/pbi.14236','10.1111/jipb.13639','10.1093/plcell/koac296','10.1073/pnas.1310949110'};papers=[]
for r in csv.DictReader((P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0/papers_master.csv').open(encoding='utf-8-sig',newline='')):
 if r['doi'].lower() in doikeys:papers.append({k:r.get(k,'NA') for k in ['source_record_key','title','doi','pmid','year','publication_date','abstract']})
cw(O/'references/expansion_primary_metadata_local.csv',papers)
want={'Zm00001eb143080','Zm00001eb057540','Zm00001eb331880','Zm00001eb327040','Zm00001eb327050','Zm00001eb159890','Zm00001eb112080','Zm00001eb113780','Zm00001eb201580'}
rows=[r for r in rd(P/'data/maizegdb/core/nodes_gene.csv') if r['gene_id'] in want];cw(O/'references/expansion_MaizeGDB_snapshot_records.csv',rows)
print('PAPERS',json.dumps([{k:x[k] for k in ['doi','pmid','year','title']} for x in papers],ensure_ascii=False));print('GENES',json.dumps([{k:x[k] for k in ['gene_id','symbol','aliases']} for x in rows],ensure_ascii=False))
