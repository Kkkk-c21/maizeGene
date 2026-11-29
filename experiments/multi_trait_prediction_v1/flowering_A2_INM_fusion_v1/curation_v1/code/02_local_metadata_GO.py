import csv,json,pickle,hashlib,re,html,unicodedata
from pathlib import Path
P=Path(r'D:\cyq\maizeGene'); O=P/'experiments/multi_trait_prediction_v1/flowering_A2_INM_fusion_v1'; C=O/'curation_v1'
def rows(p): return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def putcsv(p,rs,fields=None):
    if p.exists(): raise FileExistsError(str(p))
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rs[0]));w.writeheader();w.writerows(rs)
def norm(s): return re.sub('[^a-z0-9]','',unicodedata.normalize('NFKD',html.unescape(s)).encode('ascii','ignore').decode().lower())
keys=['Physiological genetics of the dominant gibberellin-nonresponsive maize dwarfs, Dwarf8 and Dwarf9','Pleiotropic Effects of the Duplicate Maize FLORICAULA/LEAFY Genes zfl1 and zfl2 on Traits Under Selection During Maize Domestication','Genome sequencing reveals evidence of adaptive variation in the genus Zea','CRISPR/Cas9-mediated knockout and overexpression studies reveal a role of maize phytochrome C in regulating flowering time and plant height','Molecular characterization and functional analyses of maize phytochrome A photoreceptors','Portrait of a genus: the genetic diversity of Zea','Over-expression of CONSTANS-LIKE 5 can induce flowering in short-day grown Arabidopsis','Arabidopsis, the Rosetta Stone of Flowering Time?','Plant responses to photoperiod','Flowering time: From photoperiodism to florigen']
keyset={norm(x) for x in keys};out=[]
master=P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0/papers_master.csv'
for r in csv.DictReader(master.open(encoding='utf-8-sig',newline='')):
    if norm(r['title']) in keyset: out.append({k:r.get(k,'NA') for k in ['pmid','doi','year','title','abstract','record_key']})
putcsv(C/'references/additional_primary_metadata_local.csv',out)
G=P/'experiments/multi_trait_prediction_v1/GO_functional_ranking_full_v1/cache'
b=pickle.load((G/'base.pkl').open('rb'));bp=pickle.load((G/'BP_metadata.pkl').open('rb'));ix={g:i for i,g in enumerate(b['genes'])};ti={t:i for i,t in enumerate(bp['terms'])}
# Verified local GO names: transition, timing and photoperiod-flowering roots; broad flower development separately.
roots=['GO:0010228','GO:0048510','GO:0048573']; broad=['GO:0009908']; rooti={ti[x] for x in roots};bi={ti[x] for x in broad}
a=[r for r in rows(O/'stage1_label_registry.csv') if r['cohort']=='AUTHOR_POS34']; ids={r['current_strict_gene_id_v5'] for r in a}; go={r['id']:r['name'] for r in rows(P/'data/maizegdb/core/nodes_go.csv')}; direct={g:[] for g in ids}
for r in csv.DictReader((P/'data/maizegdb/relationships/edges_gene_go.csv').open(encoding='utf-8-sig',newline='')):
    if r['start_id'] in ids: direct[r['start_id']].append(r)
out=[]
for r in a:
    g=r['current_strict_gene_id_v5']; terms=bp['terminal'][ix[g]];tt=[j for j in terms if ({j}|bp['ancestors'][j])&rooti];ff=[j for j in terms if ({j}|bp['ancestors'][j])&bi]
    ds=[]
    for e in direct[g]:
        t=e['end_id'];j=ti.get(t);is_t=j is not None and bool(({j}|bp['ancestors'][j])&rooti)
        ds.append({'original_gene_id':r['original_gene_id'],'gene_id_v5':g,'go_id_asserted':t,'go_name':go.get(t,'NA'),'direct_timing_transition_target_or_descendant':is_t,'evidence_id':e['evidence_id'],'source_id':e['source_id'],'dataset_release_id':e['dataset_release_id'],'qualifier_and_standard_evidence_code':'NOT_RECORDED_IN_LOCAL_EXPORT'})
    out.extend(ds)
    print(json.dumps({'symbol':r['symbol'],'bp':bool(terms),'target_ids':[bp['terms'][j] for j in tt],'target_names':[bp['names'][j] for j in tt],'broad_flower_ids':[bp['terms'][j] for j in ff]},ensure_ascii=False))
putcsv(C/'audit/author34_asserted_GO_audit.csv',out)
(C/'audit/additional_extraction_summary.json').write_text(json.dumps({'GO_assertion_rows':len(out),'metadata_records':len(rows(C/'references/additional_primary_metadata_local.csv')),'target_roots':{t:bp['names'][ti[t]] for t in roots},'GO_cache_reused':True},indent=2),encoding='utf-8')
