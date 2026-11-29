from pathlib import Path
import sys,csv,json,hashlib,gzip,re,datetime,collections
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'historical_data_feasibility_v1';D=Path(r'D:\cyq\1\plant-kg-audit-baseline-20260812\PlantKG-data');Q=D.parent/'plant-kg-audit-baseline-20260812';I=M/'independent_benchmark_preparation_v1';R=P/'experiments/rag_gene_ranking_v1';K=M/'kernel_development_INM_v1'
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def put(p,b):
 p=Path(p);b=b.encode('utf-8') if isinstance(b,str) else b
 if p.exists():
  if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
 else:p.write_bytes(b)
def js(p,a):put(p,json.dumps(a,ensure_ascii=False,indent=2,allow_nan=False))
def cw(p,a):
 from io import StringIO
 a=list(a);s=StringIO(newline='');w=csv.DictWriter(s,fieldnames=list(a[0]));w.writeheader();w.writerows(a);put(p,s.getvalue())
inputs=[P/'data/maizegdb/manifest.json',P/'data/maizegdb/provenance/graph.manifest.json',P/'data/maizegdb/core/nodes_evidence.csv',D/'maizegdb/graph/manifest.json',D/'maizegdb/gene_cards/gene_cards.csv',D/'maizegdb/gene_cards/Zm00001eb000010.json',D/'maizegdb/embeddings/graphrag_index.json',P/'embeddings/maize-gene-emb-768-full/manifest.json',P/'embeddings/literature-full-v1/faiss/manifest.json',P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0/papers_master.csv',P/'embeddings/literature-full-v1/faiss/papers_index.csv',K/'reproduction_20261125_v1/audit/lowconf_download_receipt.json',K/'inputs/GSE199932_edge-slimio-lowconf.txt.gz',K/'resource_inventory.csv',I/'positive_evidence_registry.csv',I/'audit/final_independent_validation.json',Q/'scripts/build/build_gene_cards.py',Q/'scripts/rag/build_graphrag_embedding_index.mjs',Q/'scripts/benchmark/download_go_release_pair.ps1',D/'ontology/go-basic.obo',P/'data/maizegdb/supplementary/expression/nodes_expression.csv',P/'data/maizegdb/supplementary/expression/edges_gene_expression.csv',R/'audit/indexed_input_field_coverage.json',R/'rag_gene_ranking_v2/config/predeclared_protocol.json']
base=D/'plantkg/benchmarks/knowledge-evolution-gwas-v0.1/real-go-ontology-2025-06-01-to-2026-06-19/source'
obos=[base/'2025-06-01/go-basic.obo',base/'2026-06-19/go-basic.obo',D/'ontology/go-basic.obo'];gafs=[D/'maizegdb/raw/maize-gamer-v4/maize.B73.AGPv4.aggregate.gaf.gz',D/'maizegdb/raw/maize-gamer/maize.B73.AGPv3.aggregate.gaf.gz'];inputs+=obos[:2]+gafs
assert all(p.exists() for p in inputs)
cw(O/'audit/input_hashes_before.csv',[{'path':str(p),'bytes':p.stat().st_size,'sha256':sha(p)} for p in dict.fromkeys(inputs)])
inv=[]
def add(id,resource,status,path='NA',url='NA',version='NA',time='NA',use='NA',limit='NA',evidence='NA'):
 p=Path(path) if path!='NA' else None
 inv.append({'resource_id':id,'resource':resource,'availability_status':status,'local_path':str(path),'local_exists':bool(p and p.exists()),'bytes':p.stat().st_size if p and p.is_file() else 'NA','sha256':sha(p) if p and p.is_file() else 'NA','stable_source_URL':url,'content_version_or_release':version,'documented_time':time,'historical_use_assessment':use,'unresolved_limitations':limit,'evidence_locator':evidence})
receipt=json.loads((K/'reproduction_20261125_v1/audit/lowconf_download_receipt.json').read_text());net=K/'inputs/GSE199932_edge-slimio-lowconf.txt.gz';assert sha(net)==receipt['compressed_sha256']
geo=(O/'references/GEO_series_metadata.txt').read_text();zen=json.loads((O/'references/Zenodo_release_metadata.json').read_text())
add('INM_PAPER','INM original published methods','LOCAL_FOUND',M/'flowering_reproduction/full_prediction_20261123/publication/publisher_article_text.txt','https://doi.org/10.1038/s41588-022-01262-1','published version of record','2022-12-29','publication and four-channel provenance recoverable','exact wet-lab completion date not reported; publication is not per-edge creation date','local lines25,110,144,215-218')
add('INM_LOWCONF','official author lowconf network payload','LOCAL_FOUND',net,receipt['url'],'AGPv4 slimio-lowconf; exact SHA256 captured',receipt['headers']['Last-Modified'],'author-era processed network candidate preserved; GEO public2022-10-30','Last-Modified alone is not immutable version proof; GEO series updated2024-06-03; no per-edge change log',str(K/'reproduction_20261125_v1/audit/lowconf_download_receipt.json'))
add('INM_GEO_METADATA','GEO Series chronology and listed supplements','LOCAL_FOUND',O/'references/GEO_series_metadata.txt','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199932','current official Series metadata','submitted2022-04-01; public2022-10-30; updated2024-06-03','identifies original release and official supplement URLs','no binary historical replacement/change history provided','!Series_status/submission_date/last_update_date')
add('INM_CODE_LOCAL','local original Section4 code commit inventory','LOCAL_FOUND',K/'resource_inventory.csv','https://github.com/hanlinqian/IntegrativeNetworkMap','4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb','NA','local original code snapshot traceable','do not infer commit date from local download date','first inventory row')
add('INM_ZENODO_ARCHIVE','versioned 2022 author code release ZIP','OFFICIAL_PUBLIC_NOT_DOWNLOADED','NA','https://doi.org/10.5281/zenodo.7263543',zen['metadata'].get('version','NA'),zen['metadata'].get('publication_date','NA'),'fixed release metadata recoverable; archive contents not downloaded','69,099,956-byte ZIP listed by API; cannot assert archived network contents without inspection',str(O/'references/Zenodo_release_metadata.json'))
for id,desc,url in [('INM_PREVIOUS_RNA_RIBO','five previous RNA/Ribo tissues','https://www.ncbi.nlm.nih.gov/bioproject/PRJNA637713'),('INM_CHIA_PET','original ChIA-PET experiment','https://www.ncbi.nlm.nih.gov/bioproject/PRJNA541043'),('INM_INTERACTION','original IMEx/IntAct interaction deposit','https://www.ebi.ac.uk/intact/search?query=IM-29553')]:
 add(id,desc,'SOURCE_CONFIRMED_HISTORICAL_VERSION_UNRECOVERED','NA',url,'published accession; not a locally verified frozen raw-input bundle','NA','provenance confirmed in original paper','no new sequence download; completeness/local historical bundle not established','INM methods/Data availability lines144,216')
add('INM_PRE_DISCOVERY_GRAPH','complete graph predating each target discovery','UNDETERMINED','NA','https://doi.org/10.1038/s41588-022-01262-1','NA','NA','not currently established','2022 author graph does not predate audited2005-2019 target papers; earlier all-channel snapshots absent from scoped sources','119registry; 10officialmetadata')
maize=P/'data/maizegdb';manifest=json.loads((maize/'manifest.json').read_text());gmanifest=json.loads((maize/'provenance/graph.manifest.json').read_text());release=manifest['datasetRelease']
add('V5_GRAPH_SNAPSHOT','MaizeGene current B73v5 core and supplementary graph manifest','LOCAL_FOUND',maize/'manifest.json','https://www.maizegdb.org/','B73v5 Zm00001eb.1; '+release,'graph built2026-07-19; copy audit2026-10-31','2026 snapshot reproducible from retained processed CSVs','assembly/release does not independently date supplemental expression/domain/GO sources','manifest warnings MISSING_ORIGINALS/VERSIONS; graph.manifest')
add('GO_2026_PROCESSED','actual gene-GO annotation snapshot used by A1','LOCAL_FOUND',maize/'relationships/edges_gene_go.csv','https://www.maizegdb.org/','source-reported20260719 v5 export','2026-07-19','can reproduce present gene-term edges and source IDs','per-annotation first-available date/evidence citation history missing; not a historical cutoff dataset',str(maize/'core/nodes_evidence.csv'))
add('GO_ORIGINAL_ANNOTATION_HISTORY','pre-discovery maize annotation versions with evidence references','SOURCE_CONFIRMED_HISTORICAL_VERSION_UNRECOVERED','NA','https://geneontology.org/docs/download-go-annotations/','raw payload URI named in core evidence; no dated original bundle recovered','NA','required for temporal annotation restriction','current v5 processed edges or GO ontology alone cannot replace old gene annotations',str(maize/'core/nodes_evidence.csv'))
for j,p in enumerate(obos):
 with p.open(encoding='utf-8-sig') as f:head=[next(f).strip() for _ in range(4)]
 version=next((x.split(': ',1)[1] for x in head if x.startswith('data-version:')),'NA')
 add('GO_DAG_'+str(j+1),'dated GO ontology DAG (not gene annotations)','LOCAL_FOUND',p,'https://release.geneontology.org/',version,version,'can restore term DAG/closure for header version','path2026-06-19 holds content release2026-06-15; prefer file header; no gene-annotation history','first4headerlines')
gafstats=[]
for j,p in enumerate(gafs):
 count=0;bad=collections.Counter();valid=collections.Counter();codes=collections.Counter();examples=[]
 with gzip.open(p,'rt',encoding='utf-8-sig',errors='strict') as f:
  for line in f:
   if line.startswith('!'):continue
   fields=line.rstrip('\n').split('\t');count+=1
   if len(fields)<15:bad['short_record']+=1;continue
   date=fields[13];codes[fields[6]]+=1
   try:
    assert re.fullmatch(r'\d{8}',date);dt=datetime.datetime.strptime(date,'%Y%m%d');valid[dt.year]+=1
   except (ValueError,AssertionError):
    bad['not_strict_YYYYMMDD_valid_date']+=1
    if len(examples)<5:examples.append(date)
  gafstats.append({'path':str(p),'annotation_rows':count,'strict_valid_dates':sum(valid.values()),'invalid_dates':sum(bad.values()),'valid_date_years':dict(valid),'invalid_date_examples':examples,'evidence_code_counts':dict(codes),'no_date_format_guessing':True})
 add('OLD_MAIZE_GAF_'+str(j+1),'retained legacy maize-GAMER GO annotations','LOCAL_FOUND',p,'https://www.maizegdb.org/','AGPv4' if j==0 else 'AGPv3','no trustworthy snapshot date established','raw legacy annotations recoverable, but not current v5 annotations used by A1','date anomalies; never infer release/first availability from filename or repair dates by guessing','audit/legacy_GAF_date_audit.json')
js(O/'audit/legacy_GAF_date_audit.json',gafstats)
add('DOMAIN_PROCESSED','v5 InterPro/Pfam processed annotation nodes','LOCAL_FOUND',maize/'core/nodes_protein_domain.csv','https://www.maizegdb.org/','B73v5 source-reported20260719 export','2026-07-19','current descriptions/IDs and source evidence recoverable','original InterProScan payload missing, InterPro/Pfam database release not independently known',str(maize/'core/nodes_evidence.csv'))
add('DOMAIN_HISTORICAL_RELEASE','exact historical InterProScan/Pfam release and raw assignments','SOURCE_CONFIRMED_HISTORICAL_VERSION_UNRECOVERED','NA','https://www.ebi.ac.uk/interpro/','NA','NA','not currently recoverable from local processed evidence','no raw versioned scan or per-assignment history; current protein sequence/model can differ across releases',str(maize/'manifest.json'))
add('EXPRESSION_23','23-tissue expression processed graph','LOCAL_FOUND',maize/'supplementary/expression/edges_gene_expression.csv','https://www.maizegdb.org/','source maizegdb_sekon; inherited20260719 dataset release','underlying collection/publication version NA','current FPKM values/tissues recoverable, no missing-to-zero conversion','original v4 input/bridge provenance incomplete; cannot equate inherited graph release to assay date',str(R/'rag_gene_ranking_v2/README.md'))
add('GEMMA_CARD_TEXT','exact retained source gene-card texts and vector metadata','LOCAL_FOUND',D/'maizegdb/embeddings/graphrag_index.json','NA','EmbeddingGemma300m;44303x768;GO/expression/PMIDtitles','2026-08-16T16:45:52','current 2026 card source text recoverable without regenerating vectors','implicit known target knowledge; exact earlier per-field versions unavailable',str(P/'embeddings/maize-gene-emb-768-full/manifest.json'))
add('RAW_CARD_SOURCE','stored old PlantKG card CSV','LOCAL_FOUND',D/'maizegdb/gene_cards/gene_cards.csv','NA',release+'; sample evidence source pubmed2026-08-16','2026-08-16 PubMed source in sampled card','can inspect text/evidenceIDs; sample matches indexed text','old build_gene_cards.py omits later expression/PMID code path; script alone does not reproduce enriched final cards',str(D/'maizegdb/gene_cards/Zm00001eb000010.json'))
add('CARD_PRE_DISCOVERY_VERSION','pre-target-discovery gene-card snapshots','SOURCE_CONFIRMED_HISTORICAL_VERSION_UNRECOVERED','NA','NA','NA','NA','no such version established locally','deleting current target words cannot recover historical inputs','card/index manifest and current input audits')
# Scan the existing paper CSV once; preserve year missingness rather than replacing by0.
master=P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0/papers_master.csv';index=rd(P/'embeddings/literature-full-v1/faiss/papers_index.csv');keys={x['source_record_key'] for x in index};years=collections.Counter();badyears=[];seen=collections.Counter();retrieval_dates=collections.Counter();date_examples=[]
with master.open(encoding='utf-8-sig',newline='') as f:
 for a in csv.DictReader(f):
  key=a['source_record_key'];seen[key]+=1;v=a.get('year','').strip()
  if re.fullmatch(r'(18|19|20)\d{2}',v):years[v]+=1
  else:
   years['NA_invalid_or_missing']+=1
   if len(badyears)<15:badyears.append({'source_record_key':key,'raw_year':v})
  retrieval_dates[a.get('retrieved_at','')]+=1
pubstats={'indexed_rows':len(index),'unique_index_keys':len(keys),'master_rows':sum(seen.values()),'unique_master_keys':len(seen),'index_keys_missing_from_master':len(keys-set(seen)),'duplicate_master_keys':sum(n-1 for n in seen.values()),'year_counts':dict(sorted(years.items())),'year_missing_examples':badyears,'retrieval_date_counts':dict(retrieval_dates),'first_publication_day_per_row':'NA; currentmaster has yearonly','yearfilter_not_historical_text_snapshot':True}
js(O/'audit/literature_year_availability.json',pubstats)
add('PAPER_LIST_YEAR','complete71767-paper metadata linked to FAISS keys','LOCAL_FOUND',master,'https://europepmc.org/','current cleaned v1.4 corpus; title/abstract/year/PMID/DOI','retrieved_at rows retained; current2026 collection','year filtering mechanically possible where valid; no missing keys','publication year is not exact first-publication day nor proof current abstract existed unchanged at cutoff; some yearmetadata future-dated','audit/literature_year_availability.json')
add('FAISS_CURRENT','existing literature FAISS with row-aligned metadata','LOCAL_FOUND',P/'embeddings/literature-full-v1/faiss/manifest.json','NA','71767; EmbeddingGemma300m; document/source SHA in manifest','original encoder-training cutoff not established','metadata keys can select existing items for known-knowledge retrieval','must audit as-of text+embedding parameters; current vector cannot be certified historical by a year filter alone','current manifests')
reg=rd(I/'positive_evidence_registry.csv');verified=[a for a in reg if a['single_gene_target_function_verified']=='YES'];later=[a for a in verified if a['verified_source_first_publication_date']!='NA' and a['verified_source_first_publication_date']>'2022-10-30']
add('LABEL_REGISTRY','119 original positives with traceable candidate sources','LOCAL_FOUND',I/'positive_evidence_registry.csv','NA','62kernel+57TBN;60/53strictmapped','10 verified source publication dates; earliest-global NA','10 pilot papers;7 single-target verified;5strictmapped functional','source existence/date does not establish globally earliest functionality;109 unreviewed;52 TBN originalsources NA','independent preparation registry and official10metadata')
add('EARLIEST_FUNCTION_DATES','global first functional discovery chronology','UNDETERMINED','NA','NA','NA','NA','0 globally earliest dates established','cannot derive date from symbol or use a review year as discovery','119 earliest_global_report_year=NA')
add('POST_2022_VERIFIED_TARGET_COHORT','strictly new functional discoveries after recoverable2022 network','UNDETERMINED','NA','NA','NA','NA',str(len(later))+' confirmed in currently adjudicated7; not an exhaustive absence claim','all7 audited targetpapers pre2022; current paperlist later titles not adjudicated independent functional labels','10-pilot metadata; registry')
add('TBN_DATA11_BLOCK','author TBN per-gene supplementary source file','OFFICIAL_PUBLIC_NOT_DOWNLOADED','NA','https://static-content.springer-cdn.com/esm/art%3A10.1038%2Fs41467-023-41022-1/MediaObjects/41467_2023_41022_MOESM14_ESM.xlsx','author Supplementary Data11','2023 authorarticle','identified but prior2failures; no new request thisround','52TBN source entries unresolved; do not repeat download',str(I/'references/TBN_Data11_attempt2_receipt.json'))
cw(O/'historical_resource_inventory.csv',inv)
js(O/'audit/history_summary.json',{'resource_count':len(inv),'availability_counts':dict(collections.Counter(x['availability_status'] for x in inv)),'GEO_public_date':'2022-10-30','GEO_last_update':'2024-06-03','network_file_Last_Modified':receipt['headers']['Last-Modified'],'Zenodo_publication_date':zen['metadata']['publication_date'],'functional_verified_with_source_date':len(verified),'globally_earliest_function_dates':0,'verified_functional_after_2022_10_30':len(later),'strict_temporal_fusion_cohort_currently_confirmed':0,'non_temporal_independent_experiment_possible_in_principle':True,'no_new_TBN_download_request':True})
print('HISTORY_INVENTORY_COMPLETE',len(inv),flush=True)
print(json.dumps(pubstats,ensure_ascii=False)[:1800],flush=True)
print(json.dumps(gafstats,ensure_ascii=False)[:1800],flush=True)
