from pathlib import Path
import sys,csv,json,re,html,unicodedata,hashlib
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'flowering_A2_INM_fusion_v1';C=O/'curation_v1';R=P/'experiments/gene_trait_v1/flowering_readiness_v0_1';G=M/'GO_functional_ranking_full_v1';L=P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0/papers_master.csv'
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def norm(s):return re.sub('[^a-z0-9]','',unicodedata.normalize('NFKD',html.unescape(re.sub('<[^>]*>','',str(s)))).encode('ascii','ignore').decode().lower())
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for x in iter(lambda:f.read(2097152),b''):h.update(x)
 return h.hexdigest()
def put(p,x):
 b=x.encode('utf-8') if isinstance(x,str) else x
 if p.exists():
  if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
 else:p.write_bytes(b)
def js(p,x):put(p,json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False))
def cw(p,rows,fields=None):
 from io import StringIO
 rows=list(rows);s=StringIO(newline='');w=csv.DictWriter(s,fieldnames=fields or list(rows[0]));w.writeheader();w.writerows(rows);put(p,s.getvalue())
protocol={'date':'2026-11-26','scope':'34authorpositivegenes; extraZmCCT10 separatelyflagged, no duplicate31/10 cohorts','review_design':'single-assistant source-anchored curation, not independent dual human review','A':'maize geneticintervention of identifiedgene with observedflowering timing or reproductive/floraltransition phenotype; interventionandendpointlocator required','B':'onlyhomology/GWAS/expression/molecularpathway or directgenetics ofotherflowerorgantrait without demonstrated timing/transition; no promotiontohighconfidence FTpositive','pending':'insufficientpaper/identity/individualgene attribution/endpoint evidence; not a functionalnegative','context':'jointmutants/context-dependent effects explicitly flagged; no silent standalone causalclaim','main_cohort':'actualmale anthesis timing only when endpointknown; calendar/thermalreference and photoperiod recorded separately; no leafcount/organidentity proxy silently pooled','GO':'directcurrentannotation and is_a/part_of descendant relationships areleakagerisks, never label evidence','unknowns':'NA, no inference fromsymbol/GO or expectedRecall','no_recall_or_model_or_ranking':True,'human_review':'reviewable candidates, human secondreview recommended; not claimed performed'}
js(C/'audit/curation_protocol.json',protocol)
inputs=[O/'stage1_label_registry.csv',O/'stage1_phenotype_scope_audit.csv',O/'stage1/author34_evidence_adjudication.csv',O/'stage1/author_Table11_verified.csv',O/'audit/final_independent_validation.json',O/'audit/output_SHA256.json',R/'paper_review.json',R/'flowering_seed_review.csv',L,G/'cache/base.pkl',G/'cache/BP_metadata.pkl',P/'data/maizegdb/relationships/edges_gene_go.csv',P/'data/maizegdb/core/nodes_go.csv',P/'data/maizegdb/core/nodes_evidence.csv',Path(r'D:\cyq\1\plant-kg-audit-baseline-20260812\PlantKG-data\ontology\go-basic.obo')]
cw(C/'audit/input_hashes_before.csv',[{'path':str(p),'sha256':sha(p),'bytes':p.stat().st_size} for p in inputs])
author=[r for r in rd(O/'stage1/author_Table11_verified.csv') if r['Type']=='Positive'];refs={r['ID']:norm(r['reference']) for r in author};review=json.loads((R/'paper_review.json').read_text(encoding='utf-8-sig'))['function'];pmids={v[5] for v in review.values() if v[5]};dois={v[6].lower() for v in review.values() if v[6]};matches=[];modern=[]
# One scan overexisting local metadata; extract identity/title-matched citedsources, not classifier-based evidence.
with L.open(encoding='utf-8-sig',newline='') as f:
 for p in csv.DictReader(f):
  title=norm(p['title']);which=[g for g,s in refs.items() if len(title)>35 and title in s]
  for g in which:matches.append({'original_gene_id':g,'author_symbol':next(r['Gene symbol'] for r in author if r['ID']==g),'citation_match':'exact normalized title contained in authorreference','pmid':p['pmid'] or 'NA','doi':p['doi'] or 'NA','year':p['year'] or 'NA','title':p['title'],'abstract':p['abstract'] or 'NA','source_record_key':p['source_record_key']})
  if p['pmid'] in pmids or p['doi'].lower() in dois:modern.append({k:(p[k] or 'NA') for k in ['pmid','doi','year','title','abstract','source_record_key']})
cw(C/'references/author_cited_primary_metadata_local.csv',matches);cw(C/'references/previous_review_primary_metadata_local.csv',modern)
js(C/'audit/local_source_extraction_summary.json',{'author_genes':34,'author_gene_citation_matches':len(matches),'distinct_author_genes_with_match':len({x['original_gene_id'] for x in matches}),'unmatched_author_geneIDs':[r['ID'] for r in author if r['ID'] not in {x['original_gene_id'] for x in matches}],'prior_review_primary_records':len(modern)})
print('CITED_SOURCE_MATCHES',len(matches),'genes',len({r['original_gene_id'] for r in matches}),flush=True)
for x in matches:print(x['original_gene_id'],x['pmid'],x['doi'],x['title'],flush=True)
print('MODERNPRIMARY',[(x['pmid'],x['title']) for x in modern],flush=True)
