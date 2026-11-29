import os,sys,csv,json,re,hashlib,collections,ast,datetime
from pathlib import Path
os.environ['OMP_NUM_THREADS']='4';os.environ['OPENBLAS_NUM_THREADS']='4';sys.dont_write_bytecode=True
import numpy as np,faiss
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'kernel_TBN_evidence_weighted_optimization_v1';R=P/'experiments/rag_gene_ranking_v1'
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def cw(p,rows,fields=None):
 rows=list(rows);p=Path(p);assert not p.exists(),str(p);p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields or list(rows[0]));w.writeheader();w.writerows(rows)
def js(p,x):
 p=Path(p);assert not p.exists(),str(p);p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str),encoding='utf-8')
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def doi(x):return re.sub(r'^(https?://(dx\.)?doi.org/|doi:\s*)','',x.strip().lower()).rstrip('.')
def title(x):return re.sub(r'[^a-z0-9]+','',re.sub('<[^>]+>','',x).lower())
def key(x):return 'DOI:'+doi(x.get('doi','')) if x.get('doi') else ('PMID:'+x['pmid'] if x.get('pmid') else 'TITLE:'+title(x.get('title',''))+':RECORD:'+str(x.get('source_record_key') or x.get('record_id') or hashlib.sha256(x.get('abstract','').encode()).hexdigest()))
queries={
 'kernel':['kernel development','seed development','endosperm development','embryo development','grain filling','defective kernel','kernel mutant','endosperm filling','basal endosperm transfer','seed maturation','aleurone development'],
 'TBN':['tassel branch number','tassel branching','tassel architecture','branch meristem','inflorescence architecture','spikelet pair meristem','tassel branches']}
mechanisms={'kernel':['pentatricopeptide','RNA editing','RNA splicing','sugar transport','starch biosynthesis','zein','auxin','endosperm cell'], 'TBN':['ramosa','auxin','CLAVATA','cytokinin','bract','SQUAMOSA','meristem determinacy','boundary gene']}
sources={
 'raw_europePMC':P/'maize_literature/01_数据/01_原始数据/maize_papers.csv',
 'clean_master':P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0/papers_master.csv',
 'gene_literature_evidence':P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0/gene_trait_evidence.csv',
 'old_registry':M/'independent_benchmark_preparation_v1/positive_evidence_registry.csv',
 'old_leakage':M/'independent_benchmark_preparation_v1/leakage_risk_matrix.csv',
 'historical_diagnostics':M/'historical_issue_resolution_v1/04_positive_gene_diagnostics.csv',
 'gwas':P/'experiments/gene_trait_v1/external_gwas_audit/gwas_evidence_levels.csv',
 'faiss':P/'embeddings/literature-full-v1/faiss/index.faiss',
 'faiss_metadata':P/'embeddings/literature-full-v1/faiss/papers_index.csv',
 'gene_nodes':P/'data/maizegdb/core/nodes_gene.csv',
 'legacy':R/'corrected_identity_v1/audit/legacy_identity_lookup_used.csv',
 'alias':R/'corrected_identity_v1/audit/alias_lookup_used.csv',
 'strict_common':M/'GO_A2_INM_fusion_validation_v1/audit/strict_common_identity.csv',
 'mapping_raw':M/'kernel_development_INM_v1/final_MaizeMine_mapping_20261125_v1/inputs/genes_to_alias_ids.csv',
 'inm_nodes':M/'kernel_development_INM_v1/candidate_ranking_20261125_v1/cache/node_order.txt',
 'inm_cache':M/'kernel_development_INM_v1/candidate_ranking_20261125_v1/cache/full_binary_undirected_no_selfloops.npz',
 'kernel_query':R/'retrieval/query_vector.npy',
 'TBN_query':M/'tassel_branch_number_RAG_v1/retrieval/query_vector.npy',
 'kernel_splits':M/'kernel_development_INM_v1/candidate_ranking_20261125_v1/validation/splits_100.json',
 'TBN_splits':M/'tassel_branch_number_INM_v1/validation/splits_100.json',
 'TBN_labels':M/'tassel_branch_number_INM_v1/inputs/tbn-traingene-57pos+63neg.txt',
 'GO_metrics':M/'GO_functional_ranking_full_v1/recall_per_round.csv',
 'GO_positive':M/'GO_functional_ranking_full_v1/evaluation/positive_per_round.csv',
 'fusion_metrics':M/'GO_A2_INM_fusion_validation_v1/fusion_per_round.csv',
 'fusion_positive':M/'GO_A2_INM_fusion_validation_v1/evaluation/positive_per_round.csv',
 'legacy_review_validation':M/'historical_issue_resolution_v1/audit/final_independent_validation.json',
 'GO_metadata':M/'GO_functional_ranking_full_v1/cache/BP_metadata.pkl',
 'GO_base':M/'GO_functional_ranking_full_v1/cache/base.pkl',
 'domains':P/'data/maizegdb/relationships/edges_gene_domain.csv',
 'ledger':M/'trait_evidence/evidence_records.csv'}
for d in ['code','audit','references','retrieval','tables','logs','config','literature_increment']:(O/d).mkdir(parents=True,exist_ok=True)
if not (O/'config/source_paths.json').exists():js(O/'config/source_paths.json',sources)
if not (O/'audit/input_hashes_before.csv').exists():cw(O/'audit/input_hashes_before.csv',[dict(role=k,path=str(v),bytes=v.stat().st_size,sha256=sha(v)) for k,v in sources.items()])
if not (O/'config/fixed_literature_search_protocol.json').exists():js(O/'config/fixed_literature_search_protocol.json',dict(date='2026-11-27',queries=queries,mechanism_terms=mechanisms,semantic='existing fixed query vectors; Top3000 each; additional query-only encodings permitted, never document index rebuild',keyword='entire raw and cleaned titles+abstracts; maize species/context flag retained',genemention='unique official aliases and exact strict IDs; mention never equals functional evidence',dedup='DOI then PMID; title-only matches require authors/year and are not automatically merged when these are unavailable',criteria='A1 intervention in maize single gene and explicit target phenotype; A2 related/combined/endpoint mismatch; B1 fine mapping/natural functional association; B2 repeated genetic associations; B3 single study; C actual supporting expression/homology/GO only; pending review separate from U',new_models=False,new_Recall=False,stage1_only=True))
reg=rd(sources['old_registry']);gene_nodes=rd(sources['gene_nodes']);canon={x['gene_id'] for x in gene_nodes};legacy={x['input_term'].lower():x['gene_id_v5'] for x in rd(sources['legacy'])};aliases=collections.defaultdict(set)
for n in gene_nodes:
 for x in [n['symbol']]+n['aliases'].split(';'):
  x=x.strip()
  if re.fullmatch(r'[A-Za-z][A-Za-z0-9_.-]{1,35}',x) and any(z.isdigit() for z in x):aliases[x.lower()].add(n['gene_id'])
for r in reg:
 if r['strict_v5_mapping']=='YES' and re.fullmatch('[A-Za-z][A-Za-z0-9_.-]{1,35}',r['gene_symbol']):aliases[r['gene_symbol'].lower()].add(r['gene_id_v5'])
canonlow={x.lower():x for x in canon}
def map_token(t):
 t=t.strip();low=t.lower()
 if low in canonlow:return canonlow[low],'EXACT_V5'
 if re.match(r'^(zm00001d|grmzm)',low):return (legacy[low],'STRICT_LEGACY') if low in legacy else (None,'UNRESOLVED_RECOGNIZED_LEGACY')
 if low in aliases and len(aliases[low])==1:return next(iter(aliases[low])),'UNIQUE_OFFICIAL_ALIAS'
 return None,'AMBIGUOUS_OR_UNKNOWN'
tok=re.compile(r'(?<![A-Za-z0-9_])[A-Za-z][A-Za-z0-9_.-]{1,35}(?![A-Za-z0-9_])');old={t:{r['gene_id_v5'] for r in reg if r['trait']==t and r['strict_v5_mapping']=='YES'} for t in queries}
bydoi={};bypmid={};bytitle={};papers={};duplicates=[];rawcounts={};hitsets={t:{} for t in queries}
faissmeta=rd(sources['faiss_metadata']);index=faiss.read_index(str(sources['faiss']));faiss.omp_set_num_threads(4);assert index.ntotal==len(faissmeta)==71767 and index.d==768
semantic={t:{} for t in queries}
for t in queries:
 q=np.load(sources[t+'_query'],allow_pickle=False);scores,ids=index.search(q,3000)
 for score,i in zip(scores[0],ids[0]):
  p=faissmeta[int(i)];k=key(p);semantic[t][k]=float(score)
if not (O/'retrieval/frozen_semantic_search_receipt.json').exists():js(O/'retrieval/frozen_semantic_search_receipt.json',dict(index_count=index.ntotal,index_dimension=index.d,queries_per_trait=1,top_per_query=3000,reused_existing_vectors=True,no_model_or_document_encoding=True,index_sha256=sha(sources['faiss'])))
all_sources=['clean_master','raw_europePMC']
for source in all_sources:
 count=0
 with sources[source].open(encoding='utf-8-sig',newline='') as h:
  for raw in csv.DictReader(h):
   count+=1;k=key(raw);d=doi(raw.get('doi',''));pm=raw.get('pmid','').strip();tt=title(raw.get('title',''));canonical_key=bydoi.get(d) if d else None
   canonical_key=canonical_key or (bypmid.get(pm) if pm else None)
   if canonical_key:
    if source=='raw_europePMC':duplicates.append(dict(source=source,doi=d or 'NA',pmid=pm or 'NA',title=raw.get('title',''),canonical_key=canonical_key,duplicate_basis='DOI_or_PMID_or_normalized_title'))
    k=canonical_key
   else:
    papers[k]=dict(doi=d or 'NA',pmid=pm or 'NA',title=raw.get('title',''),abstract=raw.get('abstract',''),year=raw.get('year','NA'),source=source,source_record_id=raw.get('source_record_key',raw.get('record_id','NA')),publication_key=k,source_file=str(sources[source]))
   if d:bydoi[d]=k
   if pm:bypmid[pm]=k
   if tt:bytitle[tt]=k
   text=re.sub('<[^>]+>',' ',raw.get('title','')+' '+raw.get('abstract',''));low=text.lower();maize=bool(re.search(r'\b(maize|zea\s+mays|corn)\b',low));genes=[]
   # No full global Embedding inference. Literal identity lookup is only candidate evidence attribution.
   if re.search(r'kernel|endosperm|embryo|seed|tassel|inflorescence|meristem|branching',low):
    for mat in tok.finditer(text):
     token=mat.group().rstrip('.');lower=token.lower()
     if lower not in canonlow and lower not in legacy and lower not in aliases:continue
     g,mode=map_token(token)
     if g and (mode!='UNIQUE_OFFICIAL_ALIAS' or maize):genes.append((g,token,mode,max(0,mat.start()-120),min(len(text),mat.end()+200)))
   gs={z[0] for z in genes}
   for trait in queries:
    kws=[x for x in queries[trait] if x in low];mech=[x for x in mechanisms[trait] if x.lower() in low];known=gs&old[trait];sem=semantic[trait].get(key(raw))
    alias_related=bool(known and (kws or ('kernel' in low or 'endosperm' in low or 'seed' in low if trait=='kernel' else 'tassel' in low or 'inflorescence' in low)))
    if not (kws or sem is not None or alias_related):continue
    if k not in hitsets[trait]:
     hitsets[trait][k]=dict(papers[k],trait=trait,methods=set(),keyword_terms=set(),mechanism_terms=set(),maize_context=maize,semantic_similarity=sem if sem is not None else 'NA',gene_mentions={},known_positive_mentioned=set(),review_status='RETRIEVAL_CANDIDATE_NOT_YET_ELIGIBLE',target_endpoint_status='TARGET_OR_RELATED_NEEDS_SCREENING')
    r=hitsets[trait][k];r['maize_context']|=maize
    if kws:r['methods'].add('KEYWORD_ALL_TITLE_ABSTRACT')
    if sem is not None:r['methods'].add('FAISS_FROZEN_QUERY_TOP3000');r['semantic_similarity']=sem
    if alias_related:r['methods'].add('KNOWN_GENE_ALIAS_OR_HISTORICAL_ID')
    if mech and kws:r['methods'].add('MECHANISM_EXTENSION')
    r['keyword_terms'].update(kws);r['mechanism_terms'].update(mech);r['known_positive_mentioned'].update(known)
    for g,t,mode,a,b in genes:
     if g not in r['gene_mentions']:r['gene_mentions'][g]=dict(gene_id_v5=g,matched_term=t,identity_type=mode,source_excerpt=text[a:b])
 rawcounts[source]=count;print('SCANNED',source,count,'unique',len(papers),'kernel',len(hitsets['kernel']),'TBN',len(hitsets['TBN']),flush=True)
# Persist metadata-only candidate evidence, no functional promotion and no changes to formal library.
for trait,hits in hitsets.items():
 output=[];mention=[]
 for k,r in sorted(hits.items()):
  x={a:b for a,b in r.items() if a not in ['methods','keyword_terms','mechanism_terms','gene_mentions','known_positive_mentioned']}
  x.update(methods='|'.join(sorted(r['methods'])),keyword_terms='|'.join(sorted(r['keyword_terms'])) or 'NA',mechanism_terms='|'.join(sorted(r['mechanism_terms'])) or 'NA',gene_ids_auto='|'.join(sorted(r['gene_mentions'])) or 'NA',historical_positive_mentioned='|'.join(sorted(r['known_positive_mentioned'])) or 'NA')
  output.append(x)
  for g,ev in r['gene_mentions'].items():mention.append(dict(trait=trait,publication_key=k,doi=r['doi'],pmid=r['pmid'],title=r['title'],source_file=r['source_file'],**ev,evidence_tier='待核实',association_type='AUTOMATIC_LITERAL_MENTION_NOT_FUNCTIONAL_EVIDENCE',historical_positive_overlap=g in old[trait],phenotype_endpoint='NA_PENDING_PRIMARY_REVIEW',experimental_method='NA_PENDING_PRIMARY_REVIEW',effect_size='NA',effect_direction='NA',source_locator='TITLE_ABSTRACT_LITERAL_CONTEXT',primary_function_reviewed=False))
 cw(O/(('kernel' if trait=='kernel' else 'TBN')+'_library_literature_hits.csv'),output)
 cw(O/'tables'/(trait+'_automatic_gene_mentions_pending.csv'),mention,fields=['trait','publication_key','doi','pmid','title','source_file','gene_id_v5','matched_term','identity_type','source_excerpt','evidence_tier','association_type','historical_positive_overlap','phenotype_endpoint','experimental_method','effect_size','effect_direction','source_locator','primary_function_reviewed'])
 # Diverse deterministic primary-review shortlist, not a phenotype-label or score-dependent ranking.
 useful=[r for r in output if r['maize_context'] and (r['keyword_terms']!='NA')]
 useful.sort(key=lambda x:(-len(x['keyword_terms'].split('|')),-bool(re.search(r'mutant|CRISPR|fine.mapping|overexpress|allelic',x['abstract'],re.I)),x['publication_key']))
 cw(O/'tables'/(trait+'_primary_review_shortlist.csv'),useful[:120])
cw(O/'tables/library_duplicate_audit_local.csv',duplicates)
js(O/'audit/local_literature_search_summary.json',dict(rows_by_source=rawcounts,deduplicated_library_records=len(papers),hits={t:dict(candidate_publications=len(v),maize_context=sum(x['maize_context'] for x in v.values()),gene_mentions_unique=len({g for r in v.values() for g in r['gene_mentions']}),keyword_hits=sum('KEYWORD_ALL_TITLE_ABSTRACT' in x['methods'] for x in v.values()),semantic_hits=sum('FAISS_FROZEN_QUERY_TOP3000' in x['methods'] for x in v.values())) for t,v in hitsets.items()},local_search_complete=True,automatic_mentions_not_admitted=True))
# Minimal metadata catalogue enables external cross-key dedup without rewriting the official master.
cw(O/'tables/library_identity_catalogue.csv',[{k:r[k] for k in ['publication_key','doi','pmid','title','year','source']} for r in papers.values()])
print('LOCAL_SEARCH_COMPLETE',json.dumps({t:len(v) for t,v in hitsets.items()}),flush=True)
