from pathlib import Path
from collections import defaultdict,Counter
import os,sys,json,csv,re,hashlib,ast
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
os.environ['OMP_NUM_THREADS']='4';os.environ['OPENBLAS_NUM_THREADS']='4'
P=Path(r'D:\cyq\maizeGene');O=P/'experiments/rag_gene_ranking_v1'
sys.path.insert(0,str(P))
os.environ['MAIZE_LITERATURE_INDEX']=str(P/'embeddings/literature-full-v1/faiss')
os.environ['MAIZE_GENE_LITERATURE_CURATED']=str(P/'backend/gene_literature_curated.json')
st=ast.parse((P/'backend/literature_api.py').read_text(encoding='utf-8-sig'))
rel=next(n.value for n in ast.walk(st) if isinstance(n,ast.Constant) and isinstance(n.value,str) and n.value.endswith('papers_master.csv'))
os.environ['MAIZE_LITERATURE_CSV']=str(P/rel)
import numpy as np,pandas as pd,faiss
from backend import literature_api as la
from backend import gene_literature as gl
faiss.omp_set_num_threads(4)
def put(p,s):
    b=s.encode('utf-8') if isinstance(s,str) else s
    if p.exists():
        if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
    else:
        with p.open('xb') as f:f.write(b)
def js(p,x):put(p,json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False))
def save(p,x):put(p,x.to_csv(index=False,float_format='%.17g'))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
put(O/'code/rag_gene_ranking_v1_run.py',Path(__file__).read_bytes())
protocol=json.loads((O/'config/predeclared_protocol.json').read_text(encoding='utf-8'));QUERY=protocol['fixed_query']
q=np.load(O/'retrieval/query_vector.npy',allow_pickle=False);assert q.shape==(1,768) and np.isfinite(q).all()
vector_dir=P/'embeddings/maize-gene-emb-768-full';ids=(vector_dir/'maize_gene_ids.txt').read_text(encoding='utf-8-sig').splitlines();canonical=set(ids);indexof={g:i for i,g in enumerate(ids)}
vectors=np.load(vector_dir/'maize_gene_emb.npy',mmap_mode='r',allow_pickle=False);assert vectors.shape==(44303,768) and len(canonical)==44303
gene_path=P/'data/maizegdb/core/nodes_gene.csv';genes=pd.read_csv(gene_path,keep_default_na=False).set_index('id');assert set(genes.index)==canonical
source_index=Path(r'D:\cyq\1\plant-kg-audit-baseline-20260812\PlantKG-data\maizegdb\embeddings\graphrag_index.json')
rawmap=P/'experiments/multi_trait_prediction_v1/kernel_development_INM_v1/final_MaizeMine_mapping_20261125_v1/inputs/genes_to_alias_ids.csv'
v4file=P/'data/maizegdb/supplementary/xref/B73v4_to_B73v5_official.tsv';v3file=P/'data/maizegdb/supplementary/xref/B73v3_to_B73v4_official.tsv'
inputs=[vector_dir/'maize_gene_emb.npy',vector_dir/'maize_gene_ids.txt',vector_dir/'manifest.json',P/'embeddings/literature-full-v1/faiss/index.faiss',P/'embeddings/literature-full-v1/faiss/papers_index.csv',P/'embeddings/literature-full-v1/faiss/manifest.json',la.PAPERS_CSV,gene_path,P/'backend/main.py',P/'backend/literature_api.py',P/'backend/gene_literature.py',P/'backend/gene_literature_curated.json',source_index,rawmap,v3file,v4file]
hashes={str(f):sha(f) for f in inputs};js(O/'audit/input_hashes.json',hashes)
gene_scores=np.empty(len(ids),np.float32)
for start in range(0,len(ids),2048):
    block=np.asarray(vectors[start:start+2048]);norm=np.linalg.norm(block,axis=1);assert np.isfinite(block).all() and (norm>0).all()
    gene_scores[start:start+2048]=(block/norm[:,None])@q[0]
card_order=np.lexsort((np.array(ids),-gene_scores));card_ranks=np.empty(len(ids),int);card_ranks[card_order]=np.arange(1,len(ids)+1)
save(O/'retrieval/gene_card_retrieval_all44303.csv',pd.DataFrame({'gene_id_v5':ids,'gene_card_similarity':gene_scores,'gene_card_rank':card_ranks}).sort_values('gene_card_rank'))
print('Gene-card retrieval completed44303; one cached query used',flush=True)

# Decode only existing card metadata/text; no new embeddings are computed.
def existing_documents(path):
    decoder=json.JSONDecoder()
    with path.open(encoding='utf-8-sig') as h:
        buf=h.read(65536);i=buf.find('"documents"');assert i>=0;pos=buf.find('[',i)+1
        while True:
            while pos<len(buf) and buf[pos] in ' \r\n\t,':pos+=1
            if pos<len(buf) and buf[pos]==']':return
            try:doc,end=decoder.raw_decode(buf,pos)
            except json.JSONDecodeError:
                tail=h.read(65536)
                if not tail:raise
                buf=buf[pos:]+tail;pos=0;continue
            yield doc;pos=end
cards={};fieldrows=[]
for row,doc in enumerate(existing_documents(source_index)):
    g=doc['geneId'];assert row<len(ids) and g==ids[row]
    lines=doc['text'].splitlines()
    go=any(l.startswith('Associated GO terms include:') for l in lines)
    expr=any(l.startswith('Expression atlas (') and 'FPKM' in l for l in lines)
    domain=any(re.match(r'^(?:InterPro(?: domains)?|Protein domains?|Domain annotations)\s*:',l,re.I) and re.search(r'\b(?:IPR\d{6}|PF\d{5})\b',l) for l in lines)
    lit=any(l.startswith('PubMed literature includes:') for l in lines)
    fn=next((l.split(':',1)[1].strip() for l in lines if l.startswith('Functional evidence indicates:')),'')
    meta={'gene_id_v5':g,'symbol':doc.get('symbol') or '', 'indexed_GO_text':go,'indexed_expression_text':expr,'indexed_explicit_InterPro_description':domain,'indexed_PMID_title_text':lit,'indexed_function_description':fn,'source_release':doc.get('release') or ''}
    cards[g]=meta;fieldrows.append(meta)
assert len(cards)==44303
fields=pd.DataFrame(fieldrows);save(O/'audit/indexed_gene_card_fields_all44303.csv',fields)
fieldcounts={k:int(fields[k].sum()) for k in ['indexed_GO_text','indexed_expression_text','indexed_explicit_InterPro_description','indexed_PMID_title_text']}
js(O/'audit/indexed_input_field_coverage.json',{'gene_cards':len(cards),'counts':fieldcounts,'rule':'Only explicit indexed field sections counted; InterPro in a PMID title is NOT a domain feature','indexed_ID_order_equals_npy_sidecar':True})
print('Indexed text audit',fieldcounts,flush=True)

# Restore existing identity resources only; never consult known62during rule construction.
def bridge(path):
    f=defaultdict(set);r=defaultdict(set)
    with path.open(encoding='utf-8-sig') as h:
        for line in h:
            g,targets=line.rstrip('\r\n').split('\t',1)
            for t in targets.split(','):
                t=t.strip()
                if t and t not in {'NA','-'}:f[g].add(t);r[t].add(g)
    return f,r
oldf,oldr=bridge(v4file);f3,r3=bridge(v3file);fw=defaultdict(set);rv=defaultdict(set)
with rawmap.open(encoding='utf-8-sig',newline='') as h:
    for v,_,g,_ in csv.reader(h):fw[g].add(v);rv[v].add(g)
legacy={};identity_rows=[]
for g,targets in fw.items():
    if len(targets)!=1:continue
    v=next(iter(targets))
    if len(rv[v])!=1 or v not in canonical:continue
    if oldf[g] and v not in oldf[g]:continue
    if len(oldr[v])==1 and g not in oldr[v]:continue
    legacy[g.casefold()]=(v,'MaizeMine_raw_global_reciprocal1to1_consistent_with_MaizeGDB')
    identity_rows.append({'input_term':g,'gene_id_v5':v,'source':str(rawmap),'mapping_rule':'global_reciprocal_1to1_and_no_cross_source_conflict'})
for g,targets in f3.items():
    if len(targets)!=1:continue
    v4=next(iter(targets))
    if len(r3[v4])==1 and v4.casefold() in legacy:
        v,_=legacy[v4.casefold()];legacy[g.casefold()]=(v,'MaizeGDB_v3v4_reciprocal1to1_then_accepted_MaizeMine_v4v5')
        identity_rows.append({'input_term':g,'gene_id_v5':v,'source':str(v3file)+';'+str(rawmap),'mapping_rule':'strict_reciprocal_1to1_composition'})
save(O/'audit/legacy_identity_lookup_used.csv',pd.DataFrame(identity_rows))
curated=gl.load_curated();aliases=defaultdict(set);alias_sources=defaultdict(set)
for g,row in genes.iterrows():
    cur=curated.get(g,gl.CuratedGene())
    for term,kind in gl.gene_terms(g,row.to_dict(),cur):
        if kind in ['gene_id','legacy_id']:continue
        if len(term)>=4 and re.fullmatch(r'[A-Za-z][A-Za-z0-9-]*',term) and any(c.isdigit() for c in term):
            aliases[term.casefold()].add(g);alias_sources[term.casefold()].add('curated_identity:'+str(cur.identity_source) if term in cur.aliases else 'MaizeGDB_nodes_gene.symbol_or_aliases')
save(O/'audit/alias_lookup_used.csv',pd.DataFrame([{'alias_normalized':k,'gene_id_candidates':'|'.join(sorted(v)),'unique':len(v)==1,'source':'|'.join(sorted(alias_sources[k]))} for k,v in aliases.items()]))
canonical_lower={g.casefold():g for g in ids}
index,papers,abstracts=la.load_resources();assert index.ntotal==71767 and index.d==768 and len(papers)==71767
scores,found=index.search(q,protocol['paper_topK_fixed']);retrieved=[]
for score,loc in zip(scores[0],found[0]):
    if loc<0:continue
    paper=papers[int(loc)];assert int(paper['row_id'])==int(loc)
    retrieved.append({**paper,'abstract':abstracts.get(paper['source_record_key'],''),'paper_similarity':float(score)})
retrieved.sort(key=lambda r:(-r['paper_similarity'],r['source_record_key']))
assert len(retrieved)==1000
source_manifest=json.loads((P/'embeddings/literature-full-v1/manifest.json').read_text(encoding='utf-8-sig'))
source_exact=hashes[str(la.PAPERS_CSV)]==source_manifest['source_sha256'];valid_text={r['source_record_key']:source_exact for r in retrieved}
if not source_exact:
    wanted={r['source_record_key']:r['text_sha256'] for r in retrieved}
    with la.PAPERS_CSV.open(encoding='utf-8-sig',newline='') as h:
        for r in csv.DictReader(h):
            key=r.get('source_record_key','')
            if key in wanted:valid_text[key]=hashlib.sha256(r.get('embedding_text','').strip().encode('utf-8')).hexdigest()==wanted[key]
for rank,r in enumerate(retrieved,1):r['paper_retrieval_rank']=rank;r['source_text_hash_confirmed']=bool(valid_text[r['source_record_key']])
save(O/'retrieval/paper_retrieval_Top1000.csv',pd.DataFrame(retrieved))
print('Paper retrieval completed1000of71767; source_byte_hash_match',source_exact,flush=True)

links=[];unconfirmed=[]
for paper in retrieved:
    key=paper['source_record_key'];maize_context=bool(re.search(r'\b(?:maize|corn|Zea\s+mays)\b',paper['title']+' '+paper['abstract'],re.I))
    seen=set()
    for field in ['title','abstract']:
        text=paper[field]
        for match in re.finditer(r'(?<![A-Za-z0-9_])[A-Za-z][A-Za-z0-9_-]*(?![A-Za-z0-9_])',text):
            term=match.group();low=term.casefold();gene=None;kind=None;mapping=None;reason=None;candidates=[]
            if low in canonical_lower:gene=canonical_lower[low];kind='exact_v5_ID';mapping='existing44303_B73v5_sidecar'
            elif low in legacy:gene,mapping=legacy[low];kind='strict_legacy_ID'
            elif low in aliases:
                candidates=sorted(aliases[low])
                if len(candidates)==1 and maize_context:gene=candidates[0];kind='unique_official_alias';mapping='|'.join(sorted(alias_sources[low]))
                else:reason='ambiguous_alias' if len(candidates)>1 else 'alias_without_maize_species_context'
            elif re.match(r'^(?:zm00001(?:eb|d)\d{6}|grmzm\d+g\d+)(?:_|$)',low):reason='unmapped_or_nonreciprocal_or_transcript_gene_ID'
            else:continue
            if reason:
                mark=(term,reason,field)
                if mark in seen:continue
                seen.add(mark);unconfirmed.append({'source_record_key':key,'term':term,'field':field,'reason':reason,'candidate_v5IDs':'|'.join(candidates),'paper_similarity':paper['paper_similarity']});continue
            mark=(gene,field,low)
            if mark in seen:continue
            seen.add(mark)
            links.append({'gene_id_v5':gene,'source_record_key':key,'title':paper['title'],'doi':paper.get('doi',''),'pmid':paper.get('pmid',''),'paper_similarity':paper['paper_similarity'],'link_type':kind,'association_status':'automatic_mention_not_verified_function','matched_term':term,'matched_field':field,'char_start':match.start(),'char_end':match.end(),'source_snippet':text[max(0,match.start()-150):min(len(text),match.end()+150)],'mapping_source':mapping,'source_text_hash_confirmed':bool(valid_text[key]),'literal_match_confirmed':text[match.start():match.end()]==term})
save(O/'audit/all_literal_link_matches.csv',pd.DataFrame(links));save(O/'audit/unconfirmed_paper_gene_associations.csv',pd.DataFrame(unconfirmed,columns=['source_record_key','term','field','reason','candidate_v5IDs','paper_similarity']))
# Deduplicate publications and multiplementions; favor exact IDs when scores tie.
strength={'exact_v5_ID':3,'strict_legacy_ID':2,'unique_official_alias':1}
links.sort(key=lambda x:(-x['paper_similarity'],-strength[x['link_type']],x['matched_field']!='title',x['source_record_key']))
seen_pub=defaultdict(set);assigned=defaultdict(list)
for link in links:
    doi,pmid=gl.paper_identifiers(link);keys=gl.dedup_keys(link['source_record_key'],doi,pmid)
    g=link['gene_id_v5'];duplicate=bool(seen_pub[g]&keys);seen_pub[g].update(keys)
    if not duplicate:assigned[g].append(link)
dedup=[r for rs in assigned.values() for r in rs];save(O/'retrieval/gene_paper_links_attributable.csv',pd.DataFrame(dedup))

# Audit20before generating any aggregate ranking, without inspecting known62.
audit_ids=[ids[i] for i in card_order[:10]];selection={g:'gene_card_top10' for g in audit_ids}
for g in sorted(assigned,key=lambda g:(-max(r['paper_similarity'] for r in assigned[g]),g)):
    if g not in selection:audit_ids.append(g);selection[g]='highest_attributable_paper_branch'
    if len(audit_ids)>=20:break
for i in card_order:
    if len(audit_ids)>=20:break
    g=ids[i]
    if g not in selection:audit_ids.append(g);selection[g]='gene_card_fill'
examples=[];preview=[];link_fail=[]
for g in audit_ids:
    rs=assigned.get(g,[]);meta=cards[g]
    for link in rs:
        if not(link['literal_match_confirmed'] and link['source_text_hash_confirmed'] and link['gene_id_v5'] in canonical):link_fail.append(link)
    sample={'gene_id_v5':g,'audit_selection_reason':selection[g],'gene_card_rank':int(card_ranks[indexof[g]]),'gene_card_similarity':float(gene_scores[indexof[g]]),'indexed_function_description':meta['indexed_function_description'],'attributable_paper_count':len(rs),'verified_functional_evidence_count':0,'association_quality':'traceable_automatic_mention_only' if rs else 'no_attributable_paper_in_fixed_Top1000','indexed_expression_present':meta['indexed_expression_text'],'indexed_InterPro_present':meta['indexed_explicit_InterPro_description'],'best_paper_title':rs[0]['title'] if rs else '', 'best_paper_DOI':rs[0]['doi'] if rs else '', 'best_paper_PMID':rs[0]['pmid'] if rs else '', 'best_paper_similarity':rs[0]['paper_similarity'] if rs else '', 'matched_term':rs[0]['matched_term'] if rs else '', 'mapping_source':rs[0]['mapping_source'] if rs else '', 'source_snippet':rs[0]['source_snippet'] if rs else ''}
    examples.append(sample)
    preview.append({'gene':g,'card_similarity':round(sample['gene_card_similarity'],5),'papers':len(rs),'link':sample['association_quality']})
save(O/'examples/audit20_gene_card_and_paper_evidence.csv',pd.DataFrame(examples))
reviewed=sum(len(c.verified_evidence) for c in curated.values())
# Current provided reviewed collection is empty; avoid inventing a reviewed match.
assert reviewed==0,'Reviewed evidence changed: pause to integrate explicitly rather than miscount it'
gate={'twenty_unique_canonical_IDs':len(set(audit_ids))==20 and all(g in canonical for g in audit_ids),'all_audited_assigned_mentions_traceable':not link_fail,'at_least1audited_real_attributable_paper':any(assigned.get(g) for g in audit_ids),'source_hash_confirmed_all_counted_links':all(r['source_text_hash_confirmed'] for r in dedup),'ambiguities_never_force_assigned':True,'reviewed_functional_evidence_records_available':reviewed,'scope':'Identity attribution checks only, NOT functional validity review'}
passed=all(gate[k] for k in ['twenty_unique_canonical_IDs','all_audited_assigned_mentions_traceable','at_least1audited_real_attributable_paper','source_hash_confirmed_all_counted_links','ambiguities_never_force_assigned']);gate['passed']=passed
js(O/'audit/audit20_identity_attribution_gate.json',gate)
md=['# 20-gene retrieval identity audit','', 'Selection:10card-ranked genes +10paper-attributed genes, fill ifneeded. No known62used. All paper associations below are automatic mentions, NOT validated functional evidence.','', '|v5gene|Card cosine|Indexed function (short)|Attributable papers|Best DOI/PMID|Term / linktype|Expression / InterPro in card|','|---|---:|---|---:|---|---|---|']
for x in examples:
    g=x['gene_id_v5'];r=assigned.get(g,[]);ident=x['best_paper_DOI'] or x['best_paper_PMID'] or 'none'
    md.append('|'+ '|'.join([g,f"{x['gene_card_similarity']:.6f}",x['indexed_function_description'][:140].replace('|','/'),str(x['attributable_paper_count']),ident,x['matched_term']+' / '+(r[0]['link_type'] if r else 'unassigned'),str(x['indexed_expression_present'])+' / '+str(x['indexed_InterPro_present'])])+'|')
md+=['','Complete function text,paper title,score,exact mention,mapping source andsource snippet are in the adjacentCSV.','',json.dumps(gate,ensure_ascii=False,indent=2)]
put(O/'examples/audit20_summary.md','\n'.join(md))
print('Audit20 attribution gate',json.dumps(gate),flush=True)
if not passed:raise RuntimeError('Identity gate not passed; retrieval preserved, aggregate ranking not generated')

rows=[]
for g in ids:
    rs=assigned.get(g,[]);meta=cards[g];lit=max([max(0.,r['paper_similarity']) for r in rs],default=0.);flags=[]
    for field,label in [('indexed_GO_text','no_explicit_GO_text'),('indexed_expression_text','no_indexed_expression_description'),('indexed_explicit_InterPro_description','no_indexed_InterPro_description'),('indexed_PMID_title_text','no_PMID_titles_in_gene_card')]:
        if not meta[field]:flags.append(label)
    if not rs:flags.append('no_attributable_paper_in_fixed_Top1000')
    flags.append('no_reviewed_functional_paper_evidence')
    rows.append({'gene_id_v5':g,'gene_card_similarity':float(gene_scores[indexof[g]]),'gene_card_rank':int(card_ranks[indexof[g]]),'literature_relevance':lit,'evidence_count':len(rs),'evidence_sources':json.dumps([{'source_record_key':r['source_record_key'],'doi':r['doi'],'pmid':r['pmid'],'link_type':r['link_type']} for r in rs],ensure_ascii=False,separators=(',',':')),'rag_score':.8*max(0.,float(gene_scores[indexof[g]]))+.2*lit,'missing_evidence_flags':';'.join(flags),'automatic_mention_count':len(rs),'verified_evidence_count':0,'score_interpretation':'known_knowledge_retrieval_relevance_not_unknown_function_probability','indexed_expression_present':meta['indexed_expression_text'],'indexed_InterPro_present':meta['indexed_explicit_InterPro_description']})
out=pd.DataFrame(rows).sort_values(['rag_score','gene_id_v5'],ascending=[False,True],kind='mergesort').reset_index(drop=True);out['rag_rank']=np.arange(1,len(out)+1)
assert len(out)==44303 and out.gene_id_v5.is_unique and np.isfinite(out.rag_score).all()
required=['gene_id_v5','gene_card_similarity','literature_relevance','evidence_count','evidence_sources','rag_score','rag_rank','missing_evidence_flags'];out=out[required+[c for c in out if c not in required]]
save(O/'results/rag_gene_ranking_all44303.csv',out)
for k in [20,50,100,500,1000]:save(O/'results'/f'rag_gene_ranking_Top{k}.csv',out.head(k))

# Only AFTER ranking, frozen gate andfiles: descriptive known62knowledge coverage.
seedlinks=P/'experiments/multi_trait_prediction_v1/kernel_development_INM_v1/kernel_evidence_reranking_v2/recovered_run_20261125_v3/audit/seed_feature_links.csv'
seed=pd.read_csv(seedlinks,keep_default_na=False);assert len(seed)==62
seed=seed.merge(out[['gene_id_v5','rag_rank','gene_card_rank']],left_on='gene_id_b73v5',right_on='gene_id_v5',how='left',validate='many_to_one');save(O/'audit/posthoc_known62_knowledge_retrieval_only.csv',seed)
coverage={str(k):int((pd.to_numeric(seed.rag_rank,errors='coerce')<=k).sum()) for k in [20,50,100,500,1000]}
status={'state':'RETRIEVAL_AND_KNOWN_KNOWLEDGE_RANKING_COMPLETE','fixed_query':QUERY,'gene_vectors_reused':44303,'paper_index_reused':71767,'papers_retrieved':1000,'papers_with_at_least1attributable_gene':len({r['source_record_key'] for r in dedup}),'genes_with_attributable_retrieved_paper':len(assigned),'distinct_gene_paper_links':len(dedup),'unconfirmed_mentions_not_assigned':len(unconfirmed),'reviewed_functional_evidence_count':0,'audit20_genes_with_paper':sum(bool(assigned.get(g)) for g in audit_ids),'audit20_identity_gate':passed,'card_input_field_counts':fieldcounts,'score_rule':protocol['evidence_aggregation']['rag_score'],'known62_only_posthoc':{'strict_v5_links':int(seed.gene_id_b73v5.ne('').sum()),'unmapped':int(seed.gene_id_b73v5.eq('').sum()),'TopK_counts_not_predictive_Recall':coverage},'no_N_NF_comparison':True,'no_remote_Neo4j_website_operations':True,'query_encoding_calls':1}
js(O/'results/ranking_metadata.json',status)
assert all(sha(Path(p))==h for p,h in hashes.items())
report='# RAG gene ranking v1 — known-knowledge retrieval prototype\n\n'+json.dumps(status,ensure_ascii=False,indent=2)+'\n\nAudit20 table: examples/audit20_summary.md; complete quotes/identity sources inCSV. Identity attribution gate is not biological functional validation. Paper vectors represent existing embedding_text documents; generic mentions,annotation-method PMIDtitles,and same-paper multiple genes do not prove kernel function. Full evidence trace and unresolved associations retained. InterPro in a paper title is not counted as an indexed protein-domain description. Expression coverage means some indexed tissue description, not complete kernel-stage coverage.\n\nWeights0.8/0.2 fixed before query and anyknown62read. Literature feature is maxquerycosine over attributable distinct retrieved publications, no paper-count or reviewed-statusboost. MissingL=0means no attributable retrieval, not biological negative. Canonical identifiers and globallyunique sourced aliases only; old-IDambiguities never forced. Possible non-maize gene name mentions/indirect comparisons remain automatic-only; full sentence-level review is stillneeded.\n\nExisting vectors/index/backend files hashed unchanged. CPUquery only,temporarylocalhostencoder stopped after one query; no fullgeneembedding,rereankingmodel,LLMgeneration,training,server,Neo4j,websiteorjxcgjchanges. No direct comparison toINMholdoutRecall; gene cards/papers may encode known62conclusions. Missing future work: fulltext/paragraph-level evidence andspecies-context resolution,expandedvalidated aliases,reviewedgene-traitstudy evidence,independent temporal/source evaluation.\n'
put(O/'README.md',report)
js(O/'audit/output_hashes.json',{str(p.relative_to(O)):sha(p) for p in O.rglob('*') if p.is_file() and 'runtime' not in p.parts and 'logs' not in p.parts and p.name!='output_hashes.json'})
print(json.dumps(status,ensure_ascii=False,indent=2),flush=True);print('AUDIT20',json.dumps(preview,ensure_ascii=False),flush=True);print('COMPLETE',O,flush=True)
