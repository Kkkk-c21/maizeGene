from pathlib import Path
import json,zipfile,hashlib,sys
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');O=P/'experiments/rag_gene_ranking_v1'
for d in ['code','config','logs','runtime','audit','retrieval','examples','results']:(O/d).mkdir(parents=True,exist_ok=True)
def put(p,s):
    b=s.encode('utf-8') if isinstance(s,str) else s
    if p.exists():
        if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
    else:
        with p.open('xb') as f:f.write(b)
protocol={
 'fixed_query':'maize kernel development and seed development',
 'task':'Known-knowledge retrieval ranking prototype, NOT unknown-function prediction performance',
 'reuse':'Existing Python backend/literature_api.py and gene_literature.py pure helpers;44303 existing gene vectors and71767 existing FAISS papers; no gene/doc vector rebuilding',
 'encoder':'Existing embeddinggemma-300m-qat-Q8_0.gguf, expectedSHA2566fa0c02a9c302be6f977521d399b4de3a46310a4f2621ee0063747881b673f67; CPU-only temporary127.0.0.1:18084, mean pooling; query passed verbatim as backend does. One query vector cached, never remote endpoint',
 'paper_topK_fixed':1000,'gene_universe':44303,
 'identity_rules':{
   'canonical':'Exact B73v5IDs in gene vector sidecar',
   'legacy':'Existing raw MaizeMine v4-v5 globally reciprocal unique mappings consistent with official bridge; v3-v4 globally reciprocal unique composed with accepted v4-v5. Ambiguities/conflicts never forced',
   'aliases':'Reuse backend.gene_literature.gene_terms from current official gene symbol/aliases and existing curated identities; global unique casefold alias only,>=4characters, contains a digit, single alphanumeric/hyphen token; no free-text inferred aliases',
   'alias_context':'Alias-only match requires maize/corn/Zea mays in title/abstract. Exact recognized geneIDs are separately typed. All links retain exact term,field,offset,snippet,source,andmapping provenance',
   'unconfirmed':'Unmapped/ambiguous tokens and source mismatches retained in audit, never assigned by semantic similarity alone',
   'functional_evidence':'Automatic ID/alias mention proves only traceable mention, not experimental kernel function. Verified function evidence only from existing reviewed_evidence records with source locator/reviewer; no automatic promotion'},
 'evidence_aggregation':{'paper_identity':'Deduplicate DOI thenPMID then stable source_record_key; identity-only automatic links retained separately from reviewed function evidence','literature_relevance':'max(0,highest query cosine among retrievable,uniquely attributable papers),0when no attributable retrieval; no claim of biological negative','evidence_count':'Distinct attributable retrieved publications, NOT number of functionally validated studies; verified_evidence_count and automatic_mention_count separately saved','rag_score':'0.8*max(0,gene_card_cosine)+0.2*literature_relevance; fixed prior prototype weights, never optimized on known62; max prevents repeated-paper count inflation','missing':'Explicit missing flags; no expression value imputation or extraInterProembedding pretended','sorting':'rag_score descending then v5ID ascending, integer1..44303'},
 'audit20_selection':'First10 gene-card ranked IDs plus first10distinct paper-attributed IDs ordered by max paper relevance thenID; remove duplicates, fill remaining from card rank. Selection audits both branches, not random performance sample; independent of known62',
 'gate_before_ranking':'20/20 canonicalIDs/rowlinks correct; every counted link exact text mention with unique sourced identity,stable publication key and matching indexed-textSHA; ambiguous unresolved links not counted; at least1real source-backed automatic link audited among20, else stop at retrieval-only',
 'known62':'Read only AFTER rule freeze,audit20gate,andranking completion; descriptive overlap only, no N/NF Recall comparison or tuning',
 'limitations':['Gene cards may directly encode known seed conclusions; this is known-knowledge retrieval','Gene card GO/expression/PMID text and INM can share evidence, not independent channels','Document-level pooled vectors do not prove sentence-level causal evidence','Alias gaps, index time/version and literature screening affect coverage; no learned reranker or answer generation'],
 'no_production_changes':True}
put(O/'config/predeclared_protocol.json',json.dumps(protocol,indent=2,ensure_ascii=False))
put(O/'code/rag_gene_ranking_v1_prepare.py',Path(__file__).read_bytes())
archive=Path('D:/下载/llama-b11981-bin-win-cpu-x64.zip');dest=(O/'runtime').resolve();extracted=[]
with zipfile.ZipFile(archive) as z:
    for item in z.infolist():
        if item.is_dir():continue
        if not(item.filename.lower().endswith('.dll') or Path(item.filename).name=='llama-server.exe'):continue
        target=(dest/item.filename).resolve()
        if not target.is_relative_to(dest):raise RuntimeError('Unsafe zip path')
        target.parent.mkdir(parents=True,exist_ok=True);put(target,z.read(item));extracted.append(item.filename)
receipt={'archive':str(archive),'archive_sha256':hashlib.sha256(archive.read_bytes()).hexdigest(),'extracted_runtime_files':extracted,'existing_GGUF_used':str(P/'embeddings/maize-gene-emb-768-full/embeddinggemma-300m-qat-Q8_0.gguf'),'no_download_or_global_install':True}
put(O/'audit/runtime_preparation.json',json.dumps(receipt,indent=2))
print('Prepared',O,'runtime files',len(extracted))
