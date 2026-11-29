from common import *
import os,time,subprocess,urllib.request,urllib.error,collections
os.environ['OMP_NUM_THREADS']='4';os.environ['OPENBLAS_NUM_THREADS']='4'
from scipy import sparse
from scipy.stats import rankdata
sys.path.insert(0,str(P));os.environ['MAIZE_EMBEDDING_URL']='http://127.0.0.1:18085/v1/embeddings';os.environ['MAIZE_EMBEDDING_MODEL']='embeddinggemma-300m'
from backend import literature_api as la
import faiss
faiss.omp_set_num_threads(4)
O=M/'tassel_branch_number_RAG_v1';A=R/'rag_gene_ranking_v2';B=R/'corrected_identity_v1'
for d in ['code','config','audit','retrieval','results','examples','pilot20','logs']:(O/d).mkdir(exist_ok=True)
put(O/'code/run_tbn_rag.py',Path(__file__).read_bytes())
queries=['maize tassel branch number','tassel branching','inflorescence branch development','branch meristem development','spikelet pair meristem'];QUERY='; '.join(queries)
exprnodes=pd.read_csv(P/'data/maizegdb/supplementary/expression/nodes_expression.csv',keep_default_na=False)
# No maleinflorescence/branchprimordium observed in audited23-tissueinventory; pollen andear/vegetativemeristem are not substituted.
assert len(exprnodes)==23
valid_expr=exprnodes[exprnodes.name.str.contains(r'tassel|male inflorescence|branch meristem|branch primord',case=False,regex=True)]
assert len(valid_expr)==0
csv(O/'audit/existing23_tissues_no_TBN_stage.csv',exprnodes)
context_pattern=r'\btassels?\b|\binflorescences?\b|\bspikelets?\b|\bbranch(?:ing)?[- ]meristems?\b'
protocol={'queries_fixed':queries,'neural_query':QUERY,'query_encoder':'existingbackend.literature_api.encode_query verbatim; existingGGUF EmbeddingGemma300m CPUmeanpooling L2normalized; onecachedquery, no genevectorrebuild','A0':'cosine existing44303cardvectors vsfixedquery','A1':'.5 Pcard + .2 PGO + .2 Pdomain + .1*0.5; samepredefinedkernelA1weights; expression neutralconstant because no suitableTBNstage','BM25':'reuseexistingGO/domaincountindexes/vocabulary/lengths; k1=1.2,b=.75,uniquetokensfixedqueries; targetcontextgate on eachannotation name; genericseed/kernel/leafbranch/rootmeristem alone excluded','target_annotation_context_regex':context_pattern,'normalization':'averageascendingrank/(availableN+1), missingfieldneutral.5; context-absent annotatedgenes haveactualrawqueryscore0; scores not biologicalabsence','expression':'NoTBNtissue existsamong23. No kernel5tissue substitution; noFPKM0imputation; maturepollen/ear/vegetativemeristem contextualonly excludedfromTBNexpression score','literature':'separate existing71767FAISS Top1000; exactv5 or previouslyacceptedstrictlegacy or globallyuniqueofficialalias>=4+maizecontext; automaticmentions displayonly,no explicitbonus,no automaticfunctionalpromotion; title/abstractoffsetsnippets available, fulltextparagraph unavailable','known_labels':'neverusedbeforefixedranking; posthocknowledgecoverageonly','old_card_limit':'originalvectorsmaycontainPMIDtitlesandknownfunction answers; no claim literaturefree or independentprediction','sorting':'scoredescthenv5IDascending; tiesaverageforRRF later','INM_scores_not_used':True}
js(O/'config/predeclared_protocol.json',protocol)
vd=P/'embeddings/maize-gene-emb-768-full';model=vd/'embeddinggemma-300m-qat-Q8_0.gguf';assert sha(model)=='6fa0c02a9c302be6f977521d399b4de3a46310a4f2621ee0063747881b673f67'
qfile=O/'retrieval/query_vector.npy'
if qfile.exists():q=np.load(qfile,allow_pickle=False)
else:
 exe=R/'runtime/llama-server.exe';args=[str(exe),'-m',str(model),'--embedding','--pooling','mean','--host','127.0.0.1','--port','18085','-ngl','0','-t','4','-c','2048','--parallel','1']
 with (O/'logs/query_encoder_stdout.log').open('xb') as so,(O/'logs/query_encoder_stderr.log').open('xb') as se:
  proc=subprocess.Popen(args,stdout=so,stderr=se,creationflags=subprocess.CREATE_NO_WINDOW)
  try:
   ready=False
   for _ in range(30):
    if proc.poll() is not None:raise RuntimeError('Localqueryencoder exited; inspect saved stderr')
    try:
     with urllib.request.urlopen('http://127.0.0.1:18085/health',timeout=1) as response:health=json.load(response)
     ready=True;break
    except (urllib.error.URLError,TimeoutError,OSError):time.sleep(.5)
   if not ready:raise RuntimeError('Localqueryencoder not ready in15seconds')
   q=la.encode_query(QUERY,timeout=60);assert q.shape==(1,768) and np.isfinite(q).all()
   with qfile.open('xb') as h:np.save(h,q,allow_pickle=False)
   js(O/'audit/query_encoding_receipt.json',{'query':QUERY,'model_sha256':sha(model),'shape':list(q.shape),'norm':float(np.linalg.norm(q)),'calls':1,'command':args,'localhost_only':True,'remote_server_accessed':False})
  finally:
   proc.terminate()
   try:proc.wait(timeout=10)
   except subprocess.TimeoutExpired:proc.kill();proc.wait(timeout=5)
print('TBN query encoded; localencoder stopped',flush=True)
vecids=(vd/'maize_gene_ids.txt').read_text(encoding='utf-8-sig').splitlines();V=np.load(vd/'maize_gene_emb.npy',mmap_mode='r');assert V.shape==(44303,768) and len(set(vecids))==44303
ids=(A/'indexes/gene_id_order.txt').read_text(encoding='utf-8-sig').splitlines();assert set(ids)==set(vecids) and len(ids)==44303
sim0=V@q[0];lookup=dict(zip(vecids,sim0));similarity=np.array([lookup[g] for g in ids]);namearr=np.array(ids);canonical=set(ids)
def ranks(v):
 order=np.lexsort((namearr,-np.asarray(v)));rank=np.empty(len(ids),int);rank[order]=np.arange(1,len(ids)+1);return rank
a0rank=ranks(similarity);target=re.compile(context_pattern,re.I);goev={};domev={};source20={};pilotids=set(namearr[a0rank<=20]);knowncardsources={}
with (A/'evidence_text/gene_evidence_documents_all44303.jsonl').open(encoding='utf-8') as h:
 for line in h:
  doc=json.loads(line);g=doc['gene_id_v5']
  goev[g]=[z for z in doc['GO_evidence'] if target.search(z['name'])];domev[g]=[z for z in doc['domain_evidence'] if target.search(z['annotation_name'])]
  if g in pilotids:source20[g]={'gene_id_v5':g,'GO':doc['GO_evidence'],'domain':doc['domain_evidence'],'source_paths':doc['source_paths'],'expression':'TBNtissue_not_present_no_grain_substitution'}
assert set(goev)==canonical and len(source20)==20
old=pd.read_csv(A/'results/A0_A1_all44303.csv',keep_default_na=False).set_index('gene_id_v5').reindex(ids)
stop={'and','or','the','of','in','to','for','a','an','with','by'};qt=set(t for t in re.findall('[a-z]+',QUERY.lower()) if t not in stop)
def bm25(field):
 X=sparse.load_npz(A/f'indexes/{field}.npz');meta=json.loads((A/f'indexes/{field}.vocabulary.json').read_text(encoding='utf-8'));vocab=meta['vocabulary'];length=np.load(A/f'indexes/{field}.lengths.npy');assert X.shape[0]==len(ids)
 vi={t:i for i,t in enumerate(vocab)};df=(X>0).sum(axis=0).A1;avg=length.mean();raw=np.zeros(len(ids))
 for t in sorted(qt&vi.keys()):
  j=vi[t];tf=X[:,j].toarray().ravel();idf=np.log(1+(len(ids)-df[j]+.5)/(df[j]+.5));raw+=idf*tf*2.2/(tf+1.2*(.25+.75*length/avg))
 gate=np.array([bool((goev if field=='GO' else domev)[g]) for g in ids]);raw[~gate]=0
 return raw,gate
def pct(v,mask):
 z=np.full(len(ids),.5);z[mask]=rankdata(np.asarray(v)[mask],method='average')/(int(mask.sum())+1);return z
go,ggate=bm25('GO');dom,dgate=bm25('domain');gmask=old.GO_available.to_numpy(bool);dmask=old.domain_available.to_numpy(bool)
# Pilot check20 sourceIDs andtraceabledescriptions before adopting fullranking.
pilot=[]
for g,doc in source20.items():
 ok=all(z['transcript_id'].split('_T')[0]==g for z in doc['domain']);assert ok and g in canonical
 pilot.append({'gene_id_v5':g,'v5_source_ID_checks_pass':ok,'TBN_expression_missing':True,'GO_context_annotations':len(goev[g]),'domain_context_annotations':len(domev[g])})
csv(O/'pilot20/checks.csv',pd.DataFrame(pilot));put(O/'pilot20/source_evidence.jsonl','\n'.join(json.dumps(z,ensure_ascii=False) for z in source20.values())+'\n')
pc=rankdata(similarity)/(len(ids)+1);pg=pct(go,gmask);pd_=pct(dom,dmask);a1=.5*pc+.2*pg+.2*pd_+.05;assert np.isfinite(a1).all()
print('Pilot20 passed; cachedGO/domain indexes searched; noTBNexpression reused',flush=True)
# Separate literature retrieval, no score contribution.
index,papers,abstracts=la.load_resources();assert index.ntotal==71767 and index.d==768
ss,ii=index.search(q,1000);retr=[]
for rr,(s,j) in enumerate(zip(ss[0],ii[0]),1):
 meta=papers[int(j)];assert int(meta['row_id'])==int(j)
 retr.append({'paper_rank':rr,'paper_similarity':float(s),'source_record_key':meta['source_record_key'],'pmid':meta.get('pmid',''),'doi':meta.get('doi',''),'title':meta.get('title',''),'abstract':abstracts.get(meta['source_record_key'],''),'source_locator':'existingpapers_master title/abstract; nofulltextparagraphavailable'})
csv(O/'retrieval/papers_Top1000.csv',pd.DataFrame(retr))
legacy=pd.read_csv(B/'audit/legacy_identity_lookup_used.csv',keep_default_na=False);lm={r.input_term.casefold():r.gene_id_v5 for r in legacy.itertuples()};aliases=pd.read_csv(B/'audit/alias_lookup_used.csv',keep_default_na=False);am={r.alias_normalized:r.gene_id_candidates for r in aliases.itertuples() if r.unique};lower={g.casefold():g for g in ids};links=[];unresolved=[]
for paper in retr:
 maize=bool(re.search(r'\b(?:maize|corn|zea\s+mays)\b',paper['title']+' '+paper['abstract'],re.I));tbncontext=bool(target.search(paper['title']+' '+paper['abstract']))
 for field in ['title','abstract']:
  text=paper[field]
  for match in re.finditer(r'(?<![A-Za-z0-9_])[A-Za-z][A-Za-z0-9_-]*(?![A-Za-z0-9_])',text):
   term=match.group();low=term.casefold();g=None;kind=''
   if low in lower:g=lower[low];kind='exact_v5_ID'
   elif low in lm:g=lm[low];kind='strict_legacy_ID'
   elif re.match(r'^(?:zm00001(?:eb|d)\d{6}|grmzm\d+g\d+)(?:_|$)',low):unresolved.append({'source_record_key':paper['source_record_key'],'term':term,'reason':'gene_identifier_not_accepted_strict_mapping'});continue
   elif low in am and maize:g=am[low];kind='globally_unique_official_alias_maize_context'
   if not g:continue
   links.append({'gene_id_v5':g,'source_record_key':paper['source_record_key'],'pmid':paper['pmid'],'doi':paper['doi'],'title':paper['title'],'matched_term':term,'matched_field':field,'char_start':match.start(),'char_end':match.end(),'source_snippet':text[max(0,match.start()-180):min(len(text),match.end()+180)],'identity_link_type':kind,'association_type':'automatic_mention_TBN_context' if tbncontext else 'automatic_mention_without_specific_TBN_context','experimental_function_evidence':'unreviewed_not_established','paper_similarity':paper['paper_similarity'],'source_locator':str(la.PAPERS_CSV)+'#'+paper['source_record_key']+':'+field})
ld=pd.DataFrame(links,columns=['gene_id_v5','source_record_key','pmid','doi','title','matched_term','matched_field','char_start','char_end','source_snippet','identity_link_type','association_type','experimental_function_evidence','paper_similarity','source_locator']);csv(O/'retrieval/all_gene_paper_literal_mentions.csv',ld)
unique=ld.drop_duplicates(['gene_id_v5','source_record_key']);csv(O/'retrieval/gene_paper_links_display_only.csv',unique);csv(O/'audit/unresolved_literal_gene_mentions.csv',pd.DataFrame(unresolved,columns=['source_record_key','term','reason']))
bygene=collections.defaultdict(list)
for row in unique.to_dict('records'):bygene[row['gene_id_v5']].append(row)
flags=[]
for g,gm,dm in zip(ids,gmask,dmask):flags.append(';'.join(([] if gm else ['GO_missing'])+([] if dm else ['InterPro_Pfam_missing'])+['TBN_expression_unavailable','old_card_may_include_known_function_PMID','automatic_papers_unreviewed_not_scored']))
out=pd.DataFrame({'gene_id_v5':ids,'rag_score':a1,'rag_rank':ranks(a1),'card_similarity':similarity,'A0_rank':a0rank,'A1_score':a1,'A1_rank':ranks(a1),'card_percentile':pc,'GO_BM25':go,'GO_percentile':pg,'domain_BM25':dom,'domain_percentile':pd_,'expression_component':.5,'GO_available':gmask,'domain_available':dmask,'TBN_expression_available':False,'go_evidence':[json.dumps(goev[g],ensure_ascii=False,separators=(',',':')) for g in ids],'domain_evidence':[json.dumps(domev[g],ensure_ascii=False,separators=(',',':')) for g in ids],'expression_evidence':'unavailable: no tassel/branchmeristem developmentalstage in23tissueatlas; rawFPKMnotimputed','literature_evidence':[json.dumps(bygene[g],ensure_ascii=False,separators=(',',':')) for g in ids],'automatic_paper_count':[len(bygene[g]) for g in ids],'evidence_coverage_flags':flags,'literature_bonus':0,'ranking_interpretation':'known_knowledge_retrieval_not_independent_unknown_function_prediction'})
csv(O/'results/TBN_RAG_A0_A1_all44303.csv',out.sort_values('rag_rank'))
for method,rankcol in [('A0','A0_rank'),('A1','rag_rank')]:
 for k in [20,50,100,500,1000]:csv(O/f'results/{method}_Top{k}.csv',out.sort_values(rankcol).head(k))
# Evidence tracing finaltop20, no positive-basedselection.
want=set(out[out.rag_rank.le(20)].gene_id_v5);topdocs={}
with (A/'evidence_text/gene_evidence_documents_all44303.jsonl').open(encoding='utf-8') as h:
 for line in h:
  m=re.match(r'\{"gene_id_v5":\s*"([^"]+)"',line)
  if m and m.group(1) in want:
   d=json.loads(line);topdocs[d['gene_id_v5']]={'gene_id_v5':d['gene_id_v5'],'GO_evidence':d['GO_evidence'],'domain_evidence':d['domain_evidence'],'source_paths':d['source_paths'],'TBN_expression':'unavailable; kernelrecordsnotused'}
  if len(topdocs)==20:break
assert len(topdocs)==20
put(O/'examples/Top20_source_evidence.jsonl','\n'.join(json.dumps({'scores':out[out.gene_id_v5.eq(g)].iloc[0].to_dict(),'sources':d},ensure_ascii=False,default=clean) for g,d in topdocs.items())+'\n')
csv(O/'examples/Top20_evidence_trace.csv',out.sort_values('rag_rank').head(20))
# Known57/63 are read only after fixed rankings, for knowledge/leakage audit.
labels=pd.read_csv(M/'tassel_branch_number_INM_v1/inputs/tbn-traingene-57pos+63neg.txt',sep='\t',names=['label','gene_id_v4']);mp={r.input_term:r.gene_id_v5 for r in legacy.itertuples()};labels['gene_id_v5']=labels.gene_id_v4.map(mp).fillna('');known=labels.merge(out[['gene_id_v5','A0_rank','rag_rank']],on='gene_id_v5',how='left',validate='many_to_one');csv(O/'audit/posthoc_known120_knowledge_retrieval_only.csv',known)
knownids=set(labels.gene_id_v5)-{''};screens=[]
for card in card_reader():
 if card.get('geneId') in knownids:
  text=card.get('text','');hits=[line for line in text.splitlines() if target.search(line)]
  screens.append({'gene_id_v5':card['geneId'],'direct_target_related_lexical_risk':bool(hits),'target_related_lines':'\n'.join(hits),'PMID_titles_in_card':'PMID:' in text})
csv(O/'audit/known_TBN_cards_target_information_screen.csv',pd.DataFrame(screens))
labelpaper=[r for r in retr if r['pmid']=='37633966' or 's41467-023-41022-1' in r['doi']];js(O/'audit/label_publication_literature_overlap.json',{'label_source_publication_DOI':'10.1038/s41467-023-41022-1','label_source_publication_in_retrieved_Top1000':bool(labelpaper),'matching_papers':labelpaper,'per_gene_label_primary_study_sources':'not provided byauthorlabel file; unresolved, cannotcertify literatureindependence','strict_holdout_validation':'blocked: fixedvectorsandannotations may contain target answers; no staticRAGRecallclaim'})
heads=[]
for k in [20,50,100,500]:
 a=out[out.A0_rank.le(k)];b=out[out.rag_rank.le(k)];heads.append({'K':k,'A0_A1_intersection':len(set(a.gene_id_v5)&set(b.gene_id_v5)),'A1_GO_available':int(b.GO_available.sum()),'A1_domain_available':int(b.domain_available.sum()),'A1_expression_available':0,'A1_with_auto_paper':int(b.automatic_paper_count.gt(0).sum())})
csv(O/'audit/head_coverage.csv',pd.DataFrame(heads))
state={'state':'COMPLETE_TBN_KNOWN_KNOWLEDGE_RAG_RETRIEVAL','genes':44303,'existing_gene_vectors_rebuilt':0,'query_encoding_calls':1,'GO_available_genes':int(gmask.sum()),'domain_available_genes':int(dmask.sum()),'GO_TBN_context_query_positive':int((go>0).sum()),'domain_TBN_context_query_positive':int((dom>0).sum()),'TBN_expression_available':0,'papers_index':71767,'papers_retrieved':len(retr),'genes_with_automatic_paper_mentions':int(out.automatic_paper_count.gt(0).sum()),'gene_paper_pairs':len(unique),'reviewed_functional_evidence':0,'known_positive_strict_mapped':int(labels[labels.label.eq(1)].gene_id_v5.ne('').sum()),'known_control_strict_mapped':int(labels[labels.label.eq(0)].gene_id_v5.ne('').sum()),'knownpositive_knowledge_TopK_counts':{str(k):int(known[known.label.eq(1)].rag_rank.le(k).sum()) for k in [20,50,100,500,1000]},'label_source_publication_in_retrieved_Top1000':bool(labelpaper),'head_coverage':heads,'strict_prediction_validation_complete':False,'INM_scores_used_in_RAG':False,'expression_missing_preserved':True,'old_card_known_function_literature_not_removed':True}
js(O/'results/retrieval_summary.json',state);js(O/'audit/input_hashes.json',{str(p):sha(p) for p in [vd/'maize_gene_emb.npy',vd/'maize_gene_ids.txt',A/'indexes/GO.npz',A/'indexes/domain.npz',A/'indexes/gene_id_order.txt',P/'embeddings/literature-full-v1/faiss/index.faiss',P/'backend/literature_api.py']})
put(O/'task_status.md','# 任务五：独立TBN检索排序完成\n\n'+json.dumps(clean(state),ensure_ascii=False,indent=2)+'\n\nA1沿用固定权重，表达项为全体相同0.5中性分数，不冒称已使用TBN表达。没有采用籽粒表达、INM分数或文献加分。GO/结构域限定花序/雄穗/小穗/分枝分生组织文字上下文，仍属辅助注释。文献只保留标题摘要可追溯片段，缺少全文段落和审校实验功能证据。原卡片可能已有目标答案，因此这里只是已有知识检索。\n')
print(json.dumps(clean(state),ensure_ascii=False,indent=2),flush=True)
