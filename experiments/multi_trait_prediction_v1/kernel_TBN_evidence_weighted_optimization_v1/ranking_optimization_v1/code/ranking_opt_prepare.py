import os,sys,json,csv,hashlib,ast,shutil,re,subprocess,time,urllib.request,urllib.error
from pathlib import Path
from collections import Counter
os.environ['OPENBLAS_NUM_THREADS']='4';os.environ['OMP_NUM_THREADS']='4';sys.dont_write_bytecode=True
import numpy as np
from scipy import sparse
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';S=M/'kernel_TBN_evidence_weighted_optimization_v1';O=S/'ranking_optimization_v1';OLD=S/'execution_20261127_v1';R=P/'experiments/rag_gene_ranking_v1';G=M/'GO_functional_ranking_full_v1';K=M/'kernel_development_INM_v1/candidate_ranking_20261125_v1'
for d in ['code','config','audit','cache','results','rankings','figures','logs','literature']:(O/d).mkdir(parents=True,exist_ok=True)
def rd(p):return list(csv.DictReader(Path(p).open(encoding='utf-8-sig',newline='')))
def cw(p,rs):
 rs=list(rs);keys=list(dict.fromkeys(k for r in rs for k in r))
 with Path(p).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rs)
def js(p,v):Path(p).write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf-8')
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
assert not (O/'results/method_comparison.csv').exists(),'Reuse completed experiment; do not overwrite'
queries={'kernel':['maize kernel embryo development embryogenesis and cell differentiation','maize seed endosperm development cellularization and cell fate differentiation','maize developing kernel regulation of cell division and proliferation','maize endosperm transfer cells nutrient sugar amino acid transport to developing seed'],'TBN':['maize tassel inflorescence meristem maintenance and stem cell proliferation','maize tassel branch meristem initiation and axillary meristem formation','maize inflorescence branch meristem determinacy and spikelet pair meristem identity','maize tassel branching regulation by auxin biosynthesis transport and hormone signaling']}
protocol=dict(seed_policy='M1U equal original historical TRAIN plus source-qualified functional extras; no weak B3 additions or evidence weight changes',queries=queries,query_origin='broad user-specified developmental mechanisms; no positive gene names or fold-specific target annotations; frozen before any new evaluation',mechanism_references=[dict(trait='kernel',doi='10.1038/s41467-023-44369-7',URL='https://pmc.ncbi.nlm.nih.gov/articles/PMC10762121/',basis='maize endosperm cellularization, differentiation, proliferation and transfer-cell developmental context'),dict(trait='TBN',doi='10.1186/s12870-025-06607-6',URL='https://pmc.ncbi.nlm.nih.gov/articles/PMC12057285/',basis='inflorescence branch-meristem initiation, identity/determinacy and auxin mechanisms')],PPR=dict(continuation=.85,restart=.15,L1_tolerance=1e-9,max_iterations=200,batch_columns=10,graph='unchanged full binary undirected no-selfloop lowconf CSR; raw omics weights not used',normalization='P=D^-1 A; use P.T for column propagation; dangling mass returns to training personalization',reuse='kernel old100 PPR plus extra-reference aggregate by linearity; TBN cached label-independent single-seed basis for57 old references plus8-extra aggregate; no isolated reference seeds'),degree_corrected_PPR='ppr/pi where pi=degree/sum_degree on nonisolates; zero-degree candidates score0, flag absence',semantic='mean cosine over four fixed compatible EmbeddingGemma queries, existing44303 vectors unchanged',BM25='same original gene-card source text as vector metadata, ASCII letter tokenizer and fixed stoplist; binary union query tokens; k1=1.2,b=.75; no new full gene embeddings',hybrid='equal rank RRF k60 MechanismEmbedding + BM25; BM25 zero signal contributes0',GO='recover original M1U GO-Function reciprocal-rank component from cached A2 minus known A0 component; restore half-integer tie ranks; no GO model rerun',improved_GO='equal rank RRF k60 HybridRetrieval + recovered M1U GO-Function; zero function signal contributes0',candidate='exact execution_20261127_v1 candidate_common_indices per fold, same all methods, train originals+qualified functional extras excluded; heldout strict mapped IDs retained',missing='no observed expression/GO imputation; absence of BM25/GO signal flagged, contributes0 in rank fusion; score0 ties genuine; old current text knowledge not stripped',fusion=dict(RRF='0.5/(60+rank_rag)+0.5/(60+rank_network)',MAX='max(0.5/(60+rank_rag),0.5/(60+rank_network)); comparable average-tie ranks; no add-back or tuned weights',pairs=[['M1U_A2','M1U_INM'],['M1U_A2','M1U_PPR'],['M1U_A2','M1U_DCPPR'],['Hybrid_GO','M1U_INM'],['Hybrid_GO','M1U_PPR'],['Hybrid_GO','M1U_DCPPR']]),metrics='tie-expected Recall/AP, legacy mean positive reciprocal rank plus standard first-relevant MRR; fixed percent cutoffs ceil(candidateN*p); no independent biological replicate tests',interpretation='current-annotation conditional developmental known-positive recovery, not independent prediction',no_tuning=True)
pp=O/'config/predeclared_protocol.json'
if pp.exists():assert json.loads(pp.read_text())==protocol
else:js(pp,protocol)
source=Path(r'D:\cyq\1\plant-kg-audit-baseline-20260812\PlantKG-data\maizegdb\embeddings\graphrag_index.json');vd=P/'embeddings/maize-gene-emb-768-full';model=vd/'embeddinggemma-300m-qat-Q8_0.gguf'
inputs=[source,vd/'maize_gene_emb.npy',vd/'maize_gene_ids.txt',model,P/'backend/literature_api.py',G/'config/fixed_splits_with_mapping.json',G/'cache/base.pkl',G/'cache/BP_metadata.pkl',K/'cache/full_binary_undirected_no_selfloops.npz',K/'validation/splits_100.json',R/'rag_gene_ranking_v2/evidence_text/gene_evidence_documents_all44303.jsonl',P/'embeddings/literature-full-v1/faiss/index.faiss',P/'embeddings/literature-full-v1/faiss/papers_index.csv']
inputs+=sorted(p for p in OLD.rglob('*') if p.is_file());inputs+=sorted((K/'scores').glob('ppr_batch_*.npz'))
freeze=O/'audit/input_hashes.json'
if not freeze.exists():js(freeze,[dict(path=str(p),sha256=sha(p)) for p in inputs])
shutil.copyfile(__file__,O/'code/ranking_opt_prepare.py')
# Eight query vectors only. Never encode the existing gene or literature corpus again.
allq=[(t,j,q) for t,qs in queries.items() for j,q in enumerate(qs)];missing=[x for x in allq if not (O/f'cache/{x[0]}_query_{x[1]}.npy').exists()];errors=[]
if missing:
 sys.path.insert(0,str(P));os.environ['MAIZE_EMBEDDING_URL']='http://127.0.0.1:18089/v1/embeddings';os.environ['MAIZE_EMBEDDING_MODEL']='embeddinggemma-300m'
 try:
  from backend import literature_api as la
  args=[str(R/'runtime/llama-server.exe'),'-m',str(model),'--embedding','--pooling','mean','--host','127.0.0.1','--port','18089','-ngl','0','-t','4','-c','2048','--parallel','1']
  with (O/'logs/query_encoder_stdout.log').open('ab') as so,(O/'logs/query_encoder_stderr.log').open('ab') as se:
   proc=subprocess.Popen(args,stdout=so,stderr=se,creationflags=subprocess.CREATE_NO_WINDOW)
   try:
    ready=False
    for _ in range(40):
     if proc.poll() is not None:raise RuntimeError('Local query encoder exited')
     try:
      with urllib.request.urlopen('http://127.0.0.1:18089/health',timeout=1) as h:json.load(h)
      ready=True;break
     except (urllib.error.URLError,TimeoutError,OSError):time.sleep(.5)
    if not ready:raise RuntimeError('Query encoder not ready in20seconds')
    for t,j,q in missing:
     v=la.encode_query(q,timeout=60);assert v.shape==(1,768) and np.isclose(np.linalg.norm(v),1,atol=1e-5);np.save(O/f'cache/{t}_query_{j}.npy',v);print('ENCODED_QUERY',t,j,flush=True)
   finally:
    proc.terminate()
    try:proc.wait(timeout=10)
    except subprocess.TimeoutExpired:proc.kill();proc.wait(timeout=5)
 except Exception as e:errors.append(dict(step='query_encoding',status='BLOCKED',exception=repr(e)));print('QUERY_BLOCKED',repr(e),flush=True)
vecids=(vd/'maize_gene_ids.txt').read_text(encoding='utf-8-sig').splitlines();V=np.load(vd/'maize_gene_emb.npy',mmap_mode='r');assert V.shape==(44303,768) and len(set(vecids))==44303;vi={g:i for i,g in enumerate(vecids)};ids=sorted(vecids);cw(O/'cache/gene_id_order.csv',[dict(gene_index=i,gene_id_v5=g) for i,g in enumerate(ids)])
for t in queries:
 if all((O/f'cache/{t}_query_{j}.npy').exists() for j in range(4)):
  Q=np.concatenate([np.load(O/f'cache/{t}_query_{j}.npy') for j in range(4)]);sim=V@Q.T;assert sim.shape==(44303,4);np.save(O/f'cache/{t}_mechanism_cosine.npy',sim[[vi[g] for g in ids]].mean(axis=1));np.save(O/f'cache/{t}_per_mechanism_cosines.npy',sim[[vi[g] for g in ids]])
stop={'and','or','the','of','in','to','for','a','an','with','by'}
def tokens(s):return [x for x in re.findall('[a-z]+',s.lower()) if x not in stop]
qt={t:set(tokens(' '.join(qs))) for t,qs in queries.items()};vocab=sorted(set.union(*qt.values()));vc={v:j for j,v in enumerate(vocab)};gidx={g:i for i,g in enumerate(ids)}
# Reuse streaming parser from the audited existing retriever; store only needed lexical sufficient statistics.
reader=R/'corrected_identity_v1/code/rag_gene_ranking_v1_run.py';tree=ast.parse(reader.read_text(encoding='utf-8-sig'));func=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='existing_documents');ns={'json':json};exec(compile(ast.Module(body=[func],type_ignores=[]),str(reader),'exec'),ns)
tf=np.zeros((44303,len(vocab)),np.float32);length=np.zeros(44303);seen=set();coverage=[]
for doc in ns['existing_documents'](source):
 if doc.get('kind')!='gene_card':continue
 g=doc.get('geneId');assert g in gidx and g not in seen;seen.add(g);i=gidx[g];counter=Counter(tokens(doc['text']));length[i]=sum(counter.values())
 for tok,n in counter.items():
  if tok in vc:tf[i,vc[tok]]=n
 coverage.append(dict(gene_id_v5=g,card_token_length=int(length[i]),card_has_PMID_title='PubMed literature includes:' in doc['text'],card_has_GO='Associated GO terms include:' in doc['text'],current_target_text_leakage_possible=True))
assert len(seen)==44303 and (length>0).all();sparse.save_npz(O/'cache/card_query_token_counts.npz',sparse.csr_matrix(tf));np.save(O/'cache/card_token_lengths.npy',length);js(O/'config/BM25_query_vocabulary.json',vocab);cw(O/'audit/card_text_coverage.csv',coverage)
df=(tf>0).sum(axis=0);idf=np.log(1+(44303-df+.5)/(df+.5));den=tf+1.2*(.25+.75*length[:,None]/length.mean());bm=tf*2.2/den*idf
for t in queries:np.save(O/f'cache/{t}_BM25_card.npy',bm[:,[vc[x] for x in sorted(qt[t])]].sum(axis=1))
print('LEXICAL_ALL44303_COMPLETE',flush=True)
# Existing FAISS literature retrieval is a separate mechanism-query provenance check, no gene score bonus.
try:
 import faiss
 faiss.omp_set_num_threads(4);ix=faiss.read_index(str(P/'embeddings/literature-full-v1/faiss/index.faiss'));papers=rd(P/'embeddings/literature-full-v1/faiss/papers_index.csv');assert ix.ntotal==len(papers)==71767 and all(int(r['row_id'])==i for i,r in enumerate(papers));lr=[]
 for t in queries:
  for j,q in enumerate(queries[t]):
   path=O/f'cache/{t}_query_{j}.npy'
   if not path.exists():continue
   ds,ss=ix.search(np.load(path).astype(np.float32),100)
   for rank,(d,k) in enumerate(zip(ds[0],ss[0]),1):lr.append(dict(trait=t,mechanism_query_index=j,query=q,retrieval_rank=rank,score=float(d),**papers[int(k)],used_for_gene_score=False,association_status='paper_retrieval_only_no_functional_promotion'))
 cw(O/'literature/mechanism_query_existing_library_Top100.csv',lr)
except Exception as e:errors.append(dict(step='literature_provenance_retrieval',status='BLOCKED',exception=repr(e)))
js(O/'audit/preparation_status.json',dict(state='COMPLETE_WITH_BLOCKS' if errors else 'COMPLETE',errors=errors,query_count=sum((O/f'cache/{t}_query_{j}.npy').exists() for t,j,q in allq),gene_vectors_rebuilt=0,literature_vectors_rebuilt=0,BM25_genes=len(seen),query_encoding_receipt=dict(model=str(model),sha256=sha(model),backend_function='backend.literature_api.encode_query unmodified',localhost_only=True,remote_server_accessed=False,temporary_local_encoder_stopped=True)))
print('PREPARATION_COMPLETE',errors,flush=True)
