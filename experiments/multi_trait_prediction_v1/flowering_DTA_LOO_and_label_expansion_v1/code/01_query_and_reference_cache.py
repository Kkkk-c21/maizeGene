import os
os.environ['OMP_NUM_THREADS']='4';os.environ['OPENBLAS_NUM_THREADS']='4';os.environ['PYTHONDONTWRITEBYTECODE']='1'
from pathlib import Path
import sys,csv,json,pickle,subprocess,urllib.request,urllib.error,time,hashlib,ast
import numpy as np
from scipy import sparse
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'flowering_DTA_LOO_and_label_expansion_v1';G=M/'GO_functional_ranking_full_v1';R=P/'experiments/rag_gene_ranking_v1'
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
def load(p):return pickle.load(p.open('rb'))
def js(p,x):
 if p.exists():raise FileExistsError(p)
 p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
protocol=json.loads((O/'config/fixed_protocol.json').read_text(encoding='utf-8'));qfile=O/'task_A/query_vector.npy';vd=P/'embeddings/maize-gene-emb-768-full';model=vd/'embeddinggemma-300m-qat-Q8_0.gguf'
if qfile.exists():q=np.load(qfile,allow_pickle=False)
else:
 sys.path.insert(0,str(P));os.environ['MAIZE_EMBEDDING_URL']='http://127.0.0.1:18086/v1/embeddings';os.environ['MAIZE_EMBEDDING_MODEL']='embeddinggemma-300m'
 from backend import literature_api as la
 args=[str(R/'runtime/llama-server.exe'),'-m',str(model),'--embedding','--pooling','mean','--host','127.0.0.1','--port','18086','-ngl','0','-t','4','-c','2048','--parallel','1']
 with (O/'logs/query_encoder_stdout.log').open('xb') as so,(O/'logs/query_encoder_stderr.log').open('xb') as se:
  proc=subprocess.Popen(args,stdout=so,stderr=se,creationflags=subprocess.CREATE_NO_WINDOW,cwd=O)
  try:
   ready=False
   for _ in range(40):
    if proc.poll() is not None:raise RuntimeError('own local query encoder exited; see stderr')
    try:
     with urllib.request.urlopen('http://127.0.0.1:18086/health',timeout=1) as response:health=json.load(response)
     ready=True;break
    except (urllib.error.URLError,TimeoutError,OSError):time.sleep(.5)
   if not ready:raise RuntimeError('localencoder startup deadline20s')
   q=la.encode_query(protocol['query'],timeout=60);assert q.shape==(1,768) and np.isfinite(q).all()
   with qfile.open('xb') as f:np.save(f,q,allow_pickle=False)
   js(O/'audit/query_encoding_receipt.json',{'query':protocol['query'],'shape':list(q.shape),'norm':float(np.linalg.norm(q)),'command':args,'calls':1,'encoder_function':'backend.literature_api.encode_query verbatim','local_process_PID':proc.pid,'remote_server_connected':False,'GPU_layers':0,'pooling':'mean','gene_embeddings_rebuilt':0})
  finally:
   proc.terminate()
   try:proc.wait(timeout=10)
   except subprocess.TimeoutExpired:proc.kill();proc.wait(timeout=5)
 print('ONE_QUERY_ENCODED; ownedlocalencoder stopped',flush=True)
base=load(G/'cache/base.pkl');genes=base['genes'];ix={g:i for i,g in enumerate(genes)};ids=(vd/'maize_gene_ids.txt').read_text(encoding='utf-8-sig').splitlines();V=np.load(vd/'maize_gene_emb.npy',mmap_mode='r');assert V.shape==(44303,768) and set(ids)==set(genes)
norms=np.linalg.norm(V,axis=1);assert np.max(np.abs(norms-1))<.002
sc=V@q[0];a0=dict(zip(ids,sc));scores=np.array([a0[g] for g in genes]);np.save(O/'task_A/A0_score_all44303.npy',scores,allow_pickle=False);print('A0_READY',flush=True)
meta=load(G/'cache/BP_metadata.pkl');A=sparse.load_npz(G/'cache/BP_terminal.npz');core=list(csv.DictReader((O/'task_A/core_DTA5_frozen.csv').open(encoding='utf-8-sig')));refs=[r['gene_id_v5'] for r in core];refrows=[ix[g] for g in refs];rterms=sorted({t for i in refrows for t in meta['terminal'][i]});rcol={t:j for j,t in enumerate(rterms)};n=len(meta['terms']);u=len(rterms)
est=4*(n*u+44303*u+44303*5*3);assert est<536870912
ar=[];ac=[]
for i,anc in enumerate(meta['ancestors']):ar.extend([i]*len(anc));ac.extend(anc)
inv=sparse.csc_matrix((np.ones(len(ar),np.uint8),(ar,ac)),shape=(n,n));S=np.zeros((n,u),np.float32)
for j,b in enumerate(rterms):
 for p in sorted(meta['ancestors'][b],key=lambda x:meta['IC'][x]):S[inv.indices[inv.indptr[p]:inv.indptr[p+1]],j]=meta['IC'][p]
nz=np.flatnonzero(np.diff(A.indptr));starts=A.indptr[nz];Rmat=np.zeros((44303,u),np.float32)
for j in range(u):Rmat[nz,j]=np.maximum.reduceat(S[A.indices,j],starts)
Q=np.zeros((u,len(refs)),np.float32)
for j,i in enumerate(refrows):
 ts=meta['terminal'][i]
 if ts:Q[[rcol[t] for t in ts],j]=1/len(ts)
sim=Rmat@Q;counts=np.maximum(meta['gene_annotation_count'],1)
for j,i in enumerate(refrows):
 ts=meta['terminal'][i]
 if ts:sim[:,j]+=(A@S[:,[rcol[t] for t in ts]].max(axis=1))/counts
sim*=.5
checks=[]
for j,i in enumerate(refrows):
 ts=meta['terminal'][i];assert ts and np.isclose(sim[i,j],np.mean(meta['IC'][ts]),rtol=2e-6,atol=2e-6)
 for v in refrows+[int(nz[len(nz)//3])]:
  ca=meta['terminal'][v];cb=ts
  pair=np.array([[max((meta['IC'][p] for p in meta['ancestors'][x]&meta['ancestors'][y]),default=0.) for y in cb] for x in ca]);brute=.5*(pair.max(axis=1).mean()+pair.max(axis=0).mean());assert np.isclose(sim[v,j],brute,rtol=3e-6,atol=3e-6);checks.append({'candidate':genes[v],'reference':refs[j],'brute_BMA':float(brute),'cache_BMA':float(sim[v,j])})
assert sim.shape==(44303,5) and np.isfinite(sim).all() and (sim>=0).all();np.save(O/'task_A/BP_BMA_all44303_by_DTA5.npy',sim,allow_pickle=False);js(O/'audit/new5_reference_BMA_assertions.json',{'status':'PASS','existing_algorithm':str(G/'code/01_semantic_cache.py'),'existing_GO_index_and_IC_unchanged':True,'only_added_reference_columns':refs,'estimated_temp_bytes':est,'assertions':checks})
print('BMA_5REFERENCE_READY',sim.shape,'neededterms',u,'tempMB',round(est/1e6),flush=True)
