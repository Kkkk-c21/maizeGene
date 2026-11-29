import sys,os,json,time,hashlib,urllib.request,urllib.error
from pathlib import Path
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');O=P/'experiments/rag_gene_ranking_v1'
sys.path.insert(0,str(P));os.environ['MAIZE_EMBEDDING_URL']='http://127.0.0.1:18084/v1/embeddings'
os.environ['MAIZE_EMBEDDING_MODEL']='embeddinggemma-300m'
import numpy as np
from backend.literature_api import encode_query
QUERY=json.loads((O/'config/predeclared_protocol.json').read_text(encoding='utf-8'))['fixed_query']
qfile=O/'retrieval/query_vector.npy';model=P/'embeddings/maize-gene-emb-768-full/embeddinggemma-300m-qat-Q8_0.gguf'
h=hashlib.sha256()
with model.open('rb') as f:
    for chunk in iter(lambda:f.read(4*1024*1024),b''):h.update(chunk)
assert h.hexdigest()=='6fa0c02a9c302be6f977521d399b4de3a46310a4f2621ee0063747881b673f67'
if qfile.exists():
    q=np.load(qfile,allow_pickle=False);print('Reused cached query',q.shape);sys.exit(0)
ready=False
for _ in range(20):
    try:
        with urllib.request.urlopen('http://127.0.0.1:18084/health',timeout=2) as response:
            health=json.load(response)
        ready=True;break
    except (urllib.error.URLError,TimeoutError,OSError):time.sleep(1)
if not ready:raise RuntimeError('Local CPU encoder did not become ready within20polls; inspect experiment server log')
with urllib.request.urlopen('http://127.0.0.1:18084/v1/models',timeout=3) as response:models=json.load(response)
q=encode_query(QUERY,timeout=60)
assert q.shape==(1,768) and np.isfinite(q).all() and np.isclose(np.linalg.norm(q),1,atol=1e-5)
with qfile.open('xb') as f:np.save(f,q,allow_pickle=False)
receipt={'query':QUERY,'vector_shape':list(q.shape),'model_sha256':h.hexdigest(),'models_response':models,'health':health,'API':'127.0.0.1:18084 only','calls_to_embedding_endpoint':1,'reuse_backend_function':'backend.literature_api.encode_query','pooling':'mean','CPU_gpu_layers':0,'no_generation':True}
(O/'audit/query_encoding_receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
(O/'code/rag_gene_ranking_v1_encode.py').write_bytes(Path(__file__).read_bytes())
print('QUERY_ENCODING_SUCCESS',q.shape,'norm',float(np.linalg.norm(q)),flush=True)
