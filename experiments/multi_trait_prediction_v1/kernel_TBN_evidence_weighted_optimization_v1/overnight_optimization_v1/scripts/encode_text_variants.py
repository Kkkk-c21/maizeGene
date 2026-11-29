from __future__ import annotations
import argparse, hashlib, json, time, urllib.request
from pathlib import Path
import numpy as np
OUT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1\overnight_optimization_v1')
MODEL=Path(r'D:\cyq\maizeGene\embeddings\maize-gene-emb-768-full\embeddinggemma-300m-qat-Q8_0.gguf')
URL='http://127.0.0.1:18085/v1/embeddings'
QUERIES={'kernel':'maize kernel development and seed development','TBN':'maize tassel branch number; tassel branching; inflorescence branch development; branch meristem development; spikelet pair meristem'}
MAX_CHARS=1100

def sha256(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def chunks(text):
 text=(text or '').strip()
 if not text:return []
 ans=[]
 while len(text)>MAX_CHARS:
  cut=text.rfind(' ',0,MAX_CHARS+1)
  if cut<MAX_CHARS//2:cut=MAX_CHARS
  ans.append(text[:cut].strip());text=text[cut:].strip()
 if text:ans.append(text)
 return ans
def request_vectors(texts):
 body=json.dumps({'input':texts,'model':'embeddinggemma-300m'}).encode('utf-8')
 last=None
 for attempt in range(3):
  try:
   req=urllib.request.Request(URL,data=body,headers={'Content-Type':'application/json'},method='POST')
   with urllib.request.urlopen(req,timeout=180) as resp: data=json.load(resp)['data']
   data=sorted(data,key=lambda x:x.get('index',0))
   if len(data)!=len(texts):raise ValueError(f'API returned {len(data)} vectors for {len(texts)} inputs')
   arr=np.asarray([x['embedding'] for x in data],dtype=np.float32)
   if arr.ndim!=2 or arr.shape[1]!=768 or not np.isfinite(arr).all():raise ValueError(f'invalid embedding matrix {arr.shape}')
   return arr
  except Exception as e:
   last=e;time.sleep(1+attempt)
 raise RuntimeError(f'Embedding API failed after 3 attempts: {last}')
def unit(v):
 n=float(np.linalg.norm(v))
 return v/n if n else v

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',default='embedding_texts_pilot20.jsonl');ap.add_argument('--prefix',default='pilot20');ap.add_argument('--limit',type=int,default=0);ap.add_argument('--resume',action='store_true');ap.add_argument('--gene-batch',type=int,default=8);a=ap.parse_args()
 src=OUT/'inputs'/a.input
 if not src.exists():raise FileNotFoundError(src)
 records=[json.loads(s) for s in src.open(encoding='utf-8') if s.strip()]
 if a.limit:records=records[:a.limit]
 n=len(records);ids=[r['gene_id_v5'] for r in records]
 if len(ids)!=len(set(ids)):raise ValueError('duplicate gene IDs in embedding corpus')
 manifest=OUT/'audit'/f'{Path(a.input).stem}_manifest.json'
 input_hash=sha256(src);model_hash=sha256(MODEL)
 base=OUT/'embeddings'/a.prefix
 base.parent.mkdir(parents=True,exist_ok=True)
 paths={k:Path(str(base)+f'_{k}.npy') for k in ['ids','e0','e2']};state_path=Path(str(base)+'_progress.json');meta_path=Path(str(base)+'_metadata.json')
 if a.resume:
  if not state_path.exists():raise FileNotFoundError('resume requested without progress state')
  state=json.loads(state_path.read_text(encoding='utf-8'))
  if state['input_sha256']!=input_hash or state['model_sha256']!=model_hash or state['n']!=n:raise ValueError('resume provenance mismatch')
  done=np.asarray(state['done'],dtype=bool)
  ids_mm=np.load(paths['ids'],mmap_mode='r+')
  e0=np.load(paths['e0'],mmap_mode='r+');e2=np.load(paths['e2'],mmap_mode='r+')
 else:
  if any(p.exists() for p in [*paths.values(),state_path,meta_path]):raise FileExistsError(f'refuse overwrite existing embedding output {base}')
  ids_mm=np.lib.format.open_memmap(paths['ids'],mode='w+',dtype='<U20',shape=(n,));ids_mm[:]=ids
  e0=np.lib.format.open_memmap(paths['e0'],mode='w+',dtype=np.float32,shape=(n,768));e2=np.lib.format.open_memmap(paths['e2'],mode='w+',dtype=np.float32,shape=(n,768))
  done=np.zeros(n,dtype=bool)
  state={'input_sha256':input_hash,'model_sha256':model_hash,'n':n,'done':done.tolist()}
  state_path.write_text(json.dumps(state),encoding='utf-8')
 qvec=request_vectors(list(QUERIES.values()))
 qvec=np.asarray([unit(v) for v in qvec],dtype=np.float32)
 t0=time.time();completed=int(done.sum())
 for start in range(0,n,a.gene_batch):
  idxs=[i for i in range(start,min(start+a.gene_batch,n)) if not done[i]]
  if not idxs:continue
  task_text=[];task_map=[]
  for i in idxs:
   for key,vec in [('e0',e0),('e2',e2)]:
    pieces=chunks(records[i]['E0_plain_text' if key=='e0' else 'E2_structured_text'])
    if not pieces:vec[i]=0;continue
    for piece in pieces:task_text.append(piece);task_map.append((i,key,len(piece)))
  sums={};weights={}
  for b in range(0,len(task_text),32):
   vs=request_vectors(task_text[b:b+32])
   for (i,key,w),v in zip(task_map[b:b+32],vs):
    g=(i,key);sums[g]=sums.get(g,np.zeros(768,dtype=np.float64))+unit(v).astype(np.float64)*w;weights[g]=weights.get(g,0)+w
  for i in idxs:
   for key,vec in [('e0',e0),('e2',e2)]:
    if (i,key) in sums:vec[i]=unit((sums[(i,key)]/weights[(i,key)]).astype(np.float32))
   done[i]=True
  e0.flush();e2.flush();ids_mm.flush()
  state['done']=done.tolist();state_path.write_text(json.dumps(state),encoding='utf-8')
  completed=int(done.sum())
  if completed%128==0 or completed==n:print(f'PROGRESS {completed}/{n} elapsed_s={time.time()-t0:.1f}',flush=True)
 # ensure each query valid and all complete
 if not done.all():raise RuntimeError(f'incomplete rows {int((~done).sum())}')
 meta={'n_genes':n,'vector_dim':768,'model':'EmbeddingGemma-300m QAT Q8_0 GGUF','model_sha256':model_hash,'model_parameters':302863104,'runtime':'local llama.cpp llama-server','compute':'CPU only, GPU layers=0, mean pooling; input batch API','max_chars_per_chunk':MAX_CHARS,'chunk_pooling':'per-chunk L2 normalize; character-length weighted mean; final L2 normalize','similarity':'cosine dot product of L2-normalized vectors','queries':QUERIES,'query_vector_sha256':hashlib.sha256(qvec.tobytes()).hexdigest(),'source_corpus':str(src),'source_corpus_sha256':input_hash,'manifest':str(manifest),'outputs':{k:{'path':str(p),'sha256':sha256(p)} for k,p in paths.items()},'elapsed_seconds':time.time()-t0,'no_literature_titles_or_trait_labels_in_text':True}
 np.save(OUT/'embeddings'/f'{a.prefix}_query_vectors.npy',qvec,allow_pickle=False)
 meta_path.write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
 print(json.dumps({'status':'SUCCESS','genes':n,'output_prefix':str(base),'elapsed_seconds':round(time.time()-t0,2),'query_shape':list(qvec.shape)},ensure_ascii=False))
if __name__=='__main__':main()
