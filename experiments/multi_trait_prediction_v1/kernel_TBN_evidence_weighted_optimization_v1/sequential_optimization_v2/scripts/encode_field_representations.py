from __future__ import annotations
import argparse,hashlib,json,traceback,time
from pathlib import Path
import numpy as np,onnxruntime as ort
from encode_minilm_onnx import tokenize,make_batch,MODEL_DIR
ROOT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1\sequential_optimization_v2')
FIELDS=['function_description','GO_terms','expression_records']

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',default='field_texts_common25289.jsonl');ap.add_argument('--prefix',default='field_full');ap.add_argument('--limit',type=int,default=0);ap.add_argument('--batch-size',type=int,default=64);ap.add_argument('--resume',action='store_true');a=ap.parse_args()
 src=ROOT/'inputs'/a.input;records=[json.loads(s) for s in src.open(encoding='utf-8') if s.strip()]
 if a.limit:records=records[:a.limit]
 n=len(records);ids=[r['gene_id_v5'] for r in records]
 if len(ids)!=len(set(ids)):raise ValueError('duplicate IDs')
 vocab={line.rstrip('\n'):i for i,line in enumerate((MODEL_DIR/'vocab.txt').open(encoding='utf-8'))}
 opts=ort.SessionOptions();opts.intra_op_num_threads=8;opts.inter_op_num_threads=1;opts.execution_mode=ort.ExecutionMode.ORT_SEQUENTIAL
 model=MODEL_DIR/'onnx/model_O4.onnx';sess=ort.InferenceSession(str(model),sess_options=opts,providers=['CPUExecutionProvider'])
 base=ROOT/'embeddings'/a.prefix;base.parent.mkdir(parents=True,exist_ok=True)
 paths={k:Path(str(base)+f'_{k}.npy') for k in ['ids',*FIELDS,'mask']};stp=Path(str(base)+'_progress.json');mp=Path(str(base)+'_metadata.json');ih=sha(src);mh=sha(model)
 if a.resume:
  st=json.loads(stp.read_text(encoding='utf-8'))
  if st['n']!=n or st['input_sha256']!=ih or st['model_sha256']!=mh:raise ValueError('resume provenance mismatch')
  done=np.asarray(st['done'],bool); idsmm=np.load(paths['ids'],mmap_mode='r+'); masks=np.load(paths['mask'],mmap_mode='r+')
  vec={k:np.load(paths[k],mmap_mode='r+') for k in FIELDS}
 else:
  if any(x.exists() for x in [*paths.values(),stp,mp]):raise FileExistsError(f'refuse overwrite {base}')
  idsmm=np.lib.format.open_memmap(paths['ids'],mode='w+',dtype='<U20',shape=(n,));idsmm[:]=ids
  vec={k:np.lib.format.open_memmap(paths[k],mode='w+',dtype=np.float32,shape=(n,384)) for k in FIELDS}
  masks=np.lib.format.open_memmap(paths['mask'],mode='w+',dtype=np.bool_,shape=(n,len(FIELDS)));masks[:]=False
  done=np.zeros(n,bool);st={'n':n,'input_sha256':ih,'model_sha256':mh,'done':done.tolist()};stp.write_text(json.dumps(st),encoding='utf-8')
 q=['maize kernel development and seed development','maize tassel branch number'];qfeed,qmask=make_batch(q,vocab);qo=sess.run(['last_hidden_state'],qfeed)[0];qvec=(qo*qmask[:,:,None]).sum(axis=1)/np.maximum(qmask.sum(axis=1,keepdims=True),1);qvec=qvec.astype(np.float32);qvec/=np.maximum(np.linalg.norm(qvec,axis=1,keepdims=True),1e-12)
 t0=time.time();count=0
 for start in range(0,n,a.batch_size):
  idx=[i for i in range(start,min(start+a.batch_size,n)) if not done[i]]
  if not idx:continue
  texts=[];owners=[]
  for i in idx:
   for field in FIELDS:
    text=records[i].get(field,'')
    if text:
     texts.append(text);owners.append((i,field))
    else: masks[i,FIELDS.index(field)]=False;vec[field][i]=0
  if texts:
   feeds,mask=make_batch(texts,vocab);hidden=sess.run(['last_hidden_state'],feeds)[0]
   pooled=(hidden*mask[:,:,None]).sum(axis=1)/np.maximum(mask.sum(axis=1,keepdims=True),1);pooled=pooled.astype(np.float32);pooled/=np.maximum(np.linalg.norm(pooled,axis=1,keepdims=True),1e-12)
   for (i,field),v in zip(owners,pooled):vec[field][i]=v;masks[i,FIELDS.index(field)]=True
  done[idx]=True;count+=len(idx)
  for x in [*vec.values(),masks,idsmm]:x.flush()
  st['done']=done.tolist();stp.write_text(json.dumps(st),encoding='utf-8')
  if count%256==0 or done.all():print(f'PROGRESS {int(done.sum())}/{n} elapsed_s={time.time()-t0:.1f}',flush=True)
 if not done.all():raise RuntimeError(f'incomplete rows={int((~done).sum())}')
 np.save(ROOT/'embeddings'/f'{a.prefix}_queries.npy',qvec,allow_pickle=False)
 meta={'model':'sentence-transformers/all-MiniLM-L6-v2','revision':'1110a243fdf4706b3f48f1d95db1a4f5529b4d41','vector_dim':384,'fields':FIELDS,'pooling':'attention-mask mean including CLS/SEP; L2 normalized','max_tokens':256,'truncation':'right-truncate each field to 256 WordPieces; record presence separately; empty field has mask false and zero-filled storage only (not treated as score)','batch_size_genes':a.batch_size,'input':str(src),'input_sha256':ih,'model_sha256':mh,'rows':n,'mask_shape':list(masks.shape),'query_texts':q,'queries_sha256':hashlib.sha256(qvec.tobytes()).hexdigest(),'elapsed_seconds':time.time()-t0}
 mp.write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps({'status':'SUCCESS','rows':n,'elapsed_s':round(time.time()-t0,2),'mask_true':np.asarray(masks).sum(axis=0).tolist()},ensure_ascii=False))
if __name__=='__main__':
 try:main()
 except Exception:traceback.print_exc();raise
