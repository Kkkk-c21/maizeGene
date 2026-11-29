from __future__ import annotations
import argparse,hashlib,json,re,time,unicodedata
from pathlib import Path
import numpy as np
import onnxruntime as ort
ROOT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1\sequential_optimization_v2')
MODEL_DIR=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1\overnight_optimization_v1\models\all-MiniLM-L6-v2')
MAX_TOKENS=256
SPECIAL={'[PAD]':0,'[UNK]':100,'[CLS]':101,'[SEP]':102}

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def basic_tokens(text):
 t=unicodedata.normalize('NFD',str(text).lower())
 t=''.join(c for c in t if unicodedata.category(c)!='Mn')
 return re.findall(r'[a-z0-9]+|[^\w\s]|[\w]+',t,flags=re.UNICODE)
def wordpiece(tok,vocab):
 if len(tok)>100:return ['[UNK]']
 if tok in vocab:return [tok]
 out=[];start=0
 while start<len(tok):
  end=len(tok);found=None
  while start<end:
   piece=tok[start:end] if start==0 else '##'+tok[start:end]
   if piece in vocab:found=piece;break
   end-=1
  if found is None:return ['[UNK]']
  out.append(found);start=end
 return out
def tokenize(text,vocab):
 ids=[vocab.get('[CLS]',101)]
 for token in basic_tokens(text):
  ids.extend(vocab.get(piece,vocab.get('[UNK]',100)) for piece in wordpiece(token,vocab))
  if len(ids)>=MAX_TOKENS-1:break
 ids.append(vocab.get('[SEP]',102))
 return ids[:MAX_TOKENS]
def make_batch(texts,vocab):
 seqs=[tokenize(t,vocab) for t in texts]
 width=max(len(x) for x in seqs)
 ids=np.zeros((len(seqs),width),dtype=np.int64); mask=np.zeros_like(ids); types=np.zeros_like(ids)
 for i,s in enumerate(seqs):ids[i,:len(s)]=s;mask[i,:len(s)]=1
 return {'input_ids':ids,'attention_mask':mask,'token_type_ids':types},mask

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',default='embedding_texts_pilot20.jsonl');ap.add_argument('--prefix',default='pilot20_minilm');ap.add_argument('--limit',type=int,default=0);ap.add_argument('--batch-size',type=int,default=32);ap.add_argument('--resume',action='store_true');a=ap.parse_args()
 src=ROOT/'inputs'/a.input;records=[json.loads(s) for s in src.open(encoding='utf-8') if s.strip()]
 if a.limit:records=records[:a.limit]
 n=len(records);ids=[r['gene_id_v5'] for r in records]
 if len(ids)!=len(set(ids)):raise ValueError('duplicate IDs')
 vocab={line.rstrip('\n'):i for i,line in enumerate((MODEL_DIR/'vocab.txt').open(encoding='utf-8'))}
 if vocab.get('[CLS]')!=101 or vocab.get('[SEP]')!=102:raise ValueError('unexpected BERT vocab special token IDs')
 opts=ort.SessionOptions();opts.intra_op_num_threads=8;opts.inter_op_num_threads=1;opts.execution_mode=ort.ExecutionMode.ORT_SEQUENTIAL
 model=MODEL_DIR/'onnx/model_O4.onnx';sess=ort.InferenceSession(str(model),sess_options=opts,providers=['CPUExecutionProvider'])
 inames={x.name for x in sess.get_inputs()}
 if inames!={'input_ids','attention_mask','token_type_ids'}:raise ValueError(f'unexpected model inputs {inames}')
 out=ROOT/'embeddings';base=out/a.prefix;base.parent.mkdir(parents=True,exist_ok=True)
 paths={k:Path(str(base)+f'_{k}.npy') for k in ['ids','e0','e2']};statep=Path(str(base)+'_progress.json');metap=Path(str(base)+'_metadata.json')
 ih=sha(src);mh=sha(model)
 if a.resume:
  st=json.loads(statep.read_text());
  if st['n']!=n or st['input_sha256']!=ih or st['model_sha256']!=mh:raise ValueError('resume provenance mismatch')
  done=np.asarray(st['done'],bool);idsmm=np.load(paths['ids'],mmap_mode='r+');e0=np.load(paths['e0'],mmap_mode='r+');e2=np.load(paths['e2'],mmap_mode='r+')
 else:
  if any(p.exists() for p in [*paths.values(),statep,metap]):raise FileExistsError(f'refuse overwrite {base}')
  idsmm=np.lib.format.open_memmap(paths['ids'],mode='w+',dtype='<U20',shape=(n,));idsmm[:]=ids
  e0=np.lib.format.open_memmap(paths['e0'],mode='w+',dtype=np.float32,shape=(n,384));e2=np.lib.format.open_memmap(paths['e2'],mode='w+',dtype=np.float32,shape=(n,384));done=np.zeros(n,bool)
  st={'n':n,'input_sha256':ih,'model_sha256':mh,'done':done.tolist()};statep.write_text(json.dumps(st))
 queries=['maize kernel development and seed development','maize tassel branch number; tassel branching; inflorescence branch development; branch meristem development; spikelet pair meristem']
 qfeed,qmask=make_batch(queries,vocab);qo=sess.run(['last_hidden_state'],qfeed)[0];qvec=np.stack([np.sum(x*m[:,None],axis=0)/max(1,int(m.sum())) for x,m in zip(qo,qmask)]).astype(np.float32);qvec/=np.maximum(np.linalg.norm(qvec,axis=1,keepdims=True),1e-12)
 t0=time.time();processed=0
 for start in range(0,n,a.batch_size):
  idx=list(range(start,min(start+a.batch_size,n)));idx=[i for i in idx if not done[i]]
  if not idx:continue
  texts=[];owners=[]
  for i in idx:
   texts.extend([records[i]['E0_plain_text'],records[i]['E2_structured_text']]);owners.extend([(i,'e0'),(i,'e2')])
  feats=[]
  for j in range(0,len(texts),a.batch_size*2):
   feed,mask=make_batch(texts[j:j+a.batch_size*2],vocab);hidden=sess.run(['last_hidden_state'],feed)[0]
   pooled=(hidden*mask[:,:,None]).sum(axis=1)/np.maximum(mask.sum(axis=1,keepdims=True),1)
   pooled=pooled.astype(np.float32);pooled/=np.maximum(np.linalg.norm(pooled,axis=1,keepdims=True),1e-12);feats.extend(pooled)
  for (i,key),v in zip(owners,feats):(e0 if key=='e0' else e2)[i]=v
  done[idx]=True;processed+=len(idx);e0.flush();e2.flush();idsmm.flush();st['done']=done.tolist();statep.write_text(json.dumps(st))
  if processed%256==0 or done.all():print(f'PROGRESS {int(done.sum())}/{n} elapsed_s={time.time()-t0:.1f}',flush=True)
 if not done.all():raise RuntimeError(f'{int((~done).sum())} incomplete')
 qpath=out/f'{a.prefix}_queries.npy';np.save(qpath,qvec,allow_pickle=False)
 meta={'model':'sentence-transformers/all-MiniLM-L6-v2','revision':'1110a243fdf4706b3f48f1d95db1a4f5529b4d41','parameters':22713728,'dimensions':384,'onnx_file':str(model),'onnx_sha256':mh,'tokenizer':'local WordPiece from pinned vocab.txt; lowercase+accent strip; [CLS]/[SEP]','max_tokens':MAX_TOKENS,'pooling':'attention-mask mean pooling including [CLS]/[SEP], then L2 normalization','query_prefix':'none; raw fixed queries','query_texts':queries,'input_corpus':str(src),'input_sha256':ih,'rows':n,'CPUExecutionProvider':True,'outputs':{k:{'path':str(p),'sha256':sha(p)} for k,p in paths.items()},'queries_path':str(qpath),'queries_sha256':sha(qpath),'elapsed_seconds':time.time()-t0,'limitations':'general English sentence embedding model; not crop-specific or biomedical-trained; no target-label inputs'}
 if metap.exists():raise FileExistsError(metap)
 metap.write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
 print(json.dumps({'status':'SUCCESS','rows':n,'prefix':a.prefix,'elapsed_s':round(time.time()-t0,2)},ensure_ascii=False))
if __name__=='__main__':main()

