"""Exact-cache reuse and contextual token encoding with per-batch checkpoints."""
import json,sys,time
from pathlib import Path
import numpy as np
O=Path(__file__).resolve().parent;V=O.parent/'rag_multitrait_optimization_v2'
sys.path.insert(0,str(V))
import encode_v2 as engine
from prepare_v2 import sha,json_in
engine.OUT=O
def js(name,x):(O/name).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def contexts():
 rows=[json.loads(l) for l in (V/'gene_chunk_recipes.jsonl').open(encoding='utf-8')]
 extra=json_in(O/'admitted_GO_texts.json');folds=json_in(V/'frozen_protocol_folds.json')
 result=set()
 for r in rows:
  for mask in {False}|{f['mask_expr'] for f in folds}:
   atoms=tuple(x['text'] for x in r['strict'] if not(mask and x['source']=='expression'))
   if r['gene'] in extra:atoms+=(extra[r['gene']]['text'],)
   if atoms:result.add(atoms)
 return sorted(result)
def main():
 start=time.perf_counter();assert sha(engine.MODEL)==engine.MODEL_HASH
 cs=contexts();js('context_texts.json',cs);key=sha(O/'context_texts.json')
 prior={tuple(x):i for i,x in enumerate(json_in(V/'S11_contexts.json'))}
 reused={i:prior[tuple(c)] for i,c in enumerate(cs) if tuple(c) in prior};needed=[i for i in range(len(cs)) if i not in reused]
 old=np.load(V/'S11_context_vectors.npy',mmap_mode='r');state=O/'context_checkpoint.json'
 if state.exists():
  ck=json_in(state);assert ck['text_sha256']==key and ck['model_sha256']==engine.MODEL_HASH
  v=np.load(O/'context_vectors.npy',mmap_mode='r+');done=ck['done']
 else:
  v=np.lib.format.open_memmap(O/'context_vectors.npy',mode='w+',dtype=np.float32,shape=(len(cs),768))
  for i,j in reused.items():v[i]=old[j]
  done=0
 js('context_plan.json',dict(contexts=len(cs),exact_reuse=len(reused),new=len(needed),seconds_estimate=len(needed)*.2))
 print('CONTEXT_PLAN',len(cs),'new',len(needed),'reuse',len(reused),flush=True)
 with engine.local('none') as (url,args):
  token_cache={}
  def tokens(s):
   if s not in token_cache:token_cache[s]=engine.post(url,'/tokenize',dict(content=s,add_special=False))['tokens']
   return token_cache[s]
  def plan(c):
   text=' '.join(c);whole=engine.post(url,'/tokenize',dict(content=text,add_special=True))['tokens']
   parts=[tokens((' ' if i else '')+s) for i,s in enumerate(c)];flat=sum(parts,[])
   off=[i for i in range(len(whole)-len(flat)+1) if whole[i:i+len(flat)]==flat]
   assert len(off)==1,(text,'token boundary discrepancy')
   assert len(whole)<2048
   return whole,np.r_[off[0],off[0]+np.cumsum([len(t) for t in parts])]
  for offset in range(done,len(needed),6):
   ix=needed[offset:offset+6];plans=[plan(cs[i]) for i in ix]
   response=sorted(engine.post(url,'/embeddings',dict(content=[p[0] for p in plans])),key=lambda x:x['index'])
   assert [r['index'] for r in response]==list(range(len(plans)))
   for i,r,(tok,spans) in zip(ix,response,plans):
    a=np.asarray(r['embedding'],np.float32);assert a.shape==(len(tok),768) and np.isfinite(a).all()
    a=np.stack([a[lo:hi].mean(axis=0) for lo,hi in zip(spans[:-1],spans[1:])]);n=np.linalg.norm(a,axis=1)
    assert (n>0).all();v[i]=(a/n[:,None]).mean(axis=0)
   n=offset+len(ix)
   if offset==done or (offset-done)%120==0 or n==len(needed):
    v.flush();js('context_checkpoint.json',dict(done=n,total=len(needed),text_sha256=key,model_sha256=engine.MODEL_HASH))
    print('LATE_CONTEXTS',n,'/',len(needed),'seconds',round(time.perf_counter()-start,1),flush=True)
 assert np.isfinite(v).all() and (np.linalg.norm(v,axis=1)>0).all()
 texts=sorted({x['relation_text'] for x in json_in(O/'admitted_GO_texts.json').values()})
 js('new_semantic_texts.json',texts)
 oldtexts=json_in(V/'encoding_vocabulary.json');oi={s:i for i,s in enumerate(oldtexts)}
 cached=np.load(V/'vectors.npy',mmap_mode='r');z=np.empty((len(texts),768),np.float32)
 todo=[]
 for i,s in enumerate(texts):
  if s in oi:z[i]=cached[oi[s]]
  else:todo.append(i)
 with engine.local('mean') as (url,args):
  for off in range(0,len(todo),8):
   ix=todo[off:off+8];emb,_=engine.request(url,[texts[i] for i in ix]);z[ix]=emb
 assert np.isfinite(z).all() and np.allclose(np.linalg.norm(z,axis=1),1,atol=1e-5)
 np.save(O/'semantic_vectors.npy',z,allow_pickle=False)
 js('encoding_receipt.json',dict(status='PASS',model_sha256=engine.MODEL_HASH,contexts=len(cs),new_contexts=len(needed),reused_contexts=len(reused),semantic_texts=len(texts),new_semantic_vectors=len(todo),seconds=time.perf_counter()-start,token_alignment='exact token sequence assertion for every source span',context_vectors_sha256=sha(O/'context_vectors.npy')))
if __name__=='__main__':main()
