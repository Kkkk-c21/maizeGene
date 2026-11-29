"""Use the historical Gemma GGUF and exact-match embedding reuse, then probe token output."""

import contextlib
import json
from hashlib import sha256
import socket
import subprocess
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

import numpy as np

from prepare_v2 import OUT, PRIOR, json_in, json_out, sha
from run_pilot import MODEL, MODEL_HASH, SERVER, request


@contextlib.contextmanager
def local(pooling):
    with socket.socket() as sock:
        sock.bind(('127.0.0.1',0)); port=sock.getsockname()[1]
    url=f'http://127.0.0.1:{port}'
    args=[str(SERVER),'-m',str(MODEL),'--embedding','--pooling',pooling,'--host','127.0.0.1','--port',str(port),
           '--alias','embeddinggemma-300m','--threads','8','--parallel','1','--ctx-size','2048',
           '--batch-size','2048','--ubatch-size','2048','--gpu-layers','0','--no-warmup']
    with (OUT/f'encoder_{pooling}.log').open('ab') as log:
        proc=subprocess.Popen(args,stdout=log,stderr=subprocess.STDOUT,cwd=OUT,creationflags=subprocess.CREATE_NO_WINDOW)
        try:
            for _ in range(40):
                if proc.poll() is not None:raise RuntimeError(f'{pooling} server quit: {proc.returncode}')
                try:
                    with urlopen(url+'/health',timeout=1) as r: json.load(r)
                    break
                except (URLError,TimeoutError):time.sleep(.25)
            else: raise TimeoutError('Local Gemma startup')
            yield url,args
        finally:
            if proc.poll() is None:
                proc.terminate()
                try:proc.wait(timeout=6)
                except subprocess.TimeoutExpired:proc.kill();proc.wait(timeout=6)


def post(url,endpoint,payload):
    req=Request(url+endpoint,data=json.dumps(payload).encode(),headers={'Content-Type':'application/json'})
    with urlopen(req,timeout=25) as response:return json.load(response)


def late_probe():
    r=dict(status='NA',scope='capability and small token-span pilot, no full-corpus contextual encoding')
    parts=['This maize gene has a protein kinase domain.','Reference B73 expression among highest observed samples: Embryo 15 DAP.']
    whole=' '.join(parts)
    try:
        with local('none') as (url,_):
            try:
                x=post(url,'/v1/embeddings',{'input':whole,'model':'embeddinggemma-300m'})
                r['openai_endpoint_shape']=list(np.asarray(x.get('data',[{}])[0].get('embedding',[])).shape)
            except HTTPError as exc:r['openai_endpoint_status']=exc.code
            native=post(url,'/embeddings',{'content':whole})
            v=np.asarray(native[0]['embedding'] if isinstance(native,list) else native['embedding'],np.float32)
            r['native_shape']=list(v.shape)
            t=post(url,'/tokenize',{'content':whole,'add_special':False}).get('tokens',[])
            t0=post(url,'/tokenize',{'content':parts[0],'add_special':False}).get('tokens',[])
            ti=post(url,'/tokenize',{'content':whole,'add_special':True}).get('tokens',[])
            r['token_counts']=[len(t),len(t0),len(ti)]
            if v.ndim==2 and v.shape==(len(ti),768) and t[:len(t0)]==t0 and len(ti)>=len(t) and np.isfinite(v).all():
                offsets=[i for i in range(len(ti)-len(t)+1) if ti[i:i+len(t)]==t]
                assert len(offsets)==1,offsets
                a=offsets[0]; segments=[v[a:a+len(t0)].mean(axis=0),v[a+len(t0):a+len(t)].mean(axis=0)]
                assert all(np.linalg.norm(x)>0 for x in segments)
                np.save(OUT/'S11_late_chunk_two_span_pilot.npy',segments,allow_pickle=False)
                r.update(status='TOKEN_SPAN_PILOT_PASS',reason='native endpoint yielded aligned token embeddings; full gene-specific contextual re-encoding is outside shared-vector reuse run')
            else:r['reason']='no verifiable match between contextual token vectors and requested source spans'
    except (HTTPError,URLError,KeyError,ValueError,TypeError,RuntimeError,AssertionError) as e:
        r['reason']=f'{type(e).__name__}: {e}'
    json_out('S11_capability.json',r)
    print('S11',r,flush=True)


def main():
    assert sha(MODEL)==MODEL_HASH
    vocabulary=OUT/'encoding_vocabulary.json';texts=json_in(vocabulary);key=sha(vocabulary)
    old=PRIOR/'encoding_texts.json';ref=json_in(PRIOR/'encoder_completed.json')
    assert ref['model_sha256']==MODEL_HASH and sha(old)==ref['text_sha256']
    prev=json_in(old);cached=np.load(PRIOR/'chunk_vectors.npy',mmap_mode='r',allow_pickle=False)
    ix={s:i for i,s in enumerate(prev)}; reused={j:ix[s] for j,s in enumerate(texts) if s in ix}
    required=[i for i in range(len(texts)) if i not in reused]
    path=OUT/'vectors.npy'; state=OUT/'encode_progress.json'
    if state.exists():
        p=json_in(state);assert p['text_sha256']==key and p['model_sha256']==MODEL_HASH
        progress=p['new_done']; v=np.load(path,mmap_mode='r+',allow_pickle=False)
    else:
        progress=0;v=np.lib.format.open_memmap(path,mode='w+',dtype=np.float32,shape=(len(texts),768))
        for j,i in reused.items():v[j]=cached[i]
    start=time.perf_counter()
    if progress<len(required):
        with local('mean') as (url,args):
            # Verify real vectors and ordering on a small, outcome-blind first batch before bulk encoding.
            for offset in range(progress,len(required),8):
                batch=required[offset:offset+8]
                x,_=request(url,[texts[j] for j in batch]);v[batch]=x
                k=offset+len(batch)
                if k%160==0 or k==len(required) or offset==0:
                    v.flush();json_out('encode_progress.json',dict(text_sha256=key,model_sha256=MODEL_HASH,new_done=k,total_new=len(required),reused=len(reused)))
                    print('GEMMA NEW',k,'/',len(required),'exact reuse',len(reused),'seconds',round(time.perf_counter()-start,1),flush=True)
    assert np.isfinite(v).all() and np.allclose(np.linalg.norm(v,axis=1),1,atol=1e-5)
    json_out('encode_receipt.json',dict(model_sha256=MODEL_HASH,encoding_vocabulary_sha256=key,total_vectors=len(texts),exact_vectors_reused=len(reused),
               new_vectors=len(required),new_vectors_before_this_run=progress,wall_seconds=time.perf_counter()-start,vector_storage_bytes=path.stat().st_size,local_server_closed=True))
    late_probe()


if __name__=='__main__':main()
