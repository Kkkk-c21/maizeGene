"""Encode distinct masked chunks and only the four newly needed phenotype queries."""

import json
from hashlib import sha256
import socket
import subprocess
import time
from urllib.error import HTTPError, URLError
from urllib.request import urlopen

import numpy as np

from build_cards import OUT, PHENOTYPE_QUERIES, old, sha, write_json
from run_pilot import MODEL, MODEL_HASH, SERVER, request


def encode():
    text_bytes=(OUT/'encoding_texts.json').read_bytes();texts=json.loads(text_bytes)
    key=sha256(text_bytes).hexdigest()
    assert texts==sorted(set(texts)) and all(0<len(t)<=1100 for t in texts)
    assert sha(MODEL)==MODEL_HASH
    cache=OUT/'chunk_vectors.npy'; checkpoint=OUT/'encoder_progress.json'
    done=0
    if checkpoint.exists():
        meta=json.loads(checkpoint.read_text(encoding='utf-8')); assert meta['text_sha256']==key and meta['model_sha256']==MODEL_HASH
        done=meta['done']; vectors=np.load(cache,mmap_mode='r+',allow_pickle=False)
        assert vectors.shape==(len(texts),768) and np.isfinite(vectors[:done]).all()
    else:
        vectors=np.lib.format.open_memmap(cache,mode='w+',dtype=np.float32,shape=(len(texts),768))
    queries={k:np.load(f,allow_pickle=False).reshape(768) for k,f in old.QUERIES.items()}
    if done==len(texts) and (OUT/'query_vectors.npz').exists():
        print('Verified complete matching encoding cache',done,flush=True); return
    with socket.socket() as sock:
        sock.bind(('127.0.0.1',0)); port=sock.getsockname()[1]
    url=f'http://127.0.0.1:{port}'
    command=[str(SERVER),'-m',str(MODEL),'--embedding','--pooling','mean','--host','127.0.0.1','--port',str(port),
             '--alias','embeddinggemma-300m','--threads','8','--parallel','1','--ctx-size','2048',
             '--batch-size','2048','--ubatch-size','2048','--gpu-layers','0','--no-warmup']
    write_json('encoder_invocation.json',dict(model_sha256=MODEL_HASH,args=command,text_sha256=key,texts=len(texts)))
    started=time.perf_counter();start_count=done
    with (OUT/'encoder_stdout.log').open('ab') as so,(OUT/'encoder_stderr.log').open('ab') as se:
        proc=subprocess.Popen(command,stdout=so,stderr=se,cwd=OUT,creationflags=subprocess.CREATE_NO_WINDOW)
        try:
            for _ in range(30):
                if proc.poll() is not None: raise RuntimeError(f'Encoder exited {proc.returncode}; see encoder_stderr.log')
                try:
                    with urlopen(url+'/health',timeout=1) as reply: json.load(reply)
                    break
                except (URLError,TimeoutError): time.sleep(.5)
            else: raise TimeoutError('Local model did not become ready')
            new=list(PHENOTYPE_QUERIES.items()); q,_=request(url,[text for _,text in new]);queries.update({trait:x for (trait,_),x in zip(new,q)})
            np.savez_compressed(OUT/'query_vectors.npz',**queries)
            for offset in range(done,len(texts),8):
                batch=texts[offset:offset+8]
                try: x,_=request(url,batch)
                except HTTPError as exc:
                    raise RuntimeError(f'Embedding batch {offset}: {exc.code} {exc.read(1500).decode(errors="replace")}') from exc
                vectors[offset:offset+len(batch)]=x
                done=offset+len(batch)
                if done % 128 == 0 or done==len(texts):
                    vectors.flush()
                    write_json('encoder_progress.json',dict(text_sha256=key,model_sha256=MODEL_HASH,done=done,total=len(texts)))
                    print('ENCODED',done,'/',len(texts),'elapsed seconds',round(time.perf_counter()-started,1),flush=True)
        finally:
            if proc.poll() is None:
                proc.terminate()
                try: proc.wait(timeout=8)
                except subprocess.TimeoutExpired: proc.kill();proc.wait(timeout=8)
    assert done==len(texts) and np.isfinite(vectors).all() and np.allclose(np.linalg.norm(vectors,axis=1),1,atol=1e-5)
    write_json('encoder_completed.json',dict(model_sha256=MODEL_HASH,text_sha256=key,encodings=done,
        new_queries=len(new),cached_queries=len(old.QUERIES),resumed_at=start_count,wall_seconds=time.perf_counter()-started,server_stopped=proc.poll() is not None))


if __name__=='__main__':
    encode()
