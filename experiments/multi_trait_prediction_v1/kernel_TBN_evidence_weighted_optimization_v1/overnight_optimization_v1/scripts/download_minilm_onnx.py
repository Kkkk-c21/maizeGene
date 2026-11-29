import hashlib,json,time,urllib.request
from pathlib import Path
OUT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1\overnight_optimization_v1\models\all-MiniLM-L6-v2')
REV='1110a243fdf4706b3f48f1d95db1a4f5529b4d41'
FILES={'onnx/model_O4.onnx':'1667d7f3ba669048b13a96ee3a44456d5e42c8f44588ae8b603430e16160c485','config.json':None,'tokenizer_config.json':None,'special_tokens_map.json':None,'tokenizer.json':None,'vocab.txt':None,'1_Pooling/config.json':None,'modules.json':None,'sentence_bert_config.json':None}
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def main():
 OUT.mkdir(parents=True,exist_ok=True); records=[]
 for rel,expected in FILES.items():
  dest=OUT/rel;dest.parent.mkdir(parents=True,exist_ok=True)
  if dest.exists():raise FileExistsError(f'refuse overwrite {dest}')
  url=f'https://huggingface.co/sentence-transformers/all-MiniLM-L6-v2/resolve/{REV}/{rel}?download=true'
  part=dest.with_suffix(dest.suffix+'.part'); last=None
  for attempt in range(3):
   try:
    req=urllib.request.Request(url,headers={'User-Agent':'MaizeGene-research-audit/1.0'})
    with urllib.request.urlopen(req,timeout=120) as res,part.open('wb') as f:
     while True:
      chunk=res.read(1024*1024)
      if not chunk:break
      f.write(chunk)
    if part.stat().st_size<100:raise ValueError(f'file unexpectedly small: {part.stat().st_size}')
    digest=sha(part)
    if expected and digest!=expected:raise ValueError(f'SHA256 mismatch {digest} != {expected}')
    part.replace(dest);last=None;break
   except Exception as e:
    last=repr(e)
    if part.exists():part.unlink()
    if attempt<2:time.sleep(2**attempt)
  if last:raise RuntimeError(f'{rel} failed after 3 attempts: {last}')
  records.append({'path':str(dest),'repo':'sentence-transformers/all-MiniLM-L6-v2','revision':REV,'file':rel,'bytes':dest.stat().st_size,'sha256':digest,'expected_sha256':expected or 'not published in web metadata'})
  print('DOWNLOADED',rel,dest.stat().st_size,flush=True)
 manifest={'model_id':'sentence-transformers/all-MiniLM-L6-v2','revision':REV,'license':'Apache-2.0','reason':'small general English retrieval/sentence-similarity model; official model card reports 22.7M parameters, 384 dimensions, semantic search and S2ORC training data','files':records,'download_source':'official Hugging Face repository'}
 m=OUT/'download_manifest.json'
 if m.exists():raise FileExistsError(m)
 m.write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
 print('MANIFEST',m)
if __name__=='__main__':main()
