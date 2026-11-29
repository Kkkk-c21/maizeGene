import hashlib,json
from pathlib import Path
ROOT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1\overnight_optimization_v1\models\all-MiniLM-L6-v2')
REV='1110a243fdf4706b3f48f1d95db1a4f5529b4d41'
FILES=['onnx/model_O4.onnx','config.json','tokenizer_config.json','special_tokens_map.json','tokenizer.json','vocab.txt','1_Pooling/config.json','modules.json']
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
rec=[]
for rel in FILES:
 p=ROOT/rel
 if not p.exists() or p.stat().st_size<100:raise FileNotFoundError(f'Required downloaded file missing/invalid: {p}')
 digest=sha(p)
 if rel=='onnx/model_O4.onnx' and digest!='1667d7f3ba669048b13a96ee3a44456d5e42c8f44588ae8b603430e16160c485':raise ValueError('ONNX checksum mismatch')
 rec.append({'file':rel,'path':str(p),'bytes':p.stat().st_size,'sha256':digest})
out=ROOT/'download_manifest.json'
if out.exists():raise FileExistsError(out)
out.write_text(json.dumps({'model_id':'sentence-transformers/all-MiniLM-L6-v2','revision':REV,'license':'Apache-2.0','parameter_count':22713728,'output_dimension':384,'official_use':'sentence similarity / semantic search','download_source':'https://huggingface.co/sentence-transformers/all-MiniLM-L6-v2','optional_missing':['sentence_bert_config.json (3 attempts failed with short non-model response; stopped, not required for ONNX+mean pooling pipeline)'],'files':rec},ensure_ascii=False,indent=2),encoding='utf-8')
print('VERIFIED_FILES',len(rec),'ONNX_SHA256',rec[0]['sha256'],'MANIFEST',out)
