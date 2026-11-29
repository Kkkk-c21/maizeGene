from __future__ import annotations
import json,hashlib,traceback
from pathlib import Path
import numpy as np,onnxruntime as ort
from encode_minilm_onnx import make_batch,MODEL_DIR
BASE=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1')
ROOT=BASE/'sequential_optimization_v2'; PROTOCOL=BASE/'ranking_optimization_v1'/'config'/'predeclared_protocol.json'
def main():
 protocol=json.loads(PROTOCOL.read_text(encoding='utf-8')); qmap={'kernel':['maize kernel development and seed development']+protocol['queries']['kernel'],'TBN':['maize tassel branch number']+protocol['queries']['TBN']}
 names=[]; texts=[]
 for trait,qs in qmap.items():
  for i,q in enumerate(qs):names.append(f'{trait}_{"direct" if i==0 else "mechanism_"+str(i)}');texts.append(q)
 vocab={line.rstrip('\n'):i for i,line in enumerate((MODEL_DIR/'vocab.txt').open(encoding='utf-8'))}
 opts=ort.SessionOptions();opts.intra_op_num_threads=8;opts.inter_op_num_threads=1;opts.execution_mode=ort.ExecutionMode.ORT_SEQUENTIAL
 sess=ort.InferenceSession(str(MODEL_DIR/'onnx/model_O4.onnx'),sess_options=opts,providers=['CPUExecutionProvider'])
 feed,mask=make_batch(texts,vocab);h=sess.run(['last_hidden_state'],feed)[0];x=(h*mask[:,:,None]).sum(axis=1)/np.maximum(mask.sum(axis=1,keepdims=True),1);x=x.astype(np.float32);x/=np.maximum(np.linalg.norm(x,axis=1,keepdims=True),1e-12)
 out=ROOT/'embeddings'/'retrieval_queries_minilm.npy';np.save(out,x,allow_pickle=False)
 meta={'model':'sentence-transformers/all-MiniLM-L6-v2','revision':'1110a243fdf4706b3f48f1d95db1a4f5529b4d41','query_names':names,'queries':texts,'origin':'fixed direct queries plus frozen ranking_optimization_v1 mechanism protocol','shape':list(x.shape),'sha256':hashlib.sha256(x.tobytes()).hexdigest(),'no positive gene names or per-test feature terms':True}
 (ROOT/'audit'/'retrieval_queries_minilm.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps({'n':len(texts),'shape':list(x.shape),'names':names},ensure_ascii=False))
if __name__=='__main__':
 try:main()
 except Exception:traceback.print_exc();raise
