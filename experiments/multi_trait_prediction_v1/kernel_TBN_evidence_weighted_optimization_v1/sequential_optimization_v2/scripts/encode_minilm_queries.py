from __future__ import annotations
import hashlib, json, traceback
from pathlib import Path
import numpy as np
import onnxruntime as ort
from encode_minilm_onnx import basic_tokens, wordpiece, make_batch, MODEL_DIR

ROOT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1\sequential_optimization_v2')
QUERIES=['maize kernel development and seed development','maize tassel branch number']

def main():
 vocab={line.rstrip('\n'):i for i,line in enumerate((MODEL_DIR/'vocab.txt').open(encoding='utf-8'))}
 opts=ort.SessionOptions();opts.intra_op_num_threads=8;opts.inter_op_num_threads=1;opts.execution_mode=ort.ExecutionMode.ORT_SEQUENTIAL
 sess=ort.InferenceSession(str(MODEL_DIR/'onnx/model_O4.onnx'),sess_options=opts,providers=['CPUExecutionProvider'])
 feed,mask=make_batch(QUERIES,vocab);hidden=sess.run(['last_hidden_state'],feed)[0]
 vec=(hidden*mask[:,:,None]).sum(axis=1)/np.maximum(mask.sum(axis=1,keepdims=True),1)
 vec=vec.astype(np.float32);vec/=np.maximum(np.linalg.norm(vec,axis=1,keepdims=True),1e-12)
 out=ROOT/'embeddings'/'minilm_direct_trait_queries.npy'
 if out.exists():raise FileExistsError(out)
 np.save(out,vec,allow_pickle=False)
 meta={'model':'sentence-transformers/all-MiniLM-L6-v2','revision':'1110a243fdf4706b3f48f1d95db1a4f5529b4d41','query_texts':QUERIES,'query_prefix':'none; raw direct-trait queries','shape':list(vec.shape),'sha256':hashlib.sha256(vec.tobytes()).hexdigest(),'vector_file':str(out),'pooling':'attention-mask mean including CLS/SEP, then L2 normalization','candidate_texts':'same E0 and E2 corpora; no labels in text'}
 (ROOT/'audit'/'minilm_direct_trait_queries.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
 print(json.dumps({'shape':list(vec.shape),'queries':QUERIES,'vectors_sha256':meta['sha256']},ensure_ascii=False))
if __name__=='__main__':
 try: main()
 except Exception: traceback.print_exc(); raise
