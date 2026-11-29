"""Freeze literal V2 evidence and historical parent inputs for model-only contrasts."""
import json,sys
from pathlib import Path
O=Path(__file__).resolve().parent;V=O.parent/'rag_multitrait_optimization_v2'
sys.path.insert(0,str(V))
from prepare_v2 import old,arms,read,sha,json_in
def js(n,x):(O/n).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def main():
 genes=(old.EMB/'maize_gene_ids.txt').read_text(encoding='utf-8-sig').splitlines()
 folds=json_in(V/'frozen_protocol_folds.json');assert len(genes)==44303 and len(folds)==174
 texts=set()
 for line in (V/'gene_chunk_recipes.jsonl').open(encoding='utf-8'):
  r=json.loads(line)
  for condition in ('strict','full'):
   for t,s in arms(r,condition)['S7']:
    if t!='@LEGACY':texts.add(t)
  for atom in r['strict']:texts.add(atom['text'])
 for t,qs in json_in(V/'query_provenance.json')['queries'].items():
  if 'Q0' in qs:texts.update(qs['Q0'])
 js('encoding_texts.json',sorted(texts))
 parents=O/'parent_cards.jsonl'
 if not parents.exists():
  with parents.open('w',encoding='utf-8') as f:
   for i,doc in enumerate(old.existing_documents(old.INDEX)):
    assert doc['geneId']==genes[i]
    f.write(json.dumps(dict(gene_id_v5=doc['geneId'],text=doc['text']),ensure_ascii=False)+'\n')
 js('gene_order.json',genes);js('context_texts.json',json_in(V/'S11_contexts.json'))
 js('protocol.json',dict(models={'M0':'EmbeddingGemma-300m unchanged GGUF','M1':'recobo/agri-sentence-transformer','M2':'FremyCompany/BioLORD-2023'},
  folds=str(V/'frozen_protocol_folds.json'),fold_count=174,traits=76,query='V2 Q0 literal strings',
  evidence='V2 exact E0/E6; V4 E1 not included',pooling='S7 mean; S11 normalized mean hidden-state span then mean spans',
  network='V2 INM-N and TBN-SD unchanged',RRF=dict(k=60,weights=[.5,.5]),candidate_order_sha256=sha(O/'gene_order.json'),
  parent_input=str(parents),E6_comparability='Native model input truncation recorded. Exact original S0 parent slicing unavailable, so E6 model-only attribution is limited; strict E0 is the primary controlled contrast.',
  parent_native_pooling='native configured sentence-transformer pooling + L2; retains exact parent text; no inferred historical chunk boundaries',
  safety='no training or negative-label assumptions',late_alignment='real contextual hidden states with verified fast-tokenizer offsets; NA if unavailable'))
 paths=[V/n for n in ('gene_chunk_recipes.jsonl','frozen_protocol_folds.json','query_provenance.json','per_fold_metrics.csv','positive_rank_bounds.csv',
   'encoding_vocabulary.json','vectors.npy','S11_contexts.json','S11_context_vectors.npy','verification_score_samples.npz','verification_samples.json')]
 paths+=[old.INDEX,old.EMB/'maize_gene_emb.npy',old.COMMON]
 js('input_manifest.json',[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in paths])
 print('PREPARED',len(genes),'genes',len(texts),'deduplicated fragments/queries',len(json_in(V/'S11_contexts.json')),'late contexts',flush=True)
if __name__=='__main__':main()
