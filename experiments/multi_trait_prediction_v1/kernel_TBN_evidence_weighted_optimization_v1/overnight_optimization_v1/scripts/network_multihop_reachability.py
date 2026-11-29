from __future__ import annotations
import csv, gzip, json, time, traceback
from collections import defaultdict, deque
from pathlib import Path
import pandas as pd

ROOT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1')
OUT=ROOT/'overnight_optimization_v1'
NET=ROOT.parent/'kernel_development_INM_v1'/'inputs'/'GSE199932_edge-slimio-lowconf.txt.gz'
MAP=ROOT/'execution_20261127_v1'/'rankings'/'common_gene_identity_order.csv'
SPLITS=ROOT/'execution_20261127_v1'/'config'/'historical_splits_unchanged.json'
DEST=OUT/'results'/'network_multihop_reachability.csv'
LOG=OUT/'logs'/'network_multihop_reachability.log'

def main():
 t0=time.time(); print(f'network={NET} bytes={NET.stat().st_size}',flush=True)
 mapping=pd.read_csv(MAP,dtype=str).drop_duplicates('gene_id_original').set_index('gene_id_original')['gene_id_v5'].to_dict()
 splits=json.loads(SPLITS.read_text(encoding='utf-8'))
 adj=defaultdict(set); edge_count=0; self_loops=0
 with gzip.open(NET,'rt',encoding='utf-8',newline='') as f:
  rd=csv.reader(f,delimiter='\t'); header=next(rd)
  print('header='+repr(header),flush=True)
  for row in rd:
   if len(row)<2: continue
   a,b=row[0].strip(),row[1].strip()
   if not a or not b: continue
   if a==b: self_loops+=1; continue
   if b not in adj[a]: adj[a].add(b); adj[b].add(a); edge_count+=1
 print(f'nodes={len(adj)} undirected_edges={edge_count} self_loops={self_loops} loading_s={time.time()-t0:.1f}',flush=True)
 records=[]
 for i,sp in enumerate(splits):
  train=[g for g in sp['train_original_ids'] if g in adj]
  tests=sp['test_original_ids']; targets={g for g in tests if g in adj}
  found={}; q=deque()
  for s in dict.fromkeys(train): found[s]=0; q.append(s)
  while q and len(found.keys() & targets)<len(targets):
   u=q.popleft(); d=found[u]+1
   for v in adj[u]:
    if v not in found:
     found[v]=d; q.append(v)
  for v4 in tests:
   dist=found.get(v4)
   records.append({'trait':sp['trait'],'repeat':sp['repeat'],'gene_id_original':v4,'gene_id_v5':mapping.get(v4,''),'is_strictly_mapped':v4 in mapping,'network_node':v4 in adj,'train_seed_count_in_network':len(set(train)),'direct_train_neighbors':sum(1 for s in set(train) if s in adj.get(v4,set())) if v4 in adj else 0,'reachable_from_train':dist is not None,'shortest_hops_to_train':dist if dist is not None else ''})
  if (i+1)%20==0: print(f'folds={i+1}/{len(splits)}',flush=True)
 df=pd.DataFrame(records); df.to_csv(DEST,index=False,encoding='utf-8-sig')
 summary=df.groupby('trait').agg(test_records=('gene_id_original','size'),mapped=('is_strictly_mapped','sum'),network_nodes=('network_node','sum'),reachable=('reachable_from_train','sum'),directly_connected=('direct_train_neighbors',lambda x:int((x>0).sum()))).reset_index()
 print(summary.to_string(index=False)); print(f'output={DEST} rows={len(df)} seconds={time.time()-t0:.1f}',flush=True)

if __name__=='__main__':
 try: main()
 except Exception:
  traceback.print_exc(); raise

