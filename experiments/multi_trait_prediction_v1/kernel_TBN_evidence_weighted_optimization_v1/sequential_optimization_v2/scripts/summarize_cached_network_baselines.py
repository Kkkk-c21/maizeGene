from pathlib import Path
import json,csv,hashlib
import numpy as np
from scipy.stats import rankdata
BASE=Path(r"D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1")
ROOT=BASE/"sequential_optimization_v2";RUN=BASE/"execution_20261127_v1"
def wr(p,rows,fields):
 with p.open("w",encoding="utf-8-sig",newline="") as f:
  w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def main():
 ids=[json.loads(s)["gene_id_v5"] for s in (ROOT/"inputs/embedding_texts_common25289_eval_scope.jsonl").open(encoding="utf-8") if s.strip()]
 ix={g:i for i,g in enumerate(ids)};splits=json.loads((RUN/"config/historical_splits_unchanged.json").read_text(encoding="utf-8"));rows=[]
 for sp in splits:
  trait=sp["trait"];rep=int(sp["repeat"]);f=RUN/"rankings"/f"{trait}_{rep:03d}_complete_common_scores.npz";z=np.load(f,allow_pickle=False)
  cand=np.asarray(z["candidate_common_indices"],int);cids=[ids[i] for i in cand];tests=[g for g in sp["test_v5"] if g in ix]
  if len(tests)!=len(sp["test_v5"]) or not set(tests)<=set(cids):raise ValueError(f"test candidate discrepancy {trait}/{rep}")
  train={g for g in sp["train_v5"] if g in ix}
  if train.intersection(cids):raise ValueError(f"training leakage {trait}/{rep}")
  y=np.isin(cand,[ix[g] for g in tests])
  for key,name in [("M1U_diagnostic_INM","INM_M1U_cached"),("M1U_diagnostic_Fusion","Fusion_RRF_M1U_cached")]:
   s=np.asarray(z[key],dtype=float);lo=rankdata(-s,method="min");hi=rankdata(-s,method="max");tie=hi-lo+1
   for k in [50,100,500,1000]:
    p=np.clip((k-lo[y]+1)/tie[y],0,1)
    rows.append({"trait":trait,"repeat":rep,"method":name,"K":k,"Recall":float(p.mean()),"candidate_n":len(cand),"test_positive_n":int(y.sum()),"scored_positive_n":int(y.sum()),"source_cache_key":key,"tie_rule":"expected random selection within boundary score tie"})
 out=ROOT/"results"/"cached_network_methods_per_round.csv"
 wr(out,rows,["trait","repeat","method","K","Recall","candidate_n","test_positive_n","scored_positive_n","source_cache_key","tie_rule"])
 summary=[]
 for t in ["kernel","TBN"]:
  for m in sorted({r["method"] for r in rows if r["trait"]==t}):
   for k in [50,100,500,1000]:
    x=np.array([r["Recall"] for r in rows if r["trait"]==t and r["method"]==m and r["K"]==k],float)
    summary.append({"trait":t,"method":m,"K":k,"rounds":len(x),"mean_recall":x.mean(),"sd_recall":x.std(ddof=1)})
 wr(ROOT/"results"/"cached_network_methods_comparison.csv",summary,["trait","method","K","rounds","mean_recall","sd_recall"])
 print(json.dumps({"per_round_rows":len(rows),"summary":summary},ensure_ascii=False))
if __name__=="__main__":main()

