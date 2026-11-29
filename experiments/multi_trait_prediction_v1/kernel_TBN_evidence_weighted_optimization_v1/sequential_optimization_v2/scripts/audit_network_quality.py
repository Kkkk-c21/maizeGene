from pathlib import Path
import csv,json,hashlib,math
BASE=Path(r"D:\cyq\maizeGene")
ROOT=BASE/"experiments/multi_trait_prediction_v1/kernel_TBN_evidence_weighted_optimization_v1/sequential_optimization_v2"
K=BASE/"experiments/multi_trait_prediction_v1/kernel_development_INM_v1"
T=BASE/"experiments/multi_trait_prediction_v1/tassel_branch_number_INM_v1"
LOW=K/"inputs/edge-slimio-lowconf.txt"
HIGH=BASE/"data/raw/GSE199932/edge-slimio-highconf.txt"
SD=T/"inputs/sd-slimiolow-57tbnposgenes.txt"
METRICS=K/"reproduction_20261125_v1/reproduction_metrics.json"
def sha(p):
 h=hashlib.sha256()
 with p.open("rb") as f:
  for b in iter(lambda:f.read(4*1024*1024),b""):h.update(b)
 return h.hexdigest()
def edge_stats(p):
 n=loops=neg=0;nodes=set();mins=math.inf;maxs=-math.inf;na={};header=None
 with p.open(encoding="utf-8",newline="") as f:
  rd=csv.DictReader(f,delimiter="\t");header=rd.fieldnames
  for r in rd:
   n+=1;u=r.get("Source",r.get("id1",""));v=r.get("Target",r.get("id2",""))
   nodes.update((u,v))
   loops+=int(u==v)
   for col in ["chia-pet","trans","ribo","ppi"]:
    x=r.get(col,"na")
    if x.lower() in {"na","","nan"}:na[col]=na.get(col,0)+1
   try:
    w=float(r.get("Weight",r.get("TotalWeight-sum","nan")))
    if math.isfinite(w):mins=min(mins,w);maxs=max(maxs,w)
    if w<0:neg+=1
   except Exception:pass
 return {"file":str(p),"file_size_bytes":p.stat().st_size,"sha256":sha(p),"header":"|".join(header or []),"edge_records":n,"unique_endpoint_IDs":len(nodes),"self_loops":loops,"negative_total_weight_rows":neg,"weight_min":mins if math.isfinite(mins) else None,"weight_max":maxs if math.isfinite(maxs) else None,"layer_na_counts":json.dumps(na,sort_keys=True),"duplicate_undirected_rows":"see_existing_lowconf_audit" if p==LOW else "not_recomputed"}
def main():
 rows=[]
 old=json.loads(METRICS.read_text(encoding="utf-8"))
 for p,conf in [(LOW,"lowconf (used for kernel N and TBN binary graph)"),(HIGH,"highconf (available, not used in existing kernel/TBN scores)")]:
  d=edge_stats(p);d.update({"network_role":conf,"edge_weight_interpretation":"raw integrated TotalWeight; not calibrated transition probability","evaluation_status":"no new holdout comparison in this audit"})
  if p==LOW:
   m=old["network"];d.update({"unique_undirected_edges":m["unique_undirected_edges"],"duplicate_undirected_rows":m["duplicate_undirected_rows"],"conflicting_duplicate_weights":m["conflicting_duplicate_weights"],"nodes_existing_audit":m["nodes"],"self_loops_existing_audit":m["self_loops"]})
  rows.append(d)
 # SD table is a distance-to-57-reference matrix derived from the lowconf unweighted graph, not a separate weighted network.
 hist={}; rowcount=0; rowids=set(); seeds=0; h=None
 with SD.open(encoding="utf-8",newline="") as f:
  rd=csv.reader(f,delimiter="\t");h=next(rd)
  for row in rd:
   rowcount+=1;rowids.add(row[0])
   if len(row)!=len(h):raise ValueError(f"SD column mismatch at row {rowcount}")
   for x in row[1:]:
    v=int(x);hist[v]=hist.get(v,0)+1
 seedcols=len(h)-1
 rows.append({"network_role":"TBN author SD distance matrix (derived from lowconf binary graph)","file":str(SD),"file_size_bytes":SD.stat().st_size,"sha256":sha(SD),"header":f"rows={rowcount};distance_columns={seedcols};source_nodes={len(rowids)}","edge_records":None,"unique_endpoint_IDs":len(rowids),"self_loops":None,"negative_total_weight_rows":None,"weight_min":None,"weight_max":None,"layer_na_counts":json.dumps({str(k):v for k,v in sorted(hist.items())}),"duplicate_undirected_rows":"not_applicable_distance_matrix","unique_undirected_edges":None,"conflicting_duplicate_weights":None,"nodes_existing_audit":30966,"self_loops_existing_audit":None,"edge_weight_interpretation":"unweighted shortest path distances to 57 positive references; score uses distance=1 + 0.01*distance=2; not edge probabilities","evaluation_status":"existing author SD reproduction and 100-round evaluation reused; no rerun"})
 out=ROOT/"results/network_signal_quality_comparison.csv"
 with out.open("w",encoding="utf-8-sig",newline="") as f:
  cols=sorted({k for r in rows for k in r});w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(rows)
 print(json.dumps({"output":str(out),"lowconf":rows[0],"highconf":rows[1],"tbn_distance_summary":rows[2]},ensure_ascii=False))
if __name__=="__main__":main()

