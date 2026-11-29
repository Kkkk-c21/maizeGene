from pathlib import Path
import csv,json
BASE=Path(r"D:\cyq\maizeGene")
ROOT=BASE/"experiments/multi_trait_prediction_v1/kernel_TBN_evidence_weighted_optimization_v1/sequential_optimization_v2"
LOW=BASE/"experiments/multi_trait_prediction_v1/kernel_development_INM_v1/inputs/edge-slimio-lowconf.txt"
HIGH=BASE/"data/raw/GSE199932/edge-slimio-highconf.txt"
KLAB=BASE/"experiments/multi_trait_prediction_v1/kernel_development_INM_v1/inputs/62kernel.txt"
TLAB=BASE/"experiments/multi_trait_prediction_v1/tassel_branch_number_INM_v1/inputs/tbn-traingene-57pos+63neg.txt"
def read_pos(p,trait):
 out=set()
 with p.open(encoding="utf-8") as f:
  for line in f:
   z=line.strip().split()
   if not z:continue
   if trait=="kernel":out.add(z[0])
   elif z[0]=="1":out.add(z[1])
 return out
def nodes(p):
 s=set()
 with p.open(encoding="utf-8",newline="") as f:
  rd=csv.DictReader(f,delimiter="\t")
  for r in rd:s.update((r.get("Source",r.get("id1","")),r.get("Target",r.get("id2",""))))
 return s
def main():
 labs={"kernel":read_pos(KLAB,"kernel"),"TBN":read_pos(TLAB,"TBN")}
 rows=[]
 for name,p in [("lowconf",LOW),("highconf",HIGH)]:
  ns=nodes(p)
  for t,pos in labs.items():
   hit=pos&ns
   rows.append({"network":name,"trait":t,"source_positive_n":len(pos),"network_node_n":len(ns),"positive_in_network_n":len(hit),"positive_absent_from_network_n":len(pos-hit),"present_ids":"|".join(sorted(hit)),"absent_ids":"|".join(sorted(pos-hit)),"status":"coverage only; no network scores calculated"})
 out=ROOT/"results/network_positive_coverage.csv"
 with out.open("w",encoding="utf-8-sig",newline="") as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 print(json.dumps({"output":str(out),"rows":rows},ensure_ascii=False))
if __name__=="__main__":main()

