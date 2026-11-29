from pathlib import Path
import csv, json, hashlib
import pandas as pd

BASE=Path(r"D:\cyq\maizeGene")
ROOT=BASE/"experiments/multi_trait_prediction_v1/kernel_TBN_evidence_weighted_optimization_v1/sequential_optimization_v2"
REVIEW=BASE/"experiments/rag_gene_ranking_v1/evidence_enrichment_v2/evidence/literature_links_review_state.csv"
TABLES=BASE/"experiments/multi_trait_prediction_v1/kernel_TBN_evidence_weighted_optimization_v1/tables"
CORPUS=ROOT/"inputs/embedding_texts_common25289_eval_scope.jsonl"
CURATED=BASE/"backend/gene_literature_curated.json"
PAPERS=BASE/"maize_literature/01_数据/01_原始数据/maize_papers.csv"

def sha(p):
 h=hashlib.sha256()
 with p.open("rb") as f:
  for b in iter(lambda:f.read(4*1024*1024),b""):h.update(b)
 return h.hexdigest()
def main():
 rows=[]
 d=pd.read_csv(REVIEW,keep_default_na=False)
 for status,g in d.groupby("review_status",dropna=False):
  rows.append({"resource":"review_state_gene_paper_links","stratum":status,"records":len(g),"unique_gene_v5":g.gene_id_v5.nunique(),"unique_publications":g.source_record_key.nunique(),"verified_functional_records":int((g.reviewed_functional_association.astype(str).str.lower()=="true").sum()),"verified_experimental_records":int((g.reviewed_experimental_validation.astype(str).str.lower()=="true").sum()),"usable_for_universal_candidate_ranking":"no; mostly unreviewed mention matches"})
 for trait in ["kernel","TBN"]:
  p=TABLES/f"{trait}_automatic_gene_mentions_pending.csv"
  x=pd.read_csv(p,keep_default_na=False)
  rows.append({"resource":f"{trait}_trait_automatic_mentions_pending","stratum":"pending_primary_review","records":len(x),"unique_gene_v5":x.gene_id_v5.nunique(),"unique_publications":x.publication_key.nunique(),"verified_functional_records":int((x.primary_function_reviewed.astype(str).str.lower()=="true").sum()),"verified_experimental_records":int((x.experimental_method.astype(str).str.lower().isin(["mutant","overexpression","crispr","complementation","gene_editing"])).sum()),"usable_for_universal_candidate_ranking":"no; pending automated matches, not functional labels"})
 recs=[json.loads(s) for s in CORPUS.open(encoding="utf-8") if s.strip()]
 for field in ["symbol","aliases","function_description","GO","domain","expression"]:
  covered=sum(bool(r.get("coverage",{}).get(field,False)) for r in recs)
  rows.append({"resource":"corrected_common_candidate_text_corpus","stratum":field,"records":len(recs),"unique_gene_v5":covered,"unique_publications":0,"verified_functional_records":0,"verified_experimental_records":0,"usable_for_universal_candidate_ranking":"no literature-specific field; candidate text only contains listed annotations"})
 if CURATED.exists():
  try:
   cur=json.loads(CURATED.read_text(encoding="utf-8"))
   verified=sum(len(v.get("verified_evidence",[])) for v in cur.values()) if isinstance(cur,dict) else 0
   rows.append({"resource":"backend_gene_literature_curated","stratum":"local_curated_mapping","records":verified,"unique_gene_v5":len(cur) if isinstance(cur,dict) else 0,"unique_publications":0,"verified_functional_records":verified,"verified_experimental_records":0,"usable_for_universal_candidate_ranking":"no; only a tiny curated gene subset is present"})
  except Exception as e:
   rows.append({"resource":"backend_gene_literature_curated","stratum":"parse_error","records":0,"unique_gene_v5":0,"unique_publications":0,"verified_functional_records":0,"verified_experimental_records":0,"usable_for_universal_candidate_ranking":f"parse failed: {e}"})
 if PAPERS.exists():
  rows.append({"resource":"EuropePMC_maize_papers_raw_collection","stratum":"raw_literature_corpus","records":"not recounted in this audit","unique_gene_v5":0,"unique_publications":"large raw collection; lacks verified gene-to-function mapping in this task","verified_functional_records":0,"verified_experimental_records":0,"usable_for_universal_candidate_ranking":"no; collection presence alone is not all-candidate evidence"})
 out=ROOT/"results/literature_evidence_coverage.csv";out.parent.mkdir(parents=True,exist_ok=True)
 with out.open("w",encoding="utf-8-sig",newline="") as f:
  w=csv.DictWriter(f,fieldnames=["resource","stratum","records","unique_gene_v5","unique_publications","verified_functional_records","verified_experimental_records","usable_for_universal_candidate_ranking"]);w.writeheader();w.writerows(rows)
 audit={"output":str(out),"input_hashes":{str(p):sha(p) for p in [REVIEW,CORPUS,CURATED,PAPERS] if p.exists()},"review_rows":len(d),"review_unique_genes":int(d.gene_id_v5.nunique()),"candidate_corpus_genes":len(recs),"literature_feature_available_in_corpus":False}
 (ROOT/"audit/literature_evidence_coverage_audit.json").write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding="utf-8")
 print(json.dumps({"rows":rows,"audit":audit},ensure_ascii=False))
if __name__=="__main__":main()

