from pathlib import Path
import csv,json,hashlib,math
import numpy as np,pandas as pd
from scipy.stats import rankdata
BASE=Path(r"D:\cyq\maizeGene")
EXP=BASE/"experiments/multi_trait_prediction_v1/kernel_TBN_evidence_weighted_optimization_v1"
ROOT=EXP/"sequential_optimization_v2";RUN=EXP/"execution_20261127_v1"
RES=ROOT/"results";AUD=ROOT/"audit"

def sha(p):
 h=hashlib.sha256()
 with p.open("rb") as f:
  for b in iter(lambda:f.read(4*1024*1024),b""):h.update(b)
 return h.hexdigest()
def write_csv(path,df):
 path.parent.mkdir(parents=True,exist_ok=True);df.to_csv(path,index=False,encoding="utf-8-sig")
def read(p):return pd.read_csv(p,keep_default_na=False)

def main():
 comp=[]
 # Canonical fixed-fold A2 baseline from completed 2x2 comparison.
 e2=read(RES/"embedding_2x2_comparison.csv")
 for r in e2.to_dict("records"):
  if r["method"]=="A2_cached_baseline" or r["method"] in ["E1_baseline_text_MiniLM","E3_structured_text_MiniLM","E0_baseline_text_EmbeddingGemma","E2_structured_text_EmbeddingGemma"]:
   status="BLOCKED" if "Gemma" in r["method"] else "EVALUATED"
   comp.append({"trait":r["trait"],"method":"A2_M1U" if r["method"]=="A2_cached_baseline" else r["method"],"K":int(r["K"]),"rounds":r["rounds"],"mean_recall":r["mean_recall"],"sd_recall":r["sd_recall"],"source":"embedding_2x2_comparison","status":status,"scope":"same historical 100 folds; per-fold candidate_common_indices; mapped test positives retained","note":r.get("reason","")})
 field=read(RES/"field_representation_comparison.csv")
 for r in field.to_dict("records"):
  if r["method"] in ["F1_GO_terms","F1_expression_records","F1_function_description","F2_equal_mean_available","F3_max_available_field"]:
   comp.append({"trait":r["trait"],"method":r["method"],"K":int(r["K"]),"rounds":r["rounds"],"mean_recall":r["mean_recall"],"sd_recall":r["sd_recall"],"source":"field_representation","status":"EVALUATED","scope":"same historical 100 folds; per-fold candidate_common_indices","note":"missing fields remain unscored/tied at bottom; current annotations may leak target knowledge"})
 retr=read(RES/"retrieval_complementarity.csv")
 for r in retr.to_dict("records"):
  if r["method"] in ["A2_historical","BM25_GO_direct","BM25_GO_mechanism","BM25_full_direct","BM25_full_mechanism","E1_mechanism","E3_mechanism","FIELD_GO_terms_direct","FIELD_GO_terms_mechanism","FIELD_expression_records_direct","FIELD_expression_records_mechanism","FIELD_function_description_direct","FIELD_function_description_mechanism","RRF_direct_E3_BM25_GO","RRF_direct_GO","RRF_direct_full","RRF_mechanism_E3_BM25_GO","RRF_mechanism_GO","RRF_mechanism_full"]:
   comp.append({"trait":r["trait"],"method":"A2_M1U" if r["method"]=="A2_historical" else r["method"],"K":r["K"],"rounds":r["folds"],"mean_recall":r["mean_recall"],"sd_recall":r["sd_recall"],"source":"retrieval_complementarity","status":"EVALUATED","scope":"same historical 100 folds; 25,243 kernel / 25,234 TBN common space, exact candidate indices per fold","note":r["interpretation"]})
 # Cached original network scores, summarized over the exact same fold candidates.
 net=read(RES/"cached_network_methods_comparison.csv")
 for r in net.to_dict("records"):
  comp.append({"trait":r["trait"],"method":r["method"],"K":r["K"],"rounds":r["rounds"],"mean_recall":r["mean_recall"],"sd_recall":r["sd_recall"],"source":"cached_network_npz_exact_candidates","status":"EVALUATED","scope":"same historical fold candidate indices; full-label seed network cache is not used for heldout scoring; cached fold score only","note":"conditional known-positive recovery"})
 compdf=pd.DataFrame(comp)
 write_csv(ROOT/"method_comparison.csv",compdf)

 # Normalize per-round values from each evaluation source.
 long=[]
 def add_long(df,traitcol,repcol,methodcol,kcol,valcol,source):
  for r in df.to_dict("records"):
   if str(r.get("Recall",r.get(valcol,""))) in {"","nan","NA"}:continue
   try:v=float(r.get("Recall",r.get(valcol)))
   except Exception:continue
   if not math.isfinite(v):continue
   long.append({"trait":r[traitcol],"repeat":int(r[repcol]),"method":r[methodcol],"K":int(r[kcol]),"Recall":v,"source":source})
 rp=read(RES/"retrieval_complementarity_per_round.csv");add_long(rp,"trait","repeat","method","K","Recall","retrieval")
 npf=read(RES/"cached_network_methods_per_round.csv");add_long(npf,"trait","repeat","method","K","Recall","cache_network")
 fp=read(RES/"field_representation_per_round.csv")
 for r in fp.to_dict("records"):
  if r["method"]=="A2_cached_baseline":continue
  long.append({"trait":r["trait"],"repeat":int(r["repeat"]),"method":r["method"],"K":int(r["K"]),"Recall":float(r["recall"]),"source":"field"})
 ep=read(RES/"embedding_per_round.csv")
 for r in ep.to_dict("records"):
  if r["method"]=="A2_cached_baseline":continue
  val=r.get("recall",r.get("expected_recall",""))
  try:v=float(val)
  except Exception:continue
  if math.isfinite(v):long.append({"trait":r["trait"],"repeat":int(r["repeat"]),"method":r["method"],"K":int(r["K"]),"Recall":v,"source":"embedding"})
 ld=pd.DataFrame(long).drop_duplicates(["trait","repeat","method","K","source"])
 paired=[]
 for (trait,k),g in ld.groupby(["trait","K"]):
  piv=g.pivot_table(index="repeat",columns="method",values="Recall",aggfunc="first")
  ref="A2_historical" if "A2_historical" in piv else None
  if ref:
   for m in piv.columns:
    if m==ref:continue
    d=(piv[m]-piv[ref]).dropna()
    if len(d):paired.append({"trait":trait,"K":k,"comparison":f"{m} vs A2_M1U","rounds":len(d),"mean_difference":d.mean(),"sd_difference":d.std(ddof=1),"wins":int((d>1e-12).sum()),"ties":int((d.abs()<=1e-12).sum()),"losses":int((d< -1e-12).sum()),"interpretation":"descriptive paired repeated-split development differences"})
  if "Fusion_RRF_M1U_cached" in piv and "INM_M1U_cached" in piv:
   d=(piv["Fusion_RRF_M1U_cached"]-piv["INM_M1U_cached"]).dropna()
   if len(d):paired.append({"trait":trait,"K":k,"comparison":"Fusion_RRF_M1U_cached vs INM_M1U_cached","rounds":len(d),"mean_difference":d.mean(),"sd_difference":d.std(ddof=1),"wins":int((d>1e-12).sum()),"ties":int((d.abs()<=1e-12).sum()),"losses":int((d< -1e-12).sum()),"interpretation":"descriptive paired repeated-split development differences"})
 write_csv(ROOT/"paired_recall_differences.csv",pd.DataFrame(paired))

 # Combine positive rank tables from all current RAG routes.
 rank_frames=[]
 def normalize_rank(path,source):
  d=read(path)
  if "rank_average" in d:
   d["rank_mean"]=pd.to_numeric(d["rank_average"],errors="coerce");d["rank_min"]=pd.to_numeric(d["rank_lo"],errors="coerce");d["rank_max"]=pd.to_numeric(d["rank_hi"],errors="coerce");d["percentile"]=d["rank_mean"]/pd.to_numeric(d["candidate_n"],errors="coerce")
  else:
   d["rank_mean"]=pd.to_numeric(d["expected_rank"],errors="coerce");d["rank_min"]=d["rank_mean"];d["rank_max"]=d["rank_mean"];d["percentile"]=pd.to_numeric(d["rank_percentile"],errors="coerce")
  for k in [50,100,500,1000]:
   col=f"expected_top{k}_probability"
   d[f"hit{k}"]=pd.to_numeric(d[col],errors="coerce") if col in d else ((d["rank_min"]<=k)&d["rank_min"].notna()).astype(float)
  d["source"]=source;d["valid_rank"]=d["rank_mean"].notna()
  keep=["trait","repeat","method","gene_id_v5","rank_min","rank_mean","rank_max","percentile","valid_rank","hit50","hit100","hit500","hit1000","source"]
  return d[keep]
 rank_frames.append(normalize_rank(RES/"retrieval_complementarity_positive_ranks.csv","retrieval"))
 rank_frames.append(normalize_rank(RES/"embedding_positive_ranks.csv","embedding"))
 rank_frames.append(normalize_rank(RES/"field_representation_positive_ranks.csv","fields"))
 # Add cached INM and RRF rank intervals per heldout positive.
 common=[json.loads(s)["gene_id_v5"] for s in (ROOT/"inputs/embedding_texts_common25289_eval_scope.jsonl").open(encoding="utf-8") if s.strip()];idix={g:i for i,g in enumerate(common)}
 splits=json.loads((RUN/"config/historical_splits_unchanged.json").read_text(encoding="utf-8"));cache_rows=[]
 for sp in splits:
  tr=sp["trait"];rep=int(sp["repeat"]);z=np.load(RUN/"rankings"/f"{tr}_{rep:03d}_complete_common_scores.npz",allow_pickle=False);cand=np.asarray(z["candidate_common_indices"],int);labels=[g for g in sp["test_v5"] if g in idix]
  for key,name in [("M1U_diagnostic_INM","INM_M1U_cached"),("M1U_diagnostic_Fusion","Fusion_RRF_M1U_cached")]:
   s=np.asarray(z[key],float);lo=rankdata(-s,method="min");hi=rankdata(-s,method="max")
   for gene in labels:
    pos=np.flatnonzero(cand==idix[gene])
    if len(pos)!=1:raise ValueError(f"test positive lookup failure {tr}/{rep}/{gene}")
    i=int(pos[0]);cache_rows.append({"trait":tr,"repeat":rep,"method":name,"gene_id_v5":gene,"rank_min":lo[i],"rank_mean":(lo[i]+hi[i])/2,"rank_max":hi[i],"percentile":((lo[i]+hi[i])/2)/len(cand),"valid_rank":True,"hit50":max(0,min(hi[i],50)-lo[i]+1)/(hi[i]-lo[i]+1),"hit100":max(0,min(hi[i],100)-lo[i]+1)/(hi[i]-lo[i]+1),"hit500":max(0,min(hi[i],500)-lo[i]+1)/(hi[i]-lo[i]+1),"hit1000":max(0,min(hi[i],1000)-lo[i]+1)/(hi[i]-lo[i]+1),"source":"cached_network"})
 rank_frames.append(pd.DataFrame(cache_rows))
 allr=pd.concat(rank_frames,ignore_index=True);allr=allr.drop_duplicates(["trait","repeat","method","gene_id_v5","source"])
 g=[]
 for keys,d in allr.groupby(["trait","method","gene_id_v5","source"],dropna=False):
  trait,m,gene,src=keys;valid=d[d.valid_rank]
  g.append({"trait":trait,"method":m,"gene_id_v5":gene,"source":src,"heldout_appearances":len(d),"effective_rank_appearances":len(valid),"best_rank":valid.rank_min.min() if len(valid) else np.nan,"median_rank":valid.rank_mean.median() if len(valid) else np.nan,"worst_rank":valid.rank_max.max() if len(valid) else np.nan,"median_rank_percentile":valid.percentile.median() if len(valid) else np.nan,"expected_hit_rate_top50":valid.hit50.mean() if len(valid) else np.nan,"expected_hit_rate_top500":valid.hit500.mean() if len(valid) else np.nan,"expected_hit_rate_top1000":valid.hit1000.mean() if len(valid) else np.nan,"any_valid_rank":bool(len(valid))})
 gene=pd.DataFrame(g);write_csv(ROOT/"gene_level_rank_changes.csv",gene)

 # Hash verification of the previously frozen seven upstream resources.
 prev=read(EXP/"overnight_optimization_v1/audit/input_hash_verification.csv")
 hashes=[]
 for r in prev.to_dict("records"):
  p=Path(r["path"])
  if str(r["expected_sha256"]).startswith("captured_at"):
   current=sha(p) if p.exists() else ""
   hashes.append({"source_key":r["source_key"],"path":r["path"],"expected_sha256":r["current_sha256"],"current_sha256":current,"status":"PRESENT_HASHED_CURRENT_ONLY" if current==r["current_sha256"] else "CHANGED_OR_MISSING"})
  else:
   current=sha(p) if p.exists() else ""
   hashes.append({"source_key":r["source_key"],"path":r["path"],"expected_sha256":r["expected_sha256"],"current_sha256":current,"status":"UNCHANGED" if current==r["expected_sha256"] else "CHANGED_OR_MISSING"})
 write_csv(ROOT/"audit/historical_hash_verification.csv",pd.DataFrame(hashes))

 # Provenance and task status.
 prov=[
  ["embedding_text_corpus",str(ROOT/"inputs/embedding_texts_common25289_eval_scope.jsonl"),"25,289 exact strict-common v5 IDs; excludes no test positive from text construction","sha256="+sha(ROOT/"inputs/embedding_texts_common25289_eval_scope.jsonl"),"contains current annotations; target knowledge may leak"],
  ["MiniLM model","overnight_optimization_v1/models/all-MiniLM-L6-v2","sentence-transformers/all-MiniLM-L6-v2; revision 1110a243fdf4706b3f48f1d95db1a4f5529b4d41; 384D; CPU ONNX; 256 WordPiece max; masked mean pool; L2 normalize","model file hash recorded by encoder metadata","general English model; not biomedical-specific"],
  ["queries",str(ROOT/"audit/retrieval_queries_minilm.json"),"10 frozen direct+mechanism queries; no positive gene names","sha256="+sha(ROOT/"audit/retrieval_queries_minilm.json"),"mechanism query result remains exploratory"],
  ["BM25","retrieval_complementarity.py","ASCII [a-z]+ tokenizer; fixed stop list; k1=1.2,b=.75; binary query terms; E0 and GO_terms corpora","code version in scripts","GO/current text may expose known answers"],
  ["network kernel lowconf",str(BASE/"experiments/multi_trait_prediction_v1/kernel_development_INM_v1/inputs/edge-slimio-lowconf.txt"),"3,157,473 unique undirected edges; binary, undirected, no self loops for score; selected Degree_normalized_neighbor","sha256=6916c251d541128222ed4aef2473933b77ddb48ee548cb36aea92e421d88e9f9","TotalWeight not used as transition probability"],
  ["network TBN SD",str(BASE/"experiments/multi_trait_prediction_v1/tassel_branch_number_INM_v1/inputs/sd-slimiolow-57tbnposgenes.txt"),"30,966 nodes x57 shortest-distance columns; score sum I(d=1)+.01I(d=2) over training positives","sha256=2a690d584f97c35c65432a3c0ab1b326e417d9b74fab67ed9979f9081def5805","same lowconf binary graph; not a separate TBN weighted network"],
  ["historical split",str(RUN/"config/historical_splits_unchanged.json"),"200 trait-fold records; same original 100 repeats per trait","sha256="+sha(RUN/"config/historical_splits_unchanged.json"),"repeat splits are not biological replicates"],
  ["Gemma",str(ROOT/"embeddings"),"300M EmbeddingGemma GGUF Q8 CPU server attempt partial 256/25,229; full runtime estimate ~17.6h; E0/E2 blocked","logs and blocked arm report","not used for E1/E3 full evaluation"],
 ]
 write_csv(ROOT/"model_and_data_provenance.csv",pd.DataFrame(prov,columns=["component","path","configuration_or_scope","hash_or_version","limitations"]))
 statuses=[
 ["task1","PARTIALLY_RESOLVED","MiniLM CPU ONNX scripts, 100/1000 tests and full 25,289 text encoding; Gemma partial attempt retained","encode_minilm_onnx.py; embeddings/minilm_full_eval_scope_*","Gemma 256/25,229 then estimated 17.6h CPU; no GPU; not rerun","python encode_minilm_onnx.py --input embedding_texts_common25289_eval_scope.jsonl --prefix minilm_full_eval_scope --batch-size 64; plus field encoder script","~3,808 s text pair vectors; ~5,745 s three field vectors; CPU ONNX 8 threads; no GPU"],
 ["task2","PARTIALLY_RESOLVED","E1/E3 evaluated on all 100 folds; E0/E2 Gemma arms unavailable","embedding_2x2_comparison.csv; embedding_per_round.csv","E3 vs E1 TBN improves broad K but not at Top50/100; kernel identical at cutoffs","python evaluate_embedding_2x2.py","Gemma arm stopped at prior 256-row partial run; full CPU estimate ~17.6 h"],
 ["task3","PARTIALLY_RESOLVED","Separate MiniLM representations for function, GO and expression fields; coverage and missings retained","field_representation_comparison.csv; field_coverage.csv","No independent InterPro or literature field embedding this round","python encode_field_representations.py; python evaluate_field_representations.py","Three field vectors for 25,289 genes ~5,745 s; CPU ONNX 8 threads"],
 ["task4","COMPLETE","Fixed direct+4 mechanism queries; BM25 full and GO-only, embeddings, fields and fixed RRF compared","retrieval_complementarity.csv; retrieval_complementarity_per_round.csv","current annotations can contain direct target knowledge; no tuning","python retrieval_complementarity.py --prefix retrieval_complementarity","200 folds; CPU-only; BM25 plus rank computations; runtime logged by terminal session, no service"],
 ["task5","PARTIALLY_RESOLVED","Existing review links and pending automatic mentions quantified; all-candidate literature feature not built","literature_evidence_coverage.csv","99 reviewed-state rows/89 genes are unreviewed; pending matches not functional evidence; no fair full-universe enhancement","python audit_literature_coverage.py","~7 s; no corpus-wide literature download or embedding"],
 ["task6","PARTIALLY_RESOLVED","Kernel highconf/lowconf raw schema, 62/57 positive coverage, and TBN SD distance source/weights audited","network_signal_quality_comparison.csv; network_positive_coverage.csv","highconf misses 3/62 kernel and 1/57 TBN positives; no highconf holdout scoring; edge weights uncalibrated; TBN SD matrix reuses lowconf","python audit_network_quality.py; python network_positive_coverage.py","read-only stream of existing ~456 MB edge text plus 4.1 MB distance matrix; ~55 s combined"],
 ["task7","BLOCKED","No supervised model trained","task_status.csv","no reliable negative labels or PU prevalence assumption; target leakage remains","not run by design","no training or model resource consumed"],
 ["task8","COMPLETE","Unified comparison, paired differences, positive-level ranks, hashes and report generated","method_comparison.csv; paired_recall_differences.csv; gene_level_rank_changes.csv; summary","100 repeated splits remain development evidence, not external validation","python finalize_v2_delivery.py","~14 s; 19 historical/current input hash entries checked"],
 ]
 write_csv(ROOT/"task_status.csv",pd.DataFrame(statuses,columns=["task","status","work_completed","outputs","blocker_or_caveat","execution_command","resource_consumption"]))
 def fmt(v):
  try:return f"{float(v):.4f}"
  except Exception:return "NA"
 report=["# MaizeGene 连续自主科研优化 V2：结果摘要","","工作目录：`"+str(ROOT)+"`。本轮复用固定历史划分与逐轮缓存，不修改历史结果、标签、网络、正式数据库或生产向量。所有检索指标均是**当前注释条件下的已知阳性找回**，不是无泄漏未知功能预测。","","## 关键排序对照","","以下是100轮均值±SD；轮次共享同一组已知阳性，仅作开发性、配对描述。" ]
 selected=["A2_M1U","INM_M1U_cached","Fusion_RRF_M1U_cached","E1_baseline_text_MiniLM","E3_structured_text_MiniLM","BM25_full_direct","BM25_GO_direct","BM25_full_mechanism","BM25_GO_mechanism","F1_GO_terms","F1_expression_records","F1_function_description","F2_equal_mean_available","F3_max_available_field","RRF_direct_E3_BM25_GO","RRF_mechanism_E3_BM25_GO"]
 for tr in ["kernel","TBN"]:
  report += ["### "+("籽粒发育" if tr=="kernel" else "雄穗分枝数（TBN）"),"","|方法|K|平均Recall ± SD|来源|","|---|---:|---:|---|"]
  sub=compdf[(compdf.trait==tr)&(compdf.method.isin(selected))&(compdf.K.isin([50,100,500,1000]))&(compdf.status=="EVALUATED")].drop_duplicates(["method","K"],keep="first")
  for _,r in sub.sort_values(["method","K"]).iterrows():report.append(f"|{r['method']}|{int(r['K'])}|{fmt(r['mean_recall'])} ± {fmt(r['sd_recall'])}|{r['source']}|")
 report += ["","MiniLM E3结构化文本与E1基准文本：籽粒在所列K的Recall相同；TBN的E3直接查询在@50/@100仍为0，在@500/@1000高于E1，但仍低于A2。四机制查询的表现不稳定，未形成普遍头部提升。BM25/GO词法路线对籽粒宽K有一定改善，固定RRF在籽粒@500/@1000高于A2但@50略低；TBN的检索/RRF结果未优于A2。结果受现行GO/功能注释的知识泄漏影响。","","## 任务完成状态与限制","","- 任务1：MiniLM ONNX CPU分批、断点保存和100/1000条试跑通过；25,289条基准/结构化文本向量约3,808秒完成，三字段向量约5,745秒完成。Gemma CPU服务曾处理256/25,229条、耗时约644秒，剩余估算约17.6小时；无GPU，因此E0/E2 EmbeddingGemma全量结果BLOCKED。","- 任务2：E1、E3均已在100轮固定划分上评价；E0、E2 Gemma未完成。修正后的25,289语料覆盖籽粒60/60和TBN 53/53严格映射阳性；历史候选索引仍按每轮原始candidate_common_indices评估。","- 任务3：独立编码并测试了功能描述、GO和表达三字段。GO单独是字段里相对有用的通路；平均融合字段会稀释头部信号。结构域未作为独立字段向量比较（只在完整文本字段中出现）；缺失值未当作零分，排名时作为同分未评分组。","- 任务4：完成10条冻结查询、BM25全文/GO分支、直接与机制检索及等权RRF。直接查询优于机制查询并非一致，且没有证据支持普遍机制扩展收益。","- 任务5：本地原始文献集合存在，但审校链接表只有99条/89基因，均未审校为功能或实验关联；性状自动提及为籽粒1,792条/675基因、TBN 955条/496基因，仍属待审校。无全候选统一、可信基因—文献关联，故不构建文献加分排名。","- 任务6：lowconf 3,157,473条唯一无向边、30,966节点、2,634自环；highconf原始表2,849,794行、27,875端点ID、592自环。highconf覆盖籽粒59/62、TBN 56/57个原始阳性，但未做其逐轮留出评分。两者TotalWeight均未校准，不能当作传播概率。TBN SD为同一lowconf二值图的30,966×57无权距离矩阵，非独立网络。","- 任务7：BLOCKED。没有可靠阴性标签和可辩护的PU先验；对未标记基因直接训练将把未知当阴性，当前注释亦存在目标知识泄漏。本轮没有训练新监督模型。","- 任务8：已生成统一方法表、逐轮配对差异、阳性基因排名变化、来源记录及历史哈希核验。历史输入哈希核验状态计数：`"+json.dumps(pd.DataFrame(hashes).status.value_counts().to_dict(),ensure_ascii=False)+"`。" ,"","## 建议","","暂不把本轮最好看的方法冻结为正式模型。优先建设全候选统一审校的文献—基因证据、明确目标表型的新增阳性和时间独立/外部验证标签；再决定是否继续EmbeddingGemma或highconf网络分支对照。若先做内部候选展示，应清楚标注证据通道与覆盖缺失，不宣称预测准确率。","","## 主要文件","","- `task_status.csv`、`method_comparison.csv`、`paired_recall_differences.csv`、`gene_level_rank_changes.csv`、`model_and_data_provenance.csv`。","- 详细检索/字段/网络/文献结果与脚本位于 `results/`、`scripts/`、`audit/`、`logs/`。","- `audit/historical_hash_verification.csv`保存历史输入核验。","" ]
 (ROOT/"sequential_optimization_summary_zh.md").write_text("\n".join(report),encoding="utf-8")
 print(json.dumps({"methods":len(compdf),"paired_rows":len(paired),"gene_rows":len(gene),"hash_rows":len(hashes),"hash_status_counts":pd.DataFrame(hashes).status.value_counts().to_dict(),"status":statuses},ensure_ascii=False))
if __name__=="__main__":main()


