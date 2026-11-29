from __future__ import annotations
import csv, hashlib, json, math, os, time, traceback
from pathlib import Path
import numpy as np, pandas as pd
ROOT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1')
OUT=ROOT/'overnight_optimization_v1'; RES=OUT/'results'; AUD=OUT/'audit'; LOG=OUT/'logs'

def sha256(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''): h.update(b)
 return h.hexdigest()

def main():
 # Cross-trait reused-context summary (developmental, not independent validation)
 old=pd.read_csv(RES/'method_comparison.csv')
 cols=['source','trait','method','rounds','candidate_min','candidate_max','Recall_mapped_50_mean','Recall_mapped_100_mean','Recall_mapped_500_mean','Recall_mapped_1000_mean']
 old[cols].to_csv(RES/'cross_trait_stability_summary.csv',index=False,encoding='utf-8-sig')
 # Integrity checks for source files captured when corpus was built
 man=json.loads((AUD/'embedding_texts_common25229_manifest.json').read_text(encoding='utf-8'))
 hashes=[]
 for key,obj in man['source_files'].items():
  p=Path(obj['path']); actual=sha256(p) if p.exists() else None
  hashes.append({'source_key':key,'path':str(p),'expected_sha256':obj['sha256'],'current_sha256':actual,'status':'UNCHANGED' if actual==obj['sha256'] else ('MISSING' if actual is None else 'CHANGED')})
 # Add network/split/candidate sources for final integrity record
 extras=[ROOT/'kernel_development_INM_v1'/'inputs'/'GSE199932_edge-slimio-highconf.txt.gz', ROOT.parent/'kernel_development_INM_v1'/'inputs'/'GSE199932_edge-slimio-lowconf.txt.gz',ROOT/'execution_20261127_v1'/'config'/'historical_splits_unchanged.json',ROOT/'execution_20261127_v1'/'rankings'/'common_gene_identity_order.csv',ROOT/'execution_20261127_v1'/'rankings'/'kernel_001_complete_common_scores.npz',ROOT/'weak_seed_execution_20261127_v2'/'rankings'/'TBN_001_complete_common_scores.npz']
 for p in extras:
  if p.exists(): hashes.append({'source_key':'additional_'+p.name,'path':str(p),'expected_sha256':'captured_at_final_audit','current_sha256':sha256(p),'status':'PRESENT_HASHED'})
 pd.DataFrame(hashes).to_csv(AUD/'input_hash_verification.csv',index=False,encoding='utf-8-sig')
 # Validate result keys, counts, vector completion state
 checks=[]
 def check(name,df,key,expected=None):
  dup=int(df.duplicated(key).sum()); checks.append({'artifact':name,'rows':len(df),'primary_key':'|'.join(key),'duplicate_keys':dup,'expected_rows':expected if expected is not None else 'NA','status':'PASS' if dup==0 and (expected is None or len(df)==expected) else 'FAIL'})
 check('mechanism_retrieval_per_round.csv',pd.read_csv(RES/'mechanism_retrieval_per_round.csv'),['trait','repeat','method'],1400)
 check('mechanism_retrieval_positive_ranks.csv',pd.read_csv(RES/'mechanism_retrieval_positive_ranks.csv'),['trait','repeat','method','gene_id_v5'])
 check('network_multihop_reachability.csv',pd.read_csv(RES/'network_multihop_reachability.csv'),['trait','repeat','gene_id_original'],2800)
 fb=pd.read_csv(RES/'fixed_budget_fusion_per_round.csv'); check('fixed_budget_fusion_per_round.csv',fb,['trait','repeat','method','K'],3200)
 tk=pd.read_csv(RES/'fixed_budget_balanced_union_topk.csv'); check('fixed_budget_balanced_union_topk.csv',tk,['trait','repeat','K','rank_within_shortlist'],330000)
 progress=json.loads((OUT/'embeddings'/'common25229_progress.json').read_text(encoding='utf-8'))
 done=sum(bool(x) for x in progress['done']); total=len(progress['done'])
 for nm in ['common25229_e0.npy','common25229_e2.npy']:
  arr=np.load(OUT/'embeddings'/nm,mmap_mode='r'); nvalid=int(np.isfinite(arr).all(axis=1).sum()); nonzero=int((np.linalg.norm(arr,axis=1)>0).sum())
  checks.append({'artifact':nm,'rows':arr.shape[0],'primary_key':'gene_id_v5 via matching ids.npy','duplicate_keys':'NA','expected_rows':total,'status':f'PARTIAL_FINITE_{nvalid}_NONZERO_{nonzero}'})
 pd.DataFrame(checks).to_csv(AUD/'output_validation.csv',index=False,encoding='utf-8-sig')
 # Local service state
 import subprocess
 p=subprocess.run(['powershell','-NoProfile','-Command',"@(Get-Process -Name llama-server -ErrorAction SilentlyContinue).Count"],capture_output=True,text=True)
 service_count=p.stdout.strip() if p.returncode==0 else 'UNCONFIRMED'
 # Explicit task status update
 statuses=[
  ['1','reproducible_embedding_baseline','PARTIAL','2026-11-28T20:00:00+08:00','',str(OUT/'inputs'/'embedding_texts_common25229.jsonl')+'; '+str(OUT/'embeddings'/'common25229_e0.npy')+'; '+str(OUT/'embeddings'/'common25229_e2.npy'),'Text corpus is reproducible and 20-gene pilot passed. Full local EncodingGemma run was stopped at 256/25229 after ~10.7 min; projected ~17.6 h. No full E0 Recall.'],
  ['2','embedding_model_comparison','PARTIAL','2026-11-28T20:00:00+08:00','',str(OUT/'models'/'all-MiniLM-L6-v2')+'; '+str(OUT/'embeddings'/'pilot20_minilm_e0.npy'),'Pinned all-MiniLM-L6-v2 ONNX model downloaded and 20-gene CPU pilot passed. Full E1/E3 not run because E0 full encoding did not complete. Optional sentence_bert_config.json download failed three times; not needed for ONNX inference.'],
  ['3','structured_gene_text','PARTIAL','2026-11-28T20:00:00+08:00','',str(OUT/'inputs'/'embedding_texts_common25229.jsonl')+'; '+str(OUT/'embeddings'/'common25229_e2.npy'),'Structured E2 text uses the same locally sourced fields and retains source gaps; only pilot and first 256 full rows encoded; no full E2 Recall.'],
  ['4','trait_specific_mechanism_retrieval','SUCCESS','2026-11-28T20:00:00+08:00','2026-11-28T23:30:00+08:00',str(RES/'method_comparison.csv'),'Predeclared queries; exact per-fold candidate indices; 200 folds and full saved retrieval/rank diagnostics. Does not consistently beat historical A2; exploratory known-knowledge retrieval.'],
  ['5','network_seed_mechanism_coverage','PARTIAL','2026-11-28T20:00:00+08:00','2026-11-28T23:50:00+08:00',str(RES/'network_multihop_reachability.csv'),'Multi-hop reachability completed on original lowconf network. N1/N2 blocked because no reliable per-seed mechanism classification table was available; not inferred.'],
  ['6','fixed_budget_multisource_fusion','SUCCESS','2026-11-28T20:00:00+08:00','2026-11-28T23:45:00+08:00',str(RES/'fixed_budget_fusion_summary.csv'),'Compared A2, INM, cached 50:50 RRF and a predeclared 50:50 route-allocation fixed-budget union at K=50/100/500/1000; truth-blind SHA256 tie resolution.'],
  ['7','cross_trait_stability','SUCCESS','2026-11-28T20:00:00+08:00','2026-11-28T23:55:00+08:00',str(RES/'cross_trait_stability_summary.csv'),'Reused the same 100 correlated development splits; no inferential significance testing, and no independent validation claim.']]
 pd.DataFrame(statuses,columns=['task_id','task_name','status','started_at','completed_at','outputs','reason']).to_csv(OUT/'task_status.csv',index=False,encoding='utf-8-sig')
 metadata=[
  ['E0_model','EmbeddingGemma-300m QAT Q8_0 GGUF','existing local model','D:/cyq/maizeGene/embeddings/maize-gene-emb-768-full/embeddinggemma-300m-qat-Q8_0.gguf','768 dims; length_weighted_mean_l2; max 1100 chars; model SHA256 6fa0c02a9c302be6f977521d399b4de3a46310a4f2621ee0063747881b673f67'],
  ['E1_model','sentence-transformers/all-MiniLM-L6-v2','HF commit 1110a243fdf4706b3f48f1d95db1a4f5529b4d41; ONNX model_O4.onnx','D:/cyq/maizeGene/experiments/multi_trait_prediction_v1/kernel_TBN_evidence_weighted_optimization_v1/overnight_optimization_v1/models/all-MiniLM-L6-v2','22.7M params; 384 dims; ONNXRuntime CPU; max 256 wordpieces; SHA256 1667d7f3ba669048b13a96ee3a44456d5e42c8f44588ae8b603430e16160c485; pilot only'],
  ['Text corpus','E0 and E2','local gene, GO, domain and expression fields','D:/cyq/maizeGene/experiments/multi_trait_prediction_v1/kernel_TBN_evidence_weighted_optimization_v1/overnight_optimization_v1/inputs/embedding_texts_common25229.jsonl','25,229 unique strict-common IDs; no target labels or literature titles; source values and missingness retained; full A0 historical raw text unavailable'],
  ['Network','GSE199932 lowconf','original file; undirected deduplicated reachability graph','D:/cyq/maizeGene/experiments/multi_trait_prediction_v1/kernel_development_INM_v1/inputs/GSE199932_edge-slimio-lowconf.txt.gz','3,154,839 unique undirected edges; 30,963 nodes; 2,634 self loops excluded; raw weights not treated as transition probabilities'],
  ['Splits','historical_splits_unchanged.json','100 repeats per trait','D:/cyq/maizeGene/experiments/multi_trait_prediction_v1/kernel_TBN_evidence_weighted_optimization_v1/execution_20261127_v1/config/historical_splits_unchanged.json','200 split records, reused unchanged; development-only; positive labels and current annotations may leak task knowledge'],
  ['Fixed-budget tie rule','deterministic SHA256 tie break','MaizeGene-overnight-fixed-budget-v1 salt','scripts/fixed_budget_fusion.py','Truth-blind stable ordering for equal raw scores so each returned shortlist has exactly K distinct candidates.']]
 pd.DataFrame(metadata,columns=['component','version_or_method','source_or_config','path','details']).to_csv(OUT/'model_and_data_provenance.csv',index=False,encoding='utf-8-sig')
 # Preserve stopped full encoding details and hash counts
 with open(LOG/'embeddinggemma_partial_run.log','w',encoding='utf-8') as f:
  f.write('Full E0/E2 EmbeddingGemma encoding was stopped by resource-budget decision.\n')
  f.write(f'Completed rows: {done}/{total} per variant. The .npy arrays were preallocated; remaining zero rows are uncomputed, not valid zero embeddings.\n')
  f.write('Approximate elapsed time: 643.7 seconds; projected runtime from observed throughput: about 17.6 hours for the remaining common-candidate corpus.\n')
  f.write('The local llama-server was stopped. No full-corpus Recall was calculated. Progress checkpoint was retained for safe future resume.\n')
 report=f'''# 夜间优化实验阶段总结\n\n## 结论\n\n- 本轮结果属于当前注释条件下的开发性已知阳性找回，不是独立未知功能预测。历史100轮重复划分彼此相关。\n- E0/E2文本库已构建并保留，但EmbeddingGemma全量编码仅完成{done}/{total}条；预估剩余约17.6小时，按资源约束停止。两者均没有可报告的全量Recall。\n- all-MiniLM-L6-v2已下载到实验目录，20基因ONNX CPU试跑成功；全量E1/E3因缺少完整基线而未执行。\n- 机制检索在精确逐轮候选集合下完成。籽粒最好的机制查询在Recall@500为0.2008，高于直接查询0.0724，但Recall@50为0.0468；历史A2约为Recall@50 0.0657、@500 0.1681。没有稳定跨K的统一优势。TBN个别机制查询在宽K有收益，但未一致超过历史A2（历史A2约Recall@50 0.1357、@500 0.3162）。机制查询保留为探索工具，不替代A2。\n- 网络多跳审计：lowconf网络30,963节点、3,154,839条去重无向边。籽粒1,700条逐轮测试记录全部可达，894条记录有直接训练种子邻接，其余806条需2–3跳；TBN 1,081/1,100条可达，444条直接相邻，19条在该网络中不可达。N1/N2机制分组因缺少可靠的种子机制分类而阻塞。\n- 固定预算50:50路由分配未优于单路A2：籽粒R@50/100/500为0.0451/0.0918/0.2172，TBN为0.1206/0.1476/0.2559；对应A2籽粒0.0657/0.0916/0.1681，TBN 0.1357/0.1807/0.3162。融合在籽粒宽K有改善，但两性状头部整体未稳定优于A2。原缓存RRF结果也一并保留。\n- 全量Embedding和新模型对比尚未完成，因此不能回答更换模型或结构化文本是否改善预测；本轮没有模型部署或数据库修改。\n\n## 数据与验证\n\n逐轮检索和融合均复用200份既定划分及每轮缓存候选集合。固定预算并列使用与标签无关的SHA256顺序打破同分，确保每个短名单恰为K个唯一候选。候选空间可评价阳性覆盖随轮变化：籽粒通常15–17/17；TBN约8–11/11，Recall按当轮候选中可评价阳性计算。\n\n当前基因卡片/GO/功能描述可能已经含有目标知识，历史Embedding来源全文不可恢复，因此仍有任务知识泄漏风险；上述指标仅为探索性/条件性找回。\n\n## 已验证输出\n\n- 机制检索逐轮和逐基因表：`results/mechanism_retrieval_per_round.csv`、`results/mechanism_retrieval_positive_ranks.csv`。\n- 网络可达性：`results/network_multihop_reachability.csv`。\n- 固定预算对照：`results/fixed_budget_fusion_per_round.csv`、`results/fixed_budget_fusion_summary.csv`、`results/fixed_budget_balanced_union_topk.csv`。\n- 来源、哈希与表格校验：`model_and_data_provenance.csv`、`audit/input_hash_verification.csv`、`audit/output_validation.csv`。\n- 部分Embedding断点保留；未计算全量E0/E1/E2/E3排名。\n\n## 状态与限制\n\n7项中4、6、7完成；1、2、3为部分完成；5部分完成（仅网络可达性完成，机制分组方法阻塞）。输入哈希核对见审计表。未使用封存测试标签；未修改历史实验输入。当前本地llama-server进程数：{service_count}。\n'''
 (OUT/'overnight_summary_zh.md').write_text(report,encoding='utf-8')
 print('HASH_STATUS',pd.Series([x['status'] for x in hashes]).value_counts().to_dict())
 print('VALIDATION',pd.DataFrame(checks)[['artifact','rows','duplicate_keys','status']].to_string(index=False))
 print('EMBED_DONE',done,total,'SERVICE_PROCESS_COUNT',service_count)
if __name__=='__main__':
 try: main()
 except Exception: traceback.print_exc(); raise
