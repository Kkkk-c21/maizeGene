# MaizeGene 连续自主科研优化 V2：结果摘要

工作目录：`D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1\sequential_optimization_v2`。本轮复用固定历史划分与逐轮缓存，不修改历史结果、标签、网络、正式数据库或生产向量。所有检索指标均是**当前注释条件下的已知阳性找回**，不是无泄漏未知功能预测。

## 关键排序对照

以下是100轮均值±SD；轮次共享同一组已知阳性，仅作开发性、配对描述。
### 籽粒发育

|方法|K|平均Recall ± SD|来源|
|---|---:|---:|---|
|A2_M1U|50|0.0657 ± 0.0507|embedding_2x2_comparison|
|A2_M1U|100|0.0916 ± 0.0587|embedding_2x2_comparison|
|A2_M1U|500|0.1681 ± 0.0739|embedding_2x2_comparison|
|A2_M1U|1000|0.2060 ± 0.0788|embedding_2x2_comparison|
|BM25_GO_direct|50|0.0740 ± 0.0571|retrieval_complementarity|
|BM25_GO_direct|100|0.1135 ± 0.0643|retrieval_complementarity|
|BM25_GO_direct|500|0.1919 ± 0.0768|retrieval_complementarity|
|BM25_GO_direct|1000|0.2310 ± 0.0782|retrieval_complementarity|
|BM25_GO_mechanism|50|0.0473 ± 0.0427|retrieval_complementarity|
|BM25_GO_mechanism|100|0.0473 ± 0.0427|retrieval_complementarity|
|BM25_GO_mechanism|500|0.1008 ± 0.0665|retrieval_complementarity|
|BM25_GO_mechanism|1000|0.1894 ± 0.0827|retrieval_complementarity|
|BM25_full_direct|50|0.0668 ± 0.0562|retrieval_complementarity|
|BM25_full_direct|100|0.0668 ± 0.0562|retrieval_complementarity|
|BM25_full_direct|500|0.2135 ± 0.0847|retrieval_complementarity|
|BM25_full_direct|1000|0.2500 ± 0.0834|retrieval_complementarity|
|BM25_full_mechanism|50|0.0328 ± 0.0338|retrieval_complementarity|
|BM25_full_mechanism|100|0.0704 ± 0.0482|retrieval_complementarity|
|BM25_full_mechanism|500|0.1001 ± 0.0580|retrieval_complementarity|
|BM25_full_mechanism|1000|0.1505 ± 0.0719|retrieval_complementarity|
|E1_baseline_text_MiniLM|50|0.0000 ± 0.0000|embedding_2x2_comparison|
|E1_baseline_text_MiniLM|100|0.0000 ± 0.0000|embedding_2x2_comparison|
|E1_baseline_text_MiniLM|500|0.0195 ± 0.0287|embedding_2x2_comparison|
|E1_baseline_text_MiniLM|1000|0.0195 ± 0.0287|embedding_2x2_comparison|
|E3_structured_text_MiniLM|50|0.0000 ± 0.0000|embedding_2x2_comparison|
|E3_structured_text_MiniLM|100|0.0000 ± 0.0000|embedding_2x2_comparison|
|E3_structured_text_MiniLM|500|0.0195 ± 0.0287|embedding_2x2_comparison|
|E3_structured_text_MiniLM|1000|0.0195 ± 0.0287|embedding_2x2_comparison|
|F1_GO_terms|50|0.0377 ± 0.0385|field_representation|
|F1_GO_terms|100|0.0377 ± 0.0385|field_representation|
|F1_GO_terms|500|0.1410 ± 0.0729|field_representation|
|F1_GO_terms|1000|0.2140 ± 0.0762|field_representation|
|F1_expression_records|50|0.0000 ± 0.0000|field_representation|
|F1_expression_records|100|0.0000 ± 0.0000|field_representation|
|F1_expression_records|500|0.0177 ± 0.0278|field_representation|
|F1_expression_records|1000|0.0581 ± 0.0471|field_representation|
|F1_function_description|50|0.0000 ± 0.0000|field_representation|
|F1_function_description|100|0.0000 ± 0.0000|field_representation|
|F1_function_description|500|0.0000 ± 0.0000|field_representation|
|F1_function_description|1000|0.0000 ± 0.0000|field_representation|
|F2_equal_mean_available|50|0.0000 ± 0.0000|field_representation|
|F2_equal_mean_available|100|0.0000 ± 0.0000|field_representation|
|F2_equal_mean_available|500|0.0000 ± 0.0000|field_representation|
|F2_equal_mean_available|1000|0.0000 ± 0.0000|field_representation|
|F3_max_available_field|50|0.0000 ± 0.0000|field_representation|
|F3_max_available_field|100|0.0000 ± 0.0000|field_representation|
|F3_max_available_field|500|0.0358 ± 0.0377|field_representation|
|F3_max_available_field|1000|0.0762 ± 0.0522|field_representation|
|Fusion_RRF_M1U_cached|50|0.0475 ± 0.0455|cached_network_npz_exact_candidates|
|Fusion_RRF_M1U_cached|100|0.0870 ± 0.0602|cached_network_npz_exact_candidates|
|Fusion_RRF_M1U_cached|500|0.2257 ± 0.0865|cached_network_npz_exact_candidates|
|Fusion_RRF_M1U_cached|1000|0.3388 ± 0.0891|cached_network_npz_exact_candidates|
|INM_M1U_cached|50|0.0261 ± 0.0314|cached_network_npz_exact_candidates|
|INM_M1U_cached|100|0.0402 ± 0.0389|cached_network_npz_exact_candidates|
|INM_M1U_cached|500|0.2055 ± 0.0892|cached_network_npz_exact_candidates|
|INM_M1U_cached|1000|0.2849 ± 0.0945|cached_network_npz_exact_candidates|
|RRF_direct_E3_BM25_GO|50|0.0626 ± 0.0534|retrieval_complementarity|
|RRF_direct_E3_BM25_GO|100|0.1032 ± 0.0681|retrieval_complementarity|
|RRF_direct_E3_BM25_GO|500|0.2330 ± 0.0930|retrieval_complementarity|
|RRF_direct_E3_BM25_GO|1000|0.2501 ± 0.0945|retrieval_complementarity|
|RRF_mechanism_E3_BM25_GO|50|0.0473 ± 0.0427|retrieval_complementarity|
|RRF_mechanism_E3_BM25_GO|100|0.0473 ± 0.0427|retrieval_complementarity|
|RRF_mechanism_E3_BM25_GO|500|0.1171 ± 0.0610|retrieval_complementarity|
|RRF_mechanism_E3_BM25_GO|1000|0.1555 ± 0.0785|retrieval_complementarity|
### 雄穗分枝数（TBN）

|方法|K|平均Recall ± SD|来源|
|---|---:|---:|---|
|A2_M1U|50|0.1357 ± 0.1060|embedding_2x2_comparison|
|A2_M1U|100|0.1807 ± 0.1159|embedding_2x2_comparison|
|A2_M1U|500|0.3162 ± 0.1388|embedding_2x2_comparison|
|A2_M1U|1000|0.4119 ± 0.1404|embedding_2x2_comparison|
|BM25_GO_direct|50|0.0015 ± 0.0000|retrieval_complementarity|
|BM25_GO_direct|100|0.0034 ± 0.0000|retrieval_complementarity|
|BM25_GO_direct|500|0.0193 ± 0.0000|retrieval_complementarity|
|BM25_GO_direct|1000|0.0391 ± 0.0000|retrieval_complementarity|
|BM25_GO_mechanism|50|0.0000 ± 0.0000|retrieval_complementarity|
|BM25_GO_mechanism|100|0.1410 ± 0.1073|retrieval_complementarity|
|BM25_GO_mechanism|500|0.2303 ± 0.1215|retrieval_complementarity|
|BM25_GO_mechanism|1000|0.2829 ± 0.1224|retrieval_complementarity|
|BM25_full_direct|50|0.1273 ± 0.0796|retrieval_complementarity|
|BM25_full_direct|100|0.1290 ± 0.0794|retrieval_complementarity|
|BM25_full_direct|500|0.1429 ± 0.0781|retrieval_complementarity|
|BM25_full_direct|1000|0.1602 ± 0.0766|retrieval_complementarity|
|BM25_full_mechanism|50|0.0782 ± 0.0710|retrieval_complementarity|
|BM25_full_mechanism|100|0.1620 ± 0.1083|retrieval_complementarity|
|BM25_full_mechanism|500|0.3043 ± 0.1320|retrieval_complementarity|
|BM25_full_mechanism|1000|0.3395 ± 0.1213|retrieval_complementarity|
|E1_baseline_text_MiniLM|50|0.0000 ± 0.0000|embedding_2x2_comparison|
|E1_baseline_text_MiniLM|100|0.0000 ± 0.0000|embedding_2x2_comparison|
|E1_baseline_text_MiniLM|500|0.0156 ± 0.0361|embedding_2x2_comparison|
|E1_baseline_text_MiniLM|1000|0.0289 ± 0.0482|embedding_2x2_comparison|
|E3_structured_text_MiniLM|50|0.0000 ± 0.0000|embedding_2x2_comparison|
|E3_structured_text_MiniLM|100|0.0000 ± 0.0000|embedding_2x2_comparison|
|E3_structured_text_MiniLM|500|0.0465 ± 0.0604|embedding_2x2_comparison|
|E3_structured_text_MiniLM|1000|0.0716 ± 0.0805|embedding_2x2_comparison|
|F1_GO_terms|50|0.0000 ± 0.0000|field_representation|
|F1_GO_terms|100|0.0155 ± 0.0356|field_representation|
|F1_GO_terms|500|0.1103 ± 0.0860|field_representation|
|F1_GO_terms|1000|0.1946 ± 0.1086|field_representation|
|F1_expression_records|50|0.0000 ± 0.0000|field_representation|
|F1_expression_records|100|0.0252 ± 0.0440|field_representation|
|F1_expression_records|500|0.0425 ± 0.0519|field_representation|
|F1_expression_records|1000|0.0962 ± 0.0790|field_representation|
|F1_function_description|50|0.0000 ± 0.0000|field_representation|
|F1_function_description|100|0.0000 ± 0.0000|field_representation|
|F1_function_description|500|0.0752 ± 0.0646|field_representation|
|F1_function_description|1000|0.1052 ± 0.0810|field_representation|
|F2_equal_mean_available|50|0.0000 ± 0.0000|field_representation|
|F2_equal_mean_available|100|0.0000 ± 0.0000|field_representation|
|F2_equal_mean_available|500|0.0000 ± 0.0000|field_representation|
|F2_equal_mean_available|1000|0.0000 ± 0.0000|field_representation|
|F3_max_available_field|50|0.0000 ± 0.0000|field_representation|
|F3_max_available_field|100|0.0252 ± 0.0440|field_representation|
|F3_max_available_field|500|0.0425 ± 0.0519|field_representation|
|F3_max_available_field|1000|0.0962 ± 0.0790|field_representation|
|Fusion_RRF_M1U_cached|50|0.1226 ± 0.0946|cached_network_npz_exact_candidates|
|Fusion_RRF_M1U_cached|100|0.1575 ± 0.1044|cached_network_npz_exact_candidates|
|Fusion_RRF_M1U_cached|500|0.2907 ± 0.1399|cached_network_npz_exact_candidates|
|Fusion_RRF_M1U_cached|1000|0.4136 ± 0.1397|cached_network_npz_exact_candidates|
|INM_M1U_cached|50|0.0119 ± 0.0326|cached_network_npz_exact_candidates|
|INM_M1U_cached|100|0.0169 ± 0.0378|cached_network_npz_exact_candidates|
|INM_M1U_cached|500|0.1093 ± 0.0983|cached_network_npz_exact_candidates|
|INM_M1U_cached|1000|0.1962 ± 0.1069|cached_network_npz_exact_candidates|
|RRF_direct_E3_BM25_GO|50|0.0332 ± 0.0510|retrieval_complementarity|
|RRF_direct_E3_BM25_GO|100|0.1270 ± 0.0796|retrieval_complementarity|
|RRF_direct_E3_BM25_GO|500|0.1403 ± 0.0883|retrieval_complementarity|
|RRF_direct_E3_BM25_GO|1000|0.1655 ± 0.1002|retrieval_complementarity|
|RRF_mechanism_E3_BM25_GO|50|0.0711 ± 0.0776|retrieval_complementarity|
|RRF_mechanism_E3_BM25_GO|100|0.1414 ± 0.1080|retrieval_complementarity|
|RRF_mechanism_E3_BM25_GO|500|0.2841 ± 0.1243|retrieval_complementarity|
|RRF_mechanism_E3_BM25_GO|1000|0.3443 ± 0.1271|retrieval_complementarity|

MiniLM E3结构化文本与E1基准文本：籽粒在所列K的Recall相同；TBN的E3直接查询在@50/@100仍为0，在@500/@1000高于E1，但仍低于A2。四机制查询的表现不稳定，未形成普遍头部提升。BM25/GO词法路线对籽粒宽K有一定改善，固定RRF在籽粒@500/@1000高于A2但@50略低；TBN的检索/RRF结果未优于A2。结果受现行GO/功能注释的知识泄漏影响。

## 任务完成状态与限制

- 任务1：MiniLM ONNX CPU分批、断点保存和100/1000条试跑通过；25,289条基准/结构化文本向量约3,808秒完成，三字段向量约5,745秒完成。Gemma CPU服务曾处理256/25,229条、耗时约644秒，剩余估算约17.6小时；无GPU，因此E0/E2 EmbeddingGemma全量结果BLOCKED。
- 任务2：E1、E3均已在100轮固定划分上评价；E0、E2 Gemma未完成。修正后的25,289语料覆盖籽粒60/60和TBN 53/53严格映射阳性；历史候选索引仍按每轮原始candidate_common_indices评估。
- 任务3：独立编码并测试了功能描述、GO和表达三字段。GO单独是字段里相对有用的通路；平均融合字段会稀释头部信号。结构域未作为独立字段向量比较（只在完整文本字段中出现）；缺失值未当作零分，排名时作为同分未评分组。
- 任务4：完成10条冻结查询、BM25全文/GO分支、直接与机制检索及等权RRF。直接查询优于机制查询并非一致，且没有证据支持普遍机制扩展收益。
- 任务5：本地原始文献集合存在，但审校链接表只有99条/89基因，均未审校为功能或实验关联；性状自动提及为籽粒1,792条/675基因、TBN 955条/496基因，仍属待审校。无全候选统一、可信基因—文献关联，故不构建文献加分排名。
- 任务6：lowconf 3,157,473条唯一无向边、30,966节点、2,634自环；highconf原始表2,849,794行、27,875端点ID、592自环。highconf覆盖籽粒59/62、TBN 56/57个原始阳性，但未做其逐轮留出评分。两者TotalWeight均未校准，不能当作传播概率。TBN SD为同一lowconf二值图的30,966×57无权距离矩阵，非独立网络。
- 任务7：BLOCKED。没有可靠阴性标签和可辩护的PU先验；对未标记基因直接训练将把未知当阴性，当前注释亦存在目标知识泄漏。本轮没有训练新监督模型。
- 任务8：已生成统一方法表、逐轮配对差异、阳性基因排名变化、来源记录及历史哈希核验。历史输入哈希核验状态计数：`{"UNCHANGED": 14, "PRESENT_HASHED_CURRENT_ONLY": 5}`。

## 建议

暂不把本轮最好看的方法冻结为正式模型。优先建设全候选统一审校的文献—基因证据、明确目标表型的新增阳性和时间独立/外部验证标签；再决定是否继续EmbeddingGemma或highconf网络分支对照。若先做内部候选展示，应清楚标注证据通道与覆盖缺失，不宣称预测准确率。

## 主要文件

- `task_status.csv`、`method_comparison.csv`、`paired_recall_differences.csv`、`gene_level_rank_changes.csv`、`model_and_data_provenance.csv`。
- 详细检索/字段/网络/文献结果与脚本位于 `results/`、`scripts/`、`audit/`、`logs/`。
- `audit/historical_hash_verification.csv`保存历史输入核验。
