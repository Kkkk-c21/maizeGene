# MaizeGene 切片策略消融

**切片会改变候选排序，当前证据不足以判断预测 Recall 是否提高。** 已核对历史 S0 基线并完成原模型的切片技术试验。历史卡片和固定 GO 分支中存在直接目标知识，而且缺少针对冻结划分、可按证据来源屏蔽的统一输入。本轮严格预测的 Recall 保留为 NA。

## 历史框架与可追溯程度

| 组件 | 实际实现与来源 |
| --- | --- |
| 文本和向量 | 历史 PlantKG 的 `graphrag_index.json` 保存完整序列化 `text` 与 base64 pooled 向量。44,303 个 `geneId` 顺序和解码后的 44,303×768 个 float32 向量均与 MaizeGene 的 NPY 逐行完全一致。因此可核查实际存档的卡片字串。卡片有 GO、同源及 KEGG；表达与文献段分别见于 30,485 和 24,624 张卡片。原索引无专门 InterPro 描述段。序列化文本与向量对应已确认，发送给编码服务的逐片边界未保存。 |
| S0 切片与聚合 | 原 manifest 指定 `embeddinggemma-300m`、768 维、`length_weighted_mean_l2`、每片最多 1,100 字符，最终每基因一个向量。31,320 张卡片原文本超过 1,100 字符。逐片向量、边界、重叠及分隔符回退规则未恢复。旧 `build_graphrag_embedding_index.mjs` 并未实现对应的本地 `local` 编码，不能据其恢复 S0 逐片评分。 |
| 查询编码和语义分数 | `backend/literature_api.py` 的 `encode_query` 发送原查询文本。基因向量 L2 后与归一化查询向量求余弦，即 A0。最初的检索原型另有 80% 卡片 + 20% 最高可归属论文相关性，早期 RAG＋INM 用的是后来的 A1。A1 将 A0 与 GO、Domain、表达独立索引组合。A2 的语义分支用 A0，本轮复用其三个历史查询向量。 |
| A2 | `GO_Function = 0.5 RR(GO-E) + 0.5 RR(GO-S)`，`A2 = 0.5/(60+r_A0) + 0.5 RR(GO_Function)`。其中 `RR(x)` 在正分时取 `1/(60+平均并列名次)`，零 GO 分支贡献为 0。GO-E 是由当轮训练阳性产生的 GO-BP 富集，GO-S 是 Resnik/BMA 对当轮可注释训练阳性的功能相似性均值。 |
| INM | 籽粒采用无向无自环的完整 lowconf 网络，`N(v)=mean_s[A(v,s)/sqrt(deg(v)·deg(s))]`，每轮 45 个原始 v4 训练种子。TBN 采用作者距离缓存，`SD(v)=sum_s[I(d(v,s)=1)+0.01 I(d(v,s)=2)]`，每轮 46 个训练阳性。DTA 留一使用 4 个训练种子的 N。 |
| 最终融合 | `0.5/(60+r_A2)+0.5/(60+r_INM)`，同分用平均名次，网络零分保留同等 RRF 贡献；评估分界并列使用期望命中。原始籽粒 A1＋N 的全种子表只用于探索性排序，历史逐轮评价来自后来独立存档的 A2＋INM。 |

原始材料和代码定位

- [向量 manifest](D:/cyq/maizeGene/embeddings/maize-gene-emb-768-full/manifest.json:8) · [历史 PlantKG 索引](D:/cyq/1/plant-kg-audit-baseline-20260812/PlantKG-data/maizegdb/embeddings/graphrag_index.json) · [早期 GraphRAG 建库代码](D:/cyq/1/plant-kg-audit-baseline-20260812/plant-kg-audit-baseline-20260812/scripts/rag/build_graphrag_embedding_index.mjs:119)
- [历史卡片抽取与 A0](D:/cyq/maizeGene/experiments/rag_gene_ranking_v1/code/rag_gene_ranking_v1_run.py:41) · [原查询编码](D:/cyq/maizeGene/backend/literature_api.py:84) · [早期 A1＋INM](D:/cyq/maizeGene/experiments/multi_trait_prediction_v1/kernel_rag_inm_fusion_v1/code/kernel_rag_inm_fusion_v1.py:31)
- [A2 实现](D:/cyq/maizeGene/experiments/multi_trait_prediction_v1/GO_functional_ranking_full_v1/code/02_evaluate.py:19) · [INM 逐轮来源与公式](D:/cyq/maizeGene/experiments/multi_trait_prediction_v1/GO_A2_INM_fusion_validation_v1/code/00_prepare.py:25) · [融合与期望并列规则](D:/cyq/maizeGene/experiments/multi_trait_prediction_v1/GO_A2_INM_fusion_validation_v1/code/01_evaluate.py:23)

## S0 历史指标复核

籽粒和 TBN 各以原 100 轮、冻结的共同候选和当轮映射成功阳性为分母。在同一共同空间补算了 A0，A2 和 A2＋INM 的各轮指标与历史记录按 1e-13 以内误差一致。DTA 为 5 个留一案例。表内是**基于当前知识的条件性已知阳性找回**，不同性状/协议的分母不互换。

| 性状 | 方法 | R@50 | R@100 | R@500 | R@1000 | 原始留出阳性可评分覆盖 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 籽粒 | 纯语义 A0 | 0.00% | 3.71% | 7.24% | 13.20% | 96.35% |
| 籽粒 | A2 | 6.15% | 8.75% | 15.55% | 21.22% | 96.35% |
| 籽粒 | A2＋INM | 5.12% | 8.71% | 22.83% | 32.62% | 96.35% |
| TBN | 纯语义 A0 | 8.67% | 14.50% | 28.63% | 37.69% | 94.00% |
| TBN | A2 | 13.01% | 16.98% | 31.58% | 41.19% | 94.00% |
| TBN | A2＋INM | 11.85% | 15.50% | 28.44% | 42.13% | 94.00% |
| DTA 5 例 | 纯语义 A0 | 0/5 | 0/5 | 0/5 | 0/5 | 100% |
| DTA 5 例 | A2 | 2/5 | 2/5 | 3/5 | 3/5 | 100% |
| DTA 5 例 | A2＋INM | 1/5 | 2/5 | 3/5 | 3/5 | 100% |

## S1 至 S5 切片、覆盖和计算成本

32 个基因按基因卡片长短分四组，每组固定哈希抽 8 个，排除冻结划分中的所有可识别测试基因。S1 保留整个功能描述，S2 按独立的功能描述语句/分号切分，S3 提取具有机制词的功能条目及卡片实际已有 KEGG ID 的本地名称，S4 使用表达组织、时期、FPKM 和卡片已有的 GO-BP 条目，S5 合并以上切片并去掉完全相同的文本。未利用外部模型生成新的功能结论。S5 另按相同文本集合拼成一个输入，控制改变证据字段本身的影响。S1 至 S5 的空文本不编码，评分留空。

| 策略 | 全 44,303 基因有文本 | 全量去重需编码的文本 | 按实测技术吞吐外推 |
| --- | ---: | ---: | ---: |
| S0 原向量 | 44,303（100%） | 原始逐片输入数量未知 | 复用 44,303 个向量，无新增编码 |
| S1 完整功能描述 | 30,851（69.64%） | 12,994 | 约 0.37 小时 |
| S2 独立功能条目 | 30,851（69.64%） | 5,921 | 约 0.17 小时 |
| S3 机制及通路 | 13,989（31.58%） | 1,116 | 约 0.03 小时 |
| S4 组织、时期与过程 | 33,662（75.98%） | 83,853 | 约 2.42 小时 |
| S5 多粒度 | 35,300（79.68%） | 101,607 | 约 2.93 小时 |
| S5 同文本拼接 | 35,300（79.68%） | 32,492 | 约 0.94 小时 |

原 EmbeddingGemma GGUF 哈希匹配，CPU 技术试验在 26.38 秒内编码了 254 个去重文本，三种性状分别复用原查询；上表是按该混合批次吞吐进行的粗略外推，未计不同长度和按折证据隔离。服务已停止。没有编码任何文献库内容。

## 聚合、消融与知识隔离

- 采用 `max`、`mean` 和 `top3_mean`，不足三片时取已有片的均值。S5 中，不同查询的最大值与切片数的 Spearman 相关为 **0.37–0.54**，均值为 **0.12–0.17**，Top3 均值为 **0.54–0.63**。同一个基因的全部切片最大值相比均匀抽 3 片的期望最大值高 **0.033–0.036** 个余弦分数，直接显示切片机会数会影响聚合结果。这是样本内的偏倚诊断，未按该信号选择部署方法。
- S5 同内容拆分与拼接，在 25 个有文本样本上的均值聚合排名 Spearman 为籽粒 **0.574**、TBN **0.671**、DTA **0.344**。去掉 S4 后，在有共同文本的 24 个样本上与原 S5 的相关为 **0.672、0.787、0.590**。两组对照分别测量分段本身的影响和组织/时期/过程来源的影响。
- 在冻结的 205 个历史划分上，把技术样本中可比较的基因使用原 GO-Function、INM 分数和固定 RRF 重排。S5 均值相对 S0 在每个性状有 16 个共同样本，排名 Spearman 如下。三个性状中，融合后的排名都比纯语义更接近 S0，说明固定的 GO 和网络分支在这个样本上减弱了切片引起的排名波动。样本不含留出阳性，表中相关系数不评价预测表现。

| 性状 | 纯语义 | A2 | A2＋INM |
| --- | ---: | ---: | ---: |
| 籽粒 | 0.488 | 0.726 | 0.832 |
| TBN | 0.309 | 0.627 | 0.757 |
| DTA | 0.415 | 0.773 | 0.783 |

- 审计了覆盖七个性状的 32 个来源分组划分，以及历史留出涉及的 135 条不同性状—基因。已有人工口径下标记的直接目标 GO 包括籽粒 **12** 个、DTA **2** 个。卡片 GO/标题筛查还发现籽粒相关、TBN 相关文本。其他性状的证据没有足够注释来源判定，不能据未命中短语或未找到相同 PMID 认定已隔离。分组可以阻止同一论文的标签记录出现在训练种子中，无法清理编入旧向量或固定 GO 缓存的答案。
- 原 S0 的基因 pooled 向量无法拆解并保留当时精确语料，同时屏蔽测试答案。S1 至 S5 的重新切片也不会自行清除功能描述、通路或 GO 中的已知答案。固定 GO 特征的 A2 和融合分支仍继承这一限制。若要完成严格性能对比，需冻结可以按来源隔离的卡片/候选文本及 GO 注释，并在同一受控文本上用可复现的 1,100 字符基准重新编码；对照使用原模型、固定划分、网络和 RRF，不需要重建文献索引。

## 结果文件

- [历史 S0 指标](D:/cyq/maizeGene/experiments/rag_chunking_ablation_v1/historical_recall_s0.csv) · [逐轮明细](D:/cyq/maizeGene/experiments/rag_chunking_ablation_v1/historical_recall_per_split.csv)
- [严格评价准入及 Recall 状态](D:/cyq/maizeGene/experiments/rag_chunking_ablation_v1/strict_prediction_eligibility.csv) · [逐性状—基因泄漏筛查](D:/cyq/maizeGene/experiments/rag_chunking_ablation_v1/test_evidence_screen.csv)
- [全量覆盖与工作量](D:/cyq/maizeGene/experiments/rag_chunking_ablation_v1/chunk_coverage_and_workload.csv) · [编码成本](D:/cyq/maizeGene/experiments/rag_chunking_ablation_v1/pilot_computational_cost.csv)
- [切片数偏倚](D:/cyq/maizeGene/experiments/rag_chunking_ablation_v1/pilot_chunk_count_bias.csv) · [证据消融](D:/cyq/maizeGene/experiments/rag_chunking_ablation_v1/pilot_evidence_and_segmentation_ablation.csv) · [A2 与融合排名变化](D:/cyq/maizeGene/experiments/rag_chunking_ablation_v1/pilot_a2_and_fusion_rank_sensitivity.csv)

校验通过。复核了 18 份核心输入哈希、615 条历史指标记录的唯一键以及 11,070 条技术排序比较。首次准备时，预设卡片长度分组有一组为空。根据全库字符长度分布修正了该分组后再抽样，未查阅指标选择抽样范围。历史实验和正式网站文件只读。
