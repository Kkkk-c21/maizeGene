# MaizeGene-Trait Similarity Ranker v0.1

## 入组与留出

重读本地 GWAS 快照并核对压缩文件和审计表 SHA256。株高共有 3,908 条源位置记录，来自 24 篇论文。316 个有唯一映射的宽候选来自 10 篇论文、29 个有映射记录的 StudyId，与已有同主题基因对重叠 0 个。
原审计优先层为 94 个基因。锁定的 B 级弱候选为 39 个，来自 5 篇论文、3 个保守来源组。要求报告单一基因、坐标双向确认落入基因体及 P 值有效。P 值保留各研究原口径。苗期低磷群体与候选提名来源存在特征依赖风险的 GEM 研究进入证据保留层。
训练 **29**，验证 **4**，GWAS 测试 **6**，单独封存的玉米功能案例 **3**。GWAS 测试预先指定来源明确的 Shoepeg 群体。验证组按最接近 15% 的整组组合选取，其余为训练。三个集合的基因 ID 互斥。重复报告基因、共享精确位点和疑似复用群体均参与来源组连通合并。
宽候选论文有 12 个已报告群体集合和 6 个保守来源组。2 个基因跨 PMID 重复。完全独立的群体数量不可确认。统一 LD 区块数不可确定。队列整体分配和精确位置去重只能部分防止泄漏。原论文的 LD 窗口、局部验证或 QTL 不能自动转换为跨研究可比较区块。

- PMID 25714370 · Tx714 testcross of 346 lines from two panels · 宽候选 2，优先 2，准入 2。 Irrigated and non-irrigated reuse the same testcross material. Goodman and other diversity panel ancestry. Conservatively grouped with WiDiv for possible accession reuse. [原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4340625/)
- PMID 27379126 · 258 inbreds, Tangsipingtou, Reid, and CIMMYT · 宽候选 6，优先 6，准入 6。 Field height measured from soil to main inflorescence tip. Paper also used linkage/NIL materials. Specific overlap with other global panels unresolved. [原文](https://doi.org/10.3389/fpls.2016.00833)
- PMID 27825295 · Chinese NAM and US NAM · 宽候选 65，优先 0，准入 0。 Repeated water regimes within each NAM. CN and US NAM populations can share founders. None pass strict row-based mapping criteria in the audit. [原文](https://pubmed.ncbi.nlm.nih.gov/27825295/)
- PMID 28676808 · GEM exotic donor BC families and BC-derived DH, B47 and Z51 · 宽候选 38，优先 37，准入 0。 Source uses rice/Arabidopsis reciprocal BLAST nomination and 1 Mb co-localization for hormone candidates. The Atlas field cannot separate nomination routes at every row. Quarantined from all scored labels. Exact repeated genes with Shoepeg keep the source cluster connected. [原文](https://doi.org/10.3389/fpls.2017.01039)
- PMID 29754325 · Field low/normal P, two natural panels 475 and 410 · 宽候选 45，优先 23，准入 23。 Combined 885 entry reuses both component panels. Field environment and P condition retained. Distinct adult P contexts remain a label-shift limitation. [原文](https://doi.org/10.1007/s00122-018-3108-4)
- PMID 30704393 · WiDiv-942 (field subset) · 宽候选 7，优先 2，准入 2。 800 were phenotyped from WiDiv-942, with height BLUP across years. Material overlap with Tx714 donors is unresolved and conservatively grouped. [原文](https://doi.org/10.1186/s12870-019-1653-x)
- PMID 31590656 · Shoepeg landrace PI 269743 · 宽候选 7，优先 6，准入 6。 Named accession and within-population sp-GWAS plus BSA. This is the predefined external holdout anchor. BSA is not a functional assay. Two genes also occur in the quarantined GEM paper. [原文](https://doi.org/10.1186/s12870-019-2000-y)
- PMID 31640296 · 300 maize F1 hybrids · 宽候选 2，优先 0，准入 0。 Possible shared founders with Chinese panels cannot be excluded. No row qualifies for the strict set. [原文](https://doi.org/10.3390/plants8100432)
- PMID 33016582 · 356 elite lines, greenhouse low-P seedlings · 宽候选 128，优先 20，准入 0。 Seedling height and treatment ratios remain separate from mature field height. Reuses previously characterized inbred panel, direct overlap with 29754325 unresolved. [原文](https://doi.org/10.3835/plantgenome2019.06.0039)
- PMID 35205395 · 879 genotyped DH lines, 26 populations analyzed as a combined panel · 宽候选 18，优先 0，准入 0。 WW and WS use the same DH collection. No row qualifies for the strict set. [原文](https://doi.org/10.3390/genes13020351)

## 冻结预测与评价

冻结预测 SHA256 为 0b66e233d50f8c03af824476c8402c1be39a42ccfac0e9f8501e7bd87229ed73。评价进程核对预测收据、配置、输入及划分锁后，才打开本轮封存标签。评分进程只读取特征和训练种子 ID。主模型按可评分模态等权，均值使用最多 5 个可比较种子。零相似度在适用模态中保留，无可比较模态时弃权。模型评分表示相似性。
评价从共同候选全集移除训练种子。全体候选口径中，弃权基因在分母中保留，且无法成为前 K 命中。共同覆盖口径限制到三模态均可评分的基因。相同分数按基因 ID 确定展示顺序，另报告同分组均匀排列期望 Recall；中位排名使用同分中位名次。HitRate 指至少找回一个基因的来源组比例。研究组不足以估计稳定的组级区间。

| 集合 | 候选范围 | 方法 | 已知候选可评分/分母 | 可评分/候选全集 | 命中 @20/50/100 | Recall @20/50/100 | 组 HitRate @20/50/100 | 可评分中位排名 |
|---|---|---|---:|---:|---:|---:|---:|---:|
| validation | all_non_training_genes | domain | 4/4 | 27,485/44,274 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 14999.0 |
| validation | all_non_training_genes | ortholog | 4/4 | 29,945/44,274 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 14544.0 |
| validation | all_non_training_genes | pan | 4/4 | 36,029/44,274 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 19194.75 |
| validation | all_non_training_genes | fusion | 4/4 | 38,042/44,274 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 18266.0 |
| validation | all_non_training_genes | random | 4/4 | 44,274/44,274 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 37069.0 |
| validation | common_all_three_modalities | domain | 4/4 | 23,606/23,606 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 12944.0 |
| validation | common_all_three_modalities | ortholog | 4/4 | 23,606/23,606 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 12379.5 |
| validation | common_all_three_modalities | pan | 4/4 | 23,606/23,606 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 15869.5 |
| validation | common_all_three_modalities | fusion | 4/4 | 23,606/23,606 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 12794.5 |
| validation | common_all_three_modalities | random | 4/4 | 23,606/23,606 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 19769.5 |
| test | all_non_training_genes | domain | 6/6 | 27,485/44,274 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 14999.0 |
| test | all_non_training_genes | ortholog | 5/6 | 29,945/44,274 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 10848.0 |
| test | all_non_training_genes | pan | 6/6 | 36,029/44,274 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 12409.5 |
| test | all_non_training_genes | fusion | 6/6 | 38,042/44,274 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 15292.0 |
| test | all_non_training_genes | random | 6/6 | 44,274/44,274 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 18027.0 |
| test | common_all_three_modalities | domain | 5/5 | 23,606/23,606 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 12944.0 |
| test | common_all_three_modalities | ortholog | 5/5 | 23,606/23,606 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 9412.0 |
| test | common_all_three_modalities | pan | 5/5 | 23,606/23,606 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 10375.0 |
| test | common_all_three_modalities | fusion | 5/5 | 23,606/23,606 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 7782.0 |
| test | common_all_three_modalities | random | 5/5 | 23,606/23,606 | 0/0/0 | 0.0000/0.0000/0.0000 | 0.0000/0.0000/0.0000 | 5353.0 |

全体候选口径下，融合找回 **0 / 0 / 0** 个测试 GWAS 候选（K=20/50/100，分母 6，可评分 6）。在完整留出集合中，可评分正例的中位排名最低的单模态为 **ortholog**（10848.0）。共同可评分集合中单模态最低中位排名为 **ortholog**（9412.0）。中位数是描述性比较，完整集合中的可评分分母可能不同。各模态保持等权配置。

## 独立于种子的玉米功能实验案例

- fzt/dcl101 · Zm00001eb001570 · 融合排名 7014（同分区间 7014–7014）。 [玉米原始实验](https://pmc.ncbi.nlm.nih.gov/articles/PMC4311206/)
- par1 · Zm00001eb034820 · 融合排名 18087（同分区间 18087–18087）。 [玉米原始实验](https://pmc.ncbi.nlm.nih.gov/articles/PMC11780886/)
- br2 · Zm00001eb038710 · 融合排名 10482（同分区间 10482–10482）。 [玉米原始实验](https://doi.org/10.1007/s00299-019-02498-8)

只报告这几个单基因案例。候选找回评价的标签是原研究的 GWAS 基因候选，未标注基因保持未标注。

## 全基因组与探索性候选

覆盖 44,303 个基因。Domain 27,512，Ortholog 29,973，Pan 36,057，融合 38,071，弃权 6,232（14.07%）。稻麦同源输入为 Ensembl Compara 冻结统计，高粱和拟南芥矩阵缺失。Pan 模态用分组和模型成员数量，当前快照缺少可验证的材料级映射。
无已收录株高证据且可评分的探索性候选为 **37,613** 个。另有 6,226 个无已收录证据的基因弃权。筛选排除宽口径 GWAS、已映射文献记录、审计映射备选、训练和全部留出基因。最高的五条如下，同分区间可用于判断排名分辨率。

- Zm00001eb403410 · 融合 0.999917817617 · 全基因组排名 1（同分 1–1） · ortholog
- Zm00001eb218660 · 融合 0.999813252682 · 全基因组排名 2（同分 2–2） · ortholog
- Zm00001eb213940 · 融合 0.999786177586 · 全基因组排名 3（同分 3–4） · ortholog
- Zm00001eb424570 · 融合 0.999786177586 · 全基因组排名 4（同分 3–4） · ortholog
- Zm00001eb396190 · 融合 0.999614150166 · 全基因组排名 5（同分 5–5） · ortholog

现有群体隔离与功能样本仍不足以支持监督训练或独立生物学准确率估计。
