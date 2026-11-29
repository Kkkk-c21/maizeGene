# 花期候选基因排序准入审计 v0.1

## 准入决定

暂缓首发花期任务的正例原型建模和正式留出评价。冻结的株高 v0.2 排序程序可复用，但首发终点的严格正例和独立留出证据尚不足。本轮只产出审计数据与证据清单。

| 问题 | 核查结果 |
|---|---|
| 34 个历史正例能否映射 | {inm_positive_unique_mapping}/34 个原始 ID 唯一映射，对应 {inm_unique_v5_genes} 个 B73 v5 基因。其余 ID 为 {inm_positive_unresolved}，保留全部候选映射。 |
| 30 个 GWAS 基因对应多少位点 | {gwas_rows} 条记录、{gwas_priority_genes} 个基因、{gwas_papers} 篇论文、{gwas_studies} 个 Atlas 研究编号。B73 v4 和 v5 分别有 {distinct_v4_markers} 和 {distinct_v5_markers} 个不同物理位点，{repeated_markers} 个位点重复出现。独立 LD 位点数未知。 |
| 两批重叠 | 唯一映射历史正例与优先 GWAS 基因重叠 {historical_gwas_count} 个。历史对照与优先 GWAS 基因重叠 {historical_control_gwas_count} 个。历史正例歧义映射的候选与优先 GWAS 基因交集为 {historical_ambiguous_positive_candidate_gwas_overlap}。 |
| 严格正例 | 核查确认 {strict_functional_genes_all_endpoints} 个 B73 v5 基因有玉米单基因功能证据，来自 {strict_functional_original_papers} 篇主要原始实验论文，其中 {strict_functional_historical_genes} 个属于历史训练正例。广义证据含不同实验终点。首发 DTA50_DAP 的完全同口径正例为 {strict_DTA50_DAP_genes} 个。 |
| 独立验证 | 已证实的合格基因为 {strict_independent_validation_genes} 个。历史训练记录、重复使用材料、行级终点或 LD 缺失均阻止当前验证准入。 |
| Domain / Ortholog / Pan 覆盖 | 广义严格功能基因分别为 {broad_coverage}。完全同口径正例分别为 {first_coverage}。这里计算的是原始模态覆盖，实际可评分率需要以后在训练折内确认。 |
| 现在能否运行正例原型模型 | 接口和特征具备技术条件。当前可做证据检索和后续方法开发，首发任务种子与留出均未达到可评价条件。 |

## 表型边界

首发任务建议采用 **DTA50_DAP**，即播种到 50% 植株开始散粉的日历天数。记录光周期、地点、年份、材料、胁迫、重复与小区定义。个体首次散粉、出苗起算、热时和长短日差值分别保留。抽雄是雄穗可见或抽出的事件，散粉是开花事件。吐丝、ASI、花转变叶数以及未定义的 flowering time 维持独立终点。已有文献可用来确认方案的可操作性，但项目需要逐条复核历史记录的测量协议。Barrero Farfan 等给出了地块 50% 散粉和吐丝口径。Bouchet 等还分别报告了日历时间和按温度定义的热时。 [Barrero Farfan 等](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0117737) · [Bouchet 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC5315527/)

## 证据和排除

- **IntegrativeNetworkMap**。作者的文本清单和训练工作簿在 68 个 ID 和原始标签上逐一一致。工作簿属于原始模型的训练材料。34 个标签 0 作为未标注对照保留。公开的训练文件没有逐基因引用。已查实的原始实验另列 PMID、DOI、处理、表型和方向。论文补充表 11 是继续查证未决记录的入口。未核实原始实验的历史正例维持待复核。作者论文另有补充表 13–14 的田间实验数据，曾用于该研究的验证，纳入新项目需先证明基因与原型种子、其他历史验证和共享试验材料的独立性。 [作者训练清单](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/INM/Section5/data/traingene-34pos%2B34neg.txt) · [原始论文及补充表](https://www.nature.com/articles/s41588-022-01262-1)
- **现有文献表**。花期相关词召回原始证据 {literature_evidence_keyword_rows} 条、标签 {literature_label_keyword_rows} 条。现有审计表召回 {literature_audit_keyword_rows} 条，其中既有人工确认的直接实验锚点 {literature_reviewed_direct_anchors} 条。关键词召回包括宽泛“开花”、吐丝和相关表型，作为待复核线索保留。正式性状注册表未启用花期模型。审计记录了与株高已知划分的基因级重叠，该重叠与花期目标标签历史使用分别解释。
- **GWAS Atlas**。沿用已冻结审计的单一报告基因、唯一 B73 v5 映射、双向坐标转换及转换位点落于报告基因区间四项条件。{gwas_genes_p_le_5e_8} 个基因至少有一条描述性 P ≤ 5×10⁻⁸ 的记录，{gwas_rows_with_original_phenology_locus_match} 条记录已对上原始论文的花期位点与表型。论文原有显著性标准保留单独状态。GWAS 候选级别不随 P 值升为功能正例。缺少方向明确的效应值和逐条终点时，效应方向为未知。单基因归属记录支持定位优先级，因果归属待证。
- **独立性**。同篇论文的多个 Atlas 研究编号不能按独立论文计。Tx714 的三种水分分析复用 346 个测交材料。低磷研究的两年 410 材料分析与合并条目关联。Bouchet 研究明确复用其早期论文的群体。与株高已知划分的来源组重合的花期 GWAS PMID 为 {gwas_pmids_in_height_split_group}。这个结果用于核查论文来源依赖。跨论文材料名称缺少可对齐 accession 名录，表型数据复用仍待查。候选行中确认的研究特异 LD 边界为 {rows_with_study_specific_ld_intervals} 条。审计用同一版本坐标识别完全重复和报告同染色体间距。 [Tx714 研究](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0117737) · [低磷研究](https://link.springer.com/article/10.1007/s00122-018-3108-4) · [Bouchet 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC5315527/)
- **功能证据实例**。ZmCCT9 敲除在自然长日下提前散粉和吐丝。conz1 敲除在不同光周期下效应不同。ZCN8 的过表达、沉默实验以叶数表征花转变。ZmCCT10 功能试验单独登记，与同论文中优先 SNP 的邻近基因证据分开。另列了 ZMM15、phyB1、ZCN3 等需要辨别旁系同源、组合效应或不显著结果的记录。 [ZmCCT9](https://pmc.ncbi.nlm.nih.gov/articles/PMC5777075/) · [conz1](https://onlinelibrary.wiley.com/doi/full/10.1111/pbi.14148) · [ZCN8](https://pmc.ncbi.nlm.nih.gov/articles/PMC3082274/) · [ZmCCT10](https://pmc.ncbi.nlm.nih.gov/articles/PMC3801022/)

## 下一轮的最小方案

1. 先补 INM 补充表 11 及四篇 GWAS 的关联结果表，以位点原始 ID、表型列、材料 accession 和 LD 计算方法为键补齐。按 DTA50_DAP 统一纳入，保留环境和遗传背景。后发表的玉米单基因实验可优先核实，例如 ZmNAL1a。其基因身份、起点与阈值、是否与历史验证集或共享材料重合仍需证明，当前不列入独立验证。 [ZmNAL1a 原始研究](https://doi.org/10.1002/advs.202514635)
2. 首先复用株高 v0.2 的 Domain、Ortholog、Pan 和固定正例相似度。比较单模态、等权百分位分层和固定随机排序。各覆盖组合分别排序并报告弃权。暂不使用 GO 预测作为输入。GWAS 弱证据单独分组；未标注基因和历史对照保持无标签。
3. 正式评价前，按基因、重复 accession 或试验来源、共享表型数据、研究内 LD 区间建立不可拆分组。论文或共享群体完全留出优先，单组不足时保留为案例。特征变换和分位参考仅用开发折。按覆盖组报告正例找回、有效分母和弃权率。对 GWAS 候选的找回率与实验功能找回分开报告。

## 文件和复现

- `flowering_trait_definition.csv` 保存术语、可比较单位和论文层面的表型边界。
- `flowering_seed_review.csv` 保存严格功能证据、待复核记录、历史未标注对照。GWAS 类证据另存 `flowering_gwas_evidence.csv`，保留源行。
- `flowering_id_mapping.csv` 保存原始 ID、目标 ID、歧义及映射依据。
- `flowering_ld_independence.csv` 保存论文、研究、研究对及位点。空白独立位点数表示无证据估计。
- `flowering_feature_coverage.csv` 保存各队列的汇总和非全基因组队列的逐基因覆盖情况。
- `input_manifest.json` 保存来源、输入哈希、规则和统计。用 `SHA256SUMS.txt` 检查交付。

用正式项目的 Python 环境运行审计目录中的 `build_flowering_readiness.py --project D:\cyq\maizeGene --output <新目录>`。如果需要记录项目交接 v1.2 文档哈希，可传入 `--roadmap-v1-2 <文档路径>`。本轮依据项目已有性状审计、株高 v0.2、多性状 v0.3 及已定位的 v1.2 交接资料核对，未把无法定位的 v1.1 原文当作已核验来源。原始论文人工核查结论在 `paper_review.json`，脚本直接使用已登记的证据并重新计算交叉映射、去重与覆盖。
