# 花期A2＋INM：第一阶段准入审计与阻断报告

日期：2026-11-26。当前状态：**第一阶段审计完成；阶段二至四BLOCKED，未生成100轮评价或探索性预测。**

依据用户要求“如果无法建立来源清楚的阳性集合，停止模型评价”，本轮没有合并34/31/10三批记录来凑样本量；没有训练历史五模型、生成A0查询向量、构建GO画像、计算N或融合。

## 1. 找回的原始标签、来源与重叠

- 作者原68标签：`D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\flowering_reproduction\inputs\traingene-34pos+34neg.txt`；训练工作簿`D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\flowering_reproduction\inputs\train.xlsx`。逐ID/标签与原始补充工作簿`D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\flowering_reproduction\full_prediction_20261123\publication\41588_2022_1262_MOESM3_ESM.xlsx`的Supplementary Table11一致（34正、34对照）。本轮直接读取原表，不只相信文件名。
- 历史31：`D:\cyq\maizeGene\experiments\gene_trait_v1\inm_flowering_transfer_v0_1\label_mapping.csv`中旧映射/准入成功的31个原34阳性；`D:\cyq\maizeGene\experiments\gene_trait_v1\inm_flowering_transfer_v0_1\splits.csv`的重复随机/家族代理留出确实覆盖这些31个。它们不是额外31个新发现或外部独立测试基因。
- 广义10：`D:\cyq\maizeGene\experiments\gene_trait_v1\flowering_readiness_v0_1\flowering_seed_review.csv`中10条`strict_functional_positive`及`D:\cyq\maizeGene\experiments\gene_trait_v1\flowering_readiness_v0_1\paper_review.json`的原始论文/干预记录。这里“strict”是旧广义功能审校类别，不自动等于本轮统一花期终点。9条来自原训练阳性；另1条是原生v5的ZmCCT10。

| 集合A / B | 原始ID重叠 | 本轮严格v5重叠 |
|---|---:|---:|
| AUTHOR_POS34 / HISTORICAL_USED_POS31 | 31 | 31 |
| AUTHOR_POS34 / BROAD_FUNCTION10 | 9 | 9 |
| HISTORICAL_USED_POS31 / BROAD_FUNCTION10 | 9 | 9 |

原作者方法明确把“玉米已克隆花期基因”和“其他物种已克隆花期基因的玉米同源基因”合编为训练集。因此34个作者正标签不等于34个经玉米干预实验证实的时序功能正例。其余引用还涉及关联、表达、花器官形态或联合突变；逐基因保留原引用及待核状态，不升级证据。

34个原label=0保留为历史弱对照/未标注背景，不能自动认作经过功能实验排除花期作用的真实阴性。未将旧训练/留出记录冒称新独立标签；未访问封存测试标签。

## 2. 严格ID核对与网络/BP覆盖

本轮主来源优先复用既有MaizeMine全局双向唯一且无跨来源冲突的映射；仅对原始导出未收录的基因，允许有直接文件证据的MaizeGDB官方双向唯一补充，并确保与已有接受配对无冲突。无法唯一的条目排除。所有新增身份裁定只写本目录，没有改变全局旧映射。

- ZmCCT9：MaizeMine原导出未收录，不等于生物身份不明。官方B73v4_to_B73v5 TSV确认`Zm00001d000176 ↔ Zm00001eb391230`双向唯一，且无MaizeMine反向冲突，因此作为有依据的补充接受。
- 原旧表中3个歧义阳性（Zm00001d049543、Zm00001d023420、Zm00001d047761）已可由现有MaizeMine审定唯一配对；这解释了当前34全部可映射，而历史用于分类的仍是31。不是重新猜选旧歧义目标。
- 对照BRK1（Zm00001d018535）仍为一对多，不强配。当前34弱对照有33个接受v5。

| 来源集合 | 记录 | 严格v5 / 44303 | 严格v5且在完整INM | 有BP |
|---|---:|---:|---:|---:|
| AUTHOR_POS34 | 34 | 34 / 34 | 34 | 32 |
| AUTHOR_CONTROL34 | 34 | 33 / 33 | 33 | 29 |
| HISTORICAL_USED_POS31 | 31 | 31 / 31 | 31 | 30 |
| BROAD_FUNCTION10 | 10 | 10 / 10 | 9 | 10 |

网络覆盖使用前两性状同一份完整lowconf30966节点轴，未构建新网络，也没有拿Section5历史高置信度层/五分类器与本轮N说成同一模型。广义10中ZmCCT10虽有原生v5和严格反向IDZm00001d024909，但不在此完整lowconf节点轴，故网络共同池只有9个；不能伪造网络分数或强纳入。

数据规模和历史身份已核实，不代表模型准入通过；所有缺失/排除都有原始ID及原因。源记录109条（68＋31＋10），高度重叠，不能当109个独立基因。

## 3. 表型定义问题：为何本轮不启动评价

**本轮没有额外强制DTA50_DAP。** 旧报告的“完全匹配DTA50_DAP=0”仅保留为历史背景。真正未解决的是：尚未在评价前建立清楚、可追溯且一致的本轮阳性入组定义，不能把同源、花器官形态、叶数代理、DTT、DTS、ASI和实际散粉开花时序混作同一标签。

在功能关联（二元）任务中，时间单位不同可在事先定义的同一实际事件下分层纳入；但必须先确认测量事件、起点、阈值、单位、材料、光周期及干预，而不是为增加阳性数默认混合。当前10条旧功能记录如下：

| 基因 | 原始论文 | 已登记终点 | 当前缺口/范围 |
|---|---|---|---|
| conz1 (Zm00001d045735) | [PMID 37558498](https://onlinelibrary.wiley.com/doi/full/10.1111/pbi.14148); DOI 10.1111/pbi.14148 | DTA | DTA_EXPLICIT_DAY_REFERENCE_AND_EVENT_THRESHOLD_TO_REGISTER |
| phyB2 (Zm00001d047632) | [PMID 17181778](https://onlinelibrary.wiley.com/doi/pdfdirect/10.1111/j.1365-313X.2006.02962.x); DOI 10.1111/j.1365-313X.2006.02962.x | flowering time in days after sowing | DAYS_FROM_SOWING_BUT_FLOWERING_EVENT_THRESHOLD_UNRESOLVED |
| ZmCCT9/cct2 (Zm00001d000176) | [PMID 29279404](https://pmc.ncbi.nlm.nih.gov/articles/PMC5777075/); DOI 10.1073/pnas.1718058115 | DTA;DTS | DTA_AND_DTS_REPORTED_SPLIT_EVENTS_REQUIRED |
| ZCN8 (Zm00001d010752) | [PMID 21441432](https://pmc.ncbi.nlm.nih.gov/articles/PMC3082274/); DOI 10.1105/tpc.110.081406 | floral transition proxy: total leaf number | LEAF_NUMBER_TRANSITION_PROXY_NOT_TIMING |
| ZmMADS1 (Zm00001d048474) | [PMID 27457125](https://pmc.ncbi.nlm.nih.gov/articles/PMC5074603/); DOI 10.1104/pp.16.00285 | flowering and floral transition measures; see strong overexpression treatment | MIXED_FLOWERING_TRANSITION_MEASURES_REQUIRES_ORIGINAL_DATA |
| ZCN2 (Zm00001d050649) | [PMID 20200067](https://pubmed.ncbi.nlm.nih.gov/20200067/); DOI 10.1104/pp.110.154211 | flowering time under ectopic expression; growing degree units | THERMAL_TIME_GDU_NOT_CALENDAR_DTA |
| gi1 (Zm00001d008826) | [PMID 23336247](https://onlinelibrary.wiley.com/doi/abs/10.1111/pce.12067); DOI 10.1111/pce.12067 | flowering time with anthesis and silking observations | ANTHESIS_AND_SILKING_OBSERVED_REFERENCE_TIME_UNRESOLVED |
| elm1 (Zm00001d011876) | [PMID 12226496](https://pmc.ncbi.nlm.nih.gov/articles/PMC166549/); DOI 10.1104/pp.006411 | flowering time under long days | FLOWERING_LONGDAY_EVENT_AND_UNIT_NOT_IN_CURRENT_RECORD |
| d9 (Zm00001d013465) | [PMID 20937610](https://pubmed.ncbi.nlm.nih.gov/20937610/); DOI 10.1093/pcp/pcq153 | flowering time under maize overexpression | OVEREXPRESSION_FLOWERING_EVENT_AND_UNIT_NOT_IN_CURRENT_RECORD |
| ZmCCT10/cct1 (Zm00001eb418700) | [PMID 24089449](https://pmc.ncbi.nlm.nih.gov/articles/PMC3801022/); DOI 10.1073/pnas.1310949110 | DTA from transplantation under long days; DTT in follow-up experiment | DTA_FROM_TRANSPLANTATION_AND_DTT_FOLLOWUP_DISTINCT |

- ZCN8以总叶数代理花转变，不能直接当开花天数；ZCN2使用热时。ZmCCT10包含移栽起算DTA及后续DTT，需拆开；GI1混有散粉/吐丝观察，其余若干记录未给当前所需事件/单位/阈值。
- 当前摘要级登记中只有ZmCCT9与CONZ1明确写DTA；这不是断言玉米只有两个花期功能基因，也不是否定其余功能实验。它表示现有可直接对齐的元数据不足以锁定完整同终点队列。仅有两条候选时，非空留出将使GO-E训练阳性不足既有最低支持2的规则，不能通过放宽规则或混入代理终点来凑比较。
- 尝试有界补查ELM1/GI1等原始方法：初始网页返回验证/空内容，官方替代元数据及ELM1全文请求又超时，按两次停止规则不再请求。PHYB原始摘要支持花转变功能，但没有据摘要猜出散粉测量协议。失败回执完整保留，不把未知字段补成数值或函数。
- 当前准入数0指“本轮同一任务、可直接启动评价的固定队列尚未建立”，不是已知功能证据为0。广义功能证据10条仍保留、严格v5全部可用；无需否定这些来源来解释阻断。

## 4. 用户六个问题的当前回答

1. **花期A2单独表现：未评价，Recall/AP均无有效结果。** 未生成静态A2去回测已有阳性。
2. **加入INM后Top50/100/500改善还是下降：未评价，不能沿用籽粒/TBN的数字，也不能由旧LR/五模型结果推断。**
3. **网络补充哪些花期阳性：尚无本轮逐轮结果，不能列作新增找回。** 映射/网内覆盖只是技术可用性。
4. **直接GO答案影响多大：本轮未计算，不能量化。** 当前GO和2026旧卡片/文献可能已有花期功能，未来必须分层；即使完成，也只能称当前注释下条件性留出已知阳性找回。
5. **网站默认排序：没有依据选择本轮A2或融合为默认。** 可以保留既有已审核证据检索入口及清晰标注的历史探索结果，但不能冒称本轮已验证模型。
6. **测试版上线：本轮模型路线未达到条件。** 缺固定且来源/事件清楚的阳性队列、逐轮共同候选与分母、完成100轮配对/并列处理、独立数值校验及可追溯最终表。本轮未操作网站或服务器。

## 5. 最小恢复条件

- 先在原始论文Methods/图表中补齐10条的实际事件/时间起点/阈值与单位，分别保留DTA、DTT、DTS、ASI、热时和叶数代理；可明确一个较广义但单一生物学事件的任务，但不能在看到Recall后再改定义。
- 对原34中其余候选核实玉米单基因实际时序干预，不能把同源或关联升级。随后选择能够支持非空训练/测试及既有GO-E规则的队列；不足时报告小样本限制或继续暂停。
- 新ZmCCT9官方补充只在新实验身份表内接受，不回写旧31标签、向量或全局映射；ZmCCT10不在本网络共同池的情况持续单列。
- 标签准入通过后再预先固定100轮划分、六种方法、候选集合、并列规则和原0.5/0.5、k60；不根据结果改权重，不重训五分类器。

## 文件与范围

- stage1_label_registry.csv：109条来源记录、严格ID、原始引用、既有功能证据、终点和覆盖。
- stage1_cohort_overlap.csv / stage1_coverage_summary.csv：集合关系及实际分母。
- stage1_phenotype_scope_audit.csv、stage1/author34_evidence_adjudication.csv：不得混合的表型/证据。
- stage1/official_fallback_identity_evidence.csv：ZmCCT9官方双向唯一证据；mapping_changes_from_legacy.csv保留历史差异。
- audit/evaluation_gate.json：BLOCKED；references保存有限补查失败，不再重试。
- 本轮不创建五份未运行的评分/指标CSV；不是填0、填虚假排名或空表伪装成功。见stage1/requested_output_status.csv。
- 所有新文件仅位于本目录；历史输入、模型、服务器、Neo4j、网站、jxcgj均未修改。
