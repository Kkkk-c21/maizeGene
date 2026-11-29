# 阳性标签来源审计

日期：2026-11-26。仅建立证据登记与验证可行性分层；没有训练、重新检索、计算融合Recall或改变历史输入。

## 冻结和覆盖

- 历史独立校验：`D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\historical_issue_resolution_v1\audit\final_independent_validation.json` 为PASS；原输出清单与129项受监控输入哈希复核通过。本轮冻结150份关键文件，清单为 `baseline_freeze_manifest.csv`。
- 原始阳性逐条登记119条：籽粒62、TBN57；不纳入TBN63个对照。119条均在INM网内。严格v5为60/53；不因映射缺失删除原始阳性。
- 籽粒作者Supplementary Table 8含63条，原62个网络种子均能精确对应。56条可在已有本地论文主表匹配被引用的论文标题、DOI和PMID；这不等于已逐篇确认因果证据。
- TBN作者正文XML及参考文献已取得。Supplementary Data 11官方附件连续两次TLS失败，按停止条件不再请求。仅对5个有官方别名/原ID链及作者参考文献支持的基因确定候选原始论文，余52条逐基因原始来源保持NA。
- 固定最多10个来源明确的可行性样本：5籽粒、5TBN；选择依据为来源和ID链完整性，并刻意保留2个未映射籽粒基因，不看模型排名或召回。

## 证据等级与不同分母

| 性状 | 原始阳性 | A | B | C | D | 本轮单基因目标功能核实 | 严格v5 | 功能核实且严格v5 | 当前可用独立测试 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| kernel | 62 | 5 | 0 | 0 | 57 | 5 | 60 | 3 | 0 |
| TBN | 57 | 2 | 3 | 0 | 52 | 2 | 53 | 2 | 0 |

- A：本轮已核实单基因目标功能干预、论文身份和可追溯出版日期。B：有真实功能干预支持，但目标终点、单基因效应或实验数据版本不完整。C仅在实际确认关联而未确认功能时使用；本轮无已完成此类判定的记录。D为尚未完成原始功能核验，不能解释为非功能基因，也不能当作阴性。
- A共7条不是119条中真正功能基因的穷尽总数，而是本轮最多10个样本的严格核实下限。TBN另3条B有分枝功能支持；不能把联合突变、宽泛花序结构功能自动当作独立单基因TBN定量验证。
- `candidate_original_paper_year`是本地匹配记录的出版年；`verified_source_first_publication_date`来自Europe PMC官方元数据。电子发表年可不同于卷期年，均不直接视为全球最早功能发现。未证明最早性的119条`earliest_global_report_*`全部NA。
- 113是可在当前RAG/网络ID框架内技术对齐的记录数；5是本轮单基因目标功能已核实且严格v5的记录数；合法独立验证样本数为0。三种分母不能混用。

## 10个样本的原始研究核查

| 性状/基因 | 原始ID | v5 | 等级 | 单基因目标验证 | 原始研究 | 日期 |
|---|---|---|---|---|---|---|
| kernel/EMP12 | Zm00001d002098 | Zm00001eb068720 | A | YES | [PMID 30535370](https://pubmed.ncbi.nlm.nih.gov/30535370/); DOI 10.1093/jxb/ery432 | 2019-02-01 |
| kernel/DEK37 | Zm00001d003543 | Zm00001eb081680 | A | YES | [PMID 29301905](https://pubmed.ncbi.nlm.nih.gov/29301905/); DOI 10.1534/genetics.117.300602 | 2018-01-04 |
| kernel/DEK40 | Zm00001d011478 | Zm00001eb359370 | A | YES | [PMID 31189659](https://pubmed.ncbi.nlm.nih.gov/31189659/); DOI 10.1104/pp.18.01419 | 2019-06-12 |
| kernel/ZMSWEET4C | Zm00001d015912 | NA | A | YES | [PMID 26523777](https://pubmed.ncbi.nlm.nih.gov/26523777/); DOI 10.1038/ng.3422 | 2015-11-02 |
| kernel/EMP11 | Zm00001d052450 | NA | A | YES | [PMID 28981788](https://pubmed.ncbi.nlm.nih.gov/28981788/); DOI 10.1093/jxb/erx212 | 2017-07-01 |
| TBN/vt2 | Zm00001d008700 | Zm00001eb336530 | A | YES | [PMID 21335375](https://pubmed.ncbi.nlm.nih.gov/21335375/); DOI 10.1105/tpc.110.075267 | 2011-02-18 |
| TBN/ra1 | Zm00001d020430 | Zm00001eb312340 | B | NA | [PMID 16041362](https://pubmed.ncbi.nlm.nih.gov/16041362/); DOI 10.1038/nature03892 | 2005-07-24 |
| TBN/ra3 | Zm00001d022193 | Zm00001eb327910 | B | NA | [PMID 16688177](https://pubmed.ncbi.nlm.nih.gov/16688177/); DOI 10.1038/nature04725 | 2006-05-01 |
| TBN/ub2 | Zm00001d031451 | Zm00001eb035030 | B | NA | [PMID 25512525](https://pubmed.ncbi.nlm.nih.gov/25512525/); DOI 10.1073/pnas.1407401112 | 2014-12-15 |
| TBN/spi1 | Zm00001d044069 | Zm00001eb158550 | A | YES | [PMID 18799737](https://pubmed.ncbi.nlm.nih.gov/18799737/); DOI 10.1073/pnas.0805596105 | 2008-09-17 |

具体干预、物种、表型终点与阅读范围见 `tables/pilot10_primary_adjudication.csv`。DEK40有转基因功能互补；EMP12/DEK37/EMP11及SWEET4c有玉米突变体种子表型。SPI1、VT2分别有单突变体分枝表型/定量图；UB2摘要强调双/三突变，不能升级为孤立UB2的TBN效应。RA1/RA3论文确实研究花序分枝功能，但本轮未完整审阅其单基因定量TBN和原始数据。

## 两个未严格映射籽粒基因

- Zm00001d015912 / ZmSWEET4c：原MaizeMine导出无目标，现有官方交叉表也未给出可接受严格对应。保持v5=NA。
- Zm00001d052450 / EMP11：官方来源给出Zm00001eb196310与Zm00001eb196320一对多；不挑选其一。保持v5=NA。
- 两者在原网络中、都有可核实功能来源；来源完整不等于映射唯一。映射完全复用历史审计，不重新选择匹配。

## 泄漏与来源重叠

| 性状 | 输入可见直接目标文字 | 潜在来源知识重叠 | 未能判断安全 | 广义卡片目标上下文 |
|---|---:|---:|---:|---:|
| kernel | 16 | 45 | 1 | 46 |
| TBN | 0 | 14 | 43 | 22 |

- 直接类依据为结构化GO目标名称，或精确对应作者引用原始论文的卡片标题中出现目标功能文本。它表示输入含目标知识，不能据此证明每一条GO注释本身具有实验因果证据。
- 潜在类包括被引用原始论文进入文献索引、卡片PMID标题出现目标上下文。索引收录不是实际检索命中；现A1没有独立文献加分，不能把这一类当作已证明影响最终分数的泄漏。
- 广义卡片上下文包括组织表达、泛花序功能等正常间接特征，不自动归为直接答案。TBN泛inflorescence或meristem GO不等于TBN数量。结构域字面筛查无目标词也不证明无泄漏。未审GO后代闭包，未确认每一条注释与论文的证据码/版本。
- 当前向量确由旧卡片生成，保留了源文本潜在信息；未测试或宣称模型记住任何特定答案。未映射基因不分配任意v5卡片。

## INM四通道不能只以RAG屏蔽代替审计

- 作者原始方法是31组织/时期共表达、21组织/时期共翻译、ChIA-PET和本研究RLL-Y2H实验互作。不是从功能标签推造的外部文本网络。
- 新RNA/Ribo与互作数据GSE199932，部分RNA/Ribo来自PRJNA637713；ChIA-PET来自PRJNA541043；互作另有IntAct IM-29553。M5P用于互作实验置信度，不是62/57个性状标签训练器。
- 论文未报告将这119条目标标签作为原始边特征。但缺少逐边/样本/论文到目标研究的联结与发现前历史快照，119条网络侧来源重叠仍标记POTENTIAL_UNRESOLVED，不宣称已证泄漏或已证独立。实验分子连接属于可保留的间接生物学信息。
- 籽粒63个文献基因取62个网内基因存在网内选择条件；同一研究的收集/评价不构成外部独立队列。

## 核查来源

- INM论文/方法：DOI https://doi.org/10.1038/s41588-022-01262-1；本地 `D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\flowering_reproduction\full_prediction_20261123\publication\publisher_article_text.txt`，定位片段 `references/INM_network_source_excerpts.json`。
- 籽粒作者表：`D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\flowering_reproduction\full_prediction_20261123\publication\41588_2022_1262_MOESM3_ESM.xlsx` / Supplementary Table 8；提取表 `tables/kernel_author_Table8_raw.csv`。
- TBN作者原文：https://doi.org/10.1038/s41467-023-41022-1；XML https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10460418/fullTextXML；本地 `references/TBN_QTG_Miner_author_article.xml`。
- 官方10篇出版元数据：`references/pilot10_official_publication_metadata.json`及请求/哈希回执；各基因DOI/PMID见登记表。
- 本地论文主表：`D:\cyq\maizeGene\maize_literature\01_数据\02_清洗数据\delivery_v1_0\papers_master.csv`。它提供元数据/摘要，不将其自动关联等级当作已审校功能证据。
- 本地卡片PMID及GO筛查：`D:\cyq\maizeGene\experiments\rag_gene_ranking_v1\evidence_enrichment_v2\evidence\gene_card_PMID_references_unreviewed.csv`、`D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\fusion_validation_feasibility_v2\tables\known_gene_target_information_screen.csv`。
- 输入路径及SHA256另见两份freeze_manifest；下载失败回执保留，不重复失败请求。
