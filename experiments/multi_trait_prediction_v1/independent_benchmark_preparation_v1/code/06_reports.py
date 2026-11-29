from registry_io import *
F=M/"flowering_reproduction/full_prediction_20261123/publication"
L=P/"maize_literature/01_数据/02_清洗数据/delivery_v1_0"
s=json.loads((O/'audit/registry_summary.json').read_text(encoding='utf-8'))
r=read(O/'positive_evidence_registry.csv');cohort=read(O/'validation_cohort_candidates.csv')
lines=['# 阳性标签来源审计','', '日期：2026-11-26。仅建立证据登记与验证可行性分层；没有训练、重新检索、计算融合Recall或改变历史输入。','', '## 冻结和覆盖','', f'- 历史独立校验：`{H / "audit/final_independent_validation.json"}` 为PASS；原输出清单与129项受监控输入哈希复核通过。本轮冻结150份关键文件，清单为 `baseline_freeze_manifest.csv`。', '- 原始阳性逐条登记119条：籽粒62、TBN57；不纳入TBN63个对照。119条均在INM网内。严格v5为60/53；不因映射缺失删除原始阳性。', '- 籽粒作者Supplementary Table 8含63条，原62个网络种子均能精确对应。56条可在已有本地论文主表匹配被引用的论文标题、DOI和PMID；这不等于已逐篇确认因果证据。', '- TBN作者正文XML及参考文献已取得。Supplementary Data 11官方附件连续两次TLS失败，按停止条件不再请求。仅对5个有官方别名/原ID链及作者参考文献支持的基因确定候选原始论文，余52条逐基因原始来源保持NA。', '- 固定最多10个来源明确的可行性样本：5籽粒、5TBN；选择依据为来源和ID链完整性，并刻意保留2个未映射籽粒基因，不看模型排名或召回。','', '## 证据等级与不同分母','', '| 性状 | 原始阳性 | A | B | C | D | 本轮单基因目标功能核实 | 严格v5 | 功能核实且严格v5 | 当前可用独立测试 |','|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
for t in ['kernel','TBN']:
 x=s[t];c=x['evidence_classes'];lines.append(f"| {t} | {x['original_positive_records']} | {c.get('A',0)} | {c.get('B',0)} | {c.get('C',0)} | {c.get('D',0)} | {x['strict_single_gene_target_function_verified']} | {x['strict_v5']} | {x['verified_single_target_and_strict_v5']} | 0 |")
lines += ['', '- A：本轮已核实单基因目标功能干预、论文身份和可追溯出版日期。B：有真实功能干预支持，但目标终点、单基因效应或实验数据版本不完整。C仅在实际确认关联而未确认功能时使用；本轮无已完成此类判定的记录。D为尚未完成原始功能核验，不能解释为非功能基因，也不能当作阴性。', '- A共7条不是119条中真正功能基因的穷尽总数，而是本轮最多10个样本的严格核实下限。TBN另3条B有分枝功能支持；不能把联合突变、宽泛花序结构功能自动当作独立单基因TBN定量验证。', '- `candidate_original_paper_year`是本地匹配记录的出版年；`verified_source_first_publication_date`来自Europe PMC官方元数据。电子发表年可不同于卷期年，均不直接视为全球最早功能发现。未证明最早性的119条`earliest_global_report_*`全部NA。', '- 113是可在当前RAG/网络ID框架内技术对齐的记录数；5是本轮单基因目标功能已核实且严格v5的记录数；合法独立验证样本数为0。三种分母不能混用。','', '## 10个样本的原始研究核查','', '| 性状/基因 | 原始ID | v5 | 等级 | 单基因目标验证 | 原始研究 | 日期 |','|---|---|---|---|---|---|---|']
for a in r:
 if a['pilot10']=='YES':lines.append(f"| {a['trait']}/{a['gene_symbol']} | {a['original_gene_id']} | {a['gene_id_v5']} | {a['evidence_class']} | {a['single_gene_target_function_verified']} | [PMID {a['candidate_original_paper_PMID']}]({a['paper_URL']}); DOI {a['candidate_original_paper_DOI']} | {a['verified_source_first_publication_date']} |")
lines += ['', '具体干预、物种、表型终点与阅读范围见 `tables/pilot10_primary_adjudication.csv`。DEK40有转基因功能互补；EMP12/DEK37/EMP11及SWEET4c有玉米突变体种子表型。SPI1、VT2分别有单突变体分枝表型/定量图；UB2摘要强调双/三突变，不能升级为孤立UB2的TBN效应。RA1/RA3论文确实研究花序分枝功能，但本轮未完整审阅其单基因定量TBN和原始数据。', '', '## 两个未严格映射籽粒基因','', '- Zm00001d015912 / ZmSWEET4c：原MaizeMine导出无目标，现有官方交叉表也未给出可接受严格对应。保持v5=NA。', '- Zm00001d052450 / EMP11：官方来源给出Zm00001eb196310与Zm00001eb196320一对多；不挑选其一。保持v5=NA。', '- 两者在原网络中、都有可核实功能来源；来源完整不等于映射唯一。映射完全复用历史审计，不重新选择匹配。','', '## 泄漏与来源重叠','', '| 性状 | 输入可见直接目标文字 | 潜在来源知识重叠 | 未能判断安全 | 广义卡片目标上下文 |','|---|---:|---:|---:|---:|']
for t in ['kernel','TBN']:
 a=s[t];d=a['knowledge_risk_states'];lines.append(f"| {t} | {d.get('DIRECT_TARGET_KNOWLEDGE_PRESENT',0)} | {d.get('POTENTIAL_SOURCE_KNOWLEDGE',0)} | {d.get('UNRESOLVED_NOT_PROVEN_SAFE',0)} | {a['card_broad_target_context']} |")
lines += ['', '- 直接类依据为结构化GO目标名称，或精确对应作者引用原始论文的卡片标题中出现目标功能文本。它表示输入含目标知识，不能据此证明每一条GO注释本身具有实验因果证据。', '- 潜在类包括被引用原始论文进入文献索引、卡片PMID标题出现目标上下文。索引收录不是实际检索命中；现A1没有独立文献加分，不能把这一类当作已证明影响最终分数的泄漏。', '- 广义卡片上下文包括组织表达、泛花序功能等正常间接特征，不自动归为直接答案。TBN泛inflorescence或meristem GO不等于TBN数量。结构域字面筛查无目标词也不证明无泄漏。未审GO后代闭包，未确认每一条注释与论文的证据码/版本。', '- 当前向量确由旧卡片生成，保留了源文本潜在信息；未测试或宣称模型记住任何特定答案。未映射基因不分配任意v5卡片。', '', '## INM四通道不能只以RAG屏蔽代替审计','', '- 作者原始方法是31组织/时期共表达、21组织/时期共翻译、ChIA-PET和本研究RLL-Y2H实验互作。不是从功能标签推造的外部文本网络。', '- 新RNA/Ribo与互作数据GSE199932，部分RNA/Ribo来自PRJNA637713；ChIA-PET来自PRJNA541043；互作另有IntAct IM-29553。M5P用于互作实验置信度，不是62/57个性状标签训练器。', '- 论文未报告将这119条目标标签作为原始边特征。但缺少逐边/样本/论文到目标研究的联结与发现前历史快照，119条网络侧来源重叠仍标记POTENTIAL_UNRESOLVED，不宣称已证泄漏或已证独立。实验分子连接属于可保留的间接生物学信息。', '- 籽粒63个文献基因取62个网内基因存在网内选择条件；同一研究的收集/评价不构成外部独立队列。', '', '## 核查来源','', f'- INM论文/方法：DOI https://doi.org/10.1038/s41588-022-01262-1；本地 `{F / "publisher_article_text.txt"}`，定位片段 `references/INM_network_source_excerpts.json`。', f'- 籽粒作者表：`{F / "41588_2022_1262_MOESM3_ESM.xlsx"}` / Supplementary Table 8；提取表 `tables/kernel_author_Table8_raw.csv`。', '- TBN作者原文：https://doi.org/10.1038/s41467-023-41022-1；XML https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10460418/fullTextXML；本地 `references/TBN_QTG_Miner_author_article.xml`。', '- 官方10篇出版元数据：`references/pilot10_official_publication_metadata.json`及请求/哈希回执；各基因DOI/PMID见登记表。', f'- 本地论文主表：`{L / "papers_master.csv"}`。它提供元数据/摘要，不将其自动关联等级当作已审校功能证据。', f'- 本地卡片PMID及GO筛查：`{R / "evidence_enrichment_v2/evidence/gene_card_PMID_references_unreviewed.csv"}`、`{M / "fusion_validation_feasibility_v2/tables/known_gene_target_information_screen.csv"}`。', '- 输入路径及SHA256另见两份freeze_manifest；下载失败回执保留，不重复失败请求。']
put(O/'label_provenance_audit.md','\n'.join(lines)+'\n')
protocol='''# 最低成本合法评价方案

日期：2026-11-26。状态：已知知识检索可执行；独立未知功能/融合预测评价BLOCKED。本轮仅准备数据，不输出任何检索或融合Recall。

## 1. 立即可执行：已知知识检索评价

冻结当前查询、A0/A1评分、候选44303个v5基因、排序并列规则，不用已知阳性调参数。使用119条原始阳性登记，分别报告映射分母：籽粒60、TBN53；未映射2/4单独报告。不要用已经排除全部已知种子的最终候选融合表来做留出评价。

可在来源核实层另描述已核实且映射的5条（3籽粒+2TBN），及完整试点中8条映射记录。小样本存在来源可得性选择偏差，不代表全体阳性分布。对于所有62/57条，仅可报告作者标签的知识找回，明确原始因果证据仍有NA。

旧Embedding可能含GO、PMID标题和目标答案，因此Recall@K/AP如以后计算只能称“已知知识检索”。不与N/NF的45/17未知候选排序指标直接比较，不声明融合预测有效或未知功能发现。

成本：复用现有静态排名做轻量集合检查，无新编码、无新训练。先补齐剩余逐基因原始来源可提高解释可靠性，但不改变非独立性质。

## 2. 目标知识屏蔽评价：条件性可行，当前BLOCKED

必须先固定任务定义、训练/测试ID与全部候选，而后建立全候选一致的统一证据语料及字段/来源规则。直接答案包括目标功能注释、对应GO后代、明确目标基因—论文功能结论、PMID标题等；泛代谢、结构域、生物学过程或合理组织表达不是一律应删除的答案。

屏蔽应依据目标声明与证据来源执行，对所有候选统一处理，不仅处理已知阳性；同一原始功能论文、别名、综述转述和GO证据链需要联动审计。基因ID的别名词典可用于识别证据归属，但不能以标签查表给特征加分。缺失保留NA，不置零伪造生物表达。

最低成本实现候选是：保留统一目标隔离后的GO/InterPro/表达文本，使用同一固定BM25索引与查询规则；完全停用旧含目标文本的Gemma卡片分量。它是新的、受限文本检索基准，不得冒充既有完整A1/融合性能。本轮不自动建立该索引或计算指标。

若保留神经检索：任何文档源文本发生屏蔽或截断变化，其对应卡片都需重新编码，不能仅改CSV。逐文档变更清单覆盖44303候选，可能不仅阳性卡片改变；未变更的向量仅在模型版本、文档编码模板、分块聚合、归一化和源哈希完全一致时可缓存复用。所有查询均使用同一兼容模型的查询编码模板，不把新文档向量与不兼容查询混用。若更换统一文本模板导致全候选变化，则需全量重编码，但本轮不执行。

仅删除关键词后继续使用旧向量不合法。即使源文本屏蔽，基础模型预训练知识或未明来源的间接转述风险也必须披露，不能据此称严格时间独立。

INM侧仍须固定完整lowconf图与仅训练种子规则，逐通道审查目标相关数据/样本是否来自目标验证研究，及调参/选择偏差。正常共表达/Y2H连接不是自动标签泄漏，但当前逐边来源不完整；不能在RAG屏蔽后直接宣称双路已独立。此前重复使用的62/57阳性只支持预注册方案下的探索性留出，不能变成新外部队列。

至少还缺：有版本的GO DAG及证据码/引用；完整逐基因原始标签来源（尤其TBN Data11）；卡片各字段到原文/版本的来源链；INM通道边/样本与原始论文清单；独立未使用的目标标签来源或明确受限的探索性协议。缺失项未解决前不生成“严格融合Recall”。

## 3. 时间外或真正外部验证：当前BLOCKED

不能把一篇较晚功能论文与2026向量相配就称时间外。必须先选定统一截止日期，证明网络每一通道、GO、InterPro、文献、卡片、表达及训练标签在该日期已真实公开可得；还须排除测试功能研究或其后续发现直接/间接参与构网、特征或参数选择。

现INM发表于2022-12-29（卷期2023），TBN作者标签于2023研究编制；现基因向量manifest创建于2026-08-16。119条均已进入既往研究/实验，不存在当前全流程发现前快照的证据。10个原始来源的发表日期已核实，但没有证明全球最早发现；即便证明，也不能倒推历史输入存在。因此本轮时间外合格数0，不据缺失字段编造时间切分。

真正最小外部方案是：先冻结并登记现有全部输入/方法，随后前瞻收集未参与方法开发、带原始实验与ID链的新功能结果；或找到早于一组新验证结果的完整真实历史快照。队列采集不能根据当前高分基因挑选，未标注背景不能当真实阴性。只有网络/文本/标签均过来源与时间门，才设计新评价。

## 4. 10个试点的结论

10个试点=5籽粒（DEK40、SWEET4c、EMP11、EMP12、DEK37）+5TBN（RA1、RA3、UB2、SPI1、VT2），选择先于任何新性能计算。8个严格v5，7个达到本轮单基因目标功能核实，其中5个严格v5；3个TBN保留B级限制，2个籽粒保留原v4。

全部10个当前独立资格为NO：旧源文本/索引可含已知功能，网络发现前快照未建立，且原标签已经使用。只能进入知识检索或后续屏蔽可行性队列，不能现在作为合法外部测试集。

## 5. 执行边界

不自动下载大型数据库、重建Embedding、训练或计算融合Recall。TBN Data11下载已连续失败两次，停止该子项，保留回执；其他独立登记与审计继续。后续先补原始来源和版本溯源，再决定是否值得建设目标隔离文本基准。现阶段可执行且最低成本的是方案1。
'''
put(O/'minimal_validation_protocol.md',protocol)
status='''# 任务状态

日期：2026-11-26。

| 工作项 | 状态 | 真实结果 |
|---|---|---|
| 历史独立PASS及基线冻结 | COMPLETED | 原历史校验PASS，150份关键文件SHA256；结束时再独立核对 |
| 119条原始阳性逐条登记 | COMPLETED_WITH_NA | 原ID/映射/网内/风险/资格均保留，缺证字段NA，不擅自删除 |
| 原始功能研究核验 | PARTIALLY_COMPLETED | 10个试点已核查；56籽粒候选论文元数据，5TBN来源，未宣称全119完成原始因果审校 |
| TBN Supplementary Data11 | BLOCKED | 官方URL连续2次TLS失败，已停止；其余52个TBN逐基因原始来源待补 |
| A/B/C/D与泄漏分层 | COMPLETED_AS_AUDIT | A7/B3/D109，C0；D不是阴性；A不是独立测试资格 |
| 合法独立融合测试集 | BLOCKED | 全通道历史快照/目标知识隔离/外部新标签条件未成立，当前独立资格0 |
| 最低成本知识找回协议 | READY_NOT_RUN | 可复用现排名，不宣称未知功能性能，本轮不算指标 |

## 核心文件

- positive_evidence_registry.csv：119条记录，包含来源、证据、严格映射和资格。
- label_provenance_audit.md：证据判定和不同计数分母解释。
- leakage_risk_matrix.csv：119条RAG与INM分开审计。
- validation_cohort_candidates.csv：最多10个来源明确的试点，全部当前独立资格NO。
- minimal_validation_protocol.md：三种方案的门槛和最低成本路径。
- baseline_freeze_manifest.csv / evidence_inputs_freeze_manifest.csv：路径和SHA256。
- tables/pilot10_primary_adjudication.csv、references/：原始研究定位、官方元数据、失败回执。
- audit/final_independent_validation.json：最终独立校验；只有该文件PASS才宣称本轮交付通过。

不修改历史排名、标签、模型、网络、Embedding、指标或任何服务器/网站/Neo4j/jxcgj文件；没有新训练、检索推理或融合评价。
'''
put(O/'task_status.md',status)
print('REPORTS_WRITTEN',flush=True)
