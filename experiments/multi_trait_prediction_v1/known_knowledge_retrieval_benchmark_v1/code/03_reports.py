from pathlib import Path
import sys,csv,json,statistics
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';B=M/'known_knowledge_retrieval_benchmark_v1';H=M/'historical_data_feasibility_v1'
def rd(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def put(p,s):
 with p.open('x',encoding='utf-8') as f:f.write(s)
bench=rd(B/'retrieval_benchmark.csv');pr=rd(B/'retrieval_positive_ranks.csv');st=rd(B/'retrieval_leakage_stratification.csv');changes=rd(B/'retrieval_change_by_K.csv')
lines=['# 已知知识检索基准解释','', '日期：2026-11-26。Verification Status: ANALYZED；最终数值与输入完整性以独立校验文件为准。','', '## Material Passport','', '- 模式：固定静态排名的描述性检索评价，不是模型训练或未知功能预测。','- 输入：现有两性状A0/A1完整44303基因排名、已校验119条阳性证据表、原严格映射审计。','- 输出：本目录CSV及解释；历史结果、网络、向量和排名全部只读。','', '## 固定集合和公式','', '籽粒原62条，严格v5=60，未映射2；TBN原57条，严格v5=53，未映射4。各方法44303个不同候选，全部113个可评价阳性均存在；不是排除全部已知种子的最终INM候选表。未映射保留在逐基因表，排名/命中NA，并附具体原因，不能作未命中0或静默缩分母。','', '定义P为固定严格映射阳性ID集合，TopK为原始历史排名的前K个不同v5 ID：','', '`Hit@K_count = |P ∩ TopK|`；`Recall@K = Hit@K_count / |P|`，分母始终60或53。另保存`Hit_any_at_K = 1(Hit_count>0)`，避免将通常的二元命中率定义与本表计数混淆。本任务不输出Accuracy。','', '排序沿用原分数降序、v5 ID升序的1起整数名次；检查全部分数有限、名次完整、顺序一致。K=20/50/100/500/1000边界均无跨界同分组，所以本次无需边界并列修正。','', '## 实际命中与Recall','', '| 性状 | 方法 | Top20 | Top50 | Top100 | Top500 | Top1000 | 阳性名次中位数 |','|---|---|---:|---:|---:|---:|---:|---:|']
for trait in ['kernel','TBN']:
 for method in ['A0','A1']:
  rows=[r for r in bench if r['trait']==trait and r['method']==method]
  vals=[f"{r['Hit_at_K_count']}/{r['strict_mapped_denominator']} ({100*float(r['Recall_at_K']):.2f}%)" for r in rows]
  lines.append('| '+trait+' | '+method+' | '+' | '.join(vals)+' | '+rows[0]['positive_rank_median']+' |')
lines+=['', '逐基因名次、分数和A1−A0名次变化见`retrieval_positive_ranks.csv`；四分位数、均值和范围见`retrieval_benchmark.csv`。','', '## A1与A0的差异','', '- 籽粒Top500从3增至5（新进入3、退出1），Top1000从6增至8（新进入4、退出2）；是同一集合下可核实的已知阳性检索找回净增加。Top100从2降至1，Top20/50均0；不是全面改善。', '- TBN Top20从4降至1（新进入1、退出4），Top50同为5但各1条进出，Top100从7降至6，Top500/1000分别仍为14/18。同命中数也可能发生基因替换。', '- 不对这些描述做独立预测性能提升或因果解释；未做显著性、最优K/权重选择或62/57标签驱动调参。','', '## 目标知识分层与审计范围扩展','', '- 119条旧登记保留原值。本轮额外扫描已有卡片的所有PMID标题，而非仅精确匹配作者引用的原始论文。明确排除仅TBN branch angle或泛inflorescence文本，将`tassel branching`/`tassel branch number`视作显式目标文字；它是内容风险诊断，不是新增真实功能标签。', '- 籽粒原直接类16，本轮全卡片检查17；TBN原直接类0，本轮1。新增卡片标题证据与旧风险状态同时保留，初版分层备份于audit；不修改历史阳性登记。', '- TBN Zm00001eb123060卡片含PMID37858961标题，明确出现抑制玉米雄穗分枝的结论。这不自动证明该卡片基因就是该论文的被干预基因，普通文献关联仍未审校。GO的胚/种子发育文字则是现有注释信息，不是本轮实验验证。', '', '| 性状/方法 | K | 显式目标文字组命中/分母 | 未发现直接文字组命中/分母 |','|---|---:|---:|---:|']
for trait in ['kernel','TBN']:
 for method in ['A0','A1']:
  for k in [100,500,1000]:
   a=next(x for x in st if x['trait']==trait and x['method']==method and x['K']==str(k) and x['stratum']=='DIRECT_TARGET_TEXT');b=next(x for x in st if x['trait']==trait and x['method']==method and x['K']==str(k) and x['stratum']=='NO_DIRECT_TARGET_TEXT_DETECTED')
   lines.append(f"| {trait}/{method} | {k} | {a['Hit_at_K_count']}/{a['stratum_positive_denominator']} | {b['Hit_at_K_count']}/{b['stratum_positive_denominator']} |")
lines+=['', '- 未发现直接文字的43个籽粒、52个TBN，仍可能存在源论文、同义表达、GO后代或模型预训练知识，绝不是无泄漏组。没有GO后代闭包/完备来源隔离，就不能称其Recall为独立预测。', '- A1没有自动论文提及加分，但A0旧向量已编码卡片GO/PMID标题，撤除额外文献权重不能消除此知识。命中与目标文本共现可说明检索利用的信息环境，不能单凭分层确定对答案的因果依赖；本轮没有屏蔽后重编码反事实。','', '## 已核实功能阳性（仅5条严格映射）','', '| 性状 | 基因 | v5 | A0名次 | A1名次 |','|---|---|---|---:|---:|']
for a in pr:
 if a['method']=='A0' and a['single_gene_target_function_verified']=='YES' and a['gene_id_v5']!='NA':
  z=next(x for x in pr if x['record_id']==a['record_id'] and x['method']=='A1');lines.append(f"| {a['trait']} | {a['gene_symbol']} | {a['gene_id_v5']} | {a['retrieval_rank']} | {z['retrieval_rank']} |")
lines+=['', '3个籽粒功能核实样本均不在Top1000；2个TBN样本只有SPI1进入Top500（两方法均如此）。5条是来源可得性选择的试点下限，不能据此做显著性推断或代表全体真实功能阳性。','', '## 与INM预测评价分开','', f'已有网络逐轮留出评价仅以引用方式保留：`{M / "historical_issue_resolution_v1/01_cleaned_summary.csv"}`、`{M / "historical_issue_resolution_v1/02_evaluation_consistency.md"}`。本轮未重算网络、未把全阳性种子最终N排名或静态融合排名拿来测同一批阳性，也没有合并为一张“性能提升”表。','', '## 统计解释检查（11/11覆盖）','', '| 项目 | 本轮处理 |','|---|---|','| Simpson反转 | 性状、方法、K、目标文本组分别展示，不合并成一项增益 |','| 生态谬误 | 群体命中不推出单基因功能 |','| 选择偏倚 | 严格映射113与功能核实5的筛选限制已披露 |','| 碰撞变量 | 目标文本分组只描述，不据其估计因果效应 |','| 基率忽略 | 保留44303候选及全部阳性分母，不称Accuracy |','| 均值回归 | 无重复拟合或因极端名次选方案 |','| 幸存偏倚 | 未映射6条保留NA，映射成功但排名遗漏0 |','| 多重查看 | 所有固定K和四排名完整报告，无显著性挑选 |','| 分析路径自由度 | 不调排名/权重，扩展文本审计规则及旧版备份公开 |','| 相关不等于因果 | 分层共现不是因果依赖证明 |','| 反向因果 | 已知功能可先进入注释再被检索；不称新功能预测 |','', '输入SHA256、评价配置、逐条集合核查和最终独立检查见audit；无新模型、Embedding或服务操作。']
put(B/'benchmark_interpretation.md','\n'.join(lines)+'\n')
y=json.loads((H/'audit/indexed_literature_year_summary.json').read_text());g=json.loads((H/'audit/legacy_GAF_date_audit.json').read_text())
report=f'''# 独立验证历史资源可行性

日期：2026-11-26。Verification Status: ANALYZED；文件、版本、数值与哈希另经独立校验。结论：作者时期网络载荷和部分版本资料确实存在；当前119阳性加2026静态RAG仍不能组成严格独立融合验证集。

## Material Passport

本轮只读取本地及有界官方元数据，未训练或生成融合指标。审计29项资源：18项本地找到、2项官方存在未下载、6项来源明确但历史版本未恢复、3项现有证据未定。每项准确路径、SHA256、版本和限制见historical_resource_inventory.csv。TBN附件不再请求。

## 可恢复资源与不能推出的结论

- 原论文在线发表2022-12-29；GEO GSE199932提交2022-04-01、公开2022-10-30，Series最后更新2024-06-03。低置信度网络已有本地官方载荷，2026下载回执保留HTTP Last-Modified=2022-08-02，SHA256经复核一致。它支持作者时期处理网络可追溯，不是“完全没有历史网络”。
- 但Series更新不能证明该文件变过，也不能据此证明从未变过；HTTP修改时间不是独立不可变时间戳。确切构网完成时间、全部源样本和逐边变更历史尚未恢复。现已核实7个单基因目标功能来源均早于2022网络发布；它们不是网络之后新发现队列。
- Zenodo v1.0发布于2022-10-29，官方API列出69,099,956字节代码ZIP。本轮只读取元数据，未下载ZIP，也未确认其中是否包含所需网络快照。现本地Section4另有记录固定commit的代码快照，下载时间不能当commit发表时间。
- INM四通道来自共表达、共翻译、ChIA-PET、实验Y2H；原文给出GSE199932、PRJNA637713、PRJNA541043、IM-29553等来源。未报告119条性状标签作为原始边输入，不表示其样本/研究选择与目标研究已证独立。真实分子关联也不能自动视作标签泄漏。
- 当前v5图可恢复为source-reported20260719导出、2026-10-31项目复制审计；但Zm00001eb.1是注释体系，不是每个GO/域/表达字段的独立发布时间。
- 找到真实GO本体：2025-06-01、2026-06-15及2026-07-26版本。目录2026-06-19的文件头实为2026-06-15，按内容记录。GO本体只提供术语关系，不提供某日期的玉米基因注释/证据引用；不能用它替换历史GAF。
- 旧AGPv4 GAMER GAF有{g[0]['annotation_rows']:,}行，严格YYYYMMDD有效日期0，且全部IEA；旧AGPv3 GAF有{g[1]['annotation_rows']:,}行，其中{g[1]['strict_valid_dates']:,}行日期有效、{g[1]['invalid_dates']:,}行日期异常，亦全部IEA。未猜测修复日期；有效注释日期也不等于文件/公开快照时间。它们不是A1实际v5注释，更不是实验功能阳性。
- InterPro/Pfam处理后的ID、名称和映射可恢复；原InterProScan载荷及确切数据库release未恢复。23组织FPKM和组织名在本地，但原始v4桥接/ assay版本链未完整；继承20260719图版本不能当实验日期。TBN相关组织缺失的限制保留。
- 现卡片/旧索引文本可恢复，Gemma manifest创建2026-08-16；样本卡片明确有GO、FPKM和PubMed2026-08-16源。现存早期build_gene_cards.py未包含后续表达/PMID补充路径，因此仅靠这份脚本不能声称精确重建最终卡片历史版本。原向量没有单独InterPro描述；A1通过独立BM25使用补充域/表达文本，不能混为原Embedding内容。

## 文献年份筛选的实际可行性

- papers_master.csv为72,467行，而FAISS子集71,767条；所有索引key均能准确连接主表，没有重复key，另700条主表记录不在索引内，选择原因未在本轮确认。
- 主表89条年缺失/无效；FAISS子集缺失/无效年份{y['indexed_missing_or_invalid_year']}条，元数据年份大于当前2026年的有{y['indexed_metadata_year_after_current_2026']}条。保留原值，不以0替代，也不按年份倒推在线首次公开日。
- 本地保存year、PMID、DOI、title、abstract、retrieved_at，可按年筛选或排除；FAISS source_sha256与现有完整主表吻合。年内截止需逐篇补正式电子发表日；同一年不能自动判前后。
- 仅按year过滤2026抓取的现行摘要不能恢复历史摘要/后补关联，旧神经模型与卡片也不会因过滤论文列表自动“去知识”。严格历史神经检索还需审查编码器参数的时间可用性；可考虑统一历史文本BM25以降低此要求，但本轮不建立新流程。

## 阳性发现时间与新验证队列

119条中10个原始来源发表日期已核实，7条达到本轮单基因目标功能核实，5条严格v5；119条全球最早功能发现时间仍未穷尽证明。不是把论文年份当最早发现。

当前已核实7条中，晚于2022-10-30网络公开的功能发现0条；这仅是现有核查范围的结果，不声称所有公开文献中不存在这样的基因。52个TBN原始来源缺口及其余原始功能审校尚未完成。当前确认时间外融合队列=0。

A1全卡片文本诊断新发现TBN现卡片还包含2024目标标题；它说明现行卡片能含网络发布后的知识，不能把2022网络和2026卡片拼在一起冒称2022系统。

## 缺少完整历史快照仍能做非时间外独立实验吗？

可以设计，但本轮未实施。先锁定现有输入、方法、候选及评价规则，再由独立人员在预先指定玉米材料、组织/时期和条件下，以突变/编辑、适当互补及对照开展盲态功能实验。候选应排除已纳入开发的119标签及已存在直接目标答案；抽样不能只报最容易成功的高分基因，应含预设排名层和匹配实验对照。

此路线不要求把当前网络伪装为发现前版本，因为测试结果尚未参与流程；它是冻结后、独立产生的实验结果。需记录完整尝试与失败，不能将未标注或未见表型简单视为真实阴性。可支持指定条件下候选的功能证据、头部实验命中率或预设对照富集；仅验证TopK不能估计全基因组Recall/AP/Accuracy，不能宣称历史时间外性能。

若采用已发表外部标签，应独立于现119条和方法开发，逐条核查目标论文/综述/GO后代/卡片等是否已进入输入。若存在目标答案，旧向量不得继续作为“屏蔽后”输入；需新统一隔离文本流程，或相同编码协议下重编码所有受影响文档，不仅测试阳性。静态外部标签加静态含答案RAG排名仍是知识找回。

## 当前现实路径与研究问题

严格融合离线评价目前BLOCKED，原因是跨RAG、注释、网络和标签的共同来源/时间隔离尚不具备，不是单纯缺一个网络文件。最现实的未知功能路线是先做有成本估算和事前规则的独立实验合作；历史/外部队列作为并行数据准备，不能先报Recall。

若暂时没有实验或可隔离外部标签，论文研究问题应限制为可追溯证据检索、覆盖偏差诊断和探索性多路排序，而非未知功能预测提升。已有INM逐轮留出只支持其网络设定下的评价；不能与当前RAG检索指标合并证明融合优越。

## 来源

- INM原文：https://doi.org/10.1038/s41588-022-01262-1；GEO：https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199932；本地官方SOFT元数据见references/GEO_series_metadata.txt。
- 固定代码发布：https://doi.org/10.5281/zenodo.7263543；本地API元数据references/Zenodo_release_metadata.json。两次有界获取（初始web工具受限，第二次官方元数据成功），未下载代码ZIP或大型数据库。
- GO档案：https://release.geneontology.org/；实际本地路径与文件头/哈希以清单为准。所有字段版本与缺口均来自本地文件，不根据文件名推断发布日期。
'''
put(H/'independent_validation_feasibility.md',report)
minimal='''# 最小数据要求与下一步选择

日期：2026-11-26。当前严格融合验证状态：BLOCKED。已有知识检索基准可用，不是未知功能预测。

| 目标 | 最少补充 | 成功后支持的结论 | 仍不能声称 |
|---|---|---|---|
| 复核知识找回 | 已完成原排名/113映射阳性/直接目标文本分层；逐基因因果来源继续补齐 | 固定语料下Hit/Recall与A0/A1可核实差异 | 未知基因准确率或融合预测提升 |
| 目标知识隔离的探索性外部评价 | 新的未用于开发的实验阳性及原始论文；完整基因—声明—来源链；版本GO DAG/注释证据码；统一屏蔽规则；逐文档变更清单；INM通道来源审计 | 受限任务下的外部或探索性排序评价 | 自动时间独立、单纯关键词删除已去泄漏 |
| 真正时间外融合评价 | 可验证的截止前全通道网络/原始输入；GO/域/表达/文献/卡片真实历史快照；截止前编码器或无未来参数方案；首次发现日已审校的新标签 | 明确截止日期与材料范围内的时间外评价 | 用当前注释、当前Embedding或某年的GO本体替代历史输入 |
| 非时间外独立实验 | 先冻结现有完整流程；未用于方法开发且无直接目标答案的候选；预设排名分层抽样与匹配对照；独立盲态实验；材料/时期/条件与功效；完整成功失败记录 | 指定条件下功能验证、预设候选集合命中/富集 | 仅TopK实验推算全网络Recall/AP/Accuracy |

## 资源补充优先级

1. 不再调模型或权重。优先联系实验合作，先估算少量事前固定候选和对照的可行性；本轮不生成新的候选模型或实验性能。
2. 补全原始标签论文/ID/具体实验终点；特别是尚未取得的TBN作者Data11。该附件此前两次失败，本轮不重试；可由用户后续提供原件或未来独立恢复任务处理。
3. 若选择外部离线标签，先审查其目标结论是否已在2026卡片/GO/文献内，不把“未用于62/57标签表”直接当输入无泄漏。现119不能换名成为外部集。
4. 利用已找到的2022网络回执/2022代码归档信息、2025/2026 GO本体，明确可恢复部分；不要先大量下载历史数据库。GO的图结构与基因注释版本必须成对恢复。修复旧GAF日期需原始格式依据，不能自行猜日期。
5. 真要保留神经路线，源文本改变的所有候选文档都要按统一模型/模板/分块/归一化重新编码；未变更文档可在源哈希完全一致时复用。查询使用同模型的正确查询模板。不自动重建全44303向量。
6. 暂无实验资源或合格外部标签时，调整当前论文研究问题为“可追溯的已知知识检索与探索性证据融合”，如实呈现籽粒低头部找回、TBN A1部分退化和覆盖/来源偏差。

本轮未满足以上外部/时间外/实验条件，因此不计算严格融合Recall，不将未标注背景认作真实阴性，不开展小样本显著性推断。
'''
put(H/'minimal_data_requirements.md',minimal)
print('INTERPRETATION_AND_FEASIBILITY_REPORTS_WRITTEN',flush=True)
