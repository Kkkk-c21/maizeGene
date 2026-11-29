# 历史问题修复总清单

独立最终校验PASS。仅写入historical_issue_resolution_v1；旧输入、模型、图、排名与失败日志只读。本轮未执行旧失败脚本、模型训练/推理、网络传播、Embedding重建或融合权重寻优。所有RESOLVED仅指已校验的程序/数据修复，科学问题分别标记。

## 已解决的程序或数据错误

DQ01–DQ03已通过新管线与独立验证；历史旧脚本的FAILED执行记录继续保留，不追溯改写。155项原数值与上游一致，真实零17项保留，QTL统计112/112/0。

## 六项结论

1. 自动校验已由全新最小管线恢复，01与最终独立校验均PASS，129份监测输入哈希未变。
2. 籽粒两个严格映射仍未找回：一个无官方对应，一个一对多；不强配、不认定已证明淘汰/拆分。
3. 既有Recall/AP未发现需数值修正的计算错误；TBN排除全部96训练标签是原协议，不是丢测试样本；重复命中不当独立阳性数。
4. RAG覆盖集中可做固定消融诊断，去表达后的A1表达覆盖50/50降至46/50，但仍92%高于背景84.74%；原融合49/50保持不变，不能宣称改善预测性能。
5. 还没有能用现有静态完整向量直接执行的合法严格融合验证；BLOCKED。
6. 两性状均有方法证据范围限制及头部区分不足；标签/外推限制未消除，不能自动归因算法差或网络错误。

## 逐问题状态

|issue_id|问题描述|来源文件|原始错误或限制|本轮检查结果|是否修复|修复依据|尚存风险|下一步建议|
|---|---|---|---|---|---|---|---|---|
|DQ01|自动清理dtype/汇总失败|D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\research_quality_review_20261126\finalize_retry_once.log|旧脚本整数列写空字符串失败，旧最终检查未完成|新建CSV显式状态管线与独立validator均PASS，未执行旧脚本|RESOLVED|01_quality_validation.json；155项上游数值一致，129份最终监测输入哈希不变|旧失败执行历史仍保留FAILED，不追溯篡改成成功|使用本目录新结果，历史只读|
|DQ02|未评价功能计数与0混淆|D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\prediction_failure_audit_v1\tables\missed_vs_recovered_network_support.csv|RA/TBN未评价的功能计数写成0|修正副本为NA；融合严格指标BLOCKED，旧失败检查FAILED；17项真实零保留|RESOLVED|01_cleaned_summary.csv及独立功能计数重汇总|CSV状态需与value字段一起读取，NA不代表生物学无功能|按audit/01_schema.json读取|
|DQ03|株高QTL占位符误作区间|D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\plant_height_data_preparation_v1\preparation_summary.json|112非空原字段均为-，名称易误读成区间|原始非空112，占位112，核实区间0；raw保留，端点NA；其他既有坐标表仅位点/无已核实区间|RESOLVED|01_quality_validation.json及01_other_coordinate_resource_audit.csv|未收集到真实QTL区间，29GWAS弱种子不是因果阳性|补有来源和基因组版本的QTL置信区间，不从SNP或基因体推断|
|MAP01|籽粒Zm00001d015912严格映射|D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\historical_issue_resolution_v1\02_kernel_id_audit.csv|MaizeMine无记录，MaizeGDB对应为空|原网存在，v4留出未丢弃；没有新唯一官方对应，不强配|BLOCKED|两份官方本地映射与网络节点核查；在线官方页面不可访问|不能凭缺少交叉表认定版本淘汰；搜索摘要不构成映射证明|后续取得可追溯官方历史/当前基因模型关系|
|MAP02|籽粒Zm00001d052450严格映射|D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\historical_issue_resolution_v1\02_kernel_id_audit.csv|两个官方来源均一对多|v5目标为Zm00001eb196310和Zm00001eb196320，严格映射继续空缺|BLOCKED|原始MaizeMine及MaizeGDB逐条一致|一对多交叉引用不等于已确认生物学拆分；无依据挑一个|保留歧义，须官方模型生命周期与位点证据|
|MAP03|TBN数量与跨路线映射|D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\historical_issue_resolution_v1\02_tbn_id_audit.csv|57阳性63对照与最终非种子候选容易混淆|全120在网，严格v5为53+59；原v4测试不按映射过滤，最终候选排除全120|PARTIALLY_RESOLVED|120行逐基因审计及200轮候选集合核对|4阳性+4对照仍无严格映射，阻塞全标签v5融合评价|保持原ID评价并明确条件v5分母|
|EV01|历史Recall/AP计算与重复命中|D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\historical_issue_resolution_v1\tables\02_old_metrics_vs_independent_reaggregation.csv|担心分母、并列、ID重复、候选排除或排名方向错误|29组Recall和6组AP独立重汇总一致，未发现需修正的数值；展示与期望命中、独立基因数分别记录|NOT_A_BUG|audit/02_validation.json；测试均保留且无重复|重复划分不是独立生物实验；全背景完整分数未对所有模型重新评分|保留旧指标与此次核对值，不宣称重汇总为新性能|
|EV02|TBN不是只排除训练种子|D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\historical_issue_resolution_v1\02_evaluation_consistency.md|若误用只排除46阳性会预期30920候选|旧预注册协议排除46阳性+50训练对照共96，真实候选30870；11+13测试保留，所有方法同口径|NOT_A_BUG|逐轮原始划分和标签集合独立核对|该口径需写清；最终30846候选不能用于留出验证|不静默变更候选定义或重算未授权模型|
|RAG01|直接目标知识与间接特征混淆|D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\historical_issue_resolution_v1\03_leakage_audit.md|目标词匹配不能证明所有相关特征均泄漏，反向删除所有生物学证据也不合理|已分直接目标知识、间接生物学、来源不明的潜在泄漏；未宣称全部完成源级隔离|PARTIALLY_RESOLVED|03_evidence_classification.csv，GO名称/卡片/文献来源核对|GO后代DAG与单基因标签原文献/时间未齐，旧向量知识仍在|保留可靠间接特征，针对直接断言及来源重叠审校|
|RAG02|证据覆盖集中与缺失评分|D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\historical_issue_resolution_v1\03_coverage_bias.csv|籽粒融合Top50表达49/50，背景84.74%，难判断直接缺失惩罚|缺失分量0.5中性并非扣0；固定RAG去表达使共同集合Top50表达从50降至46；仍高于背景。TBN去常数表达/Domain不改排名|PARTIALLY_RESOLVED|258项独立消融/覆盖核对；原融合未重算，正式榜不变|覆盖集中未消失；旧卡片也含同类知识，变化不能当性能提升|做独立来源审计和预注册评价，不按已知阳性选权重|
|FUS01|合法严格融合预测验证|D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\historical_issue_resolution_v1\03_validation_feasibility.md|静态完整向量含目标知识；最终候选表排除已知标签|当前仍无可执行且已证实无泄漏的融合验证输入；不生成Recall/AP|BLOCKED|来源/时间/GO闭包/映射分母审计|不能靠BM25删词修复旧向量；缺外部独立标签|保留神经通道需统一审校重编码改变文档，否则另建经源级审校的检索；不只处理阳性|
|PERF01|低Top50原因是否已定位|D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\historical_issue_resolution_v1\04_kernel_failure_diagnosis.md|弱性能可能由代码、连接、排序、标签多因素造成|119阳性均在网；籽粒3/5/5/2独立找回；TBN只同一基因。既有缓存显示RA长期高连接常客，LR并非统一枢纽偏好|PARTIALLY_RESOLVED|04正样本表、LR/RA既有分数缓存200次头部重汇总、逐轮支持|描述性证据不能做单一因果归因，未知高分候选未必错误|先补独立标签和证据来源，不通过加权调参掩盖问题|
|LABEL01|TBN对照与标签质量|D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\historical_issue_resolution_v1\04_tbn_failure_diagnosis.md|63作者0标签没有逐基因真阴性实验定义；阳性研究来源不全|标签限制已明确，未把未标注基因变真阴性，未臆断标签错误是低召回原因|BLOCKED|原始标签与来源审阅|弱阴性和正样本异质性影响外推，独立研究不足|补原始研究与实验端点，独立来源锁定后再评价|

## 主要输出

- 01_cleaned_summary.csv、01_quality_validation.json、01_fix_report.md：状态与数字分开、QTL占位与NA修复。
- 02_kernel_id_audit.csv、02_tbn_id_audit.csv、02_evaluation_consistency.md：映射/分母/候选及指标一致性。
- 03_leakage_audit.md、03_coverage_bias.csv、03_ablation_summary.md、03_validation_feasibility.md：证据分类、覆盖、固定消融和验证边界。
- 04_kernel_failure_diagnosis.md、04_tbn_failure_diagnosis.md、04_positive_gene_diagnostics.csv：低召回分类诊断。
- audit/final_independent_validation.json：最终独立PASS；tables/02_old_metrics_vs_independent_reaggregation.csv保留旧值与复核值。

输入缺失、科学阻塞和真实数值0不能混用；未标注候选不当作已证实阴性。
