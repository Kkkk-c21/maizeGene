# V3 精细化证据屏蔽实验

完成现有证据来源审计及E0、E6缓存复核。E1—E5没有新增证据通过来源隔离准入，统一标为NA。不能由零准入推断间接知识无效，也无法确认V2低召回是否由过度屏蔽造成。

保留76个表型、174折。历史32折、扩展142折及单阳性、多阳性分层均保留。E0指标与V2逐条一致，独立复算32个原始评分样本及MRR，核验75个输入哈希。

|证据类型|记录|覆盖基因|限制|
|---|---:|---:|---|
|expression|52972|26637|V2 B73 developmental expression retained except fold expression-source conflicts.|
|domain|12598|11878|V2 generic sequence-derived signature retained without additional phenotype annotation.|
|GO|155215|30337|Upstream gene-GO rows lack per-annotation reference, EXP/IEA code, qualifier and derivation chain.|
|equivalence_orthology|125838|29257|Orthology assertion lacks independently sourced experimental functional text for the ortholog.|
|literature|79578|24624|PMID/title association is not a reviewed gene-specific molecular mechanism or independent experiment.|
|pathway|15493|6443|KEGG gene membership lacks per-assignment reference, date and verified sequence-only derivation.|
|genetic_association|10987|10987|Trait-specific statement has no demonstrated isolation from test-paper derivation.|
|experimental_label|189|115|Explicit phenotype statement generated from the functional label registry reveals target answers.|
|network|25289|25289|Frozen V2 graph; train-only seeds and known source-conflict abstentions preserved.|

|E0扩展队列方法|折数|微R@50|微R@100|微R@500|微R@1000|
|---|---:|---:|---:|---:|---:|
|INM|92|1.68%|2.27%|8.06%|10.38%|
|S11|142|2.36%|3.46%|5.86%|10.51%|
|S11_INM_RRF|92|3.33%|5.00%|8.33%|15.00%|
|S7|142|0.21%|0.45%|2.39%|3.98%|
|S7_INM_RRF|92|0.56%|2.22%|4.44%|7.78%|

## 结论与准入依据

GO原始关系及其上游表缺少逐条来源论文、限定符、实验代码与推断链。数据库下载日期不能替代注释发表日期。文献标题虽含PMID或年份，但无法据标题关联确认独立的基因分子机制。现有同源关系不含对应物种的直接功能实验文本与原始文献。KEGG归属缺乏逐条分配方法与实验出处，抽查KO/EC为空，无法假定全部由独立序列证据产生。以上判断依据字段及来源链，未用关键词决定准入。
E5无法执行，S11＋INM扩展92折R@50、R@100仍为3.33%、5.00%。目前无法对哪类新增间接证据最有价值、E5是否改善、改善是否跨性状稳定给出结论。
结构域、表达与网络仅沿用V2条件准入。网络逐边来源和Embedding预训练知识尚未完整追溯，E0仍属于开发性屏蔽评价。保留S11＋INM作为已有探索框架，优先补充带原始参考文献、注释者、限定符、实验代码和日期的GO原表，以及已审校的基因—机制—实验关系。当前没有证据支持更换模型。
E6沿用V2完整卡片与显式标签陈述，仅用于已知知识检索。严格评价不含这些文本。原始资料无法核实的字段保留NA，发表年份未当作精确发现日期。所有时间隔离结果为NA，未用当前注释模拟历史发现。

## 表格口径

evidence_provenance_audit.csv逐条登记所有档案GO、文献、同源、通路事实及实际使用的结构域、表达、网络节点证据。文献原始年份保留在evidence_text；缺少核实的注释时间不填source_date。数据库转载记录保留共享来源，不计为独立实验。
evidence_admission_by_fold.csv逐条列出留出基因证据，并提供每折每类证据的全候选准入规则。使用evidence_id、evidence_type和冻结候选ID可以连接展开全候选逐条记录，避免写入千万条相同拒绝理由。此表record_scope明确区分逐条记录和规则记录。
本轮没有合格新增证据，未启动无输入增量的E1—E5评分。E0、E6完整复用合法V2缓存，无重复编码。所有NA指标与实际0分结果分开。
原始文件、正式网站及其他窗口的实验保持只读。

独立输出校验通过。核对12180个指标主键、4680条阳性排名区间及所有期望TopK命中。对留出基因逐条证据与已登记标签DOI/PMID比对，发现11条同源论文重合记录并显式屏蔽。无精确匹配不等于来源独立。未审校发现日期与间接引用链仍为NA。
