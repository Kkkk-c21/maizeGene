# TBN 融合严格验证可行性

Level 1：可复用现有已知知识检索排名，报告映射覆盖与TopK已知基因数量；不称未知功能预测。

Level 2：当前不可执行。112个已映射标签卡片中，38个有目标上下文文字、1个结构化GO目标名称命中、0个结构域名称命中；这是风险筛查，不证明其余无泄漏。BM25可在新目录屏蔽，但旧向量已编码卡片，不能因此称无泄漏。

Level 3：当前不可执行。卡片向量2026-08-16创建，GO及表达版本2026-07-19；现有标签来源早于这些快照。网络与阳性发现的逐条时间关系、单基因原始论文清单未齐，不能宣称训练/证据早于测试发现。论文PMID/DOI可追踪，papers_index不带发表日期；master有何字段另记录，年月或构建时间不等于独立性证明。

原始样本数120、严格映射112；逐轮原始阳性分母11，v5条件可评估阳性数范围8–11。当前最终非种子候选表合法留出阳性覆盖为0。原v4网络评价没有排除这些映射失败基因。

未映射确切原因：

gene_id_v4,label,mapping_reason,raw_MaizeMine_v5_targets,raw_reverse_sources
Zm00001d000002,0,no_AGPv4_alias_in_user_original_MaizeMine_export,,{}
Zm00001d029295,0,no_AGPv4_alias_in_user_original_MaizeMine_export,,{}
Zm00001d042097,0,no_AGPv4_alias_in_user_original_MaizeMine_export,,{}
Zm00001d053331,0,many_to_one,Zm00001eb203670,"{""Zm00001eb203670"": [""Zm00001d053329"", ""Zm00001d053331""]}"
Zm00001d010987,1,many_to_one,Zm00001eb355240,"{""Zm00001eb355240"": [""Zm00001d010987"", ""Zm00001d010988""]}"
Zm00001d042989,1,no_AGPv4_alias_in_user_original_MaizeMine_export,,{}
Zm00001d043841,1,one_to_many,Zm00001eb156560|Zm00001eb156570,"{""Zm00001eb156570"": [""Zm00001d043841""], ""Zm00001eb156560"": [""Zm00001d043841""]}"
Zm00001d045427,1,no_AGPv4_alias_in_user_original_MaizeMine_export,,{}

不能强行匹配，不能删除未映射测试样本后仍沿用原分母。严格映射子集评价需要预先声明条件分母和原始覆盖，原始全标签目标则仍阻塞。

现在可合法完成网络单路既有逐轮评价的复用与描述，不必再次训练；未运行新的融合Recall/AP原型。
