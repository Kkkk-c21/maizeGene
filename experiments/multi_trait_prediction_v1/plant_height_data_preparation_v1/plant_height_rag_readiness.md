# 株高RAG准备状态

仅准备固定查询和来源清单，不编码查询、不检索排序、不融合。配置见config/future_plant_height_RAG_queries.json。GO35个主题相关术语、Domain14条主题描述匹配只是辅助线索，激素通路不能自动视为株高因果证据。

condition_label,genes_with_positive_record,genes_without_record,observed_min_FPKM,unit,sample_stage_interpretation,safe_for_quantitative_model_now,reason
EXPR:6-7 internode,22548,21755,1.0,FPKM,"retainliteralname, internodepositionsnotverifiedasages",False,metadata/threshold/mapping/duplicatehandling unresolved; useexistingv02expressionaudit
EXPR:7-8 internode,22453,21850,1.0,FPKM,"retainliteralname, internodepositionsnotverifiedasages",False,metadata/threshold/mapping/duplicatehandling unresolved; useexistingv02expressionaudit
EXPR:Vegetative Meristem 16-19 Day,22479,21824,1.0,FPKM,"retainliteralname, internodepositionsnotverifiedasages",False,metadata/threshold/mapping/duplicatehandling unresolved; useexistingv02expressionaudit


两个节间FPKM记录确实存在，但无法从名称推断发育年龄，缺失不能填0；既有完整审计发现所有导出值>=1、疑似阈值过滤、两个节间997/956冲突键、大部分测量无原v4来源，仅1个基因具可追溯来源。两列均有值且往返唯一无冲突的17280是候选筛查上界，不是已验证独立表达数据。详见旧feature_audit/expression_feature_audit.md。故先列为可追溯待清洗辅助证据，不纳入定量模态。

旧Embedding含功能和PMID标题，未来只能直接用于Level1已有知识检索；如要严格预测，适用fusion_validation_feasibility_v2的屏蔽与时间/来源规则。
