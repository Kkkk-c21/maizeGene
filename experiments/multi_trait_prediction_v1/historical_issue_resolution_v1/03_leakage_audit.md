# 泄漏与可用生物学特征分开

已核对既有卡片、GO、Domain和文献来源记录。03_evidence_classification.csv逐条保留实词及来源；不能把所有性状相关词都当错误。

1. DIRECT_TARGET_KNOWLEDGE_IN_INPUT：如GO:2000014 regulation of endosperm development明确给出与籽粒目标过程的关系。它是输入中已有目标知识，但是否与构建阳性的同一实验来源/时间重叠仍须追踪，不冒称已证实逐基因训练测试标签泄漏。
2. INDIRECT_TARGET_RELATED_BIOLOGY：通用花序发育对TBN分枝数是间接功能线索，结构域/激素/表达并非自动因果标签。保留可核实、来源独立的间接特征，不整体删除所有GO或生物学词。
3. POTENTIAL_UNATTRIBUTED_TARGET_KNOWLEDGE：PMID标题和普通自动提及可能只是共用注释/图谱文献，未经基因—性状—实验审校不能升级成直接功能证据。
4. 文献来源交集：TBN标签汇编论文PMID37633966确实进入检索集，属于已确认论文来源重叠；逐个57阳性的最初功能研究仍不完整。不能把该重叠等同所有候选均已实验验证。

旧向量的输入是完整卡片，功能/GO/PMID标题已参与编码，BM25词遮蔽不能删除神经向量中的知识。GO注释名称存在，但版本化父子DAG/namespace未齐，后代术语检查未完成。当前不能证明目标知识隔离。
