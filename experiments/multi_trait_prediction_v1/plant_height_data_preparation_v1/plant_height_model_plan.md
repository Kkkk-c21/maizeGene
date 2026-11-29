# 株高建模数据与顺序

[
  {
    "group": "direct_function_cases",
    "unique_genes": 3,
    "native_v5_identified": 3,
    "strict_v5_to_v4_mapped": 2,
    "strict_network_covered": 2,
    "strict_mapped_outside_network": 0,
    "unresolved_strict_mapping": 1,
    "onehop_to_other_group_seed": 0,
    "only_twohop": 0,
    "farther_connected": 2,
    "unreachable": 0,
    "raw_full_network_nodes": 30966,
    "network_nodes_with_strict_v5": 25289,
    "prospective_network_candidates_excluding_covered_group_seeds": 30964
  },
  {
    "group": "legacy29_weak_GWAS_training_seeds",
    "unique_genes": 29,
    "native_v5_identified": 29,
    "strict_v5_to_v4_mapped": 29,
    "strict_network_covered": 29,
    "strict_mapped_outside_network": 0,
    "unresolved_strict_mapping": 0,
    "onehop_to_other_group_seed": 7,
    "only_twohop": 21,
    "farther_connected": 1,
    "unreachable": 0,
    "raw_full_network_nodes": 30966,
    "network_nodes_with_strict_v5": 25289,
    "prospective_network_candidates_excluding_covered_group_seeds": 30937
  },
  {
    "group": "GWAS_tierB_candidates",
    "unique_genes": 39,
    "native_v5_identified": 39,
    "strict_v5_to_v4_mapped": 38,
    "strict_network_covered": 38,
    "strict_mapped_outside_network": 0,
    "unresolved_strict_mapping": 1,
    "onehop_to_other_group_seed": 9,
    "only_twohop": 28,
    "farther_connected": 1,
    "unreachable": 0,
    "raw_full_network_nodes": 30966,
    "network_nodes_with_strict_v5": 25289,
    "prospective_network_candidates_excluding_covered_group_seeds": 30928
  }
]

直接功能案例仅3个，严格v5↔AGPv4可用情况见上；par1旧模型分裂不能为网络强行反向匹配。这些案例此前已经公开并参与过项目审阅，不是新的独立测试。与GWAS关联、QTL区间和同源/文献提及分开。

最低条件判定：可以启动探索性网络种子排序的数据准备，暂不具备正式监督株高因果预测与可靠独立验证的标签条件。不能因全网有30966节点就认为阳性足够。29个旧GWAS种子的可用严格网络子集可形成弱关联基线，但必须称GWAS相关性排序，不能升级成P1。

下一阶段顺序：P0补直接功能基因的原始ID/独立研究和成熟株高定义、扩大来源可审校阳性及新研究测试；P1冻结种子后复用INM完整图，比较原始一跳/度数归一化网络评分、作者SD、度数与随机基线，保留零分并列和全部未标注候选；P2只有阳性数量与研究隔离足够时才考虑L2 LR或PU，未标注基因不是真阴性。

本轮没有评分、模型训练、100轮验证或株高融合排名。可以复用籽粒/TBN稀疏图、映射和协议实现，不能直接搬用它们的性状种子或参数最优结论。

测量定义与群体：成熟田间株高与低磷苗高/处理比值分开；保留环境、群体、材料、取样端点、BLUP/原始测量。GWAS SNP落在基因内仍不证明因果，LD区间基因不可全标阳性。Tx714/WiDiv、CN/US NAM、低磷群体可能共享材料，按研究/群体组隔离，不能以文献篇数当独立性。
