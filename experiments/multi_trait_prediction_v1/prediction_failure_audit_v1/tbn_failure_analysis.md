# TBN Top50低召回专项审计

没有重新评分、训练或重复100轮。基于既有逐轮阳性排名，补算已有二值图上的已知种子一/二跳关系和连通分量。二跳只指最短距离2；更远不等于微效、无关联不等于网络错误。

{
  "trait": "TBN",
  "known_positive": 57,
  "network_covered": 57,
  "strict_v5_mapped": 53,
  "isolated_positive": 0,
  "has_direct_other_positive": 24,
  "only_twohop_to_other_positive": 28,
  "farther_than_two_connected": 4,
  "unreachable_from_all_other_positives": 1,
  "heldout_positive_appearances": 1100,
  "fold_onehop": 444,
  "fold_only_twohop": 557,
  "fold_farther_connected": 80,
  "fold_unreachable": 19
}

|method|display_Top50_hits|expected_Top50_hits|mean_Recall50|unique_Top50_genes_display|Top50_gene_IDs|
|---|---|---|---|---|---|
|LR_L2|17|17.0|0.015454545454545453|1|Zm00001d033859|
|SD_author|15|14.857142857142858|0.013506493506493506|1|Zm00001d033859|

未进入Top50的留出记录：

|method|appearances|onehop_appearances|onlytwohop_appearances|farther_or_unreachable|median_degree|positive_function_score_appearances|
|---|---|---|---|---|---|---|
|LR_L2|1083|427|557|99|44.0|0|
|SD_author|1085|429|557|99|44.0|0|

每轮96训练标签=46阳性+50对照，24测试标签=11阳性+13对照；候选30966−96=30870，全部测试保留。Recall分母11，Top50期望命中处理边界并列，展示命中按v4ID稳定破并列；独立基因按v4ID去重。不存在以57作为逐轮分母或把独立基因数当累计命中的混用。

同一阳性反复被留出、反复找回；累计命中与独立覆盖不同，但这是重复划分指标的定义，不是把平均Recall算错。重复100轮不是100个独立生物实验，给出分布不做独立样本p检验。

A：SD只为距离1/2给分，距离>=3或不可达没有该方法的正向证据；孤立阳性也不可被SD邻近性优先排序。

B：具有一跳或二跳联系却未进入Top50的记录见表。相对度数/随机基线SD仍提取了部分种子特异信息，但这些信息没有普遍转化为头部独立阳性覆盖。LR Recall@500较高不能证明Top50难题解决。

C：63个0标签只可称作者对照，文件未给逐基因阴性实验定义；现有来源审阅不能确认生物学真阴性，影响LR条件分类与标签集ROC解释。全网络留出召回用未标注背景，不能称真实Precision。120标签全在网内，原v4评价不受4阳性和4对照严格v5失败影响。

主要结论：当前直接证据支持头部区分与已知阳性集中性是重要限制；部分阳性确有方法范围之外/孤立问题。弱对照与小标签集合限制外推，不能单独归因于网络错误或标签错误。
