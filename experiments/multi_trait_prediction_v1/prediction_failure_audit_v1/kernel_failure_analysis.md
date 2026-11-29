# 籽粒发育 Top50低召回专项审计

没有重新评分、训练或重复100轮。基于既有逐轮阳性排名，补算已有二值图上的已知种子一/二跳关系和连通分量。二跳只指最短距离2；更远不等于微效、无关联不等于网络错误。

{
  "trait": "kernel",
  "known_positive": 62,
  "network_covered": 62,
  "strict_v5_mapped": 60,
  "isolated_positive": 0,
  "has_direct_other_positive": 37,
  "only_twohop_to_other_positive": 23,
  "farther_than_two_connected": 2,
  "unreachable_from_all_other_positives": 0,
  "heldout_positive_appearances": 1700,
  "fold_onehop": 894,
  "fold_only_twohop": 734,
  "fold_farther_connected": 72,
  "fold_unreachable": 0
}

|method|display_Top50_hits|expected_Top50_hits|mean_Recall50|unique_Top50_genes_display|Top50_gene_IDs|
|---|---|---|---|---|---|
|LR_PU|16|16.0|0.009411764705882352|5|Zm00001d003543|Zm00001d003776|Zm00001d022480|Zm00001d034111|Zm00001d049576|
|N|42|42.0|0.024705882352941168|3|Zm00001d003776|Zm00001d022480|Zm00001d049576|
|NF|37|37.0|0.021764705882352936|5|Zm00001d002098|Zm00001d022480|Zm00001d034111|Zm00001d034253|Zm00001d045089|
|RA_twohop|4|4.0|0.002352941176470588|2|Zm00001d005016|Zm00001d018971|

未进入Top50的留出记录：

|method|appearances|onehop_appearances|onlytwohop_appearances|farther_or_unreachable|median_degree|positive_function_score_appearances|
|---|---|---|---|---|---|---|
|LR_PU|1684|878|734|72|104.0|1506|
|N|1658|852|734|72|107.5|1493|
|NF|1663|857|734|72|104.0|1484|
|RA_twohop|1696|890|734|72|104.0|0|

A：25/62没有其他已知种子的一跳连接，但这不是没有二跳或更远网络信息。N本身只用一跳，该部分天然不给正向N分数。RA扩展至二跳后既有表现仍差，不能把增加网络半径当作已解决。

B：大量Top50未找回记录仍有一跳/功能支持；原固定LR分数缺口分解显示网络项约占68.8%，表达贡献很小，说明已有证据未转化为头部区分能力。NF和LR有功能证据仍不能在大背景中稳定进入头部，单纯缺失值不能解释。度数归一化也可能偏好低度数的强种子邻居，相关性与分组比较均为描述性，不是因果结论。

C：原始v4评价保留全部62个已知阳性，映射失败的2个没有被从原网络留出评价中排除。它们阻塞的是严格v5跨路线融合，不解释原v4 N/NF/LR低召回。N Top20字典序1命中与期望0.5命中的已知差异来自边界并列；NF/LR Top50未发现此类边界并列。多次复用62基因做方法研究有选择偏差。

主要结论：一跳覆盖范围限制与头部排序区分不足共同存在；无法从现有已知标签召回确定未标注高排名基因是真假阳性，也不能区分网络缺边与未记录生物联系。
