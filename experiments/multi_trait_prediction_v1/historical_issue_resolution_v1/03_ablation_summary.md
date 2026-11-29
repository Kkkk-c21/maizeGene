# 固定消融诊断（不是新增生产排名）

同原A1权重，只移除指定项、不调权或重新归一化；未重算RRF、未重建Embedding，未依据已知阳性选方案。卡片本身仍含GO/表达/PMID信息，删除外接项不代表彻底去除该类知识。

|性状|候选范围|方案|Top20重合|Top50重合|Top100重合|
|---|---|---|---:|---:|---:|
|kernel|all44303|existing_A1|20|50|100|
|kernel|all44303|card_only|3|13|25|
|kernel|all44303|no_expression|6|19|60|
|kernel|all44303|no_GO|4|10|28|
|kernel|all44303|no_domain|15|42|86|
|kernel|strict_common|existing_A1|20|50|100|
|kernel|strict_common|card_only|3|13|27|
|kernel|strict_common|no_expression|8|21|62|
|kernel|strict_common|no_GO|4|13|26|
|kernel|strict_common|no_domain|15|41|86|
|TBN|all44303|existing_A1|20|50|100|
|TBN|all44303|card_only|1|30|81|
|TBN|all44303|no_expression|20|50|100|
|TBN|all44303|no_GO|1|30|81|
|TBN|all44303|no_domain|20|50|100|
|TBN|strict_common|existing_A1|20|50|100|
|TBN|strict_common|card_only|1|34|84|
|TBN|strict_common|no_expression|20|50|100|
|TBN|strict_common|no_GO|1|34|84|
|TBN|strict_common|no_domain|20|50|100|

缺失分量是0.5中性，不是0：不存在对每个缺失基因统一扣成0的规则；但缺失基因不能获得高正向证据尾部，而有注释但查询得分0的基因有时低于中性，亦可出现反向优待缺失。详见missingness_scoring_policy与分布表。

TBN表达项与结构域项均为常数，去除它们不改变名次。TBN头部结构域覆盖高不能归因于这个常数项的直接加分；可能来自卡片/GO、网络共同集合和注释共现。籽粒去表达/GO/Domain的变化仅用于诊断，不能据此宣布准确率或Recall改善。
