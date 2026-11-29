# 籽粒候选最终原始MaizeMine映射

原文件：`D:\下载\genes_to_alias_ids.csv`，SHA256 `175978fe94917a29318f12fdff850dfa2ceeec2b9c9fa1c65a013ee8f119e7a4`。32927行、4列、**无表头**；第一行已保留。导出版本AGPv4_Zm00001d.2 → B73 Zm00001eb.1，唯一v4为31723、唯一v5为32290，完整重复行0。原始文件字节副本保存于inputs，未修改提供的文件。

在全部原始导出行上建立正反关系，不只在候选子集中判断唯一性。30,904候选中25,286满足原始导出严格双向一对一；其中57条与旧MaizeGDB表存在明确跨来源冲突，全部隔离。最终可交付v5候选**25229条**，其中非零评分**6869条**。所有不明确或冲突关系的最终v5字段为空，原始候选关系及冲突原因保留。源表重复次数不等同关系多重性；本表无重复行。

|范围|候选数|最终成功映射|非零评分|非零且成功映射|隔离冲突|
|---|---:|---:|---:|---:|---:|
|all_original_candidates|30904|25229|7714|6869|57|
|all_nonzero_score_candidates|7714|6869|7714|6869|7|
|all_zero_score_candidates|23190|18360|0|0|50|
|original_candidate_Top100_no_refilling|100|80|100|80|0|
|original_candidate_Top500_no_refilling|500|425|500|425|1|
|original_candidate_Top1000_no_refilling|1000|859|1000|859|1|

全部7,714个非零评分候选保留；23,190个零分候选单独标记is_zero_score并另存，未删去、未解释成阴性。相对旧23,329条映射的完整原始导出核对：{"consistent": 22765, "unverifiable": 518, "inconsistent": 46}，明细见audit。

主表：tables/MaizeGene_kernel_candidates_v5_final.csv；非零v5表：tables/MaizeGene_kernel_nonzero_candidates_v5_final.csv；全30,904候选及未映射关系、原Top100/500/1000均保留。字段含原始v4、最终v5、原评分、原排名、方法、已知种子标记、零分标记、映射状态、来源路径/哈希及发布版本。

统计表中的TopK是**原始全候选TopK，不补位**；另附MaizeGene_kernel_TopK_v5是映射成功子集的前K条，两者不混称。分数降序、同分原ID升序，固定K不扩展并列。所有TopK均无已知种子。原rank保留，v5子集名次另列rank_v5_mapped_candidates。

没有重新运行网络评分、传播、模型验证或训练；没有修改网站、Neo4j、花期和旧映射结果。评分及原排名逐值保持，原始输入前后哈希一致。映射的一对多、多对一、多对多及跨来源冲突均未强制选定目标。
