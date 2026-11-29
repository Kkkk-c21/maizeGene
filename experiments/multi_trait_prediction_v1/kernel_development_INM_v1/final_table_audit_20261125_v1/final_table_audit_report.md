# 籽粒候选最终表审计

本轮仅复用candidate_ranking_20261125_v1；没有重新计算评分/传播或100次验证，没有修改原模型、花期、网站、Neo4j。

## 映射核对

- 现有23,329条严格映射与原MaizeGDB官方桥接表再次核对：23,329一致，未发现反向非唯一或源表缺失。
- 新定位`flowering_reproduction/inputs/flowering_v5_strict_1to1_13546.csv`，13,546对v4/v5均在该表内唯一；mapping_source注明源于用户导出的MaizeMine genes_to_alias_ids.csv。**它是派生预测表，原始导出文件尚未定位，不能宣称完成原始官方导出的直接独立核验。**
- 按这一现有MaizeMine派生对应集核对23,329条：**一致12,411；冲突16；未覆盖、无法核实10,902**。冲突分类：{"forward_pair_disagreement": 8, "reverse_pair_disagreement": 8}。逐条关系见audit/mapping_crosscheck_23329.csv及mapping_inconsistent.csv；未选取任何冲突或歧义目标。
- 最终v5对照一致表只纳入12,411条；其余映射的原MaizeGDB建议值保存在gene_id_b73v5_original_bridge，最终gene_id_b73v5留空。10,902条未覆盖记录不能按“无冲突”视为已证实一致。原有非严格关系也未升级。

## 候选与结构检查

有效候选记录30,904，其中AGPv4基因30,594，其他原网络ID310；分数>0有7,714，零分23,190。**零分记录只为保持全量，不代表有直接邻居关联支持。**ID重复0、评分缺失/NaN/Inf 0；原评分逐值未变。62种子单列，待预测候选及所有TopK中种子数均0。

复用已有CSR检查：对角非零0，度数列与现有缓存一致；未重新构建网络。原图2,634自环在评分缓存中已去除，未发现自环处理异常。

存在558个多记录精确并列组（含23,190条零分大并列），不对原分数四舍五入。规则：**分数降序，精确同分按原v4/网络ID升序，TopK固定K条、不扩展并列。**

## 最终表

- tables/kernel_candidates_all_audited.csv：30,904条全候选，保留原排名、所有源关系与核对状态。
- tables/MaizeGene_kernel_candidates_v5_pair_agreement.csv：12,411条双表对应一致的v5候选；原始v4、v5、关联分数、方法、原候选排名、当前子集排名、映射来源和种子标记齐全。原始MaizeMine导出仍待补齐，表中有验证层级字段，不能误标为已直接核验原始导出。
- 两套Top100/500/1000均输出，数量严格100/500/1000，已知种子0。一套沿用30,904原候选空间；另一套在12,411对应一致子集内排序。后者rank是该子集内名次，original_candidate_rank仍保留，两套TopK不可混称。
- tables/kernel_candidates_mapping_pending.csv：所有非一致、无法核实及原本非严格的关系保留；最终v5字段为空，原建议值及来源不丢失。
- tables/kernel_known62_seeds_audited.csv：单列62种子。

所有表明确score_type为network_association_score_not_probability。无新参数、无新模型；源文件执行前后哈希一致。完整统计、输入哈希与TopK并列边界见audit/result_audit_summary.json和TopK_audit.csv。
