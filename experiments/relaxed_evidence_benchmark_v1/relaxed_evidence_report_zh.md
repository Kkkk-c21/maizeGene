# 宽松证据四组快速比较

结论：本轮未见Top50或Top100改善。仅放宽种子时两项头部指标持平，较宽TopK总体下降；放宽功能信息或同时放宽两者时，头部找回下降。少数花期端点在Top500/1000有所改善，不能解释为跨性状稳定增益。

本轮保留28个性状的92个扩展网络可比折，复用原候选空间、测试分母、查询和Gemma向量。M0为原严格条件，M1仅增加参考种子，M2仅放宽功能片段，M3同时放宽两者。

|组|方法|微R@50|微R@100|微R@500|微R@1000|Top50确定命中关系|MRR|
|---|---|---:|---:|---:|---:|---:|---:|
| M0 | S11_cached_core_INM_RRF | 3.33% | 5.00% | 8.33% | 15.00% | 3 | 0.00133 |
| M0 | S7_INM_RRF | 0.56% | 2.22% | 4.44% | 7.78% | 1 | 0.00065 |
| M1 | S11_cached_core_INM_RRF | 3.33% | 5.00% | 7.78% | 10.00% | 3 | 0.00132 |
| M1 | S7_INM_RRF | 0.56% | 2.22% | 3.89% | 5.56% | 1 | 0.00061 |
| M2 | S11_cached_core_INM_RRF | 0.56% | 1.67% | 7.22% | 10.56% | 1 | 0.00065 |
| M2 | S7_INM_RRF | 0.00% | 1.67% | 5.56% | 10.00% | 0 | 0.00061 |
| M3 | S11_cached_core_INM_RRF | 0.56% | 1.67% | 6.67% | 8.33% | 1 | 0.00058 |
| M3 | S7_INM_RRF | 0.00% | 1.67% | 3.89% | 7.78% | 0 | 0.00055 |

## 改善集中度

- M1，S7_INM_RRF，Top50为0胜/92平/0负。改善性状为 无。
- M1，S11_cached_core_INM_RRF，Top50为0胜/92平/0负。改善性状为 无。
- M2，S7_INM_RRF，Top50为0胜/91平/1负。改善性状为 无。
- M2，S11_cached_core_INM_RRF，Top50为0胜/87平/5负。改善性状为 无。
- M3，S7_INM_RRF，Top50为0胜/91平/1负。改善性状为 无。
- M3，S11_cached_core_INM_RRF，Top50为0胜/87平/5负。改善性状为 无。

Top500/1000局部改善如下。数值是该性状的逐折平均Recall差值，并非独立验证效应。
- M2，S7_INM_RRF，Top500。days_to_anthesis（+5.00个百分点）；days_to_silking（+8.33个百分点）。
- M2，S7_INM_RRF，Top1000。days_to_anthesis（+5.00个百分点）；days_to_silking（+20.83个百分点）。
- M2，S11_cached_core_INM_RRF，Top500。flowering_protocol:tassel_emergence（+50.00个百分点）。
- M2，S11_cached_core_INM_RRF，Top1000。flowering_protocol:tassel_emergence（+50.00个百分点）。
- M3，S7_INM_RRF，Top500。days_to_anthesis（+5.00个百分点）。
- M3，S7_INM_RRF，Top1000。days_to_anthesis（+5.00个百分点）；days_to_silking（+20.83个百分点）。
- M3，S11_cached_core_INM_RRF，Top500。flowering_protocol:tassel_emergence（+50.00个百分点）。
- M3，S11_cached_core_INM_RRF，Top1000。flowering_protocol:tassel_emergence（+50.00个百分点）。

## 准入和局限

新增种子性状为 days_to_anthesis、days_to_silking、days_to_tassel、ear_height、ear_length、kernel_development、plant_height_mature、tassel_branch_number。功能、强遗传和普通候选分别固定1.0、0.8和0.4，同一基因取通过当折来源隔离后的最大权重，重复论文和区间不增加权重。测试基因从每一证据层剔除，已知测试论文关联记录剔除。新增辅助种子保持在原冻结候选空间，但自连接和SD的零距离自支持为0。
N改为按种子权重归一化的原度数校正贡献均值，SD改为加权距离1与距离2贡献和。SD采用整数0.2权重单位累计，以保留数学同分，未调整网络边、距离系数或RRF参数。
M2/M3保留现有GO、文献标题、同源和通路片段，删除所有显式功能标签/遗传关联文字，屏蔽可识别测试PMID以及留出基因的明确目标名及近义表型断言。未知来源、跨论文衍生及未完全识别的目标功能代理可能残留。因此结果只属于宽松的开发性找回，不能作为独立预测性能。原始基因库中的标签质量限制继续保留。
S7沿用独立片段均值。S11_cached_core表示复用严格证据的真实Late Chunking上下文核心，并按历史V2 E6的来源槽位规则加入独立缓存片段均值；新增知识没有重新进行上下文编码。因此它是缓存核心混合表示，不能解释成全部新增证据的Late Chunking实验。历史完整卡片向量未参与任何宽松评分。
独立校验PASS，20个原始评分样本重新计算同分Recall和MRR。M1纯语义与M0相同、M2独立INM与M0相同的控制关系通过。全候选和共同可评分空间分别保存在CSV。
为节省计算，本轮仅执行指定优先的92折，没有扩展额外历史划分，没有新编码、训练或权重搜索。暂停的专业模型下载文件及检查点已保留。