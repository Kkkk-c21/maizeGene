# 花期DTA五例留一流程与阳性证据扩充（2026-11-26）

## Material Passport

- 类型：CPU确定性5折留一流程试验＋限定来源核查。
- 样本：冻结5个DTA核心，逐轮4训练／1留出；任务B新增标签不用于任务A。
- 状态：任务A完成；任务B完成限定范围审计；独立数据校验PASS。
- 解释边界：当前注释下已知阳性案例分析；不是稳定Recall、外部验证或未知功能预测准确率。
- 未训练历史五模型、未运行100轮、未按结果调权重、未生成全种子最终排名、未选择网站正式默认模型。

## 1. 五个留出基因的实际名次

全部方法同一候选空间：原严格共同25,289＋已核实官方回退的ZmCCT9＝25,290；每轮仅移除4个训练基因，候选25,286，测试分母1。没有移除全体已知阳性，也未使用历史非种子最终CSV代替留出候选。

| 留出基因 | A0 | GO-E | GO-S | A2 | INM-N | A2＋INM |
|---|---:|---:|---:|---:|---:|---:|
| CONZ1 | 3528 | 112 | 4 | 35 | 97-25286 | 71 |
| PHYB2 | 17119 | 2767-25286 | 1540-1543 | 5732 | 142-25286 | 5840 |
| ZmCCT9 | 25072 | 49 | 103 | 123 | 116-25286 | 236 |
| ZmMADS1 | 7944 | 412-424 | 993-999 | 1120 | 125-25286 | 1239 |
| ZmPRR7 | 1452 | 195-198 | 9 | 16 | 131-25286 | 35 |

区间为完整同分组的最优—最差名次，不能按ID或CSV顺序挑选命中。逐例CSV另提供平均名次、Top20/50/100/500确定进入/未进入/边界并列状态及期望入选值；边界期望不冒称实际找回。INM-N五个案例都为0分，绝不把零分同分组造出独立网络名次。

| 方法 | Top20确定找回 | Top50确定找回 | Top100确定找回 | Top500确定找回 |
|---|---|---|---|---|
| A0 | NONE | NONE | NONE | NONE |
| GO-E | NONE | ZmCCT9 | ZmCCT9 | CONZ1|ZmCCT9|ZmMADS1|ZmPRR7 |
| GO-S | CONZ1|ZmPRR7 | CONZ1|ZmPRR7 | CONZ1|ZmPRR7 | CONZ1|ZmCCT9|ZmPRR7 |
| A2 | ZmPRR7 | CONZ1|ZmPRR7 | CONZ1|ZmPRR7 | CONZ1|ZmCCT9|ZmPRR7 |
| INM-N | NONE | NONE | NONE | NONE |
| A2+INM-N | NONE | ZmPRR7 | CONZ1|ZmPRR7 | CONZ1|ZmCCT9|ZmPRR7 |

以上只列5个已知案例，不给出总体模型性能、置信区间或显著性结论。INM边界大并列的理论期望存在于原始逐例表，不能当成新增阳性。

## 2. GO评分是否因4个训练种子失效

五轮均有有效GO-E画像，显著项数依次为21, 28, 28, 37, 2。固定阈值始终BH-FDR≤0.05、训练支持数≥2；背景、IC、GO数量归一化和祖先传播沿用旧实现，没有放宽规则。相关GO祖先/后代不能当成互相独立的生物学证据。

PHYB2的GO-E得分为0，是没有匹配当轮显著训练画像，不是全轮无显著项，也不是没有BP注释。其余案例GO-E有效，但A2加入A0排名后不一定保留单独GO的头部位置；例如ZmCCT9在GO-E为49，在A2为123。GO-S的CONZ1=4、ZmPRR7=9不能直接解释为新功能推断成功。

复用当前BP本体和全局IC，只为旧113参考缓存之外的5个基因补算44,303×5 BMA列，临时内存估算约7MB，没有重建GO索引或全量Embedding。保留自相似及小集合直接BMA校验。A0仅用现有EmbeddingGemma-300m编码一条预先固定查询`maize flowering time days to anthesis`，本次临时本地CPU进程已关闭；未连接远程服务器。

## 3. INM是否补充了RAG之外的案例

5个留出基因在完整lowconf网络内，度数依次为CONZ1=76, PHYB2=13, ZmCCT9=46, ZmMADS1=34, ZmPRR7=23，均不是网外或孤立节点。但是5个基因之间的10对直接边全部不存在，因此每轮留出基因与4个训练种子的直接连接均为0。N仅采用直接邻居关联，不做二跳传播，得0符合预先固定公式。

固定公式N(v)=1/4 Σ训练s A(v,s)/√[deg(v)deg(s)]；RRF=0.5/(60+rank_A2)+0.5/(60+rank_N)。N零分仍按旧规则获得完全相同的并列名次和RRF常数；它不构成正向网络关联证据。网络把其他与训练种子相连的候选提升，造成这5个零分案例被向后挤。不是通过为零分基因按ID赋秩造成的差异。

本轮融合相对A2没有新增Top50案例；CONZ1由35降至71，失去Top50；ZmPRR7由16降至35，仍在Top50但失去Top20。Top500的确定找回集合没有增加。不能据此断言INM对其他标签集永远无用，也不能据此选择正式网站默认排序。

## 4. 答案泄漏：本轮发现旧窄根筛查不完整

旧表使用GO:0010228、GO:0048510、GO:0048573的is_a/part_of后代，未覆盖通过regulates类关系联系到开花光周期的显式术语。另有本地导出名称缩略现象：同一GO ID的名称省略了flowering。

按真实Gene–GO边和当前2026-07-26 OBO名称核对：CONZ1具有GO:0048576、GO:0048579；ZmPRR7具有GO:0048579，其规范名称明确指向开花光周期调节。两者的GO-S匹配解释中共同祖先/匹配项直接包括GO:0048579。故这两个头部案例有明确目标知识风险，不能当成无泄漏未知功能预测。

这是新目录中的诊断范围补充，旧标签注册表未修改；分数、名次和标签也未修改。原窄根标记与新显式术语标记分别保留，不能将旧NA解释为确认无答案。

4/5卡片检出花或光周期等相关文本，5/5卡片有PMID标题；CONZ1还含光周期表达论文标题。卡片文本筛查不等于逐句人工功能审校；当前卡片和向量没有按发现前版本隔离，也没有逐行源文本→向量的密码学回执。PHYB2未检出直接目标文本，也不能据此认定无泄漏。注释与Embedding潜在答案使本试验只能作条件性案例分析。

## 5. 独立的DTA证据扩充

固定生物学检索清单在评分前记录；任务B代码不读取任何预测评分或名次。新增7个原作者34标签之外的基因，来自5项原始研究；均有玉米自身干预、明确日历DTA实测、严格双向v5映射及lowconf覆盖。MaizeGDB网页部分记录访问受限，身份核对主要复用已有官方导出快照，不声称所有网页实时核验成功。

| 新基因 | 原v4 → 严格v5 | 玉米干预及测量 | 原始文献 |
|---|---|---|---|
| ZmMADS69 | Zm00001d042315 → Zm00001eb143080 | maize UBI overexpression and Mu insertion mutant；Fig4 explicitlyDTA calendar days; counting origin and exact within-tassel threshold not recovered | [10.1111/nph.15512](https://doi.org/10.1111/nph.15512)；PMID 30288760；Fig4c/f; main Results functional validation |
| ZmELF3.1 | Zm00001d044232 → Zm00001eb159890 | CRISPR/Cas9 single knockout vs WT; double mutants separately；anthesis and silking days; start/event threshold not recovered from accessible Methods | [10.1093/plcell/koac296](https://doi.org/10.1093/plcell/koac296)；PMID 36173348；Results singlemutants; Fig3A-D; Accessionnumbers explicitv4 |
| ZmPRR37 (Su et al.) | Zm00001d007240 → Zm00001eb112080 | Ds insertion, independent CRISPR knockouts and OE maize lines；Fig1b/e explicitlydays toanthesis; origin/percentpollen threshold notspecified in checkedtext | [10.1111/pbi.14236](https://doi.org/10.1111/pbi.14236)；PMID 38009862；Fig1b/e; Results explicitZm00001d007240 |
| ZmFKF1a | Zm00001d007445 → Zm00001eb113780 | three independent maize CRISPR single knockouts in KN5585；germination to pollen shedding onflorets; germination to silk emergence; days | [10.1111/jipb.13639](https://doi.org/10.1111/jipb.13639)；PMID 38501459；Results andFig1B-E; explicit d007445 |
| ZmFKF1b | Zm00001d053091 → Zm00001eb201580 | three independent maize CRISPR single knockouts in KN5585；germination to pollen shedding onflorets; germination to silk emergence; days | [10.1111/jipb.13639](https://doi.org/10.1111/jipb.13639)；PMID 38501459；Results andFig1F-I; explicit d053091 |
| DLF1 | Zm00001d022613 → Zm00001eb331880 | maize Mu7 mutant; five backcrosses into B73; WT vs mutant homozygotes；days aftersowing whenhalf ofcentralspike shedspollen | [10.1111/nph.16772](https://doi.org/10.1111/nph.16772)；PMID 32579713；Methods Trait measurement / Mutantvalidation; Fig2g; explicit d022613 |
| ZmMADS4/ZMM4 | Zm00001d034045 → Zm00001eb057540 | two maize CRISPR single-gene knockout lines; WT LH244；samepaper days aftersowing whenhalf ofcentralspike shedspollen | [10.1111/nph.16772](https://doi.org/10.1111/nph.16772)；PMID 32579713；Methods / mutant validation; Fig6a/b/e-g |

- **DLF1与ZmMADS4**的测量定义与原PHYB2一致：从播种至单株雄穗中央穗轴一半散粉。它们可进入该严格子类。
- FKF1a/b从萌发计时到散粉，需单列；MADS69、ELF3.1、PRR37有DTA实测，但本轮未完整核实起算点/散粉比例，不假称统一DTA50。
- `proposed_DTA_evidence_pool_not_evaluated.csv`为原5＋新7的12基因证据池，不是已经同质化并验证的正式12阳性队列；只有PHYB2＋新DLF1＋新MADS4三者明确共享上述严格测量定义。
- ZmMADS67/ZMM28有玉米单基因CRISPR及DTA实验，但官方别名对应eb327040与eb327050，未取得实验序列到v5的唯一依据。保留两者，v5填NA，不能自行选择。
- ZmCCT10已有广义标签来源，不计新发现；原v4 d024909不在lowconf，单列辅助，不强塞共同空间。
- PRR名称在论文间不统一：本轮Su等PRR37是d007240（本地符号cct14），不与另一论文的PRR37a d022590或历史PRR7 d047761合并。
- 原始研究的发表年份为期刊年份，在线年份可能更早；未作穷尽性最早发现核查。新增独立基因不等于独立实验样本或外部验证集；与INM输入研究、当前GO及文献的重叠尚未排除。

## 6. 网站与下一步边界

目前仍只适合探索性网站证据展示。本轮没有评选网站模型，也没有生成上线导入排名或修改网站。不能用这5例挑选权重/默认模型；INM零分应明确显示缺少直接种子网络证据。

后续首先完成起算点、散粉事件阈值及环境的逐论文协调，保留同质子类；再在预先冻结队列和候选空间中制定新的小样本评价方案。即使扩大为12基因证据池，静态GO/Embedding含已知答案的问题仍在，不能据此宣称未知功能预测性能。没有自动开展扩充后的评价、重新融合或100轮。

## 7. 独立校验及异常处理

独立数据校验**399项PASS**，32份冻结历史输入SHA256及字节数全部不变。检查包含训练/测试隔离、完整候选集合、GO阈值及Fisher交叉核对、BMA训练列、N及固定RRF、同分区间、标签去重和映射；不是另一名科学审阅者的独立文献审查。

初始新脚本在身份表导出中重复构造相同集合，导致不必要的平方级耗时；在评分前暂停，保留原脚本与日志，只将不变集合移出循环并复用相同JSON检查点，最小修复一次后成功。评分公式、标签、阈值、划分均未修改，diff保存在audit/one_minimal_efficiency_fix.diff。没有重复运行已完成的五折评分。

## 8. 主要文件

- task_A/heldout_gene_ranks_5folds.csv：30条基因×方法案例，分数、名次区间、TopK状态、GO画像、连接及原因。
- task_A/case_rank_comparison.csv：五例六方法名次对照。
- task_A/heldout_GO_annotation.csv、GO_S_matching_evidence.csv：实际GO与语义相似性解释。
- task_A/heldout_network_connections.csv、core5_pairwise_connections.csv：完整网络连接证据。
- task_A/GO_leakage_scope_correction.csv、core5_card_and_GO_leakage.csv：目标GO及卡片文本审计。
- task_A/per_fold/：5份完整候选评分及5份只由训练种子生成的GO画像；不是全种子最终排名。
- task_B/DTA_expansion_evidence_registry.csv：新DTA来源、待核实身份和网外辅助记录。
- task_B/proposed_DTA_evidence_pool_not_evaluated.csv：12基因证据池，不代表已批准混合评价。
- references/：本地文献元数据、MaizeGDB快照摘录和公开原始来源访问回执。
- config/fixed_protocol.json、audit/independent_validation.json、audit/input_SHA256_before.csv、audit/input_SHA256_after.csv、audit/output_SHA256.csv、logs/：规则、校验、哈希与日志。
