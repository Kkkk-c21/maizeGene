# 开花期阳性标签准入审查（2026-11-26）

本轮仅整理来源、实验物种、基因归因与表型，不训练、不算Recall、不生成预测或融合排名。历史文件只读。此前366项通过的是身份/覆盖审计，不代表34条作者标签均有直接功能证据。

## 结论

- 作者34条唯一原ID逐条保留，严格v5映射34/34、44,303基因集合34/34、原lowconf网络34/34；BP覆盖32/34。
- **A层14条；B层16条；待核实4条。** A层包含13条单一位点/可识别因子作用和1条明确条件背景（PHYB1）。另有PHYC1/PHYC2双敲开花实验，但不能识别PHYC1个体贡献，列待核实；不纳入A层或主要队列。
- A层定义为玉米自身干预、可追溯花期/营养至生殖转变表型。DRL1/DRL2确有玉米花器官实验，但不证明花期时间或花转变，留B层辅助。表中的B不等于无生物学功能；待核实不等于阴性。
- **单基因日历DTA核心5个：CONZ1、PHYB2、ZmCCT9、ZmMADS1、ZmPRR7。** 加入ZFL1的DTP形成6个雄性开花事件的扩展队列；再加ZCN2热时为7个，但热时不得混写为日历天数。
- 原34条的统一队列评价仍不能直接启动。现已具备5基因DTA核心的小样本条件性内部比较标签基础；数量不足以支持原34规模的稳定100轮主评价。若后续比较，须先固定5基因核心或6基因扩展定义、小样本分割及每轮分母；不能复用不存在的45/17或34阳性协议。重复100轮不能增加独立基因数量。

## 预先固定的判定方法

先固定准入规则再提取证据，全程未读取任何新Recall、候选名次或调参结果来选择标签。A要求玉米干预+目标表型；B保留同源、表达、GWAS/QTL、分子通路及不具备花期效应的其他实验；身份/位点归因/实验终点不足者待核实。单一双敲中两个位点的各自效应不可识别时不晋级A。PHYB1在phyB2固定背景下的对照仅改变PHYB1，贡献可归因，但背景条件明确单列。

这是单助手来源核查，不宣称完成双人独立文献审阅；自动独立校验只核对数据一致性。先复用本地72,467条文献主表、旧原文审阅和作者Table11，补查必要原始研究。元数据精确标题匹配覆盖28/34作者引用；其余6条另录原始引用与可核实标识。未找到或未访问的字段为NA。不是穷尽式最新文献综述，B/待核实仅表示本轮已审来源的支持程度；没有进行穷尽性“最早发现”核查。

## A层逐基因证据（14个，非重复计数）

| 原v4 ID / 基因 | 玉米实验及实际终点 | 条件与准入 | 实验证据来源 |
|---|---|---|---|
| Zm00001d045735 / CONZ1 | CRISPR/Cas9 maize knockout; Cas9-free homozygote vs WT；DTA;LEAF_NUMBER（days;leaves） | 单基因玉米干预且明确DTA；效应依赖光周期，不能从KO推定所有环境均有作用 | [10.1111/pbi.14148](https://doi.org/10.1111/pbi.14148)；Fig1g-i; primary Results; 2008 cited paper only expression |
| Zm00001d033680 / D8 | maize dominant D8 mutant alleles; WT sibling comparisons and GA response experiments；FLOWERING_TIME_UNSPECIFIED（NA） | 玉米突变体有延迟开花报告；未取得定量时间终点定义，不进入主要DTA队列 | [10.1007/BF00201811](https://doi.org/10.1007/BF00201811)；Winkler & Freeling 1994 Abstract; 2001 author reference is association |
| Zm00001d033859 / KN1 | maize kn1-e1; introgression B73; factorial d3 interaction；LEAF_NUMBER;FLORAL_TRANSITION_PROXY（leaves） | A仅针对花转变叶数代理；非DTA。普通背景Table2小差异不显著，不夸大单一背景结果 | [10.1105/tpc.109.068221](https://doi.org/10.1105/tpc.109.068221)；Table2; SupplementalTable1 cited in Results; Table2 footnote leaves before tassel initiation |
| Zm00001d028905 / PHYB1 | Mu phyB1-563; comparison on homozygous phyB2-F2 background；DTA（days after sowing） | 直接玉米因子效应存在，但依赖另一位点缺失；只进上下文敏感性队列，不声称单突变独立效应 | [10.1111/j.1365-313X.2006.02962.x](https://doi.org/10.1111/j.1365-313X.2006.02962.x)；Fig10a-c; flowering Methods male event 50% main tassel spike shedding pollen |
| Zm00001d047632 / PHYB2 | phyB2-F2 natural deletion; functional allele introgression; single mutants vs WT；DTA（days after sowing） | 单基因DTA；50%指单株主雄穗花粉散出阈值，不是50%群体开花；原2004引用仅结构/表达 | [10.1111/j.1365-313X.2006.02962.x](https://doi.org/10.1111/j.1365-313X.2006.02962.x)；Fig10c; Methods flowering event 50% main tassel spike actively shedding pollen |
| Zm00001d000176 / ZmCCT9 | CRISPR/Cas9 three knockout lines vs WT in maize ZC01；DTA;DTS（days） | 单基因DTA及DTS；严格v5沿用上阶段官方MaizeGDB双向唯一回退，不改全局映射 | [10.1073/pnas.1718058115](https://doi.org/10.1073/pnas.1718058115)；Fig2A-E: DTA panelD; DTS panelE; separate NIL mapping Fig1 |
| Zm00001d010752 / ZCN8 | maize ectopic meristem expression; artificial-miRNA knockdown；LEAF_NUMBER;FLORAL_TRANSITION_PROXY（leaves） | 玉米双向干预支持花转变；本次不把叶数代理转换为DTA | [10.1105/tpc.110.081406](https://doi.org/10.1105/tpc.110.081406)；Primary Abstract; existing local primary review: total leaf number in transgenic maize |
| Zm00001d048474 / ZmMADS1 | maize UBI overexpression and RNA interference; Arabidopsis complementation separately excluded as maize evidence；DTA;DTS;TASSEL_EMERGENCE;LEAF_NUMBER（days after sowing;leaves） | 单基因DTA和R1吐丝；抽雄VT不与DTA混同；拟南芥互补不作为玉米证据 | [10.1104/pp.16.00285](https://doi.org/10.1104/pp.16.00285)；Fig6C-E and TableS9; Fig7C-D and TableS10; Results define VT and R1 |
| Zm00001d050649 / ZCN2 | UBI driven maize cDNA overexpression; NTG siblings; independent events；ANTHESIS_GDU;SILKING_GDU;LEAF_NUMBER;FLORAL_TRANSITION（GDU;leaves） | 可进入雄性散粉事件扩展队列；热时保留，不能伪造为日历DTA | [10.1104/pp.110.154211](https://doi.org/10.1104/pp.110.154211)；TableI; Methods first pollen shed/first silk converted toGDU; cDNA EU241918 |
| Zm00001d026231 / ZFL1 | segregating maize transposon-mutant vs functional zfl1 alleles; factorial zfl1/zfl2 gene dosage；DTP;DTS;LEAF_NUMBER;FLORAL_TRANSITION（days;leaves） | 受控突变体基因剂量设计，不是普通群体GWAS；保留另一同源位点及多背景信息 | [10.1534/genetics.105.048595](https://doi.org/10.1534/genetics.105.048595)；Tables1-2 flowering-time analysis; original 2003 DOI10.1242/dev.00457 is joint mutant development study |
| Zm00001d008826 / GI1 | maize two Mu gi1 loss-of-function alleles; A632; reciprocal noncomplementation between alleles；LEAF_NUMBER;FLORAL_TRANSITION_PROXY;VEGETATIVE_PHASE_CHANGE（leaves） | A为叶数花转变代理；anthesis/silking仅用于计数/身高观察时点，不证明记录DTA/DTS | [10.1111/pce.12067](https://doi.org/10.1111/pce.12067)；Maize Results flowering time measured as total leaves main stalk; Fig1a and Fig2a |
| Zm00001d011876 / elm1/ZmHY2 | maize recessive elm1 mutant; biochemical loss of phytochrome chromophore synthesis；FLOWERING_TIME_UNSPECIFIED（NA） | 直接玉米早花；缺少当前可读原文中的事件阈值及计时起点，不进入主要DTA队列 | [10.1104/pp.006411](https://doi.org/10.1104/pp.006411)；Primary Abstract; INM Table11 assigns locus to Zm00001d011876 |
| Zm00001d013465 / D9 | maize MS-S2A promoter expression of d9 and D9-1; separate Arabidopsis experiments；FLOWERING_TIME_UNSPECIFIED（NA） | 玉米与拟南芥严格分开；定量开花事件定义待全文复核，不进入主要DTA队列 | [10.1093/pcp/pcq153](https://doi.org/10.1093/pcp/pcq153)；Primary Abstract; original1990 mutant note not sufficient by itself |
| Zm00001d047761 / ZmPRR7 | CRISPR/Cas9 maize knockout; 5.8kb deletion; WT comparisons in tropical/temperate environments；DTA;DTS;TASSEL_EMERGENCE（days） | 原2021预印本已对应2022正式论文；三个事件分别记录，不把单一环境DTS无差异升级为普遍效应 | [10.1038/s41588-022-01184-y](https://doi.org/10.1038/s41588-022-01184-y)；Fig3c-d; ExtendedDataFig8b-e; primary text explicitly identifies Zm00001d047761 |

以上14条是本轮可追溯直接花期/转变功能证据数，不是声称34条中只有14条在全部文献中具有功能。若只计不依赖另一位点缺失的证据，则为13条。加上PHYC1/PHYC2联合干预，15条作者记录具有玉米干预及花期相关观察，但PHYC1不能成为单独功能标签。

## 表型子类（A层唯一基因；子类可重叠）

| 子类 | 数量 | 基因 | 边界 |
|---|---:|---|---|
| A_DTA_CALENDAR | 6 | CONZ1|PHYB1|PHYB2|ZmCCT9|ZmMADS1|ZmPRR7 | 含PHYB1条件背景；日历DTA |
| PRIMARY_DTA_CORE | 5 | CONZ1|PHYB2|ZmCCT9|ZmMADS1|ZmPRR7 | 单基因日历DTA；各论文散粉阈值和起算点保留，不假设统一DTA50 |
| A_DTP | 1 | ZFL1 | 日数到散粉，非抽雄 |
| A_DTS_CALENDAR | 4 | ZmCCT9|ZmMADS1|ZFL1|ZmPRR7 | 日数到吐丝；各环境显著性不同 |
| A_THERMAL | 1 | ZCN2 | 热时到散粉/吐丝 |
| A_TASSEL_EMERGENCE | 2 | ZmMADS1|ZmPRR7 | VT/DTT与DTA分开 |
| A_LEAF_PROXY_ONLY | 3 | KN1|ZCN8|GI1 | 花转变叶数代理，不加入DTA核心 |
| A_TIME_UNSPECIFIED | 3 | D8|elm1/ZmHY2|D9 | 玉米早/迟花存在；事件定义未取全 |
| A_ASI_EFFECT | 0 | NA | 本轮没有核实到34条作者正例的直接ASI效应，不能凭DTA/DTS相减推造 |

- DTA=到散粉/anthesis的日数；DTP=到pollen shed的日数；DTS=到silk emergence的日数。不同论文事件阈值、计时起点与光周期不同，均保留原值，不假称相同DTA50。
- PHYB1/PHYB2文中Methods明确：50%指**单株主雄穗中部穗轴正在散粉**，起点为播种；不是群体50%植株开花。上一阶段对阈值未确认，本轮已补足。
- ZmMADS1的VT（雄穗露出）、R1（吐丝）与anthesis分别记录。ZmPRR7正式论文主图记录DTT，Extended Data Fig8另有DTA/DTS；不因主图标题将三者混为一个终点。
- GI1的玉米Methods/Results以总叶数衡量花转变；anthesis/silking用于观察时点，不当成DTA/DTS。ZCN8与KN1的本轮支持同属叶数/花转变代理。
- D8、D9和elm1已核实玉米早迟花干预结论，但当前可访问证据不足以填写其事件阈值与计时起点，故不加入DTA核心。
- 本轮未核实作者34条中的直接ASI效应（计数0表示未核实到）；不根据DTA和DTS自行造出ASI正例。

## B层和待核实记录

| 基因 | 层级 | 已查依据与不能晋级的原因 |
|---|---|---|
| LDP1/ZmLD / Zm00001d042212 | B | B：同源/表达及异源发育结果，不作为玉米花期直接功能证据；maize intervention not demonstrated in cited work；[10.1023/a:1006472929800](https://doi.org/10.1023/a:1006472929800) |
| CCA1 / Zm00001d049543 | B | B：明确区分实验物种，不能从拟南芥结果升级为玉米因果标签；Arabidopsis OE delays flowering; not maize FT intervention；[10.1007/s00299-011-1036-8](https://doi.org/10.1007/s00299-011-1036-8) |
| ZMM15 / Zm00001d013259 | B | B：有玉米实验但该实验未支持花期效应；不当作真实功能阴性；ZMM15 OE no significant flowering/leaf effect; ZMM4 in same paper is positive；[10.1104/pp.107.115261](https://doi.org/10.1104/pp.107.115261) |
| DRL1 / Zm00001d028216 | B | B：玉米花器官实验证据真实，但不是开花时间或营养到生殖转变的证据；unfused carpels/sterility; extra stamens; floral development defects；[10.1242/dev.171181](https://doi.org/10.1242/dev.171181) |
| DRL2 / Zm00001d048083 | B | B：联合背景的花器官实验证据；不能直接充当花期阳性；drl2 enhances drl1 floral meristem indeterminacy；[10.1242/dev.171181](https://doi.org/10.1242/dev.171181) |
| ZCN3/PEBP3 / Zm00001d023420 | B | B：区分ZCN2与ZCN3，未见花期效应不是经过验证的全局阴性；ZCN3 OE no flowering delay; tassel spikelet-density phenotype；[10.1104/pp.110.154211](https://doi.org/10.1104/pp.110.154211) |
| PHYC1 / Zm00001d034038 | 待核实 | PHYC1/PHYC2联合敲除支持该基因对的作用，但PHYC1单独因果贡献不可识别；单基因OE无花期差异；待核实个体位点，不能纳入高可信单基因标签；double KO earlier anthesis under natural LD; no early phenotype under SD; individual OE no flowering difference；[10.1111/pbi.13429](https://doi.org/10.1111/pbi.13429) |
| CRY2 / Zm00001d003477 | B | B：物种/证据不合格；玉米该ID功能需另找原始实验；review discusses Arabidopsis CRY2 photoperiodic control；[原始来源](https://www.esalq.usp.br/lepse/imgs/conteudo_thumb/mini/Flowering-time-From-photoperiodism-to-florigen-1.pdf) |
| PRRH1 / Zm00001d006212 | 待核实 | 待核实：作者表指向PRRH1，但当前原文摘要只支持跨物种选择扫描；须核对基因级来源；exact maize locus-specific intervention/endpoint not recovered；[10.1111/tpj.13806](https://doi.org/10.1111/tpj.13806) |
| ZAP1 / Zm00001d007949 | B | B：克隆和表达不能证明该位点改变花期；no maize FT intervention demonstrated in checked citation；[10.1046/j.1365-313x.1995.8060845.x](https://doi.org/10.1046/j.1365-313x.1995.8060845.x) |
| PHYA2 / Zm00001d013402 | B | B：未检得足够玉米花期终点依据；新近幼苗表型不能自动升级为花期证据；checked original paper does not test maize flowering intervention；[10.1534/genetics.103.026096](https://doi.org/10.1534/genetics.103.026096) |
| CRY1 / Zm00001d016915 | B | B：原引用为综述与异种机制，具体玉米位点花期效应未核实；review not maize CRY1 locus functional study；[10.1126/science.296.5566.285](https://doi.org/10.1126/science.296.5566.285) |
| TOC2 / Zm00001d017241 | 待核实 | 待核实：不能把TOC1/PRR7/PRR37家族名称直接对应该ID；exact maize TOC2 locus and individual intervention not resolved；[10.1111/j.1469-8137.2008.02681.x](https://doi.org/10.1111/j.1469-8137.2008.02681.x) |
| UNNAMED_Zm00001d020364 / Zm00001d020364 | 待核实 | 待核实：保留原ID及严格映射；不以高粱同源功能补写玉米表型；gene-level maize experimental endpoint not recovered；[10.1111/tpj.13806](https://doi.org/10.1111/tpj.13806) |
| COL16 / Zm00001d031662 | B | B：异种及不同基因命名不构成玉米直接实验；cited gene is Arabidopsis COL5, not maize COL16 intervention；[10.1007/s00425-009-0958-7](https://doi.org/10.1007/s00425-009-0958-7) |
| PHYA1 / Zm00001d033799 | B | B：原引用仅结构/表达；后续研究以幼苗/光形态为主，不能自动升为花期阳性；no maize flowering-time effect established in checked original citation；[10.1534/genetics.103.026096](https://doi.org/10.1534/genetics.103.026096) |
| GA2OX1 / Zm00001d037565 | B | B：KN1突变表型不能转移为ga2ox1功能标签；ga2ox1 is direct KN1 target; maize phenotype of ga2ox1 intervention not shown；[10.1105/tpc.109.068221](https://doi.org/10.1105/tpc.109.068221) |
| GI2 / Zm00001d039589 | B | B：不能用GI1干预或后续双基因结果代替该位点独立实验；no gene-specific maize GI2 timing intervention shown by cited study；[10.1007/s00425-008-0709-1](https://doi.org/10.1007/s00425-008-0709-1) |
| ZmHD6 / Zm00001d007951 | B | B：克隆/同源命名不能证明开花时间因果作用；sequence determined; no maize FT intervention in citation；[10.1016/0167-4781(91)90230-j](https://doi.org/10.1016/0167-4781(91)90230-j) |
| ZmCCT23 / Zm00001d052781 | B | B：遗传关联为辅助，不将QTL区间或同家族其他基因实验等同该位点因果；Table4 days-to-silk association points to region containing multiple genes；[10.1093/aobpla/plab048](https://doi.org/10.1093/aobpla/plab048) |

关键反例：ZMM15过表达未显著改变花期，不能把同篇ZMM4证据转移给它；ZCN3影响雄穗形态但没有花期变化，不能套用ZCN2；CCA1的原引用过表达在拟南芥中，COL16引用的是拟南芥COL5，均不能升级为玉米直接功能标签。上述无效实验不能构成“真实功能阴性”。

## 重复、映射与网络空间

31条历史留出全为作者34条的复用子集，外部独立验证计数为0；10条广义阳性与作者34条重叠9条，不重复计数。唯一额外ZmCCT10（v5 Zm00001eb418700；反向v4 Zm00001d024909）有独立功能来源，但不在完整lowconf网络，不插入共同候选空间，也不加入本表34条。详见curation_v1/audit/extra_ZmCCT10_exclusion.csv。

ZmCCT9 d000176→eb391230沿用上一阶段已核实的官方MaizeGDB双向唯一回退；原MaizeMine导出缺少该target不能被误报为本轮映射失败。其余映射复用上一阶段严格表，不改全局映射。所有A层、5个DTA核心均在44,303集合、lowconf及BP注释中。

## GO目标答案与潜在泄漏

直接读取原Gene–GO边，并复用现有GO-BP本体缓存。窄口径目标根为GO:0010228（营养到生殖分生组织转变）、GO:0048510（转变时间调节）、GO:0048573（开花光周期）及is_a/适用part_of有效后代；宽口径另列GO:0009908花过程后代。原始asserted GO和经现有缓存解析的最具体GO分别保留。没有重建索引或Embedding。

- A层14条中**2条**具有窄口径直接时间/转变目标GO：ZCN8（GO:0048573）、ZCN2（GO:0048510）。
- 宽口径包含花过程时为**9/14**：CONZ1、KN1、ZmCCT9、ZCN8、ZmMADS1、ZCN2、ZFL1、GI1、ZmPRR7。宽泛flower development或anther dehiscence不能全部称为DTA直接答案，须区别窄口径与潜在风险。
- 5个DTA核心中4个有宽口径花过程GO；PHYB2未检测到本规则的目标GO，不能据此宣布无泄漏。未发现直接GO也可能存在卡片、PMID标题、当前注释或Embedding中的目标知识。
- 当前本地Gene–GO导出没有标准EXP/IEA等证据代码与NOT限定字段，不能将GO关联伪称人工实验注释；沿用上游缓存这一限制。GO只是答案泄漏审计，绝不用来确定A层或填充缺失表型。

## 是否可启动下一阶段

**可以建立清楚但很小的DTA核心队列；当前不能直接沿用34正例启动既定100轮主评价。** 5基因核心提供小样本内部探索比较的标签基础，若纳入ZFL1须把研究问题明确扩大为雄性散粉时间并预先记录DTP差异；若纳入ZCN2须单列热时。PHYB1只做条件背景敏感性，PHYC1个体标签仍待实验归因，不为扩大样本混入。

后续最低要求：固定主表型和准入表版本、预先固定小队列分割/每轮分母、相同严格v5/lowconf候选集合、只排除训练种子、同分期望指标及固定A2/INM/50:50规则。不得依据本轮标签的预期Recall挑选方案。即使完成，也只能称“当前注释下条件性留出已知阳性找回”，不是独立未知功能预测。当前Embedding/GO目标知识未隔离，严格无泄漏比较仍BLOCKED。

本轮没有启动100轮、训练、Recall或预测排名；也没有改旧task_status.md及旧报告。本文件是新的标签准入依据，不回写历史结论。

## 可审查文件与核验

- flowering_curated_positive_registry.csv：34条，一基因一行，保留原始引用与实际实验来源、表型、准入、v5/INM/GO。
- flowering_phenotype_subgroup_summary.csv：非互斥表型组，按唯一基因计数；全34、A/B/待核实及候选主队列各自列明。
- curation_v1/references/：本地原始文献元数据、摘要与本轮网页检索来源回执；未声称下载成功的全文不会伪列为本地原文。
- curation_v1/audit/independent_validation.json：独立代码校验人数、身份、源标识、GO、组汇总与输入SHA256，具体状态见文件。
- curation_v1/audit/output_SHA256.csv：本轮交付文件与新代码的哈希。

人工后续优先：确认4条待核实记录的个体位点作用/原始来源；补齐D8/D9/elm1具体终点；复核主要队列中各论文起算点/事件阈值。不得从同源基因或GO补写。

独立数据校验：PASS，396项一致性检查通过，15份冻结输入SHA256及字节数不变。仅验证数据/计算一致性，不替代人工生物学来源复审。
