# 玉米多性状关联预测：资源阶段评估

日期：2026-11-22。阶段：只读盘点与定向来源调查；未训练模型。本报告区分基因层面的性状关联优先级与品种/材料层面的表型数值预测；现有注释和网络主要支持前者，不代表已有足够的基因型—表型配对数据支持后者。

## 已核实的本地资源

扫描项目文件 1598 个（8,882,799,625 bytes），结构/容器资源档案 1273 份。排除依赖目录、Git及缓存；运行数据库和已有封存测试集不打开内容。扫描错误 0。二进制模型、数组只登记元数据或容器目录，未反序列化。核心归档39文件与原清单SHA256一致，INM两个原始Excel与先前GitHub校验值一致。完整清单见 resource_inventory/，非生物学计数均标明单位。

本地基因主表实际为 **44,303 个唯一 Gene ID**，均声明 NAM5.0、Zm00001eb.1；不是仅凭文件名确认。官方命名说明区分正式 Zm00001eb.1 与早期 Zm00001e.1，其他数据中的 v5b 不等于 B73 v5。[GEN01](https://www.maizegdb.org/assembly) · [GEN05](https://plants.ensembl.org/Zea_mays/Info/Index)

| 资源 | 实际记录数 | 覆盖的B73 v5基因数/严格映射数 |
|---|---:|---:|
| GO | 187842 | 30337 |
| ProteinDomain | 73786 | 27512 |
| Ortholog | 517530 | 29973 |
| PanGene | 36057 | 36057 |
| GSE199932_Transcriptome | 46272 | 27149 |
| GSE199932_Translatome | 39498 | 27149 |
| GSE199932_network | 2849794 | 21939 |

网络的2,849,794是原始边记录数，本轮没有将其宣称为去重无向边数。严格映射口径要求源到目标及反向均一对一；原v4-v5表38,356个源ID，仅27,149个满足该规则且落入当前基因全集。GO缺失、Domain缺失、网络未覆盖均是资源覆盖状态，不是功能阴性。所有 **7组模态**（GO/Domain/Ortholog/Pan/网络/转录组/转译组）交集为16,541个基因；不能只在交集中训练后把结论泛化全基因组。具体逐基因覆盖见 data_audit/modality_gene_coverage.csv。

## 可以直接复用与需要清洗的部分

- 可复用基因主键、坐标表、官方映射候选和通过哈希校验的归档。GO、Domain、Ortholog、Pan可作为后续特征原料，仍需证据来源隔离、重复关系处理和折内拟合；GO预测与实验GO分开。
- GSE199932本地文件实际是26个转录组表达列、16个转译组表达列，作者INM工作簿为31/21。正常发育背景不是干旱/盐/高温/病害处理表达。需核对额外5个组织来源及预处理后再统一，不能凭同一研究名称直接拼接。[DY18](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199932) · [GEN08](https://doi.org/10.1038/s41588-022-01262-1)
- 本地Ortholog含one-to-one、one-to-many和many-to-many，不得把所有关系视为等价功能转移。原始GFF3、InterProScan、UniProt GO payload在项目内未定位，核心Evidence中的旧相对URI不能证明原文件存在。优先从官方入口补取对应版本并记录校验值，而不是覆盖已有派生表。[GEN02](https://www.maizegdb.org/download) · [GEN05](https://plants.ensembl.org/Zea_mays/Info/Index) · [GEN06](https://maize-pangenome.gramene.org/)
- supplementary/evidence/nodes_evidence.source.csv实际510,542行，其中494,994行与11列表头字段数不一致。保留隔离，不自动补齐或合并核心证据。另有GSE160288原表达文件1行字段数异常。详见 source_schema_issues.csv。
- 本地GWAS快照实际43,015条、321个术语、616个StudyId、157个PMID。616不等于616个独立研究；42,925条具有历史双向唯一坐标转换状态，90条无对齐块。记录位点、候选基因、原始显著性和LD分别处理，不把报告基因或区间直接当作因果基因。[GEN03](https://ngdc.cncb.ac.cn/gwas/download)
- NHGRI-EBI **GWAS Catalog**当前官方纳入标准为人类，不是本地CNCB **GWAS Atlas**。玉米关联资料优先Atlas、Panzea、MaizeGDB和原论文补表。[GEN04](https://www.ebi.ac.uk/gwas/docs/methods/criteria/) · [GEN03](https://ngdc.cncb.ac.cn/gwas/download) · [DY15](https://www.panzea.org/phenotypes)
- INM原始Excel只作历史方法参考。原脚本存在test.xlsx/test.xls不一致、未定义KNN/AdaBoost成员、验证集选epoch后报告性能等问题，不能原样当新项目金标准。2651条预测不是P1标签。[GEN07](https://github.com/hanlinqian/IntegrativeNetworkMap/tree/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5) · [GEN08](https://doi.org/10.1038/s41588-022-01262-1)

## 性状证据矩阵：本次核实下界

本轮来源目录共59条（含数据库、GEO、原始论文与综述），证据明细79条。不是系统综述或全领域基因总量统计。P1主列按单基因直接玉米、终点匹配筛选；同一基因按符号/明确身份去重。P2/P3主列是来源级支持数，不是基因数或独立研究数。0只表示本次账本未核实到合格条目；未知写NA。逐条文献read_scope、方法和排除理由全部保留。

| 性状 | 单基因P1下界 | 联合干预靶标（不计主列） | P2来源数 | P3来源数 |
|---|---:|---:|---:|---:|
| 干旱 | 1 | 0 | 1 | 2 |
| 盐胁迫 | 1 | 0 | 2 | 1 |
| 高温 | 4 | 0 | 0 | 1 |
| 低温 | 2 | 0 | 1 | 2 |
| 开花期 | 3 | 0 | 2 | 1 |
| 株高 | 1 | 2 | 1 | 1 |
| 根系发育 | 1 | 0 | 1 | 1 |
| 穗长 | 2 | 0 | 1 | 1 |
| 穗粒数 | 1 | 0 | 1 | 1 |
| 百粒重 | 0 | 0 | 2 | 1 |
| 产量 | 0 | 0 | 0 | 1 |
| 大斑病 | 1 | 0 | 1 | 1 |
| 普通锈病 | 1 | 0 | 1 | 0 |
| 南方锈病 | 1 | 0 | 1 | 1 |
| 玉米螟抗性 | 0 | 0 | 0 | 1 |
| 淀粉含量 | 2 | 2 | 1 | 1 |
| 籽粒蛋白质含量 | 0 | 2 | 1 | 1 |
| 籽粒油分 | 1 | 0 | 2 | 0 |

关键边界：ARGOS8为干旱稳产而非苗期存活；GA20ox3/5和NAC128/130是联合干预，不能视为分别验证；qKW9的NIL百粒重和CRISPR籽粒重量终点尚未完全对齐；ACO2/KNR6的单穗产量不等于kg/ha；ZmDLS的幼虫趋避吸引性不等于田间抗蛀茎。每行粒数不等于每穗总粒数；普通锈病/南方锈病、大斑病/小斑病、Ostrinia/Sesamia分别建标签。[AB02](https://onlinelibrary.wiley.com/doi/10.1111/pbi.12603) · [DY07](https://onlinelibrary.wiley.com/doi/10.1111/pbi.13797) · [DQ12](https://pubmed.ncbi.nlm.nih.gov/31110006/) · [DY11](https://pmc.ncbi.nlm.nih.gov/articles/PMC7401109/) · [DY09](https://www.nature.com/articles/s41467-021-26123-z) · [DY10](https://pmc.ncbi.nlm.nih.gov/articles/PMC7033126/) · [DQ08](https://www.frontiersin.org/journals/plant-science/articles/10.3389/fpls.2023.1162826/full)

## 哪些性状具备建模条件？

**事实：**通用基因特征已具备；新证据账本没有完成统一终点、全部ID映射和独立验证冻结。本地历史花期审查有10个广义严格功能正例，但DTA50_DAP完全同口径为0，639条记录的独立验证均未建立；历史7380条性状证据不能自动转换为本轮P1，现有A/B/C/D与P1/P2/P3不等价。

**阶段判断（推断）：**开花期、株高适合先建设可追溯证据集；高温、干旱、盐及淀粉可作为后续专门子终点；根系、病虫害、严格百粒重、总蛋白和单位面积产量需先补足证据与身份核对。当前没有一个性状可在本轮资源上直接宣称具备经独立验证的正式监督预测条件。未来可评估正例—未标注或候选优先级方案，但本阶段不训练，也不为凑二分类把未注释基因当负类。

## 哪些性状高可信正例最充足？

本次新核实、严格单基因主列最多的是高温4个、广义开花期3个；这只是定向检索下界，不能据此给领域资源丰富程度排绝对名次。已有历史花期表有10个广义功能基因，须按原文和精确终点复审后才并入新标签。历史株高29个排序种子不能直接说成29个本轮P1。联合干预/候选GWAS/作者预测均不并入严格计数。[AB05](https://doi.org/10.1093/plcell/koae106) · [AB06](https://pubmed.ncbi.nlm.nih.gov/38892463/) · [DY01](https://pmc.ncbi.nlm.nih.gov/articles/PMC3082274/) · [DY02](https://pubmed.ncbi.nlm.nih.gov/9604934/) · [DY03](https://pmc.ncbi.nlm.nih.gov/articles/PMC1676038/)

## 哪些性状缺独立验证？

**18个性状均未建立新的、可证明未用于历史开发的冻结独立验证集。**已找到的不同论文数不是独立群体数，配套GEO不是另一项独立研究，NAM/368等重复群体及同一LD区间必须归组。普通锈病有公开GWAS/DH数据入口，可作候选外部来源，仍需群体及历史使用核查；不得直接称独立测试集。[DQ04](https://www.frontiersin.org/journals/plant-science/articles/10.3389/fpls.2021.692205/full) · [DY15](https://www.panzea.org/phenotypes)

## 推荐首先开展哪一个性状？

**推荐先开展开花期的证据准入与ID核对。**理由是已有INM参考、历史逐基因审查、表达/网络背景和NAM等公开遗传资源，最适合把P1/P2/P3、跨版本映射与来源独立性流程建立完整；这一推荐不等于现在开训。[GEN07](https://github.com/hanlinqian/IntegrativeNetworkMap/tree/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5) · [DY01](https://pmc.ncbi.nlm.nih.gov/articles/PMC3082274/) · [DY04](https://www.ars.usda.gov/ARSUserFiles/60701500/Publications/Holland/BucklerHollandScience09.pdf) · [DY05](https://pmc.ncbi.nlm.nih.gov/articles/PMC3396540/) · [DY15](https://www.panzea.org/phenotypes)

主要风险是花期终点与光周期/环境不同、34个作者正类不全是玉米直接验证、v4-v5歧义、已有标签历史暴露及小样本。首个明确终点可先讨论DTA50_DAP，但按该终点目前合格标签为0，不能用广义开花文献直接填数。株高作为第二个对照性状可复用已有特征审计，但同样先找新独立来源，不打开旧封存测试集。

## 建议的下一阶段产物（未执行）

1. 为花期逐条登记干预宿主、材料、DTA/DTS/DTT/ASI、起算点、光周期、环境、测量及误差；依据原始模型ID/序列与官方关系确认v5身份。
2. 下载候选论文补表及数据集的原始元数据，逐项核实可下载性、许可、校验值与参考版本。综述只作检索导航，不增加实验计数。[REV01](https://doi.org/10.1007/s11032-020-01194-w) · [REV02](https://doi.org/10.1007/s00497-024-00510-0)
3. 建立基因/家族/研究/共享群体/LD依赖图，再冻结独立来源；保留无标签背景，避免注释丰富度和网络覆盖偏差。

## 核实范围与限制

文件全路径、字节数、表头/记录数、核心关系覆盖、映射交集和列结构由本轮只读计算。论文有全文/方法/摘要/官方索引不同read_scope，不能一律称全文核验。网页验证码、403与JavaScript跳转、仅定位而未下载的补表均保留。没有完成全量撤稿审查、所有PMID原文重审或所有跨论文材料独立性审查。当前来源台账和证据下界可复核，但不声称完整文献覆盖。AI协助了检索、结构化和代码统计；人工最终生物学标签准入仍待完成。
