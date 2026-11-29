# GWAS Atlas 玉米下载文件字段与统计单位

## 文件指纹

官网页面标示 **GWAS Atlas 2.0**。下载文件内部没有正式发布号。实际下载地址为官方 CNCB HTTPS 镜像，文件大小 **1,142,883 字节**，解压后 **21,644,318 字节**。HTTP Last-Modified 是 Mon, 27 Jun 2022 02:54:42 GMT。SHA256 为 `08e8e8304b9aae9beee3b399bcd5566847887296456bf951cb90bd543d7a84c7`。本审计以该压缩文件为准，站点在线计数可能对应不同快照。 [官方下载页](https://ngdc.cncb.ac.cn/gwas/download) · [实际下载文件](https://download.cncb.ac.cn/gwas_atlas/gwas_association_result_for_maize.txt.gz)

## 记录的含义

每行是一条**变异位置—性状—研究**关联记录。行内可附论文报告的候选基因或 QTL 标记。文件没有全量变异序列、标准 REF/ALT 对、原研究显著性阈值、基因级关联检验、功能扰动或因果分类等结构化字段。官方文档区分关联记录与另行整理的因果变异记录，并说明通过 GVM 对变异位置统一及使用 VEP 注释。 [GWAS Atlas 官方文档](https://ngdc.cncb.ac.cn/gwas/documentation)

| 原始字段 | 含义和使用方式 |
|---|---|
| `#GaP_id` | Atlas 记录标识。重复 ID 下可见不同记录，保留每条 TSV 源行号 |
| `Chr`、`Pos`、`Ref ver` | Atlas 标准化的 B73 v4 染色体或 contig 和 1-based 位置。版本原拼写保留 |
| `StudyId` | Atlas 研究标识，一个 PMID 可对应多个 StudyId |
| `Environment`、`Sampling spot`、`Sampling year`、`Sampling condition` | 实验环境及采样背景，原始 `Sampling spot` 内部为 NBSP |
| `Species/Population`、`Sample size`、`Tissue` | 群体、样本量及组织。样本量按原值保留，跨研究直接相加会重复计数 |
| `Trait`、`Trait accession`、`Penotype type` | 表型名、PPTO ID 及原库表型类型。保留原列拼写 |
| `Genotype technology`、`GWAS model` | 分型技术及关联模型 |
| `Reported location` | 原论文位置文本，检测到 AGPv1–v4 等版本标记。保持原值，统一坐标以 `Chr/Pos/Ref ver` 为准 |
| `Effect allele`、`Effect allele frequence` | 报告效应等位基因及频率，原列拼写保留。只有 605 行具备单字符 A/C/G/T 效应等位基因 |
| `P-value`、`R2(%)` | 源关联显著性和模型解释变异字段。R² 未作为 SNP 间 LD |
| `Reported gene(S)`、`Gene symbol` | 原报告基因或列表、符号及部分窗口或基因间区标记。保留原文本，符号单独出现时留待身份核查 |
| `QTL` | 源 QTL 字段混有其他文本。461 行含非空非缺失文本，按 PMID 和完整文本去重有 191 种记录。没有统一 QTL 坐标边界 |
| `PMID`、`Journal`、`Title`、`First author`、`Corresponding author`、`Published time` | 发表信息，论文以 PMID 去重 |

## 去重键

| 项目 | 数量 | 去重键 |
|---|---:|---|
| 源数据行 | 43,015 | 31 字段精确去重后仍为同一数量 |
| Atlas 记录 ID | 33,103 | `#GaP_id`。8,949 个值对应多条不同源行 |
| 变异坐标 | 34,174 | B73 v4、标准化染色体或 contig、位置。同坐标异等位基因和独立 LD 区块均无法从该文件计数 |
| 研究—性状—位置 | 42,806 | `StudyId × PPTO × B73 v4 坐标` |
| 性状术语 | 321 | PPTO accession |
| 研究 | 616 | StudyId |
| 论文 | 157 | PMID |
| 原始基因字段词元 | 7,835 | 拆分并去重，忽略空值和显式非基因占位符。保留原词元和基因 ID 命名空间 |
| B73 v5 候选基因 | 4,824 | 通过唯一映射的 `Zm00001eb.1` gene_id |
| B73 v5 基因—PPTO 候选对 | 6,259 | `gene_id × PPTO accession`。同一基因在同一性状的多个 SNP、研究和论文只计一对 |

## B73 v5 映射

坐标用 Ensembl Plants release 55 双向官方链。按 UCSC chain 对齐块做 1-based 点坐标双向核对，两向唯一且反投返回原位点才通过。34,099 个去重坐标通过，75 个无对齐块。原坐标、版本、映射坐标、方向及链标识均保留。该步骤核对参考坐标，精确变异等位基因身份仍需原始变异序列。 [正向链](https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-55/assembly_chain/zea_mays/B73_RefGen_v4_to_Zm-B73-REFERENCE-NAM-5.0.chain.gz) · [UCSC chain 规范](https://www.genome.ucsc.edu/goldenPath/help/chain.html)

基因 ID 用本地 MaizeGDB v3/v4/v5 交叉表、v5 基因注册表及 Ensembl Plants release 63 Entrez 交叉表核对。优先要求交叉表中的往返唯一，历史路径存在时检查冲突、合并和拆分。历史命名空间与 `Reported location` 的原研究坐标版本分开。5,022 个原始词元通过唯一映射。635 个一对多、312 个非双射、1,742 个无参考匹配、124 个不支持或未解析。未用基因符号、转录本后缀猜测或最近基因回填。 [MaizeGDB 基因模型和交叉引用说明](https://www.maizegdb.org/gene_center/gene)

## 显著性和证据层级

- **源报告位点关联。** 40,128 行有有效数值 P，2,860 行缺失、26 行带限定或无法解析、1 行为零或越界。描述性阈值 `P ≤ 5×10⁻⁸` 命中 16,177 行、16,153 个研究—性状—位置和 12,971 个坐标。它用于敏感性对照。各研究的显著性要按原论文阈值和多重检验规则核验。耐盐 PMID 30803125 是表内单独核对的原文阈值示例。 [Atlas LeadSNPFinder 说明](https://ngdc.cncb.ac.cn/gwas/documentation) · [耐盐研究](https://doi.org/10.1111/jipb.12797)
- **原文或 Atlas 报告的基因候选。** 有可唯一映射的原字段基因。多基因列表进入检索层。优先层须同一行只有一个非占位基因词元、P 可解析，且双向映射位置落入该基因的 v5 基因体。该条件会遗漏远端调控候选。基因体重叠也可能来自 LD。
- **功能支持。** TSV 自身没有结构化扰动证据。审计对少量可定位到原文的案例另设字段，区分另一论文的玉米扰动、同论文玉米扰动、异源宿主与重测序/表达关联。`not_manually_reviewed` 表示未逐篇核对。所有候选的 `model_label_admitted` 均为 false。

`gwas_gene_mapping_audit.csv` 以源行 × 行内去重基因词元输出，缺少基因词元时保留一行。`gwas_evidence_levels.csv` 每个源行一行。两表通过 `source_tsv_line` 联结。源行号包含首行表头。
