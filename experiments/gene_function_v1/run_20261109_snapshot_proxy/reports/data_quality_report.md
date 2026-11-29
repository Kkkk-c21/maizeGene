# 数据质量报告

B73 v5 正式注释 Zm00001eb.1，离线图谱 release Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_full_downloads_20260719。逐文件路径、SHA256、大小及运行环境列于 data/manifest.json。本次未连接运行中的 Neo4j。用项目离线 CSV 与来源文件核对，指定本地 Bolt 7688 无监听。以下规模对应这次实际读取的快照。

| 数据对象 | 实测 |
|---|---:|
| 唯一 B73 v5 基因 | 44,303 |
| GO 节点 / 关系 / 有 GO 的基因 | 7,277 / 187,842 / 30,337 |
| ProteinDomain 节点 / 命中关系 / 有结构域的基因 | 4,024 / 73,786 / 27,512 |
| 同时有 GO 和结构域 / 两者均无 | 25,912 / 12,366 |
| 同源目标节点 / 关系 / B73 覆盖 | 322,682 / 517,530 / 29,973 |
| 水稻同源边 / 小麦同源边 | 61,705 / 455,825 |
| B73 相关 PanGene / 唯一基因—PanGene 对 / B73 覆盖 | 35,009 / 36,057 / 36,057 |
| 原始 Pan-Zea 分组 / 成员模型条目 | 97,202 / 2,280,569 |
| 三种模态都无的 B73 基因 | 6,232 |

现有同源表比路线参考少 126,819 条关系和 2,082 个覆盖基因。泛基因组采用 pan-zea.v4 原始分组 JSONL 与关系 CSV 的一致交集，未取得路线中的 Neo4j PanMember 节点表。成员数量按各基因所属组的去重模型 ID 统计。材料到模型的版本化映射未核实，因此省略材料覆盖。

## 实际读取

- 主索引和映射。core/nodes_gene.csv、core/nodes_gene_model_xref.csv、relationships/edges_gene_xref.csv、relationships/edges_gene_transcript.csv。基因主键与版本校验通过。21,218 个歧义查询键须消歧。
- GO 标签。core/nodes_go.csv、relationships/edges_gene_go.csv、原始压缩 GOTerms 汇总表、core/nodes_evidence.csv、本地 PANNZER B73_v5_GO.out 和 GO ontology releases/2026-07-26。图谱 GO 对与 GOTerms 汇总对完全一致。PANNZER 文件只用 qpid、术语和分支供排查，分数未进模型。
- 特征。ProteinDomain 节点及关系、同源节点及关系、对应证据、PanGene 节点及关系、pan_genes.jsonl。源表、版本和字段见 data/manifest.json 和 data/feature_provenance.json。
- 性状交付。gene_trait_labels.csv 与 gene_trait_evidence.csv 各 7,380 条，gene_id_mapping.csv 4,201 条，trait_sample_statistics.csv 559 条。7,378 条保持未标注。两条株高 positive_relation 均为未人工复核规则候选。gene_features.parquet 5,000 行，读取其 schema 和行数用于审计。quality_report.md 已核对并记录指纹。
- 路线文档 v1.2、项目图谱 manifest、Pan-Zea 来源 manifest 已纳入指纹记录。本地来源目录的 maize-GAMER v3/v4 GAF 证据代码仅 IEA，且基于历史组装，未纳入。

## 特征定义

| 模态 | 生成方式 | 全基因组覆盖 |
|---|---|---:|
| 结构域 | InterPro/Pfam 命中 ID 组合，转录本映射到基因并去重 | 62.10% |
| 直系同源 | 按物种统计 Ensembl Plants release-63 / Compara.116 的边数、三种同源类型计数、目标序列一致性均值/最大值/标准差 | 67.65% |
| 泛基因组 | pan-zea.v4 每基因的唯一分组数、去重成员模型数 | 81.39% |

结构域命中来源由边及 InterProScan 证据节点交叉核查；原始 InterProScan TSV 与精确软件版本在项目快照中缺失。表达、序列、通路和农艺性状均未进入本轮特征或训练。

MaizeGDB 的参考注释命名与来源见 [MaizeGDB B73 v5](https://www.maizegdb.org/genome/assembly/Zm-B73-REFERENCE-NAM-5.0) 和 [MaizeGDB Gene Center](https://www.maizegdb.org/gene_center/gene)。
