# MaizeGene GO v1.2 独立实验来源核查

## 范围与时序

本次来源筛查在 v1.2 模型和预测冻结后运行。冻结清单 prediction_freeze.json 的 SHA256 为 e0c84539a07ca2770a86bd8f2faa256bf21e880e85fe1704371144718ddb2067。筛查只使用冻结模型的术语词表，不连接候选关系与模型分数或排名。历史隔离使用公开基因名册和 GOA 试点资格表中的排除字段。旧封存标签和旧 GOA 评价文件未读取。

## 筛查结果

| GO 分支 | 旧 GOA 实验记录 | 历史集合外唯一 B73 v5 关系 | 基因数 | 人工复核关系 | 严格独立关系 |
| --- | ---: | ---: | ---: | ---: | ---: |
| BP | 324 | 72 | 48 | 1 | 0 |
| MF | 329 | 80 | 52 | 0 | 0 |
| CC | 118 | 26 | 24 | 0 | 0 |
| 全部分支去重 | 771 | 178 | 75 | 1 | 0 |

178 条关系涉及 130 个 GO 术语及 74 个 PMID，65 条关系在 v1.2 词表内。所有结果基于 2026-07-28 本地存档 GAF/GPI。官方现行 GAF/GPI、NCBI RefSeq GAF 和 Europe PMC 限时检索 API 均未取得文件，先出现 DNS 失败，随后授权网络重试出现 TLS 握手失败。现行发布的实际新增量未知。MaizeGDB 本地汇总表缺少逐条实验与论文来源。下载和文献入口分别见来源清单和检索日志。[GO 玉米注释下载](https://geneontology.org/docs/download-go-annotations/downloads/) · [NCBI B73 v5 注释版本](https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/Zea_mays/GCF_902167145.1-RS_2025_02/)

## 待核实关系与近期论文

唯一 BP 待人工复核项为 Zm00001eb115450 参与 GO:0009960，证据代码 IMP，PMID 31548423，2019-09-23 在线发表。W822Gse/W822GSe 近等基因系及 RNAi 玉米结果支持 se1 对籽粒表型和胚乳碳水代谢的影响。确切 GO 生物过程仍需复核。论文给出 B73 v4 模型 Zm00001d007657。GOA GPI 将同一蛋白 accession 明示关联至 v5 转录本，MaizeGDB 对这条 v5 基因模型的历史对应标明共线性推断。冻结词表的扩展使该条进入 v1.2 人工复核范围。论文早于数据与模型冻结，旧图谱缺乏逐条 PMID，因此状态为 SOURCE_INDEPENDENCE_UNVERIFIABLE。 [原始论文](https://doi.org/10.1073/pnas.1902747116) · [PubMed 记录](https://pubmed.ncbi.nlm.nih.gov/31548423/) · [MaizeGDB 基因记录](https://maizegdb.org/gene_center/gene/Zm00001eb115450)

PubMed、期刊和 Europe PMC 的定向检索记录了 6 篇晚于本地 GOA 存档的论文线索。Opaque1 的确切 v5 基因出现在旧测试 ID 名册中，已排除。dizzy1 论文未解析出单一因果基因。其余四篇保留实验材料、表型和缺口，待验证 B73 映射、精确 GO 术语、早期来源及家族重叠。按 2026-11-11 模型冻结日期，本轮未确认冻结后发表且通过筛查的关系。 [Opaque1 论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13579333/) · [dizzy1 论文](https://doi.org/10.3389/fpls.2026.1927522) · [ZmEIL2 论文](https://doi.org/10.3389/fpls.2026.1946405) · [ZmSPL12–ZmYUC5 论文](https://doi.org/10.1111/nph.71592) · [ZmLACS9 论文](https://doi.org/10.1071/fp26135) · [Wilty3 论文](https://doi.org/10.1002/pld3.70189)

## 判定与交付

- GAF 逐条记录保留原始证据代码、原始基因和 GO ID、Qualifier、Assigned_by、日期、With/From、Annotation Extension、参考来源、B73 映射依据和状态。27 条涉及旧测试基因的记录只保留排除所需的最少字段，关系内容屏蔽。
- GO 词表按冻结 ontology 区分主 ID、替代 ID、废弃和未解析状态。IEA、同源推断、ND 单独归入来源统计。实验代码记录中的 NOT 或冲突证据排除。
- 按 3,569 个旧训练、893 个旧验证、1,116 个旧测试及 34 个已用 GOA 试点基因排除，共 5,612 个基因。另筛查试点 44 个同对关系、33 个已用 PMID、旧图谱关系、PANNZER、结构域和同源计算标签、PanGene 及跨物种共同目标。共同目标只作为已观测的家族重叠证据。
- experimental_go_annotations.csv 是审计记录，screened_relations.csv 是关系层判定，source_independence_unverifiable.csv 保留唯一待审关系。paper_review.csv 包含一篇当前待审和十篇仅供未来词表覆盖追踪的文献。recent_literature_leads.csv 是论文线索，尚未建立 GO 评价标签。
- independent_candidates.csv 只有表头。当前严格集为零，且未指定独立外部保管方。同一 Windows 账户下的目录、ACL 与 SHA256 只能记录流程边界，不能证明盲法。未运行外部评价。

screen_sources.py 使用旧版原始 GOA GAF/GPI 的缓存目录和冻结模型目录，后者仅读取术语清单。source_screening_manifest.json 记录本次实际输入和指纹。finalize_screen.py 将机器筛查产物与人工核验文献整理成当前报告的交付表。
