# MaizeNetome 原方法核查与 B73 v5 迁移

## 复现状态

**原始评分的独立重算仍受阻。** 已恢复出版商补充材料、作者表单及帮助页存档、qPH7 网页示例参数、发表名次和一条可见的原始分数。用 GEO 的 Slim Co-expression 边表核验了示例的网络输入和直接连接。本次输出保留作者 v4 坐标及原始得分或名次，并给出可验证的 v5 对应关系。[论文](https://doi.org/10.1016/j.molp.2023.08.002) · [补充材料](https://ars.els-cdn.com/content/image/1-s2.0-S1674205223002186-mmc1.pdf) · [作者表单存档](https://web.archive.org/web/20240917230600/http://minteractome.ncpgr.cn/qtgfinder.php) · [作者帮助页存档](https://web.archive.org/web/20240917211510/http://minteractome.ncpgr.cn/help.php#3.1)

| 核查项 | 可核实结论 |
| --- | --- |
| QTG Interaction Score | 补充 PDF 第 3 页说明，先计算区间候选与 QTL 相关基因之间的平均最短距离，再依据该候选到全网基因的最短距离归一化。设候选为 `g`、相关基因为 `R`、所选网络最短距离为 `d`，第一步是对 `d(g,r)` 在有效参考基因上取均值。第二步的精确统计量或运算、有效参考基因集合、不可达节点及自距离处理、是否使用加权距离、默认缺失分数和同分规则均未确认。 |
| 原网站输入 | `networktype` 指定网络，`qtl` 为 B73 AGPv4 区间，`deg` 为相关基因或差异表达基因。可选 `dme` 与 `dee` 用于标注突变及亲本差异表达。2024 年表单有 8 个网络选项，默认 Slim Co-expression，图示论文补充表另含非 Slim Co-expression。 |
| 原网站输出 | 截图可见基因 ID、区间、功能与 GO 注释、直接相连的参考基因、可选证据标记及评分。帮助页说分数越小连接越强，截图按升序显示。论文正文则把更高 potential score 描述为更优，缺少实装无法确认两者是否采用同一数值定义。 |
| 后端和代码 | 实时 HTTP 返回 403，HTTPS 连接未完成。公开表单 POST 到 `cgi-bin/qtgfinder.py`，公开档案的可用性索引未返回该后端快照。INM 的 Section5 五模型脚本和单独的 TBNnetwork 脚本属于公开的其他实现。 |
| QTG-Miner | 另文使用最短距离向量及机器学习，TBN 作者数据包括 57 个已知正例和 63 个对照，并讨论差异表达及变异的进一步筛选。INM Section5 和 TBNnetwork 是其文献所指的代码。两者的历史结果只放在参考表。 |

[INM 论文](https://doi.org/10.1038/s41588-022-01262-1) · [INM Section5](https://github.com/hanlinqian/IntegrativeNetworkMap/tree/INM/Section5) · [QTG-Miner 论文](https://doi.org/10.1038/s41467-023-41022-1) · [TBNnetwork 源码](https://github.com/hanlinqian/TBNnetwork)

## AGPv4 示例与发表结果

- 补充表 S2 有开花期 36 个、株高 19 个作者基准基因。描述包含功能验证、同源推断及广义发育关联，保留为作者基准标签。补充表 S3 的 495 条基因与网络名次百分比和 S4 的 18 条 qPH7 名次已录入。严格迁移后，S2 有开花期 29/36、株高 13/19 个基因，作者结果总计 397/514 条有严格 v5 ID，其中 1 条带可见原始分数。
- qPH7 因果基因 `Zm00001d020874` 严格映射到 `Zm00001eb316260`。S4 公开名次为 `7:128190000–138120000` 的 Co-translation 第 4/209 位、`7:134000000–136000000` 的 Co-expression 第 1/52 位。保留两组 AGPv4 坐标。截图中可见的评分 `0.6052183186171212` 属于另一个候选 `Zm00001d020851`（严格 v5 `Zm00001eb316050`）、网络为 Slim Co-expression、宽区间。qPH7 因果基因的原始数值评分没有出现在已取得的 S4 名次表中。[qPH7 原始实验](https://doi.org/10.1016/j.molp.2018.12.018) · [作者结果截图](https://web.archive.org/web/20231028211216/http://minteractome.ncpgr.cn/img/pic2/qtg_2.png)
- 已恢复宽区间表单中的 251 个相关基因，其中 216 个严格映射到 v5。用 GEO Slim Co-expression 边表重现了作者截图 140 个参考基因在网和首行候选 12 个直接参考邻居。该检验验证了输入和网络邻接关系，数值评分以作者截图为来源。
- 论文正文称前 30% 的找回最高达 49%。按 S3 印出的百分比直接计数且使用 `≤30%`，Co-translation 为 26/55（47.27%），Slim Co-expression 为 25/55（45.45%）。缺少图 1G 的逐候选分数、精确名次判定及分母生成规则，保留这项差异，未将表中百分比调整到论文汇总值。[表 S3](https://ars.els-cdn.com/content/image/1-s2.0-S1674205223002186-mmc1.pdf)

## 网络和 ID 迁移

严格映射要求同一配对同时出现在 MaizeGDB v4→v5、v5→v4 两份官方表和 MaizeMine `AGPv4_Zm00001d.2` 导出中。三份数据取并集后还须全局双向唯一，目标属于本地 44,303 个 `Zm00001eb.1` 基因。历史配对全部保留为历史记录。当前表中保留歧义候选及来源，严格 v5 字段留空。[MaizeGDB 官方跨版本表](https://download.maizegdb.org/Pan-genes/B73_gene_xref/) · [MaizeMine](https://maizemine.maizegdb.org/maizemine/)

| 已逐行核查的 GEO 网络层 | 原节点 | 原边记录 | 严格 v5 | 占原节点 | 占 44,303 个 B73 v5 基因 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Slim Integrative Omics lowconf | 30,966 | 3,157,473 | 22,823 | 73.70% | 51.52% |
| Co-translation | 17,835 | 1,355,426 | 14,886 | 83.47% | 33.60% |
| Slim Co-expression | 18,607 | 1,862,532 | 14,412 | 77.45% | 32.53% |

三个网络层去重后共覆盖 22,823 个严格 v5 基因。lowconf 的 3,157,473 条原始边记录含 2,634 条自环，其历史无自环处理保留 3,154,839 条无向边。lowconf 另有 474 个单一对应但未通过所有核验、1,873 个一对多、1,332 个多对一、1,389 个多对多、2,765 个无候选 + 310 个非标准 AGPv4 基因 ID。`network_node_v5_mapping.csv` 按原始节点和层记录。[GEO GSE199932 官方补充文件](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE199nnn/GSE199932/suppl/)

历史 lowconf 严格表的 25,289 对中，22,823 对在本轮保持一致，2,466 对未满足三源双向规则。其中 1,157 对出现一对多、371 对出现多对一、926 对出现多对多、12 对表现为单一候选但未被三源共同确认。新增规则保守排除本轮存在冲突的配对，历史表及其用途照原记录。既有 INM 花期五模型分数映射 12,446/15,231，TBN 历史 SD/LR 表映射 22,823/30,966。迁移保留原值、原排名和来源，未对筛出的 v5 子集重新排名。

## 性状和全基因组可行性

324 个登记项有单独的可用性记录，其中有作者发表证据的性状范围是开花期、株高两项。用本地 v0.3 冻结准入规则及原始 CUBIC 数据，另有 6 个具体测量终点具有至少一个严格映射、在已审计网络层出现的获准功能种子，以及 CUBIC 区间基因集合。性状范围和实际测量终点保留各自 ID。

| 冻结性状终点 | 在网获准功能种子 | CUBIC AGPv3 区间 | 区间内严格 v5 候选 |
| --- | ---: | ---: | ---: |
| 散粉期 DTA | 4 | 48 | 1,198 |
| 抽雄期 | 2 | 50 | 1,167 |
| 穗长 | 1 | 31 | 892 |
| 行粒数 | 1 | 31 | 537 |
| 成熟株高 | 2 | 34 | 2,162 |
| 雄穗分枝数 | 1 | 56 | 1,842 |

当前 **0 个性状能够运行经验证的原版评分**。CUBIC 的 AGPv3 区间须有可核验的对应 AGPv4 位置或有依据的候选接口才可进入作者流程。GWAS/QTL 候选保留为关联证据，获准种子数量也只表示输入覆盖。论文和表单只验证区间排序，归一化使用全网络背景并不能确认全基因组候选模式。即使评分实现齐备，现有已审计网络层也只覆盖约半数本地 v5 基因。[CUBIC 原文](https://doi.org/10.1186/s13059-020-1930-x) · [CUBIC 原始区间存档](https://doi.org/10.6084/m9.figshare.12220367)

## 交付和使用许可

- `author_results_v4_v5.csv` 保存带逐行来源的发表名次及截图分数。`author_gene_v5_mapping.csv` 保留作者基准基因与 qPH7 参考输入。`local_functional_seed_mapping.csv` 保存现有功能标签与 V4 网络的可连接情况。`trait_availability.csv` 用于选择后续可核对的终点。
- `query_qtg_v5.py` 是只读查表接口。它使用严格 v5 ID 和可选的案例、网络、原始区间，输出历史来源、评分状态和作者结果。未见过的输入仍返回明确的未评分状态。未部署到网站，也未新增模型或融合规则。
- Feng、Han、Liu、Xie、Liu、Li 和 Chen，Molecular Plant 2023，16:1229–1231，出版商和 Crossref 对论文正式版本登记 **CC BY-NC-ND 4.0**。网页可访问性不能代替后端代码、数据库或结果再发布的授权。GEO 本身不限制数据使用，仍可能存在提交者权利。MaizeGDB 描述其数据库为公共资源，迁移记录保留版本及出处。两个公开 GitHub 仓库 API 的许可证字段为空，Zenodo 的两个对应版本均标为 `other-open`，未找到明确的再发布条款。QTG-Miner 论文的 CC BY 4.0 适用于其论文授权范围，作为另一份文献记录。[Crossref 登记](https://api.crossref.org/works/10.1016/j.molp.2023.08.002) · [NCBI GEO 说明](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html) · [MaizeGDB 数据资源说明](https://pmc.ncbi.nlm.nih.gov/articles/PMC2518694/) · [INM 代码存档](https://doi.org/10.5281/zenodo.7263543) · [TBN 代码存档](https://doi.org/10.5281/zenodo.8246635)
- 运行原版所缺的材料是作者后端或完整公式及边界规则、该次服务器运行所用的确切层版本与背景定义、用于定点校验的一套完整候选数值和名次，以及上线时适用的分发许可。若要开展全基因组评分，还需作者确认候选范围改变时的实现和验证口径。

21 份输入前后 SHA256 一致。`independent_verification.json` 记录导出键、双向关系、原例直接邻居及接口自检，`public_probe_log.json` 和 `public_probe_details.json` 记录外部资源取得状态。
