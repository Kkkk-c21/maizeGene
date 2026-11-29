# B73 互作网络

| 来源 | 基因边 | B73 v5 基因覆盖 | 最大分量 | 最大度 |
|---|---:|---:|---:|---:|
| GEO RLL-Y2H 实验基因对 | 248,245 | 18,943 | 18,941 | 3,972 |
| Poretsky B73 STRING 物理关联预测 | 334,973 | 13,318 | 13,143 | 1,923 |

两源同一无向基因对 655 个，覆盖基因交集 8,666 个。保留两个独立文件，原始重复及来源行可追溯。Y2H 文件发布的是基因对，蛋白亚型、逐对打分、BiFC 验证及原始文库未随该表提供。Poretsky 只提取作者原始 B73 网络，未导入 GO 富集、性状候选、共表达整合或核心/泛网络。其来源权重已在 0 到 1 之间，9 条源权重为零的边只保留在证据表。无法拆分实验、数据库、转移、文本等证据渠道，也无法从基因端点还原蛋白亚型。因此作为预测物理关联对照，等待渠道核验和同研究依赖筛查。STRING functional 和 physical 下载需要分开处理。 [Poretsky 数据及许可](https://gsajournals.figshare.com/articles/dataset/Supplemental_Material_for_Poretsky_et_al_2024/25301212) · [STRING 证据说明](https://string-db.org/cgi/info)
