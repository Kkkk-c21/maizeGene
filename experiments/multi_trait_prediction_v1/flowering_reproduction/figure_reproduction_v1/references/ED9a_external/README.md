# Extended Data Fig.9a 外部证据追溯

审计结果为“已确认来源链，尚不能逐基因复现”。总审计文件位于上级 `figure9a_external_audit.json`，各次真实下载链接、错误、字节数及 SHA256 保存在 `retrieval_log.json`。

## 已核实

- Han 等正文和图注明确引用参考文献 43：Liu 等，*High-Throughput CRISPR/Cas9 Mutagenesis Streamlines Trait Gene Identification in Maize*，DOI [10.1105/tpc.19.00934](https://doi.org/10.1105/tpc.19.00934)。该论文自身引用 CUBIC GWAS，不能直接把 ref43 换成另一篇 Liu2020。
- CRISPR 论文官方补充 ZIP 已下载并提取：四个数据集分别涉及突变等位序列、条码、捕获引物、示例表型；另含补图和两张表。未找到标明为 Han Fig.9a 输入的完整 GWAS 支持基因表。
- 间接来源 CUBIC 论文 DOI [10.1186/s13059-020-1930-x](https://doi.org/10.1186/s13059-020-1930-x) 的原出版社 sGWAS/hGWAS 表已下载。DTA/DTT/DTS 分别合计 54 行 sQTL、49 行 hQTL；它们是区间记录，不能等同于因果基因或 Fig.9a 成员。
- 原作者 MaizeGO 链接的 [GWAS结果存档](https://doi.org/10.6084/m9.figshare.12220367.v1) 也已下载，包含显著 SNP 与 QTL 表。
- FLOR-ID 原论文 DOI [10.1093/nar/gkv1054](https://doi.org/10.1093/nar/gkv1054) 报告 306 个拟南芥基因。已取得该论文**官方原始补充 ZIP**，其中只有一份六页 S1 PDF，内容为建表检索方法及综述参考文献，不是 306 个基因的完整表。该 PDF 有对象指针警告，结构预检为 UNAVAILABLE，未把其页码作为可靠引用锚点。
- 官方 Fig.9 原图 `extended_data9_original.jpg` 已取得并视觉检查。显示百分比为：

|类别|Prediction|Background|
|---|---:|---:|
|Homolog|2.39|1.11|
|SNPs-GWAS|3.84|2.58|
|Others|93.96|96.35|

## 仍未确认

1. Han 所用 FLOR-ID 的下载日期、数据库版本与完整拟南芥成员表。
2. Han 所用拟南芥到玉米的完整同源映射、软件/阈值及多对多处理。
3. Fig.9a 的 GWAS 支持基因清单、性状子集、SNP/QTL 到基因的映射规则与 ID 转换。
4. Background 的实际基因名单、分母、排除规则及抽样方式。
5. Fig.9a 逐基因输入表、分组重叠规则、富集检验及绘图代码。

没有按百分比倒推成员或计数，也没有自行建立现代同源映射来替代作者映射。完整固定 GitHub 树已保存为 `author_repo_tree.json`，未发现可识别的 Fig.9a 外部支持集合或绘图输入。所有工作只发生在本聊天 work 目录，无训练，无 D 盘写入，无 UI 操作。
