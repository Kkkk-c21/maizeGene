# MaizeNetome通用功能关联预测复现与集成V1

结论：已完成原始一跳邻域方法和作者预计算MCL模块成员检索的可运行原型；Pathway Mapping为部分复现；QTG Interaction Score精确评分仍受阻。没有把自拟评分、MaizeNet的LLS求和或QTG-Miner机器学习冒充MaizeNetome。没有新增模型训练或权重。

## 四个模块的真实方法与状态

|模块|本轮状态|实际完成|
|---|---|---|
|Directly Connected Network|METHOD_REPRODUCTION|严格复用Section4一跳端点集合与邻域诱导边规则；原始边权保留，没有新造基因评分|
|Module Network|METHOD_REPRODUCTION|9套MCL原始分组，按种子找成员；没有重新聚类|
|Pathway Mapping|PARTIAL_REPRODUCTION|原生无权距离1/2、共同中间节点及54对S1逐层核对；未获得完整网站规则|
|QTG Interaction Score|BLOCKED|已有公式仅描述平均最短距离及全网背景归一化；后半步和边界条件未公开|

直接邻域：先保留与至少一个参考基因相连的边的全部端点，再提取这些端点之间的原始边；候选为端点集合减去参考基因。多种子取并集、节点去重、原始边和自环保留。原Perl不定义候选综合分数、候选排序或数量上限。独立接口也不擅自对边权求和、取最大值或按连接数排序；original_score、rank为NA，原始边权位于network_evidence。ID排序仅用于稳定展示。

作者模块由MCL14-137构建，公开命令为mcl <edge-abc> --abc -o <module-file>，未显式给出inflation参数。优先复用分组，不能把Section2/module.pl误作聚类器：该脚本统计重复基因是否同模块。Module Hit另用Fisher富集，帮助页默认最少3个命中、最小模块5节点；网站背景及多重检验实装未取得，本轮没有用猜测的Fisher结果给候选排名。

Pathway Mapping补充方法说至少一个转录组/翻译组/PPI层距离小于2才支持，但S1和帮助页明确展示距离2为一个中间节点的关系。原NetInfo.r用make_graph(...,directed=F)，只输入前两列，再distances(p)，因此该公开脚本的距离是无权跳数，没有把权重反转当距离。本轮把<2和<=2两种标志同时保留；候选基因发现与输入基因之间的路径补边分别记录。不能将路径展示直接宣称全基因组新基因评分。

QTG第一步是区间候选到相关元素的平均最短距离，第二步使用该候选到全网基因的距离归一化；未确认是何种统计量/函数、有效参考集合、不可达与自距离处理。正文说高分更好，存档帮助页说低分更强，方向也不能擅自统一。网站表单要求AGPv4 QTL区间和相关基因，差异表达/变异字段用于标注；全网背景归一化不等于已验证全基因组候选模式。

## 原始案例核对

公开NG分蘖案例采用Tb1/Gt1/Tru1三个原生ID，在当前Slim Co-expression中获得32节点、130条诱导边、29个非种子；独立两遍原始文件扫描与稀疏接口完全一致。但ZmALOG1/2均未进入此单跳集合，因此没有成功完整复原Fig4a。无法据此判断是图示关系范围、full/slim层或版本原因，保留待核实，不扩大跳数以凑图。

MP原例Zm00001d042282在当前公开Slim Co-expression模块表命中1个模块，除本身外6个成员与原始文件逐项一致；网站实际输出/模块编号尚未核验。qPH7以前已核验251个输入、140个在网参考及截图首基因的12个直接参考邻居，本轮直接复用，没有重跑已完成检查。0.6052183186171212仅为截图中Zm00001d020851的作者分数，不是本轮计算结果。

|S1候选层|54对中双端覆盖|覆盖对的距离值一致数|
|---|---:|---:|
|interactome_highconf|13|5|
|interactome_lowconf|41|41|
|cotranslation|37|37|
|slimcoexpression|36|22|

低置信PPI与翻译层在双端覆盖的S1记录上完全一致；高置信PPI和Slim Co-expression不完全一致。S1没有标清这些具体文件的置信版本及full/slim选择，缺失端点没有伪装为真实无连接。未覆盖对、缺3D层和阈值矛盾阻止网站级完整一致性认证。

## 网络、映射与复用

完整登记10种层/置信配置，6套边表可直接计算，9套预计算模块可用。SlimIO低置信原始网络30966节点、3157473条边记录（含2634自环），严格三源双向映射22823个v5基因，占原节点73.70%，占44,303个v5基因51.52%。详见network_inventory.csv。
映射复用MaizeGDB正反向表与MaizeMine官方导出的交集，并在三源并集上要求全局双向唯一。与更早仅用单源/双源的25,289映射口径不同，不能无解释混用。本轮先在完整原生图上计算，再赋v5；未映射及歧义候选仍保留原ID。26308个全局严格配对并不意味着全部26308都在某个网络中。
新增下载仅包括确实缺失的9套模块及低置信Interactome边表，全部核对作者Git blob SHA。其余网络、文献补充材料、标签、Section4/5历史结果均复用。未用MaizeNet2019的LLS网络与评分代替本项目；未用Section5分类器作为通用关联算法。

## 作者评价与历史复用

Section4原45/17的1000轮结果保留：平均邻居找回率52.95%±9.71%，45个均匀随机非种子参考背景24.23%±11.15%；原数字索引显著性脚本P=0无效，修正后的1000次置换P=1/1001。这些留出曾在全部62种子预先提取的7776节点集合上进行，具有筛选泄漏风险，不视为严格整网预测评价，也不重复运行。

MaizeNetome QTG作者用36个花期与19个株高基准基因、1–2Mb局部区间，报告Top30%最高约49%。按已取得S3的印出百分比直接计数，翻译层26/55=47.27%、Slim Co-expression25/55=45.45%，与正文49%仍有口径差异，不能调整阈值强行匹配。qPH7发表名次4/209（宽区间、翻译层）、1/52（窄区间、Co-expression）只作作者结果复用；缺完整分数和参考规则，未声称重算复现。Top30%名义随机预算为30%，每个区间实际候选数和并列判定不全，精确随机基线为NA。

## 独立接口与三个性状测试

|输入精确表型|合格种子/在网种子|原生候选|严格v5候选|
|---|---:|---:|---:|
|籽粒发育|1/1|199|137|
|散粉期 DTA|4/4|162|128|
|雄穗分枝数|1/1|895|749|

共有55个已有精确表型至少有1个冻结准入、严格映射且在lowconf中的参考基因，可生成邻域候选集合；这不是55项已经独立验证的预测模型。
自然语言入口目前复用冻结知识图谱功能证据导出及精确表型/同义词登记；宽口径“花期”返回歧义、要求选择DTA/DTS等。严格沿用approved_training_global，因此自动参考池为保守子集，不能误说只有上述数量的生物学已知基因。单/多原始v4或严格v5 ID可直接调用。已有RAG可将检索ID传给retrieved_gene_ids，但普通语义命中不能提升为功能种子；本轮未调用在线RAG、未新编码、未访问正式Neo4j，复杂任意自然语言的在线全链路尚未验证。
来源隔离参数exclude_genes同时支持v4/v5，exclude_publications排除已知测试论文。测试证明留出ID/论文不会经冻结功能记录重新进入参考池；本轮仅作接口验证，没有新算Recall或宣称独立功能验证。没有合格参考或没有网内覆盖时弃权。AGPv4区间注释未核实，region参数明确返回BLOCKED_INTERVAL_ANNOTATION，不拿AGPv3 CUBIC或v5坐标硬筛。QTG请求返回BLOCKED。

示例（在本实验目录运行；不会启动正式服务）：

```powershell
& D:\cyq\maizeGene\.venv\Scripts\python.exe integration_api.py --trait "籽粒发育" --method direct
& D:\cyq\maizeGene\.venv\Scripts\python.exe integration_api.py --genes Zm00001d042282 --network slimcoexpression --method module
```

## 部署前仍需完成

先取得作者QTG计算函数、真实版本的网络/SD背景、完整案例数值和网站输出，解决路径阈值与层版本差异；确认AGPv4区间注释；审查生产种子准入与表型歧义交互；将已有RAG/知识图谱只读检索与本原型连接并作端到端测试；确认第三方代码、数据和派生结果的发布许可。随后再经用户确认部署。本轮没有改网站、服务器、正式知识库或历史实验。

文章Crossref历史存档登记CC BY-NC-ND4.0；公开GitHub未见明确LICENSE，网站公开可访问不等于后端/数据库发布授权。原始资料仅本地缓存并保留归属，未重新公开发布。

## 资料定位

- [NG原文](https://doi.org/10.1038/s41588-022-01262-1)：Methods“Integrative omics”及“Network characteristics”；本地publisher_article_text.txt181、211行。
- [原始net-direct.pl](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section4/code/net-direct.pl)：1–34行。
- [网络构建/MCL命令](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section1/networkconstruction.md)。
- [NetInfo.r](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section1/code/NetInfo.r)：5行无向建图、17行无权距离。
- [MP原文](https://doi.org/10.1016/j.molp.2023.08.002)和[原始补充材料](https://ars.els-cdn.com/content/image/1-s2.0-S1674205223002186-mmc1.pdf)：PDF3–4页方法、5–8页S1、9–13页S2、14–31页S3、32页S4。
- 存档帮助页2.2/2.3/3.1/3.3/4.5/4.6；表单明确指向cgi-bin/qtgfinder.py。完整真实路径和哈希见source_manifest.csv。
- 出版社正文直连403；方法以本地原始补充材料、NG原文及原仓库为依据。当前网站HTTP403、HTTPS SSL中断，未取得可比网站输出。

独立核验记录见independent_verification.json，限定为本轮确实实现的操作，不认证未取得公式的QTG或网站一致性。