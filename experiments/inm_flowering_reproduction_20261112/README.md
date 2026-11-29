# INM 花期基因预测复跑

本实验用作者公开的 B73 RefGen_v4 训练工作簿做内部留出评价。训练与评价都来自这张公开的 68 行训练表。脚本通过 SHA-256 只接受这份工作簿，输出目录必须是新目录。

## 原始实现

- 论文最终用逻辑回归筛选花期候选基因。公开代码的具体实现为 `LogisticRegressionCV`，外套 5 折、以 ROC AUC 为目标的 `GridSearchCV`，比较两种截距设置及五种求解器。在复跑用的 scikit-learn 1.5.1 中，内置 5 折按默认准确率选择 L2 正则化参数 C。论文另比较 Bagging、XGBoost、SVM 和全连接神经网络。公开的预测脚本设计为重复训练 20 次，分别平均每种算法的候选基因概率。 [论文](https://www.nature.com/articles/s41588-022-01262-1) · [预测源码](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code/predresult.py)
- 正例由 34 个文献花期基因构成，包括玉米中克隆的基因和其他物种花期基因的玉米同源基因。对照为 34 个 MaizeGDB 经典基因。对照的 0 是作者的分类标签，不能推广为经过统一花期试验的阴性。作者文本清单与工作簿的 68 个 ID 和标签逐项一致。 [数据目录](https://github.com/hanlinqian/IntegrativeNetworkMap/tree/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/data)
- 输入有 124 列特征。互作网络有 68 个到训练参考基因的无权最短路和 4 个节点属性（离心率、接近中心性、度、特征向量中心性），另有 31 列 RNA-seq TPM 和 21 列 Ribo-seq TPM。逐项对照作者源文件后，4,624 个距离完全相同，272 个节点值和 3,536 个表达值在相对容差 1e-6、绝对容差 1e-8 下吻合。论文测试过的 676 个图属性还包括七类两节点相似度和 128 维 node2vec。公开训练表使用的是上述 72 个图属性。 [互作边](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section0/data/edge-proteome-highconf.txt) · [节点和距离计算](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section1/code/NetInfo.r)
- 原文的计算评价是约 80/20 随机留出 20 次，报告 ROC AUC 和 F1。绘图脚本用 55/13，其余相关脚本对 68 行取整得到 54/14。每次保留与外层训练行对应的距离列。原代码未固定外层随机种子，未分层，也未隔离同源家族或标签来源。外层训练锚点在整个内层调参过程固定。论文另做了候选富集和选定候选的田间功能验证，属于后续证据。 [绘图源码](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code/Draw_picture.py)

## 与 MaizeGene 的关系

| 版本 | 本地方法及与原方法的差异 |
| --- | --- |
| v0.4 | B73 v5 的 Domain、Ortholog、Pan 相似度和组内融合。广义花期使用 10 个功能正例留一，Domain 原始分组 Top100 为 3/10。 |
| v0.5 | 在共享 Domain、Ortholog、Pan 投影图上做 RWR/PPR。花期 Domain PPR 为 5/10，同池一跳加权 Domain 也为 5/10。 |
| v0.6 | 构建 Han TPM、Walley 表达、实验 Y2H、预测 PPI 和 GWAS 证据。特征准入表无合格共表达或 eQTL，GWAS 仅作证据。MaizeGene 的特征和图覆盖未构成作者的完整输入。 |
| v0.6.1 | 在本地 10 折花期、29 折株高的开发任务中检验新增特征。花期共同候选池中 Domain Top100 命中 5 个，Walley 及 Domain＋Walley 均为 0。该花期对比整源排除了 Han TPM 和 Han Y2H。 |

本地准入审计显示，原作者 34 个正例中 31 个唯一映射到 v5。本地 10 个广义花期功能正例中 9 个已在作者训练正例中。复用这些标签来评价作者训练后的模型会造成重叠。按本地审计的严格 DTA50_DAP 口径，现有合格独立验证数为 0。MaizeGene 的 TopK 是大候选池排序，INM 的 AUC/F1 来自小型训练表内部留出，两者的分母和估计目标不同。

对原始基因做算法复跑已具备条件。当前公开快照中没有作者训练权重，完整原样运行还受脚本输入与实现差异影响。两份算法比较脚本读取的 `transsd.xlsx` 与 `input.xlsx` 在快照中缺失。候选脚本请求 `test.xlsx`，仓库实际提交 `test.xls`。脚本还调用未初始化的 KNN/AdaBoost 成员。多组学比较代码把 KNN imputer 分别拟合到训练和留出，候选脚本甚至在拆分训练/验证前拟合，均需在迁移前重新明确缺失值策略。

迁移到 v5 可以先把原图上已有的候选和证据通过唯一映射附到 v5。若要用 MaizeGene 的新图和表达重新训练，需重新定义距离锚点与特征，明确一对多映射及缺失处理。独立评价还需要新收集、表型一致、与 Han 训练及后续验证去重的标签，按论文或同源家族分组，并把基线和新方法放在同一候选池。

## 本次执行

使用公开工作簿中完整的特征值，以 `Draw_picture.py` 的 55/13 为主设定。固定外层种子为 20261112，保留五求解器、截距和 5 折 AUC 搜索，使用原始量纲。距离列按基因 ID 与训练行配对，且已确认原表行顺序等于距离列顺序。固定折上额外比较互作特征和表达特征，并记录平均精确率与收敛警告。此处“表达”含 RNA-seq 和 Ribo-seq 两个区块。互作特征消融沿用绘图脚本的原始量纲，与原单独互作比较脚本的 MinMax 缩放不同。内部留出结果只用于复跑和特征消融。

在实验目录中运行。命令使用项目现有 Python 环境和项目保存的公开工作簿副本。

```powershell
& 'D:\cyq\maizeGene\.venv\Scripts\python.exe' -B .\run_inm_flowering.py --train 'D:\cyq\maizeGene\experiments\gene_trait_v1\flowering_readiness_v0_1\inm_train.xlsx' --output .\results_rerun
```

`results/summary.json` 保存运行参数与各重复的均值和样本标准差。`results/fold_metrics.csv` 保存 20 个随机拆分的行号、每种输入的结果及收敛信息。样本标准差描述重复间波动，重复使用同一批基因。

| 输入 | 每折特征数 | ROC AUC | F1 | 平均精确率 |
| --- | ---: | ---: | ---: | ---: |
| 全特征 | 111 | 0.894 ± 0.094 | 0.861 ± 0.076 | 0.876 ± 0.110 |
| 仅互作 | 59 | 0.752 ± 0.125 | 0.722 ± 0.135 | 0.762 ± 0.151 |
| 仅表达 | 52 | 0.906 ± 0.103 | 0.816 ± 0.129 | 0.898 ± 0.113 |

独立重写的首轮检查复现了全特征的 ROC AUC、F1、平均精确率和求解器。60 条结果通过拆分配对和汇总复算，三组均未记录到收敛警告。第 16 轮仅表达的平均精确率保留库输出的浮点原值 1.0000000000000002，数学值为 1。
