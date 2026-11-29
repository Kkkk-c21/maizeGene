# 师姐INM花期模型复现审计

审计日期：2026-11-23。项目：`D:\cyq\maizeGene`。新目录：`D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\flowering_reproduction`。

## 结论与本次实际执行

**以前运行过LR内部留出复跑和B73 v5迁移/排序实验；未找到原始predresult.py完整执行后产生的15231候选五模型概率表，也未找到2651行的已保存候选结果。**本次真实执行了两份原始脚本的环境预检，均因缺少TensorFlow在导入阶段失败；没有启动训练。随后成功重算了已保存迁移LR的推理，27149个有效分数与历史值最大差为2.22e-16。

**完整原始模型复现停在算法定义缺失处。**P第150–151、160–161行调用未定义的KNN/AdaBoost模型和参数网格。选择这些模型/参数或删除分支都超出兼容性修复。按用户要求，不自行补写，不静默跳过，不以迁移模型替代原始复现。未新增任何训练模型、未生成新的原始predresult.xlsx。这里的“未生成”不表示模型预测了0个阳性。

## 1. 历史结果与准确路径

本次枚举1623个项目文件，关键词/明确原始路径命中300条；16条保护路径只登记元数据。16张候选/排名相关CSV按内容检查；另复用并按大小/mtime重新确认244份CSV结构档案，检查所有非封存XLSX的真实行和表头。四个非保护ZIP仅检查目录，嵌套归档不宣称完全检查。结果查找范围和例外见history_file_scan.json。

| 历史版本 | 结果行数 | 真实结果路径 |
|---|---:|---|
| internal_LR_replay_20261112 | 60 | `D:\cyq\maizeGene\experiments\inm_flowering_reproduction_20261112\results\fold_metrics.csv` |
| INM_transfer_v0.1_exploratory | 44,303 | `D:\cyq\maizeGene\experiments\gene_trait_v1\inm_flowering_transfer_v0_1\flowering_predictions.csv` |
| MaizeGene_Universal_Trait_Ranker_v0.4 | 44,303 | `D:\cyq\maizeGene\experiments\gene_trait_v1\universal_trait_ranker_v0_4\flowering_predictions.csv` |
| MaizeGene_Network_Ranker_v0.5 | 44,303 | `D:\cyq\maizeGene\experiments\gene_trait_v1\network_ranker_v0_5\flowering_predictions.csv` |
| MaizeGene_feature_gain_v0.6.1 | 44,303 | `D:\cyq\maizeGene\experiments\gene_trait_v1\trait_feature_gain_v0_6_1\flowering_predictions.csv` |

20261112目录只有README、运行脚本、60行fold_metrics和summary；无候选预测表、权重或完整stdout日志。脚本明确只读取68行train.xlsx，不读取test.xls，运行55/13、20轮LR及消融，外层种子20261112。这是原图/原表上的本地重实现，不是P的五模型候选预测。已从60行结果重算三组均值和样本标准差，全部与summary一致；该核对不等于重新训练或外部性能验证。

迁移v0.1另有`D:\cyq\maizeGene\experiments\gene_trait_v1\inm_flowering_transfer_v0_1\trained_model.joblib`、111列表达/图特征Parquet、run_transfer.py、transfer_features.py、transfer_evaluation.py、splits.csv、fit_diagnostics.csv、fold_metrics.csv及audit_v2。完整路径和SHA256在historical_result_classification.csv、history_file_inventory.csv、historical_transfer_recheck.json。没有把joblib视为原作者发布权重。原作者固定快照未提供训练权重。

迁移v0.1的生成代码使用61个映射历史标签，重建Y2H、近似节点指标、26列RNA、20列Ribo和Walley组级FPKM，并采用中位填补/标准化、内层C网格等；这些都是历史迁移算法，不是本次兼容性修复。v0.4为相似度组内融合，v0.5为图随机游走/PPR，v0.6.1为特征增益开发实验。各来源的代码路径/哈希可追溯；未找到足以确认这些本地文件“生成时Git提交号”的记录，因此不以当前Git状态替代历史版本证明。

## 2. GitHub版本与原始数据齐全性

2026-11-23查询INM分支，HEAD仍为 **4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb**。两份原始代码副本的Git blob SHA-1分别为F：`1e120ed0b12baefcb4a30d432727476e947b6cfd`，P：`8d63859a0f6d4cea89e43ecdc9f69d1651ed2adb`；与固定提交一致，原始字节保存在original_code/，没有就地编辑。[F源码](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code/Training_results_for_different_features.py) · [P源码](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code/predresult.py)

| 文件/资源 | 核实结果 |
|---|---|
| train.xlsx | `D:\cyq\maizeGene\reference\INM_Section5\train.xlsx`；86207 bytes；68行×126列；Sheet `intergrative-attributes-train`；34个0、34个1 |
| test.xls | `D:\cyq\maizeGene\reference\INM_Section5\test.xls`；22001664 bytes；15231行×125列；Sheet `intergrative-attributes-learn`；扩展名保持.xls |
| traingene-34pos+34neg.txt | 项目旧reference目录原本没有该文件；本次从固定源副本完整保存在新inputs/；与train逐ID对齐标签冲突0 |
| GSE199932_edge-slimio-highconf.txt.gz | 项目中未保存该精确压缩文件；已有未压缩payload `D:\cyq\maizeGene\data\raw\GSE199932\edge-slimio-highconf.txt`（2,849,794条记录）；不能宣称已核验原始gzip字节 |
| GEO转录组/转译组 | `D:\cyq\maizeGene\data\raw\GSE199932`中有26/16个表达列的版本；不同于作者Excel的31/21列 |
| 作者特征源 | 上次已下载的固定GitHub转录组31列、转译组21列、高置信PPI及nodeinfo，本次按字节复用到reference_sources/；清单含原始路径与SHA256 |

直接工作簿预测所需的特征已经完整包含在train/test中，不需要先用整合网络重造特征。GSE199932的slimIO网络与作者工作簿使用的高置信PPI网络不同，不得互换。原始文件全部保持不变；新目录inputs只作字节相同副本。两表无缺失、Gene ID各自唯一、样本交集0；去掉训练label后全部列名及顺序一致，68行ID顺序也与距离列顺序一致。完整列名在original_data_check.json。

## 3. 原始代码实际逻辑

- **特征**：124列为68个到训练参考基因的网络最短距离、4个PPI节点指标、31个RNA TPM、21个Ribo TPM。NetInfo.r第3–14行创建无向图、计算指标和distances。P第69–84行读取和按位置选取特征，不能把基因ID列误当表达。[P:69–84](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code/predresult.py#L69-L84)
- **划分**：P第76–94行打乱68个索引，前int(0.8×68)=54个训练、14个验证；同一54索引用作距离锚点列。没有外层分层或固定NumPy随机种子。F allfeature/ppi同类划分；trans/ribo用train_test_split(train_size=0.8)，四种特征方案未共享同一划分。历史Draw_picture的55/13不能冒充这两份脚本的54/14。[F:111–161](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code/Training_results_for_different_features.py#L111-L161)
- **模型**：F和P均初始化LogisticRegressionCV、SVC、BaggingClassifier、XGBClassifier；四种经典模型通过GridSearchCV(cv=5, scoring=roc_auc, refit=True)选参。LR搜索截距True/False及五solver、max_iter10000、random_state0；SVM四kernel、C1–5、gamma0.1/0.25/0.5/0.75/1、ovo/ovr、probability=True、random_state0；Bagging估计器10/50/100/300、max_samples0.1/0.25/0.5/0.75/1、random_state0；XGB learning_rate0.01/0.03/0.05/0.1/0.25、max_depth1/2/4/6/8/10、估计器10/50/100/300、seed0。LogisticRegressionCV内部默认行为还取决于库版本，未将其当普通单次LR。[F:28–61,370–395](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code/Training_results_for_different_features.py#L28-L61) · [P:28–61,145–192](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code/predresult.py#L145-L192)
- **NN**：P为31、21、58三个输入分支，Dense100/50/50、ReLU和Dropout0.1，拼接后Dense50、sigmoid输出；Adam、binary_crossentropy、batch64、500epochs，按val_loss保存最佳nn677.h5。F全特征NN使用不同宽度、RMSprop和100epochs，因此两者不能当同一网络参数。[P:109–142](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code/predresult.py#L109-L142) · [F:170–225](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code/Training_results_for_different_features.py#L170-L225)
- **缺失与缩放**：P在拆分前对68行fit_transform KNNImputer，并对候选表再次独立fit_transform；导入的MinMax/StandardScaler没有被调用。当前原始表无NA，该填补路径不改变数值。F分别对训练与验证fit_transform，也不统一缩放。未为了改进验证而修改这些逻辑。[P:86–105](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code/predresult.py#L86-L105) · [F:166–168](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code/Training_results_for_different_features.py#L166-L168)
- **重复与聚合**：F对四种特征各调用20次；P第203–214行20次调用train，分别累加并除20，保留NN、Bagging、LR、SVM、XGB五种平均概率。不是五模型混合平均。[F:462–467](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code/Training_results_for_different_features.py#L462-L467) · [P:203–216](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code/predresult.py#L203-L216)
- **输出**：若P完整成功，应为test每行一个基因，输出predresult.xlsx，列为nnpredresult/baggingpredresult/lrpredresult/svmpredresult/xgbpredresult/Gene，并默认写入DataFrame索引。P有KNN/AdaBoost返回值，却不聚合输出；其未定义成员仍会阻止整个train调用返回。
- **阈值**：P第203–216行没有筛选、排序或截取2651的逻辑。F里的0.5是NN验证二值化阈值，不能据此推断论文2651筛选标准。P后面的featureimportance.xlsx来自额外LR，使用test_size=0.8，不能混为54/14候选预测，也不是原始输入归一化。

## 4. 本次运行、环境、兼容性边界

项目现有Python为3.12.7，NumPy1.26.4、pandas3.0.3、sklearn1.5.1、openpyxl3.1.5、imbalanced-learn0.12.3、tqdm4.66.5；缺TensorFlow、Keras、XGBoost、plotnine、xlrd。原始Excel检查使用本聊天任务专用xlrd，没有修改项目依赖。环境清单见environment.json。

实际命令与cwd完整记录在preflight_result.json；初次执行在独立的本聊天work/flowering_audit_20261123目录，随后把整个工作产物按字节交付至项目新目录。两份原脚本各执行一次，exit_code=1，F在第5行、P在第8行导入tensorflow失败，stdout/stderr全部保存到logs/。没有关闭NN、删除KNN/AdaBoost或安装并替换项目环境来掩盖失败。

compatibility_code/只准备了输入路径、test.xls扩展名和np.float/np.int别名修复；diffs/与compatibility_patch_manifest.json可逐项复核。F的input.xlsx路径改指同一公开train.xlsx只是计划中的输入绑定，未执行训练；没有改变样本/特征/划分。其他尚需按目标Keras版本验证的API问题（period、Input形状）及F的checkpoint保存/加载路径不一致保持明确未解决，没有宣称副本已可运行。

算法定义阻断见P第150–151、160–161行。缺失依赖可以在独立环境解决，但不能解决缺失的算法定义；本轮没有为一个仍需算法选择的完整运行安装大型训练栈。需要用户决定的范围是取得作者完整定义，或明确授权一个有清楚算法差异的新实验；本轮停在这里。

## 5. 本次确实成功的运行：历史迁移推理复核

先核验迁移目录SHA256SUMS内24项全部匹配，才读取其保存模型。没有fit，只调用历史imputer.transform、scaler.transform、estimator.predict_proba；没有读取任何封存测试标签。

输入是历史111列Parquet、44303行，与保存模型的特征顺序一致。输出 **27149个有效分数、17154个因全特征未观测而弃权的行**，ID重复0，NA掩码与历史完全一致；有效分数最大差`2.220446049250313e-16`，1e-12容差内全部一致。新复核表：`D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\flowering_reproduction\historical_transfer_score_recheck.csv`；命令stdout：`D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\flowering_reproduction\logs\historical_transfer_inference.log`。

这份重算属于“本次验证了历史迁移结果”，不能命名为新的原始GitHub预测结果。没有新增模型性能统计或原作者模型权重。

## 6. 预测结果数量、重复、缺失与分数含义

| 历史评分表 | 唯一Gene ID数 | 重复行 | 主要有效分数数 |
|---|---:|---:|---|
| `D:\cyq\maizeGene\experiments\gene_trait_v1\inm_flowering_transfer_v0_1\flowering_predictions.csv` | 44,303 | 0 | prediction_score=27149 |
| `D:\cyq\maizeGene\experiments\gene_trait_v1\network_ranker_v0_5\flowering_predictions.csv` | 44,303 | 0 | network_score=16964 |
| `D:\cyq\maizeGene\experiments\gene_trait_v1\trait_feature_gain_v0_6_1\flowering_predictions.csv` | 44,303 | 0 | F0_score=27512; F1_score=23632; F2_score=19339 |
| `D:\cyq\maizeGene\experiments\gene_trait_v1\universal_trait_ranker_v0_4\flowering_predictions.csv` | 44,303 | 0 | score=38071 |

迁移LR历史表含27088个未标注探索候选、61个历史标签基因（有分数但不排名）、17154个弃权行；prediction_rank空值17215=17154+61，是明确状态，不应填0。score范围约7.23e-7至0.998904；是历史病例对照拟合的类别1分数，不是全基因组真实功能概率或模型准确率。v0.4是相似度分位融合分数，只能在指定覆盖组内比较排名；v0.5为图游走/融合；v0.6.1为不同特征方案的开发评分。逐列缺失和范围见history_prediction_tables.json。

原始GitHub五模型本次没有输出：NN/SVM/Bagging/XGB/LR候选概率均不能报告为“本次已生成”。没有人为截取Top2651或调阈值凑数。

## 7. 与论文2651候选及验证基因的核对

论文公布2651个FT相关候选，名单入口为Supplementary Table12，功能验证信息在Table13–14。**2651是候选数量，不是准确率。**[论文及补充材料](https://www.nature.com/articles/s41588-022-01262-1)

当前项目中未定位到已核实的Table12/13/14原始工作簿。已核查的244份CSV及非封存XLSX未出现2651行的结果表；这仅证明在已检查文件范围未找到，不等于证明过去从未在其他位置运行。此次尝试获取出版社页面及官方CDN补充工作簿，页面握手超时/重定向受限，候选CDN请求连接提前结束；未取得可解析工作簿。尝试的CDN文件名不视为已确认来源链接，详见publication_retrieval_log.json。

因此，**论文候选名单重叠数=NA，论文验证基因完整名单重叠数=NA**。不能将已有10个本地广义功能种子当作论文20个验证基因完整名单，也不能用摘要、仅少数示例基因或预测文件行数替代名单交集。本次新原始预测集合未生成，谈其与2651名单的命中率没有依据。

## 8. B73 v5映射

对原始test的15231个v4候选，用项目官方对照表及当前44303基因全集重新计算：

| 状态 | 原始候选数量 |
|---|---:|
| 严格双向一对一 | 12705 |
| 多目标候选 | 1410 |
| 正向唯一但反向非唯一 | 491 |
| 无当前有效目标 | 625 |

合计15231。全部候选映射保存在original_candidate_v4_v5_mapping.csv；不任取多目标第一个，不将多对一作为独立样本，不对缺失强制补ID。已有迁移表本来就是44303个v5 ID，但其模型和特征已改变，不能据此说原始模型已经迁移成功。

## 9. 仍存在的问题与四类结果区分

| 类别 | 本轮确认状态 |
|---|---|
| 原论文公布结果 | 报告2651候选和20个验证基因；完整表尚未取得，逐ID重叠未确认 |
| 原始GitHub代码复现结果 | 未找到历史完整候选输出；本次原脚本导入预检失败，且存在算法定义缺失；没有新的原始五模型结果 |
| 之前迁移实验结果 | 四份44303行花期表及保存的迁移LR均实际存在；方法/特征/评价与原始模型不同 |
| 本次重新运行结果 | 原脚本两次导入预检失败日志；历史迁移LR推理复核成功，输出44303行复核表，其中27149个有效分数；没有新训练 |

尚需：作者完整KNN/AdaBoost定义、原始环境/权重（若存在）、论文补表、2651筛选规则、精确版本和验证来源独立性。外层拆分未固定种子，NN同验证集选epoch后评价、内部距离锚点未重新按内折选择等原有风险没有为追求更好结果而改写。P第86–88行填补及F第166–168行处理保留原样作为审计事项。

所有历史项目文件的大小及mtime与开始扫描时一致；历史迁移归档的内容哈希亦通过。没有修改网站、Neo4j、原始数据或历史实验结果。保护路径仅元数据，标签内容未打开。
