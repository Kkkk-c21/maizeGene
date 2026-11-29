# MaizeGene v0.5 异质网络传播

实验复用冻结的 B73 v5 基因全集、v0.4 稳定评分内核、株高 29 个 GWAS 弱种子和广义花期 10 个功能正例。GO 和性状关系、文献文本及标签派生特征不参与网络。

## 复现

使用正式项目的现有环境。输出目录必须是新目录。

```powershell
Set-Location D:\cyq\maizeGene
$env:PYTHONUTF8 = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$exp = '.\experiments\gene_trait_v1\network_ranker_v0_5'
& .\.venv\Scripts\python.exe -B "$exp\test_network.py" -v
& .\.venv\Scripts\python.exe -B "$exp\run.py" --output "$exp\reproduced_run"
& .\.venv\Scripts\python.exe -B "$exp\diagnose_mechanism.py" --output "$exp\reproduced_run"
& .\.venv\Scripts\python.exe -B "$exp\verify_results.py" "$exp\reproduced_run"
```

## 关系与评分

- Domain 连接共享的真实 InterPro/Pfam 原始命中。Ortholog 连接共享的稻麦 Compara 对应基因。Pan 连接同一 PanGene 中不同的 B73 基因。源表保留物种、同源类型、原始对应基因、百分比一致性和版本。各连接体以 (1/(d-1)) 分配到其他 B73 成员，避免仅因有更多成员获得更大的总权重。多个共享连接体累加。
- M0/M1 复用 v0.4 Domain 与原融合。M2 在 Domain 图传播。M3 将每个已独立行归一化的层等权混合，再传播。M4 各层先传播，拟合无标签参考百分位，再在完全相同的可评分层组合中等权融合。只对实际可达且具备关系边的基因发布网络得分。
- 所有 PPR 使用 `alpha=0.3`。悬挂质量回到均匀训练种子分布。L1 收敛阈值为 `1e-10`，最多 250 步。单元测试与线性系统解交叉核对。

## 评价口径

- 每折的候选池为固定背景加该折留出基因。训练正例从候选榜去除。株高另隔离 v0.2 公布的 13 个历史开发/留出成员。分位参考排除整个正例集合。所有未知标签保持未标注。
- `feature_group` 按 v0.4 的静态特征覆盖组排名。花期 M0/M1 的 20 条留出排名、同分和候选池分母逐项复现。
- `feature_and_network_group` 按 v0.4 静态覆盖及该折仅由训练种子决定的传播层组排名。M4 与同一分组中的对照配对。
- `global_network` 对每个有可比较全局网络分数的模型，在每折同一个候选池只取一张 TopK 榜。两种分层融合不参与此口径。随机以 100 个固定的 PCG64 随机排列重复。分层指标的总计表示各组命中数相加。
- 家族敏感性依据共享外部同源基因、B73 PanGene 及这些关系的联合连通分量，移除对应训练种子。模型仍能使用部署时可用的独立关系边。该诊断仅反映关系依赖。

## 产物

- `network_manifest.json` 固定输入、图定义、证据来源、种子及每折收敛。原始关系记录可按基因与共享连接体在源表复核。 `network_gene_index.csv` 把预测中的分量号映射至基因及度数。`network_statistics.csv` 和 `network_component_sizes.csv` 保存网络规模和结构。
- `comparison_metrics.csv`、`heldout_ranks.csv`、`coverage_report.csv` 分别保存指标、留出真实名次和候选覆盖。随机重复、消融、家族代理敏感性和节点度诊断另表记录。
- `height_predictions.csv` 和 `flowering_predictions.csv` 保存全基因组排名、各层传播分数、来源和弃权。M3 的排名范围是全基因组，M4 的排名范围是自身覆盖组。已知种子保留为已知证据，连接种子 ID 表示同一可达分量。
- `experiment_report.md` 汇总实际结果。 `SHA256SUMS.txt` 保存交付文件校验值。
- `domain_mechanism_diagnosis.csv` 和 `scientific_decision.md` 保存一跳结构域、度数对照及后续研究判断，属于固定候选池上的事后诊断。
