# MaizeGene v0.6.1 特征增益实验

使用 v0.5 的 29 折株高和 10 折广义花期。冻结特征与数据仅作只读输入。

```powershell
Set-Location D:\cyq\maizeGene
$env:PYTHONUTF8 = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$exp = '.\experiments\gene_trait_v1\trait_feature_gain_v0_6_1'
& .\.venv\Scripts\python.exe -B "$exp\run.py" --output "$exp\reproduced_run"
& .\.venv\Scripts\python.exe -B "$exp\report_results.py" "$exp\reproduced_run"
& .\.venv\Scripts\python.exe -B "$exp\verify_results.py" "$exp\reproduced_run"
```

## 方法和数据

- H0、F0 是 v0.4 Domain-only。H0b 是冻结 v0.5 Domain PPR。H1 使用真实域命中的固定全基因组 IDF 和 Top 5 加权 Jaccard。
- H2 使用 Walley 两段节间和营养分生组织，F1 只用 Walley 营养分生组织。H4 使用 Han 五个明确的茎、节间、分生组织 TPM 样本。两个表达源分别计算 log2 与标准化。每折中心仅用训练正例，分母标准差来自无标签背景。缺失特征保留弃权。
- H5 是实验 Y2H 的度校正一跳和。存在网络边且能与训练网络比较、但与种子没有一跳边的零值是拓扑分数。H6 是 H1、H2、H5 的等权分位融合。H3 是 H1 和 H2，F2 是 F0 和 F1。融合只在所需模态完整时评分。
- Han 与株高种子来源的关系见 `source_independence.csv`。花期整源屏蔽 Han。目标 GWAS 证据和预测互作不进入特征。

## 评价口径

- `whole_fold` 在冻结候选池输出各方法单榜，保留方法各自弃权。跨方法增益使用 `paired_core` 与 `paired_common` 的交集候选榜。配对结果另按固定 v0.5 覆盖组提供。
- 全基因组始终对 44,303 个基因计算特征评分。评价池沿用 v0.5，排除该折训练基因和历史隔离名单。全种子预测表保留历史隔离与种子标志，这些行不参与正式候选排名。
- Recall 的主分母包含全部折，附列共同可评分折的 Recall。报告可评分中位名次、全部折中位倒数名次（弃权贡献为零），以及完整同分区间。分值表示候选优先级。
- 100 次随机排名沿用 v0.5 的 PCG64 规则。分组命中数汇总保留分组预算含义。
