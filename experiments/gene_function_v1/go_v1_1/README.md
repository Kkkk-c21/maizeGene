# MaizeGene GO v1.1

B73 v5 的 44,303 个基因统一按规范 ID 对齐。BP、MF、CC 分别构建训练正例词表，比较训练标签频率、固定种子随机排序和结构域邻近排序。实验评价目标为基因互斥的快照注释找回。

## 复现

使用项目现有的 Python 3.12 环境和 `../requirements.txt` 依赖。训练入口验证沿用的 v1.0 清单及来源指纹，复用现有结构域特征与开发划分。每次复现需指定新子目录。

```powershell
Set-Location 'D:\cyq\maizeGene\experiments\gene_function_v1\go_v1_1'
$py = 'D:\cyq\maizeGene\.venv\Scripts\python.exe'
$out = Join-Path $PWD 'run_reproduction'

& $py -B -m unittest -v test_experiment
& $py -B -u .\experiment.py train --out $out
& $py -B -u .\experiment.py predict --out $out
& $py -B -u .\experiment.py evaluate --out $out
```

本轮真实结果位于 `run_development`。按顺序执行三阶段。训练阶段仅加载训练正例，预测生成全基因组稀疏分数及 SHA256，评价阶段核对指纹后加载普通验证标签。旧测试只引用公开的基因 ID 名册。随机基线由固定种子 20261110 和查询键派生，原基因划分种子为 20261109。

结构域模型使用训练折拟合的 IDF 和加权 Jaccard。在每个 GO 分支取至多 25 个有正相似度的训练正例邻居，按归一化相似度进行标签投票。候选由正分配对生成，分数用于排序。无比较证据时弃权。验证报告中弃权按未召回计算。

## 文件

| 文件 | 用途 |
| --- | --- |
| `experiment.py`、`config.json`、`test_experiment.py` | 训练、预测、评价入口，固定配置和单元测试 |
| `audit_report.md`、`experiment_report.md` | 来源和泄漏审计，实验结果与失败分析 |
| `run_development/model.joblib`、`model_config.json` | 本轮训练产物和实际配置 |
| `run_development/data_manifest.json`、`split_manifest.json`、`split_ids.csv` | 数据指纹、版本及三份基因名册 |
| `run_development/prediction_manifest.json`、`evaluation_manifest.json` | 预测、验证标签及指标 SHA256 |
| `run_development/metrics.csv`、`failure_examples.csv` | 三分支双向宏/微 Recall、分层结果和失败例 |
| `run_development/predictions/genome_status.parquet` | 全部基因的结构域覆盖、各分支评分或弃权状态，同时提供稀疏矩阵行顺序 |
| `run_development/predictions/vocabulary.csv` | 各分支训练词表、术语名、训练支持基因数和矩阵列顺序 |
| `run_development/predictions/*_scores.npz`、`*_neighbor_votes.npz` | 分支正分稀疏矩阵与邻居投票，可追溯到 `model.joblib` 中的训练基因及标签 |
| `run_development/predictions/gene_to_go_top20.parquet`、`go_to_gene_top100.parquet` | 全基因组双向候选榜，正分排名分别在基因–分支及 GO 术语内计算 |
| `run_development/predictions/unannotated_gene_candidates.parquet` | 快照无 GO 注释基因的候选关系 |

全基因组榜单与验证排名使用不同候选池。已知关联仍可能出现在全基因组榜单，优先查无注释基因时使用专用子表。未注释配对保持 unlabeled。
