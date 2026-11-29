# MaizeGene GO v1.2

冻结版覆盖 B73 v5 的 44,303 个基因。支持按基因检索 GO 候选、按 GO 检索基因，以及快照无 GO 注释基因的候选发现。评分来自开发集训练正例，按 BP、MF、CC 分开。模型面向探索性排序，评价口径为基因或观测家族互斥的快照注释找回。

## 查询

在本目录运行。已生成结果通过只读脚本查询，无需重新训练。

~~~powershell
$py = 'D:\cyq\maizeGene\.venv\Scripts\python.exe'
& $py -B .\src\query.py --gene Zm00001eb000010 --top 5
& $py -B .\src\query.py --go GO:0003677 --top 5
~~~

GO→Gene 返回各精确覆盖组的组内名次。Gene→GO 在单个基因和 GO 分支内排序。候选行携带原始模态分数、共享结构域、带物种 taxon 的同源目标、PanGene ID 及训练参考。每个模态最多列三个贡献参考，每个参考最多列十二个共享特征。无正分邻居、无可用输入或校准不足时，基因分支状态行给出弃权原因。全基因组榜单可能包含已有注释关系，快照无 GO 注释候选见独立子表。

## 复现

先在正式项目内创建另一个全新的实验子目录，仅复制 `src` 和 `config`，然后从新目录执行。原始输入为现有快照，使用现有 Python 虚拟环境。模型、评价和预测写入脚本所在目录，不要在已冻结交付目录重跑这些写入入口。

~~~powershell
$py = 'D:\cyq\maizeGene\.venv\Scripts\python.exe'
& $py -B -m unittest discover -s src -p test_models.py -v
& $py -B -u .\src\build_features.py
& $py -B -u .\src\evaluate_models.py
& $py -B -u .\src\train_models.py
& $py -B -u .\src\predict_genome.py
& $py -B -u .\src\summarize_results.py
& $py -B -u .\src\validate_predictions.py
& $py -B -u .\src\freeze_predictions.py
~~~

## 结果和文件

| 路径 | 用途 |
| --- | --- |
| `audit/asset_inventory.csv`、`audit/data_provenance_audit.md` | 历史模型及 SHA256，标签来源 |
| `audit/leakage_audit.md`、`audit/model_inputs.json` | 防泄漏、输入校验、软件可复用来源 |
| `audit/family_group_audit.csv`、`audit/development_folds.csv` | 连通组规模与实际分组 |
| `audit/feature_coverage.csv`、`audit/pan_family_sizes.csv` | 模态原始覆盖与 Pan 家族大小 |
| `evaluation/metrics.csv`、`evaluation/coverage.csv` | 所有开发方案、模型、K 值的指标和覆盖 |
| `evaluation/cc_per_term_metrics.csv`、`evaluation/cc_failures.csv` | CC 分术语表现和失败诊断 |
| `predictions/genome_branch_status.parquet` | 全体基因的逐分支状态 |
| `predictions/*_gene_to_go_top20.parquet`、`*_go_to_gene_top100_by_group.parquet` | 双向排名与可追溯证据 |
| `predictions/unannotated_gene_candidates.parquet`、`unannotated_summary.json` | 未知候选与支持统计 |
| `freeze/prediction_freeze.json`、`freeze/SHA256SUMS` | 开发模型与预测冻结清单 |
| `validation/` | 单独整理的证据来源及候选核查 |
| `experiment_report.md` | 开发指标、CC 诊断和科学边界 |

`src/evaluate_external_once.py` 仅供将来真正独立的保管方使用。它要求独立保管凭证、预先登记的标签及冻结预测 SHA256，先独占写入一次性读取凭证，再读取外部标签。程序无法代替对保管方身份、独立性和标签来源的人工审查。
