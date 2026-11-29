# MaizeGene Universal Trait Ranker v0.4

输入为标准性状 ID、名称、定义和已经核验的唯一 B73 v5 正例基因。以固定的 Top 5 正例近邻计算结构域 Jaccard、分物种同源谱余弦、Pan 分组和成员数相似度。单模态分数经无标签参考背景的经验中点分位转换后等权融合。每种确切覆盖组合独立排名。缺少可比较种子或参考分布不足时记录弃权。

## 复现本轮实验

使用正式项目现有的 Python 环境。输出目录必须是新目录。

```powershell
Set-Location D:\cyq\maizeGene
$env:PYTHONUTF8 = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
& .\.venv\Scripts\python.exe -B .\experiments\gene_trait_v1\universal_trait_ranker_v0_4\run.py experiments --output .\experiments\gene_trait_v1\universal_trait_ranker_v0_4\reproduced_run
& .\.venv\Scripts\python.exe -B .\experiments\gene_trait_v1\universal_trait_ranker_v0_4\verify_run.py .\experiments\gene_trait_v1\universal_trait_ranker_v0_4\reproduced_run
```

## 输入另一个性状

提供 CSV，至少包含 `gene_id` 和 `source`。可选字段 `endpoint`、`pmid`、`doi` 提供实验和表型追溯。每行一个经核验的正例。程序只接收标准 B73 v5 ID，未知 ID、别名和重复行会拒绝。调用方需完成证据准入核验。

```powershell
& .\.venv\Scripts\python.exe -B .\experiments\gene_trait_v1\universal_trait_ranker_v0_4\run.py rank --trait-id 'MAIZEGENE:FLOWERING_BROAD' --trait-name '广义开花相关性' --definition '有玉米单基因功能证据的生殖转换或开花相关表型' --seeds .\experiments\gene_trait_v1\universal_trait_ranker_v0_4\seed_evidence.csv --output .\experiments\gene_trait_v1\universal_trait_ranker_v0_4\custom_run
```

通用入口读取相同的冻结基因全集和特征快照。当前白名单为结构域、稻麦 Compara 同源谱及 Pan-Zea 分组/成员数。各邻居 ID 对应 `seed_evidence.csv` 的来源。输出还提供共享结构域、共享 Pan 分组及可比同源物种。Pan 相似度可由成员数比例提供支持。分数用于排序。

## 评价与输出

- `height_reproduction_report.md` 核对冻结株高基因顺序、分数、覆盖组、排名、邻居和状态。
- `flowering_predictions.csv` 给出全部 44,303 个基因及各方法评分。融合名次仅在确切覆盖组内有效，单模态列的原始排序以该模态全部可评分基因为范围。
- `flowering_heldout_ranks.csv` 给出 10 折 × 5 种方法的真实组内名次、同分区间、可评分分母和种子清单。排序分数同分时按基因 ID 打破。
- `flowering_loocv_metrics.csv` 给出各组 Recall@10/20/50/100，以及各组命中的合计。弃权计入分母。同分上下界区分可保证和可能命中。留出为空的分组指标留空。
- `flowering_evaluation_universe.csv` 给出冻结的组定义及固定背景池。每折先排除九个训练正例，再为所有组生成同预算的榜单。每个方法在同一个候选池上运行。随机对照按固定种子和基因 ID 的 SHA256 排序。
- `coverage_report.csv` 给出完整预测与各折的覆盖和弃权统计。
- `experiment_report.md` 汇报样本量、结果及局限。不同花期终点保留在 `seed_evidence.csv` 中。花期 LOPO 仅用于探索性开发评价。
- `input_manifest.json` 和 `SHA256SUMS.txt` 记录版本、来源和校验值。
