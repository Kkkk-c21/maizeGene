
# MaizeGene-Trait Similarity Ranker v0.2

株高示例运行于 B73 v5 / Zm00001eb.1。v0.2 保留 v0.1 的 Domain、Ortholog、Pan 和 29 个训练种子。新增模态内百分位和分层发布，Expression 未启用。

## 运行

在项目的 `height_ranker_v0_2` 目录中使用现有 Python 环境，指定一个新的输出目录。默认运行使用本目录固定的 `ranker_config.json`。

    $py = "D:\cyq\maizeGene\.venv\Scripts\python.exe"
    & $py -B .\run_height.py --prior-run ..\height_ranker_v0_1 --output .\replay_001

程序校验旧版输入和冻结特征，避免写入 v0.1 目录，并拒绝覆盖已有预测。已有 `feature_audit` 保留在原处。

## 通用接口

    import json
    from pathlib import Path
    from ranker import rank_genes

    config = json.loads(Path("ranker_config.json").read_text(encoding="utf-8"))
    result = rank_genes(trait_id, seed_gene_ids, feature_matrix, config)
    rows = result.predictions

`feature_matrix` 可为现有特征格式的 Parquet 路径、PyArrow 表或列映射。`seed_gene_ids` 必须在矩阵中。调用方可用 `reference_exclude_gene_ids` 隔离已知留出或开发验收基因。训练种子总是排除自身相似度，并从参考分布移除。证据属性由调用方在完成评分后连接。示例脚本的株高证据连接独立于 `rank_genes`。

## 读表

- `height_predictions_v0_2.csv` 覆盖 44,303 个基因。`rank` 仅在相同 `coverage_group` 内定义。`domain_rank` 等列各自在相应模态内定义。
- `height_novel_candidates_v0_2.csv` 只包含可评分、无本地明确或歧义株高记录且未进入旧训练、验证或留出集合的候选。`novel_rank_within_coverage_group` 是组内候选名次。
- `coverage_group_summary.csv` 和 `modality_score_comparison.csv` 描述开发参考的覆盖、分布和组内前 100。旧规则混排前 100 仅作为分数结构对照。
- `v0_2_run_manifest.json` 记录冻结输入、模态来源、参考分布计数、配置和文件哈希。`v0_2_model_report.md` 给出运行与验证边界。

经验百分位以同分中点计算。只有可用模态完全相同的基因共享一个榜。空白分数表示未评分，原始相似度零保留为数值。同分区间用于区分展示次序和有效分辨率。当前版本发布探索性优先级，开发诊断没有使用旧的揭示案例计算性能。
