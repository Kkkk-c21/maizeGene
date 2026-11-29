"""Summarize measured transfer results and lock the released artifacts."""

import argparse
from pathlib import Path

import pandas as pd

from run_transfer import read_json, sha


def markdown(lines, headers, rows):
    lines.append("| " + " | ".join(headers) + " |")
    lines.append("| " + " | ".join("---" for _ in headers) + " |")
    lines.extend("| " + " | ".join(map(str, row)) + " |" for row in rows)
    lines.append("")


def format_metric(value):
    return f"{value:.3f}" if pd.notna(value) else "不可评估"


def report(out):
    manifest = read_json(out / "feature_manifest.json")
    metrics = pd.read_csv(out / "model_comparison.csv")
    folds = pd.read_csv(out / "fold_metrics.csv")
    pairs = pd.read_csv(out / "paired_comparison.csv")
    coverage = pd.read_csv(out / "feature_coverage.csv")
    label = pd.read_csv(out / "label_mapping.csv")
    final = manifest["full_model"]
    names = {"stratified_random": "分层随机", "family_proxy_grouped": "家族代理分组"}
    keys = ["roc_auc_mean", "auprc_average_precision_mean", "f1_mean", "recall_at_10_mean", "recall_at_20_mean",
            "recall_at_50_mean", "recall_at_100_mean", "recall_at_443_mean"]
    main = metrics[metrics.scope.eq("main_common")]
    network_effect = "M4_expression_only_LR__M4_multimodal_LR"
    mdl = "M4_multimodal_LR"
    grouped = main[main.split.eq("family_proxy_grouped")].set_index("method")
    decision = "C. 暂不复用"
    report_lines = [
        "# INM 花期迁移 v0.1 实验报告", "",
        f"**决策 {decision}。** B73 v5 适配版已完成训练和全基因组评分。历史对照分类提供开发集证据。"
        "共同候选池的找回结果和来源依赖限制了其作为花期候选排序模型的用途。", "",
        "## 原方法、标签和特征", "",
        "工作簿 68 行、124 列。按原顺序核实为 68 列最短路径（表头为原始参考基因 ID）、"
        "4 列节点属性（eccentricity、closeness、degree、eigen_centrality）、31 列 RNA TPM、21 列 Ribo TPM。"
        "完整列名与顺序见 `author_feature_order.csv`。公开方法以逻辑回归为主，迁移及工作簿对照均重新训练。"
        "原 20 次 55/13 留出结果来自冻结复跑目录。由于标签和划分不同，该数字仅供历史参照。"
        "公开工作簿只支持原始名单范围，原模型无法据此对 B73 v5 全基因组忠实重建。"
        " [原代码](https://github.com/hanlinqian/IntegrativeNetworkMap/tree/INM/Section5)", "",
    ]
    old = manifest["original_author_replay"]["integrative"]
    report_lines.extend([
        "原冻结复跑中，整合特征逻辑回归的 ROC-AUC、AP、F1 分别为 "
        + "、".join(format_metric(old[key]["mean"]) for key in ("roc_auc", "average_precision", "f1")) + "。", "",
        "68 个历史标签中，唯一映射并纳入的有 "
        f"{int((label.gene_id.notna() & label.label.eq(1)).sum())} 个正例和 "
        f"{int((label.gene_id.notna() & label.label.eq(0)).sum())} 个历史对照。"
        f"{int(label.gene_id.isna().sum())} 个映射歧义的原始 ID 被排除。"
        "使用官方 B73 v4/v5 对照表独立复算后，68 个 ID 的映射状态和 61 个唯一映射与旧审计完全一致。"
        "31 个正例中 9 个具有已核验的玉米直接功能实验，其余 22 个缺逐条证据来源，保留原正例标签与证据子类型未决状态。"
        "论文描述了实验基因和跨物种同源证据的混合来源，现有可验证资料无法逐条指定同源子类。"
        "已核验的本地 10 个功能正例中有 9 个属于历史训练名单，未纳入独立测试。"
        " [原研究](https://www.nature.com/articles/s41588-022-01262-1)", "",
        "适配版使用实验 Y2H 重算无向最短路、度、分量内特征向量中心性，使用固定 64 个背景节点"
        "近似离心率和接近中心性。Han RNA、同一项目的 GEO Ribo 和 Y2H 与 INM 名单来源有关联。"
        "Walley 以三个组织组的 FPKM 单独编码。GEO 可重建 20 列 Ribo，原工作簿的 21 列只用于 M3。"
        " [GEO GSE160288](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE160288)", "",
    ])
    markdown(report_lines, ["特征块", "列数", "覆盖基因", "覆盖率"],
             [(r.feature_block, r.n_columns, r.n_genes, f"{r.n_genes / r.n_total_b73_v5:.1%}")
              for r in coverage.itertuples(index=False)])
    report_lines.extend([
        "## 评价协议与结果", "",
        "20 次分层 80/20 留出加 5 折 Ortholog/Pan 家族代理隔离。61 个标签对应 "
        f"{manifest['n_labeled_family_proxies']} 个代理组，最大组 {manifest['max_labeled_per_proxy']} 个标签。"
        "该隔离覆盖已知代理关系。内折选 C 和截距，并仅使用当折训练锚点、填补和标准化。"
        "历史对照都来自同一名单，且许多正例的文献来源未解析，无法构造含两类的可信文献来源隔离。"
        "可选 XGBoost 在现有环境中不可用。", "",
        "下表以模型共同可评分的候选池比较。每折从 44,303 基因中排除该折训练标签，"
        "全基因组排序 Recall 的分母固定为该折全部留出历史正例，缺失和不在共同候选池中的正例记作未找回。"
        "Top 1% 固定为 443。AUPRC 使用 average precision。表中指标为折均值，"
        "具体样本数、完整背景各方法覆盖率与弃权率见 `fold_metrics.csv` 和 `model_comparison.csv`。", "",
    ])
    markdown(report_lines, ["划分", "方法", "ROC-AUC", "AP", "F1", "R@10", "R@20", "R@50", "R@100", "R@443"],
             [(names[row.split], row.method, *(format_metric(getattr(row, key)) for key in keys))
              for row in main.itertuples(index=False)])
    main_folds = folds[folds.scope.eq("main_common") & folds.method.eq(mdl)]
    for split, subset in main_folds.groupby("split"):
        genome = subset.genome_candidate_pool.astype(int)
        classified = subset.n_classified
        report_lines.append(f"- {names[split]}每折共同排序池 {genome.min():,}–{genome.max():,} 基因，"
                            f"历史分类池 {classified.min()}–{classified.max()} 个标签。")
    report_lines.extend(["", "### 配对名次、消融与原工作簿对照", ""])
    pair_rows = []
    for (split, comp), subset in pairs.groupby(["split", "comparison"]):
        if comp not in {"M1_domain__" + mdl, "M2_domain_PPR__" + mdl}:
            continue
        delta = subset.delta_rank_model_minus_baseline.dropna()
        pair_rows.append((names[split], comp.split("__")[0], len(delta), int(delta.lt(0).sum()),
                          int(delta.eq(0).sum()), int(delta.gt(0).sum()), format_metric(delta.median())))
    markdown(report_lines, ["划分", "与 M4 配对的基线", "均有名次", "M4 更靠前", "同名次", "M4 更靠后", "名次差中位数"],
             pair_rows)
    subs = metrics[metrics.scope.str.startswith(("M4_network_only", "M4_expression_only", "M4_Walley_only"))]
    markdown(report_lines, ["划分", "共同池", "方法", "ROC-AUC", "R@100", "R@443"],
             [(names[row.split], row.scope.split("__")[0], row.method, format_metric(row.roc_auc_mean),
               format_metric(row.recall_at_100_mean), format_metric(row.recall_at_443_mean))
              for row in subs.itertuples(index=False)])
    authors = metrics[metrics.scope.eq("per_method_coverage") & metrics.method.eq("M3_author_workbook_LR")]
    markdown(report_lines, ["划分", "M3 ROC-AUC", "M3 AP", "M3 F1"],
             [(names[row.split], *(format_metric(getattr(row, key)) for key in keys[:3]))
              for row in authors.itertuples(index=False)])
    report_lines.extend([
        "M3 只报告历史分类。M4 相对仅表达模型的配对结果显示，加入网络未稳定改善候选找回。"
        "M4 相对仅网络模型的结果支持表达具有开发集信号，Han 相关数据的来源依赖仍需解决。"
        "Walley 单源结果不足以确认独立的排序增益。", "",
        "## 全基因组产物", "",
        f"模型输入保留 {final['selected_features']} 列。最终 44,303 个基因中，"
        f"{final['n_scored']:,} 个可评分，{final['n_abstained']:,} 个弃权。"
        f"{final['n_ranked_unlabeled']:,} 个未标注基因进入探索榜；61 个历史标签基因单独标记。"
        "基因级特征缺失、证据和最高线性贡献见 `flowering_predictions.csv`，原始缺失掩码可由 "
        "`b73v5_transfer_features.parquet` 的空值恢复。病例对照逻辑回归分数仅用于排序。", "",
    ])
    expression = metrics[metrics.scope.eq(network_effect) & metrics.split.eq("family_proxy_grouped")].set_index("method")
    decision_lines = [
        "# 科研决策", "",
        f"**{decision}。** 保留全基因组探索性排序和可重训实现，正式花期排序继续使用现有 Domain/PPR 对照。", "",
        "1. INM 逻辑回归设计可迁移到 B73 v5。68 个原始距离列和原节点属性仅在原工作簿名单内可直接恢复。"
        "B73 v5 模型使用逐折锚点、近似网络节点指标、26 列 Han RNA、20 列 GEO Ribo 与 3 列 Walley FPKM。",
        "2. 31 个正例和 30 个历史对照足以完成病例对照拟合。9 个正例具有核验过的玉米直接功能证据。"
        "其余 22 个缺逐基因证据子类型；历史对照的生物学阴性状态未知。",
        f"3. 家族代理分组共同候选池的 R@100，M4 为 {grouped.loc[mdl, 'recall_at_100_mean']:.1%}，"
        f"Domain 为 {grouped.loc['M1_domain', 'recall_at_100_mean']:.1%}，"
        f"Domain PPR 为 {grouped.loc['M2_domain_PPR', 'recall_at_100_mean']:.1%}。"
        f"M4 的历史对照 AUC 为 {grouped.loc[mdl, 'roc_auc_mean']:.3f}，"
        "分类池与候选找回池分开计算。",
        f"4. 家族分组的表达消融共同池 R@443，完整模型为 {expression.loc[mdl, 'recall_at_443_mean']:.1%}，"
        f"仅表达为 {expression.loc['M4_expression_only_LR', 'recall_at_443_mean']:.1%}。"
        "网络加入后缺乏稳定增益。实验 Y2H、Han RNA 和 Ribo 的来源依赖仍存在。",
        "5. 无法建立可信的文献来源分组。若继续研究，应优先获取有逐条原始功能证据、与历史名单和输入组学来源分离的玉米花期基因，"
        "用固定模型和相同候选池做前瞻比较。", "",
    ]
    for name, lines in [("experiment_report.md", report_lines), ("scientific_decision.md", decision_lines)]:
        with (out / name).open("x", encoding="utf-8", newline="\n") as stream:
            stream.write("\n".join(lines))
    with (out / "SHA256SUMS.txt").open("x", encoding="utf-8", newline="\n") as stream:
        for path in sorted(p for p in out.iterdir() if p.is_file() and p.name != "SHA256SUMS.txt"):
            stream.write(f"{sha(path)}  {path.name}\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    report(parser.parse_args().output)
