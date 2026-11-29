"""Summarize actual results and freeze the completed experiment files."""

import argparse
from pathlib import Path

import pandas as pd

from run import sha


def report(out):
    metrics = pd.read_csv(out / "comparison_metrics.csv", keep_default_na=False)
    paired = pd.read_csv(out / "ablation_results.csv", keep_default_na=False)
    cover = pd.read_csv(out / "modality_coverage.csv", keep_default_na=False)
    lines = [
        "# MaizeGene v0.6.1 新特征增益", "",
        "原有 29 折株高 GWAS 弱正例和 10 折广义花期功能正例全部复用。已逐项重现 97 条基线排名及 7,800 个历史随机名次。",
        "主比较使用相同基因池及共同可评分正例。不同方法各自的全池排名、冻结覆盖组排名、精确同分区间及随机分布另表保存。", "",
    ]
    for trait, name in (("height", "株高"), ("flowering", "广义花期")):
        lines.extend([f"## {name}", ""])
        for scope, label in (("paired_core", "共同候选集"), ("whole_fold", "各方法全池排序及覆盖")):
            rows = metrics[(metrics.trait == trait) & (metrics.scope == scope) & (metrics.feature_group == "all")]
            lines += [f"### {label}", "",
                      "| 方法 | Top10/20/50/100 命中 | 可评分折 | 中位排名 | 全折中位倒数排名 |",
                      "|---|---:|---:|---:|---:|"]
            for r in rows.itertuples(index=False):
                hits = " / ".join(str(getattr(r, f"hits_at_{k}")) for k in (10, 20, 50, 100))
                med = f"{float(r.median_rank_scored):g}" if r.median_rank_scored != "" else "—"
                lines.append(f"| {r.method} | {hits} | {r.n_scored}/{r.n_folds} | {med} | {r.median_reciprocal_rank_all_folds:.6g} |")
            lines.append("")
        lines += ["### 配对名次变化", "",
                  "| 对照 → 方法 | 配对折 | 改善 / 持平 / 下降 | 中位名次变化 | 完全跨同分区间改善 / 下降 |",
                  "|---|---:|---:|---:|---:|"]
        rows = paired[(paired.trait == trait) & (paired.scope == "paired_common")]
        for r in rows.itertuples(index=False):
            lines.append(f"| {r.comparison_id.replace('__',' → ')} | {r.n_paired}/{r.n_folds} | "
                         f"{r.improved} / {r.same} / {r.worsened} | {r.median_delta_rank if r.median_delta_rank != '' else '—'} | "
                         f"{r.disjoint_tie_improved} / {r.disjoint_tie_worsened} |")
        lines += ["", "全种子评分覆盖如下。", "",
                  "| 方法 | 可评分基因 | 弃权基因 |", "|---|---:|---:|"]
        for r in cover[(cover.trait == trait) & ~cover.methods.str.contains("__")].itertuples(index=False):
            lines.append(f"| {r.methods} | {r.scored:,} | {r.abstained:,} |")
        lines.append("")
    lines += [
        "## 来源与证据限制", "",
        "Han 株高准入建立在已核对的独立实验来源上。公开的株高训练证据来自两篇田间 GWAS。"
        "Han 的 B73 组织测序与实验 Y2H 使用另外的文库与实验读出。B73 参考基因型的共有不能证明材料亲缘独立。"
        "Han 花期特征整源屏蔽，Walley 保留组级 FPKM 特征，GWAS 和预测互作未用作输入。",
        "株高 29 折仅涉及两个种子论文来源。花期终点异质且只有 10 折。结果用于开发诊断。"
        "零度网络节点弃权，有网络覆盖但与种子无一跳关系的候选允许拓扑零分。"
        "稀疏特征导致大同分组时，请同时查阅同分上下界和随机对照。",
        "", "研究判断与是否建立候选版本见 `scientific_decision.md`。", "",
    ]
    with (out / "experiment_report.md").open("x", encoding="utf-8") as file:
        file.write("\n".join(lines))


def freeze(out):
    with (out / "SHA256SUMS.txt").open("x", encoding="utf-8", newline="\n") as file:
        for path in sorted(out.iterdir()):
            if path.is_file() and path.name != "SHA256SUMS.txt":
                file.write(f"{sha(path)}  {path.name}\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report(args.output)
    decision = Path(__file__).with_name("scientific_decision.md")
    if decision.exists() and not (args.output / decision.name).exists():
        (args.output / decision.name).write_bytes(decision.read_bytes())
    freeze(args.output)
