"""Build and verify an independent, read-only MaizeGene feature release."""

import argparse
import hashlib
import itertools
import platform
import shutil
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow
import scipy

from build_coexpression_network import audit_coexpression
from build_expression_features import build_expression
from build_gwas_features import FLOWER, HEIGHT, build_gwas
from build_ppi_network import build_ppi
from build_walley_expression import DOI as WALLEY_DOI, URL as WALLEY_PAGE, build_walley
from common import Mapping, sha, write_csv, write_json


HERE = Path(__file__).resolve().parent
GEO_ROOT = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE160nnn/GSE160288"
GEO_PAGE = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE160288"
HAN_DOI = "10.1038/s41588-022-01262-1"
FIGSHARE = "https://gsajournals.figshare.com/articles/dataset/Supplemental_Material_for_Poretsky_et_al_2024/25301212"
WALLEY_ROOT = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE50nnn/GSE50191"
RAW = {
    "expression_tpm.gz": (GEO_ROOT + "/suppl/GSE160288_totalRNA-TPM.txt.gz", "GSE160288", "GEO public record; explicit matrix reuse license not declared"),
    "geo_family.soft.gz": (GEO_ROOT + "/soft/GSE160288_family.soft.gz", "GSE160288", "GEO public metadata"),
    "ppi_y2h.gz": (GEO_ROOT + "/suppl/GSE160288_PPIs.txt.gz", "GSE160288", "GEO public record; explicit edge table reuse license not declared"),
    "figshare.json": ("https://api.figshare.com/v2/articles/25301212", "Figshare article 25301212 v1", "CC BY 4.0"),
    "poretsky.cys": ("https://ndownloader.figshare.com/files/44717668", "Figshare v1 file 44717668", "CC BY 4.0"),
    "qteller_list.html": ("https://datacommons.cyverse.org/browse/iplant/home/maizegdb/maizegdb/MaizeGDB_qTeller_FPKM/B73v5_qTeller_FPKM", "B73 v5 qTeller collection landing page", "Public landing page only"),
    "walley_fpkm.gz": (WALLEY_ROOT + "/suppl/GSE50191_FPKM.tsv.gz", "GSE50191", "GEO public record; explicit matrix reuse license not declared"),
    "walley_family.soft.gz": (WALLEY_ROOT + "/soft/GSE50191_family.soft.gz", "GSE50191", "GEO public metadata"),
    "walley_runinfo.csv": ("https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRP029238", "SRP029238", "NCBI public run metadata"),
}


def copy_raw(source, output):
    manifest = {}
    for name, (url, release, license_name) in RAW.items():
        path = source / name
        destination = output / "data/raw" / name
        shutil.copy2(path, destination)
        manifest[name] = {"path": f"data/raw/{name}", "url": url, "release": release, "license": license_name,
                          "retrieved_utc": datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).isoformat(),
                          "retrieval_time_basis": "mtime of the archived download", "bytes": path.stat().st_size,
                          "sha256": sha(destination)}
    import json
    with (source / "figshare.json").open(encoding="utf-8") as stream:
        figshare = json.load(stream)
    metadata = next(f for f in figshare["files"] if f["id"] == 44717668)
    with (source / "poretsky.cys").open("rb") as stream:
        observed = hashlib.file_digest(stream, "md5").hexdigest()
    if observed != metadata["supplied_md5"] or manifest["poretsky.cys"]["bytes"] != metadata["size"]:
        raise ValueError("Poretsky published MD5 or file size mismatch")
    manifest["poretsky.cys"]["publisher_md5"] = observed
    return manifest


def coverage(output, genes, feature_path, new):
    baseline = pd.read_parquet(feature_path, columns=["gene_id", "has_domain", "has_ortholog", "has_pan"])
    if len(baseline) != len(genes) or set(baseline.gene_id) != set(genes):
        raise ValueError("Frozen baseline feature universe mismatch")
    baseline = baseline.set_index("gene_id").reindex(genes)
    flags = {name: set(baseline.index[baseline[f"has_{name}"]]) for name in ("domain", "ortholog", "pan")}
    old_union = set.union(*flags.values())
    for name, ids in new.items():
        baseline[f"has_{name}"] = baseline.index.isin(ids)
    baseline.to_parquet(output / "data/metadata/gene_modality_availability.parquet")
    write_csv(output / "data/metadata/b73_gene_order.csv", ({"index": i, "gene_id": g} for i, g in enumerate(genes)))
    old_all = set.intersection(*flags.values())
    result = []
    for name, ids in new.items():
        result.append({"modality": name, "covered": len(ids), "coverage_fraction": len(ids) / len(genes),
                       **{f"overlap_{old}": len(ids & group) for old, group in flags.items()},
                       "overlap_all_three": len(ids & old_all), "overlap_any_original": len(ids & old_union),
                       "outside_original_three_union": len(ids - old_union)})
    write_csv(output / "data/metadata/feature_coverage.csv", result)
    write_csv(output / "data/metadata/pairwise_coverage.csv", (
        {"modality_a": a, "modality_b": b, "intersection": len(x & y), "union": len(x | y)}
        for (a, x), (b, y) in itertools.combinations({**flags, **new}.items(), 2)
    ))
    return result, {name: len(ids) for name, ids in flags.items()}


def build_reports(out, counts, walley, ppi, coexp, gw, coverage_rows):
    reports = out / "reports"
    y, p = (ppi[k] for k in ("experimental_y2h", "predicted_string"))
    h, f = gw[HEIGHT], gw[FLOWER]
    (reports / "data_inventory.md").write_text(
        "# 数据资产清单\n\n"
        "数据表见 `data/metadata/data_inventory.csv`。原始 GEO 和 Figshare 文件保留在 `data/raw/`，"
        "本地研究文件保持只读。旧文献 gene_features 仅含一个约 5,000 基因的子集。旧 Sekhon 图导出只有条件标签和稀疏正值记录。"
        "它们均未作为本轮模型输入。Walley 的原始节间和分生组织 FPKM 单独处理，避免将组织标签相似的旧 Sekhon 图当作独立重复。"
        "qTeller 官方原生 v5 FPKM 目录已定位。CyVerse 目录页面只有网页，DAV 文件列表超时，"
        "本轮未取得该目录的完整矩阵与配套样本表。STRING 的直接下载资源用于核查，当前保存的 STRING 衍生网络来自作者发布的 B73 物理预测表。\n",
        encoding="utf-8")
    (reports / "expression_report.md").write_text(
        f"# B73 RNA-seq 表达\n\nGEO 发布 {counts['samples']} 个 RNA 样本列、{counts['source_data_lines']:,} 条数据行。"
        f"隔离 {counts['malformed_source_lines']} 条字段数异常的数据行，原始压缩包保留。"
        f"严格跨版本映射后有数值的 v5 基因为 **{counts['mapped_genes_with_values']:,}/44,303**。"
        f"保留 {counts['observed_zeros']:,} 个源文件显式零及 {counts['mapped_sample_missing']:,} 个已映射但样本值缺失的单元。"
        "源数据说明使用 AGPv4 比对，矩阵实际同时含旧 ID。v3 需逐步往返唯一才纳入。任何多个源行映射到同一目标的情况均排除。"
        "样本单位均为 TPM。提供每列原值、log1p TPM 和可空的正值标记。原始零表示源表报告值为零。\n\n"
        "- 株高相关组织为 V6 茎与节间，及 V1、V3、V4 茎尖分生组织。\n"
        "- 花期相关组织为 V1、V3、V4 茎尖分生组织，2/5 mm 与 1 cm 幼穗，2 mm 与 1 cm 雄穗和未定阶段花序。穗叶及苞叶年龄未登记，不能当作已确认的生殖期叶片。\n\n"
        "各组织/阶段只有单库，植株编号、独立重复和批次未齐。保留样本级强度，未生成组织特异性、发育趋势推断、跨组织差异统计。"
        "同一研究的 IntegrativeNetworkMap 曾使用本来源表达和互作研究花期。历史花期来源需整组屏蔽。 [GEO 原始记录](" + GEO_PAGE + ")\n\n"
        f"独立 Walley FPKM 表有 {walley['sample_columns']} 列，GEO/SRA 有 {walley['geo_libraries']} 个文库。"
        f"{walley['verified_group_columns']} 列可按列名和同组样本数对应到两段节间及营养茎尖分生组织，尚无逐列 GSM 对照。"
        f"用基因 ID 旧版交叉引用及去歧义后，{walley['mapped_genes']:,} 个 v5 基因可提供组内 FPKM 中位数。"
        "源比对使用 RefGen_v2，旧基因名称通过官方旧版表桥接。未转换源坐标。其余列保留数值和未解析状态，仅供审计。"
        "FPKM 组内汇总和 Han TPM 保持两个特征块。 [Walley GEO 原始记录](" + WALLEY_PAGE + ")\n",
        encoding="utf-8")
    (reports / "coexpression_report.md").write_text(
        f"# 共表达准入\n\n{coexp['n_strata']} 个组织/阶段分层，任一分层最多 {coexp['max_reported_libraries_per_stratum']} 个文库。"
        f"Walley 可核实的组级列最多 {walley['max_group_libraries']} 个，缺少逐列对应和批次。"
        "无法确认足量可比较的独立生物学样本，构建边数为 0。跨组织混合不能补足独立样本。"
        "未拟合 Spearman 网络或 WGCNA。下一步需获取同组织、阶段和处理下的独立样本，先预注册筛选与稳定性检验。\n",
        encoding="utf-8")
    (reports / "ppi_report.md").write_text(
        f"# B73 互作网络\n\n| 来源 | 基因边 | B73 v5 基因覆盖 | 最大分量 | 最大度 |\n|---|---:|---:|---:|---:|\n"
        f"| GEO RLL-Y2H 实验基因对 | {y['graph_edges']:,} | {y['graph_covered_genes']:,} | {y['largest_component']:,} | {y['max_degree']:,} |\n"
        f"| Poretsky B73 STRING 物理关联预测 | {p['graph_edges']:,} | {p['graph_covered_genes']:,} | {p['largest_component']:,} | {p['max_degree']:,} |\n\n"
        f"两源同一无向基因对 {ppi['shared_gene_pairs']:,} 个，覆盖基因交集 {ppi['shared_covered_genes']:,} 个。"
        "保留两个独立文件，原始重复及来源行可追溯。Y2H 文件发布的是基因对，蛋白亚型、逐对打分、BiFC 验证及原始文库未随该表提供。"
        "Poretsky 只提取作者原始 B73 网络，未导入 GO 富集、性状候选、共表达整合或核心/泛网络。"
        f"其来源权重已在 0 到 1 之间，{p['unique_unordered_edges'] - p['graph_edges']} 条源权重为零的边只保留在证据表。"
        "无法拆分实验、数据库、转移、文本等证据渠道，也无法从基因端点还原蛋白亚型。"
        "因此作为预测物理关联对照，等待渠道核验和同研究依赖筛查。STRING functional 和 physical 下载需要分开处理。 "
        "[Poretsky 数据及许可](" + FIGSHARE + ") · [STRING 证据说明](https://string-db.org/cgi/info)\n",
        encoding="utf-8")
    (reports / "gwas_report.md").write_text(
        f"# 株高与花期关联证据\n\n株高 {h['records']:,} 行、{h['genes']:,} 个有映射的候选基因。"
        f"花期 {f['records']:,} 行、{f['genes']:,} 个有映射的候选基因。"
        f"分别有 {h['doi_records']:,} 和 {f['doi_records']:,} 行补入已核验或本地唯一 DOI，"
        f"{h['v5_coordinate_records']:,} 和 {f['v5_coordinate_records']:,} 行保留 B73 v5 坐标。"
        "合并了原始位置、效应等位、P 值、研究、样本量、群体、出版年及映射依据。"
        "实验功能锚点另表。Atlas 位点与基因对应只按统计或位置证据保留。\n\n"
        f"株高有 {h['overlap_flags'].get('overlaps_height_seed_study', 0):,} 行与原种子研究 ID 重合。"
        "另外逐行保留来源行、PMID、群体文本与坐标重叠标记。相同文本只能提示重用，缺少样本 accession 时无法证明独立。"
        "当前无经核实的有符号效应量或 LD 边界。原文 QTL 名称与坐标区间分开。"
        "Zhan 等的 B73×Mo17 eQTL 研究明确提示参考基因组比对偏差，本轮未取得可作为本项目特征的逐位点独立记录。"
        "全部目标 GWAS 及相关证据仅供审计或按折屏蔽。\n",
        encoding="utf-8")
    lines = [
        "# MaizeGene v0.6 数据增强与特征准入", "",
        "本轮只构建与核验数据。后续排序优先比较原有 Domain 基线和可追溯的组织表达。"
        "同一研究的表达与 Y2H 分别做消融，花期历史队列先屏蔽该研究来源。"
        "Poretsky B73 网络先做渠道和来源审计。目标 GWAS 只作证据和来源屏蔽。", "",
        "| 模态 | B73 v5 覆盖 | 与 Domain 重叠 | 与 Ortholog 重叠 | 与 Pan 重叠 | 超出三者并集 |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for row in coverage_rows:
        lines.append("| {modality} | {covered:,} | {overlap_domain:,} | {overlap_ortholog:,} | {overlap_pan:,} | {outside_original_three_union:,} |".format(**row))
    lines += [
        "", "## 准入与来源约束", "",
        "- 原有 Domain、Ortholog、Pan 沿用冻结接口。",
        "- Walley 的节间与营养分生组织 FPKM 中位数可作为另一来源的候选特征，在来源核验后的开发折分别比较。"
        "保留 v2 旧编号桥接限制和组级对应限制。",
        "- GEO TPM 样本强度与 Y2H 可在通过来源核验的株高开发折分别试验。对既有广义花期，先整源屏蔽 GSE160288。"
        "历史 IntegrativeNetworkMap 使用同源数据开展花期候选学习，已核验功能论文与历史训练标签来源需要分别登记。",
        "- 预测物理关联缺少逐边证据渠道，保留研究对照。作者对 Han 花期案例的下游验证没有并入本表。",
        "- 共表达、组织特异性、阶段趋势、LD 和 eQTL 暂无合格输入。",
        "- 同研究或位点产生的目标 GWAS 特征和训练标签会造成泄漏。未纳入模型特征白名单。"
        "可用性表用于覆盖审计，目标证据覆盖字段也不能用于排序。",
        "", "下一轮应先固定外部验证研究和来源隔离规则，再做单源增益比较。无须先把所有新来源融合。", "",
    ]
    (reports / "feature_readiness_report.md").write_text("\n".join(lines), encoding="utf-8")


def main(project, raw, output):
    mapping = Mapping(project)
    feature_path = project / "experiments/gene_function_v1/run_20261109_snapshot_proxy/data/features.parquet"
    out = output.resolve()
    experiments = project / "experiments"
    if out.is_relative_to(project) and not out.is_relative_to(experiments / "gene_trait_v1/feature_enrichment_v0_6"):
        raise ValueError("Formal output must be under the new v0.6 experiment directory")
    out.mkdir(parents=True, exist_ok=False)
    for name in ("raw", "metadata", "expression", "coexpression", "ppi", "gwas"):
        (out / "data" / name).mkdir(parents=True)
    (out / "reports").mkdir()
    (out / "manifests").mkdir()
    acquired = copy_raw(raw, out)
    source = out / "data/raw"
    expression, samples, expr_stats = build_expression(source, out, mapping)
    print("Expression:", expr_stats, flush=True)
    walley_genes, walley = build_walley(source, out, mapping)
    print("Walley expression:", walley, flush=True)
    coexpr = audit_coexpression(samples, out)
    coexpr["walley_max_group_libraries"] = walley["max_group_libraries"]
    ppi_genes, ppi_stats = build_ppi(source, out, mapping)
    print("Networks:", ppi_stats, flush=True)
    gwas_genes, gw_stats, gw_inputs = build_gwas(project, out, mapping)
    print("GWAS:", gw_stats, flush=True)
    new = {"geo_expression": expression, "walley_expression": walley_genes, **ppi_genes, "gwas_height_evidence": gwas_genes[HEIGHT],
           "gwas_flowering_evidence": gwas_genes[FLOWER], "coexpression": set(), "eqtl": set()}
    coverage_rows, base_coverage = coverage(out, mapping.genes, feature_path, new)
    trait_root = project / "experiments/gene_trait_v1"
    local_export = project / "data/maizegdb/supplementary/expression/edges_gene_expression.csv"
    old_feature = project / "maize_literature/01_数据/02_清洗数据/delivery_v1_0/gene_features.parquet"
    import pyarrow.parquet as pq
    old_feature_n = pq.ParquetFile(old_feature).metadata.num_rows
    inventory = [
        {"data_name": "GEO_B73_totalRNA", "path": "data/raw/expression_tpm.gz", "format": "gzip TSV",
         "assembly": "AGPv4 with mixed gene namespaces; strict B73 v5 mapped", "samples": len(samples),
         "genes": len(expression), "source": GEO_PAGE, "model_status": "conditional height; block in historical flowering"},
        {"data_name": "GEO_Y2H", "path": "data/raw/ppi_y2h.gz", "format": "gzip TSV", "assembly": "strict B73 v5 mapped",
         "genes": len(ppi_genes["experimental_y2h"]), "source": GEO_PAGE, "model_status": "conditional height; block in historical flowering"},
        {"data_name": "Walley_FPKM", "path": "data/raw/walley_fpkm.gz", "format": "gzip TSV", "assembly": "RefGen_v2 with legacy ID crosswalk to v5",
         "samples": walley["sample_columns"], "genes": len(walley_genes), "source": WALLEY_PAGE,
         "model_status": "conditional development; named group medians only"},
        {"data_name": "Poretsky_B73", "path": "data/raw/poretsky.cys", "format": "Cytoscape ZIP", "assembly": "B73 v5",
         "genes": len(ppi_genes["predicted_string"]), "source": FIGSHARE, "model_status": "research_only_unresolved_channel"},
        {"data_name": "Sekhon_graph_export", "path": str(local_export), "format": "CSV", "assembly": "B73 v4 to v5",
         "samples": "23 labels, biological sample count unknown", "genes": 30485, "source": "MaizeGDB graph export",
         "model_status": "exclude; sparse censored positives, missing raw sample and mapping records"},
        {"data_name": "old_literature_gene_features", "path": str(old_feature), "format": "Parquet", "assembly": "see old build",
         "genes": old_feature_n, "source": "local legacy feature subset", "model_status": "exclude from genome-wide feature build"},
        {"data_name": "frozen_original_modalities", "path": str(feature_path), "format": "Parquet", "assembly": "B73 v5",
         "genes": 44303, "source": "MaizeGDB and Compara; frozen v0.5-compatible feature matrix", "model_status": "baseline"},
        {"data_name": "target_atlas_audit", "path": str(gw_inputs[0]), "format": "CSV", "assembly": "B73 v4 and v5",
         "genes": len(gwas_genes[HEIGHT] | gwas_genes[FLOWER]), "source": "GWAS Atlas 2.0",
         "model_status": "audit only; targets and seed sources overlap"},
        {"data_name": "native_qTeller", "path": "data/raw/qteller_list.html", "format": "HTML", "assembly": "B73 v5",
         "source": acquired["qteller_list.html"]["url"], "model_status": "portal retrieved; matrix not acquired"},
        {"data_name": "literature_trait_labels", "path": str(old_feature.with_name("gene_trait_labels.csv")),
         "format": "CSV", "assembly": "mixed source IDs", "source": "frozen literature delivery",
         "model_status": "target label source; not an input modality"},
    ]
    write_csv(out / "data/metadata/data_inventory.csv", inventory)
    local_files = [mapping.gene_file, mapping.old_to_v4, mapping.v4_to_v5, feature_path, old_feature,
                   trait_root / "height_ranker_v0_2/feature_audit/expression_feature_audit.md", *gw_inputs]
    write_json(out / "manifests/input_manifest.json", {
        "version": "feature_enrichment_v0_6", "external_sources": acquired,
        "local_input_sha256": {str(p): sha(p) for p in local_files},
        "source_checks": {"native_qteller_web_directory": "HTML only", "native_qteller_dav": "read timeout",
                          "string": "official channels reviewed; derived B73 file obtained from authors",
                          "walley_ebi_baseline_attempt": "EBI matrix 404 and design 400; original GEO and SRA acquired",
                          "eqtl": "discovery only; no admitted row-level data",
                          "eqtl_primary_lead": "https://doi.org/10.1186/s12864-021-07577-3"},
        "runtime": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
                    "pyarrow": pyarrow.__version__, "scipy": scipy.__version__},
    })
    write_json(out / "manifests/feature_manifest.json", {
        "n_b73_v5_genes": 44303, "gene_order": "data/metadata/b73_gene_order.csv",
        "expression": expr_stats, "walley_expression": walley, "ppi": ppi_stats, "coexpression": coexpr, "gwas": gw_stats, "original_coverage": base_coverage,
        "sources_and_gates": [
            {"id": "GSE160288_expression", "path": "data/expression/geo_gene_features.parquet", "publication": HAN_DOI,
             "group": "Han_2022_B73_IntegrativeNetworkMap", "height": "conditional_development_only",
             "historical_flowering": "exclude_entire_source", "training_column_patterns": ["log1p_tpm_*"]},
            {"id": "GSE160288_Y2H", "path": "data/ppi/geo_y2h_adjacency.npz", "publication": HAN_DOI,
             "group": "Han_2022_B73_IntegrativeNetworkMap", "height": "conditional_development_only",
             "historical_flowering": "exclude_entire_source"},
            {"id": "GSE50191_expression", "path": "data/expression/walley_gene_features.parquet", "publication": WALLEY_DOI,
             "group": "Walley_2016_B73_developmental_atlas", "all_traits": "conditional_development_only_group_medians",
             "training_column_patterns": ["log1p_fpkm_median_*"]},
            {"id": "Poretsky_B73_STRING", "path": "data/ppi/poretsky_b73_adjacency.npz",
             "publication": "10.1093/g3journal/jkae059", "group": "Poretsky_2024_STRING_B73", "all_traits": "research_only_unresolved_channels"},
            {"id": "target_gwas", "path": "data/gwas/target_trait_association_evidence.csv", "all_traits": "never_train_directly"},
            {"id": "availability", "path": "data/metadata/gene_modality_availability.parquet", "all_traits": "audit_only"},
        ],
        "null_policy": {"expression": "unreported/null; zero only when source numeric zero; gene mapping state separate",
                        "network": "no mapped edge does not imply confirmed noninteraction", "gwas": "unavailable effect or LD stays null"},
        "predictor_trained": False,
    })
    build_reports(out, expr_stats, walley, ppi_stats, coexpr, gw_stats, coverage_rows)
    for p in HERE.iterdir():
        if p.is_file() and (p.suffix == ".py" or p.name in {"README.md", "git_status_before.txt"}):
            shutil.copy2(p, out / p.name)
    sums = out / "manifests/SHA256SUMS.txt"
    sums.write_text("".join(f"{sha(p)}  {p.relative_to(out).as_posix()}\n"
                            for p in sorted(out.rglob("*")) if p.is_file()), encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path(r"D:\cyq\maizeGene"))
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    main(args.project.resolve(), args.raw.resolve(), args.output.resolve())
