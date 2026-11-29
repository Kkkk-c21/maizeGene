from collections import Counter, defaultdict
from pathlib import Path
import hashlib
import json
import re
import sys

import numpy as np
import pandas as pd

ROOT = Path(r"D:\cyq\maizeGene")
EXP = ROOT / "experiments"
OUT = EXP / "maize_trait_kg_v0_2"
V1 = EXP / "maize_trait_kg_v0_1"
LEGACY = EXP / "gene_trait_v1"
MULTI = EXP / "multi_trait_prediction_v1"
ATLAS = LEGACY / "external_gwas_audit"
CUBIC = MULTI / "flowering_reproduction/figure_reproduction_v1/references/ED9a_external"
FEAT = LEGACY / "feature_enrichment_v0_6/data"
BASE = ROOT / "data/maizegdb"
PACKAGE = ROOT / "collaboration/MaizeGene_24Traits_Prediction_Base_v1/data"
ATLAS_URL = "https://ngdc.cncb.ac.cn/gwas/download"
CUBIC_DOI = "https://doi.org/10.1186/s13059-020-1930-x"
CUBIC_DATA = "https://doi.org/10.6084/m9.figshare.12220367.v1"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199932"
NA = "NA"
GENE = r"Zm00001eb[0-9]{6}"
OLD = r"Zm00001d[0-9]{6}"
EMPTY = ["", "-", "—", "–", ".", "na", "n/a", "none", "null", "nan", "not available"]
OUTPUTS = ("gwas_data_inventory.csv", "multiomics_feature_inventory.csv",
           "maize_feature_store_resources.csv", "trait_modeling_eligibility.csv")

def read(path, **opts):
    return pd.read_csv(path, encoding="utf-8-sig", low_memory=False, **opts)

def clean(series):
    values = series.astype("string").str.strip()
    return values.mask(values.str.lower().isin(EMPTY))

def distinct(series):
    return sorted(set(clean(series).dropna().astype(str)))

def joined(series):
    return " | ".join(distinct(series))

def genes_in(series):
    return set(re.findall(GENE, "\n".join(series.dropna().astype(str))))

def existing(path):
    if not path.is_file():
        raise FileNotFoundError(path)
    return str(path)

def progress(s):
    print(s, flush=True)

def atlas_inventory(registry):
    path = LEGACY / "height_ranker_v0_1/inputs/gwas_association_result_for_maize.txt.gz"
    raw = read(path, sep="\t", dtype=str)
    audit_path = ATLAS / "gwas_evidence_levels.csv"
    a = read(audit_path, dtype={"source_tsv_line": int, "b73_v4_chr_original": str, "pmid": str})
    fingerprint = hashlib.sha256(path.read_bytes()).hexdigest()
    manifest = json.loads((ATLAS / "gwas_source_manifest.json").read_text(encoding="utf-8-sig"))
    assert fingerprint == manifest["compressed_sha256_verified"]
    assert len(raw) == len(a) and a.source_tsv_line.tolist() == list(range(2, len(raw) + 2))
    assert raw["Trait accession"].astype(str).tolist() == a.trait_accession.astype(str).tolist()
    assert raw["#GaP_id"].tolist() == a.atlas_gap_id.astype(str).tolist()
    coverage = read(MULTI / "trait_evidence/local_gwas_trait_coverage.csv")
    assert set(coverage.trait_accession) == set(raw["Trait accession"]) and len(coverage) == 321
    cross = registry[registry.record_scope.eq("GWAS_EXTENSION")].set_index("trait_id")
    rows = []

    def record(d, scope, accession="", trait="", study=""):
        coord = ["b73_v4_chr_original", "b73_v4_pos_1based"]
        reciprocal = d[d.b73_v5_coordinate_status.eq("unique_reciprocal_coordinate")]
        passed = d[d.study_significance_status.str.startswith("passes_", na=False)]
        focal = genes_in(passed.priority_single_intragenic_gene_ids)
        source_pop = joined(d.population_original)
        cross_row = cross.loc["gwas:" + accession] if accession else None
        return dict(
            resource="CNCB GWAS Atlas maize", audit_scope=scope, trait_key=accession,
            trait_name=trait, trait_definition="原文件 Trait/PPTO；按原研究复核表型测量和发育时期",
            canonical_trait_id=cross_row.canonical_trait_id if cross_row is not None else "",
            endpoint_crosswalk=cross_row.crosswalk_status if cross_row is not None else "",
            source_file=existing(path), audit_or_method_file=existing(audit_path), source_url=ATLAS_URL,
            source_file_bytes=path.stat().st_size, source_sha256=fingerprint,
            data_type="reported_associated_variants", records=len(d),
            input_fields=" | ".join(raw.columns), study_ids=study or joined(d.study_id),
            publication_ids=joined(d.pmid), study_count=d.study_id.nunique(),
            publication_count=d.pmid.nunique(), population=source_pop,
            environment=joined(d.environment_original), condition=joined(d.sampling_condition_original),
            variant_id_field="#GaP_id 为 Atlas 记录号；Reported location 保留源位点文本；无规范 REF/ALT",
            coordinate_fields="Chr; Pos; Ref ver; Reported location",
            assembly="Atlas 标准坐标 B73 RefGen v4；原研究版本见 Reported location",
            distinct_coordinate_count=d.dropna(subset=coord)[coord].drop_duplicates().shape[0],
            v5_coordinate_count=reciprocal[coord].dropna().drop_duplicates().shape[0],
            v5_coordinate_method="冻结审计的 Ensembl 双向唯一坐标转换；未核验等位基因身份",
            numerical_p_rows=d.p_value_status.eq("numeric").sum(),
            source_threshold="PMID 30803125 P≤6e-6 已核实" if len(passed) else "未逐研究核实；描述阈值仅用于筛选",
            source_threshold_confirmed_rows=len(passed),
            effect="效应等位基因、频率、R²部分有；效应大小和SE未结构化",
            ld_or_interval="无可直接使用的LD或区间边界；R²为表型解释指标；QTL文本未经作区间使用",
            independent_locus_count=NA, genomewide_summary_stats="NO",
            candidate_assignment="原字段 Reported gene(S)；历史核验优先层为原报告单基因且双向位点位于其基因体",
            mapped_reported_v5_genes=len(genes_in(d.mapped_candidate_gene_ids)),
            conservative_weak_seed_count=len(focal), conservative_weak_seed_ids=" | ".join(sorted(focal)),
            associated_gene_scope="仅原报告身份通过历史唯一映射的基因；无最近基因回填",
            admission_note="仅确认来源阈值且基因映射通过的子集作探索弱种子；其他记录先补端点、阈值、基因归属和LD")
    rows.append(record(a, "SOURCE"))
    for (acc, name), d in a.groupby(["trait_accession", "atlas_trait"], sort=True):
        rows.append(record(d, "ONTOLOGY_TERM", acc, name))
        for study, sub in d.groupby("study_id", dropna=False):
            rows.append(record(sub, "STUDY_TERM", acc, name, str(study)))
    assert sum(r["records"] for r in rows if r["audit_scope"] == "STUDY_TERM") == len(raw)
    return rows, a

CUBIC_TRAITS = {
    "DTT": "播种至半数植株抽雄", "DTA": "播种至半数植株散粉", "DTS": "播种至半数植株吐丝",
    "ATI": "散粉与抽雄间隔", "STI": "吐丝与抽雄间隔", "SAI": "吐丝与散粉间隔",
    "PH": "地面至雄穗顶高度", "EH": "地面至最上部果穗着生节高度", "ELL": "穗位叶直线长",
    "ELW": "穗位叶最大宽度", "LNAE": "穗位以上叶或节数（含穗位叶）",
    "LNBE": "穗位以下叶或节数（不含穗位叶）", "TBN": "一级雄穗分枝数",
    "TL": "雄穗主轴直线长", "EW": "穗重", "ED": "穗径", "EL": "穗长",
    "ERN": "穗行数", "KNPR": "每行粒数", "KNPE": "每穗粒数",
    "KWPE": "每穗粒重", "CW": "穗轴重", "LBT": "秃尖长",
}
CUBIC_CORE = {
    "DTA": "days_to_anthesis", "DTS": "days_to_silking", "DTT": "days_to_tassel",
    "SAI": "anthesis_silking_interval", "PH": "plant_height_mature", "EH": "ear_height",
    "TBN": "tassel_branch_number", "EL": "ear_length", "KNPE": "kernel_number_per_ear",
    "KNPR": "kernel_number_per_row",
}

def cubic_inventory():
    data = []
    base = dict(resource="CUBIC Liu et al. 2020", audit_scope="AUTHOR_TRAIT",
                source_url=CUBIC_DATA, publication_ids=CUBIC_DOI, study_count=1, publication_count=1,
                population="CUBIC，1,404系，24个创始系",
                environment="2014年北方5个地点；论文关联分析使用跨环境BLUP",
                condition="共享群体；sGWAS与hGWAS不可相互作为外部留出",
                assembly="B73 v3.25（论文方法，工作簿不含版本列）",
                genomewide_summary_stats="NO", independent_locus_count=NA,
                v5_coordinate_count=NA, mapped_reported_v5_genes=NA,
                v5_coordinate_method="未获得本地候选区间逐段 v3→v5 验证及完整每区间基因表",
                audit_or_method_file=existing(CUBIC / "cubic_publisher.html"))
    for method in ("s", "h"):
        path = CUBIC / f"figshare_QTL information via {method}GWAS.xlsx"
        d = pd.read_excel(path, header=1)
        d.columns = d.columns.str.strip()
        marker = "Peak SNP" if method == "s" else "Peak bin"
        valid = d[["Chr", "Start", "End"]].apply(pd.to_numeric, errors="coerce")
        good = valid.notna().all(axis=1) & valid.Start.le(valid.End) & clean(d[marker]).notna()
        d = d[good].copy()
        assert set(d.Trait).issubset(CUBIC_TRAITS)
        expected = 355 if method == "s" else 421
        assert len(d) == expected, (method, len(d), expected)
        for code, g in d.groupby("Trait"):
            data.append(dict(base, trait_key=code, trait_name=code, trait_definition=CUBIC_TRAITS[code],
                canonical_trait_id=CUBIC_CORE.get(code, ""), source_file=existing(path),
                source_file_bytes=path.stat().st_size, input_fields=" | ".join(d.columns), records=len(g),
                data_type="LD_defined_association_interval" if method == "s" else "QTL_interval",
                variant_id_field=marker, coordinate_fields="Chr; Start; End",
                distinct_coordinate_count=g[["Chr", "Start", "End"]].drop_duplicates().shape[0],
                numerical_p_rows=pd.to_numeric(g["P"], errors="coerce").notna().sum() if method == "s" else NA,
                source_threshold="P ≤ 1.23e-8，按论文的sQTL峰和LD定义" if method == "s" else "LRT ≥ 7.1，按论文hGWAS",
                effect="Additive effect/normalized additive effect/PVE；无SE" if method == "s" else "LRT/PVE；无SE或带方向的单SNP效应",
                ld_or_interval="作者sQTL LD与扩展区间" if method == "s" else "作者IBD单倍型区间",
                candidate_assignment="Gene_counts为区间内基因计数；Genes为部分注释；无完整逐QTL候选名单",
                admission_note="B候选资源，需完成原版区间对基因和严格v5映射；跨方法去重和位点隔离待核实"))
    path = CUBIC / "cubic_sigSNP_svMLM.txt"
    d = read(path, sep="\t", dtype=str)
    d = d[pd.to_numeric(d.Site, errors="coerce").notna() & pd.to_numeric(d.p, errors="coerce").notna()]
    for code, g in d.groupby("Trait"):
        pvals = pd.to_numeric(g.p)
        data.append(dict(base, trait_key=code, trait_name=code,
            trait_definition=CUBIC_TRAITS.get(code, "显著SNP归档额外代码；具体表型待核实"),
            canonical_trait_id=CUBIC_CORE.get(code, ""), source_file=existing(path),
            source_file_bytes=path.stat().st_size, input_fields=" | ".join(d.columns), records=len(g),
            data_type="reported_significant_SNP_list", variant_id_field="Marker",
            coordinate_fields="Locus; Site", distinct_coordinate_count=g[["Locus", "Site"]].drop_duplicates().shape[0],
            numerical_p_rows=len(g), source_threshold="论文sGWAS阈值1.23e-8；额外代码不外推表型或筛选协议",
            source_threshold_confirmed_rows=int(pvals.le(1.23e-8).sum()) if code in CUBIC_TRAITS else NA,
            effect="markerR2；无beta/SE", ld_or_interval="仅点坐标；用原独立方法或参考LD判定同位点",
            candidate_assignment="文件无基因列；需同版本基因注释或作者归属",
            admission_note="数据归档为显著SNP；本表保留原始记录，阈值计数单列"))
    return data

def gene_lists():
    p = MULTI / "kernel_TBN_evidence_weighted_optimization_v1/weak_seed_execution_20261127_v2/results/weak_seed_admission_all560.csv"
    w = read(p, dtype=str)
    out = []
    for label, group in w.groupby("trait"):
        admitted = group[group.admitted.str.lower().eq("true")]
        out.append(dict(resource="历史弱种子原文核查", audit_scope="SOURCE_TRAIT", trait_key=label,
            trait_name=label, source_file=existing(p), data_type="candidate_gene_list",
            source_file_bytes=p.stat().st_size, input_fields=" | ".join(w.columns),
            records=len(group), trait_definition=joined(group.reported_endpoints),
            publication_ids=joined(group.PMID), source_url=joined(admitted.source_url) or "见逐行 source_url/DOI",
            source_threshold=joined(admitted.original_threshold) or NA, effect="逐候选效应和SE未完整核实",
            candidate_assignment="历史作者归属查证；admitted 结论保留",
            mapped_reported_v5_genes=len(genes_in(group.gene_id_v5)),
            strict_network_common_candidate_count=len(genes_in(group.loc[group.strict_common.str.lower().eq("true"), "gene_id_v5"])),
            conservative_weak_seed_count=len(genes_in(admitted.gene_id_v5)),
            conservative_weak_seed_ids=" | ".join(sorted(genes_in(admitted.gene_id_v5))),
            genomewide_summary_stats="NO", independent_locus_count=NA,
            ld_or_interval="入选候选仍缺逐位点LD/效应；相邻粒重、粒宽等端点不能代替籽粒发育",
            admission_note="作者端点及归属审查通过的子集可以作为探索弱种子；不作外部答案"))
    p = MULTI / "plant_height_prediction_v1/PH_evidence_registry.csv"
    ph = read(p, dtype=str)
    qtl = clean(ph.reported_QTL_raw_field)
    start = pd.to_numeric(ph.QTL_interval_start, errors="coerce")
    end = pd.to_numeric(ph.QTL_interval_end, errors="coerce")
    g = ph[ph.evidence_class.str.contains("genetic|GWAS|QTL|association", case=False, na=False)]
    out.append(dict(resource="历史株高遗传关联证据", audit_scope="SOURCE_TRAIT", trait_key="PH",
        trait_name="株高及相关测量", source_file=existing(p), source_file_bytes=p.stat().st_size,
        data_type="candidate_gene_list", records=len(g), input_fields=" | ".join(ph.columns),
        trait_definition="成熟株高与穗位高、节间和苗期高度分开",
        source_url="见逐行来源；多条与Atlas重叠", candidate_assignment="与历史模型选种与标签隔离",
        mapped_reported_v5_genes=len(genes_in(g.gene_id_v5)),
        conservative_weak_seed_count=NA, genomewide_summary_stats="NO", independent_locus_count=NA,
        ld_or_interval=f"QTL 字段有效文本 {int(qtl.notna().sum())}，有序坐标区间 {int((start.notna() & end.notna() & start.le(end)).sum())}",
        admission_note="既有29株高种子用于历史打分；留出不能再用同一来源"))
    return out

def curated_study_index():
    path = MULTI / "trait_evidence/evidence_records.csv"
    d = read(path, dtype=str)
    out = []
    for r in d.loc[d.evidence_level.eq("P2")].itertuples():
        out.append(dict(resource="v0.1正式矩阵遗传证据索引", audit_scope="CURATED_SOURCE_POINTER",
            trait_key=r.trait, trait_name=r.trait, study_ids=r.source_id,
            publication_ids=r.doi, source_url=r.source_url, source_file=existing(path),
            source_file_bytes=path.stat().st_size, records=1,
            data_type="study_pointer_only", candidate_assignment=r.validation_method,
            trait_definition=r.claim, input_fields="trait | evidence_id | source_id | DOI | claim | evidence_unit | gene_id",
            original_record_locator=r.evidence_id, genomewide_summary_stats="未确认",
            independent_locus_count=NA,
            mapped_reported_v5_genes=len(genes_in(pd.Series([r.b73_v5_gene_id]))),
            admission_note="原文定位线索与证据单位分开；证据卡未提供全量位点或候选清单，不能按记录数推算位点和基因"))
    return out

def feature_inventory():
    universe = set(read(BASE / "core/nodes_gene.csv", usecols=["gene_id"]).gene_id)
    assert len(universe) == 44303 and all(re.fullmatch(GENE, x) for x in universe)
    pairs = pd.read_csv(BASE / "supplementary/xref/B73v4_to_B73v5_official.tsv", sep="\t", names=["old","new"], dtype=str)
    forward, back = defaultdict(set), defaultdict(set)
    for a, b in pairs.itertuples(index=False, name=None):
        for target in re.findall(GENE, str(b)):
            if re.fullmatch(OLD, str(a)):
                forward[a].add(target)
                back[target].add(a)
    strict = {a: next(iter(b)) for a, b in forward.items()
              if len(b) == 1 and len(back[next(iter(b))]) == 1 and next(iter(b)) in universe}
    common = read(PACKAGE / "id_mapping/strict_common_identity_25289.csv")
    assert common.gene_id_original.is_unique and common.gene_id_v5.is_unique
    output = []

    def put(name, path, shape, coverage, source, status, version, unit, notes, **opts):
        output.append(dict(feature=name, path=existing(path), file_bytes=path.stat().st_size,
            format="".join(path.suffixes), data_rows=shape[0], data_columns=shape[1],
            source_url=source, data_version=version, row_unit=unit,
            project_gene_universe=len(universe), v5_genes_covered=coverage,
            v5_coverage_fraction=coverage / len(universe) if isinstance(coverage, int) else NA,
            v5_uncovered_fraction=1-coverage/len(universe) if isinstance(coverage,int) else NA,
            use_status=status, notes=notes, **opts))

    def numeric_info(frame, columns):
        values = frame[columns].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        return dict(numeric_cells_missing_fraction=float((~np.isfinite(values)).mean()),
                    numeric_feature_columns=len(columns))

    for file, name in [("GSE199932_slim-transcriptome.tpm.txt", "INM 转录组TPM"),
                       ("GSE199932_translatome.tpm.txt", "INM 翻译组TPM")]:
        path = ROOT / "data/raw/GSE199932" / file
        d = read(path, sep="\t")
        numeric = list(d.columns[1:])
        usable = np.isfinite(d[numeric].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)).any(axis=1)
        mapped = set(d.loc[usable, "gene"].map(strict).dropna())
        put(name,path,d.shape,len(mapped),GEO,"可用：保留实际TPM；严格映射后对齐",
            "AGPv4（转录矩阵含其他命名空间）→ B73 v5 官方基因交叉表双向唯一","基因×样品列",
            "胚、胚乳、籽粒、根、茎、叶、SAM、穗和雄穗；列名含可见发育时点；零为源数值；跨INM边缘特征避免重复计分",
            feature_columns=" | ".join(numeric), input_gene_ids=d.gene.nunique(),
            **numeric_info(d, numeric))

    for name, file, left, right, weight in [
        ("INM lowconf", MULTI/"kernel_development_INM_v1/inputs/GSE199932_edge-slimio-lowconf.txt.gz", "id1", "id2", "TotalWeight-sum"),
        ("INM highconf", ROOT/"data/raw/GSE199932/edge-slimio-highconf.txt", "Source", "Target", "Weight"),
    ]:
        count = 0
        ids = set()
        missing, nonmissing = Counter(), Counter()
        numeric = ["chia-pet", "trans", "ribo", "ppi", weight]
        for chunk in pd.read_csv(file, sep="\t", chunksize=250000, na_values=["na"]):
            count += len(chunk)
            ids.update(chunk[left].dropna().unique())
            ids.update(chunk[right].dropna().unique())
            for col in numeric:
                retained = np.isfinite(pd.to_numeric(chunk[col], errors="coerce")).sum()
                nonmissing[col] += int(retained)
                missing[col] += len(chunk) - int(retained)
        coverage = len({strict[x] for x in ids & strict.keys()})
        corroborated = int(common.gene_id_original.isin(ids).sum())
        put(name,file,(count,7),coverage,GEO,"可用：按边来源分层，网络本身无GWAS目标标签列",
            "AGPv4","互作边", "trans/ribo对应共表达/共翻译；ppi为蛋白互作；缺失通道不同于零；网络由相同INM组学构建",
            input_gene_ids=len(ids), corroborated_project_strict_network_v5_genes=corroborated,
            numeric_cells_missing_fraction=sum(missing.values()) / (count * len(numeric)),
            channel_nonmissing=json.dumps(nonmissing), feature_columns=" | ".join(numeric))

    tables = [
        ("GO 注释", BASE/"relationships/edges_gene_go.csv", "start_id", "GO关系；派生稀疏特征；审核直接目标GO"),
        ("InterPro 蛋白结构域", BASE/"relationships/edges_gene_domain.csv", "start_id", "结构域关系；可编码为稀疏向量；多转录本去重"),
        ("泛基因组", BASE/"relationships/edges_gene_pan_gene.csv", "start_id", "泛基因组关系；可派生组大小与成员计数"),
        ("同源基因", BASE/"supplementary/ortholog/edges_gene_ortholog.csv", "start_id", "同源关系与同一性；统计列派生，空值不能等同无同源"),
        ("组织表达图导出", BASE/"supplementary/expression/edges_gene_expression.csv", "start_id", "稀疏已报告表达；组织矩阵需重新对齐；缺失不能填零；原样品和映射溯源未齐"),
        ("序列索引", BASE/"core/nodes_sequence.csv", "gene_id", "序列元数据，可按序列类别和转录本抽取"),
    ]
    for name, path, key, note in tables:
        d = read(path, dtype=str)
        cols = [k for k in ["value", "length", "target_perc_id"] if k in d.columns]
        details = numeric_info(d, cols) if cols else {}
        if name == "组织表达图导出":
            details["tissue_levels_in_file"] = d.end_id.nunique()
            ids = d.loc[pd.to_numeric(d.value, errors="coerce").notna(), key]
        else:
            ids = d[key]
        put(name,path,d.shape,len(universe & set(ids.dropna())),"https://www.maizegdb.org/" if name!="同源基因" else "https://plants.ensembl.org/Zea_mays/Info/Index",
            "条件使用：溯源与样本审核" if name == "组织表达图导出" else "可用：按记录类型编码",
            "B73 v5 参照ID；其他物种或源版本另列","记录",note,input_gene_ids=ids.nunique(),**details)

    for name, file, key, source, note in [
        ("GEO RNA 基因特征", "expression/geo_gene_features.parquet", "tpm_total", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE160288", "复核是否与INM的同一论文数据重复；原始材料与标签审核"),
        ("Walley RNA组织特征", "expression/walley_gene_features.parquet", "fpkm_median", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50191", "组织中位FPKM；现有处理仅三个已核实名组"),
        ("Domain/同源/泛基因组衍生基线", "", "", "https://www.maizegdb.org/", "use has_domain/has_ortholog/has_pan 分模态覆盖，见补充字段"),
    ]:
        path = FEAT / file if file else EXP/"gene_function_v1/run_20261109_snapshot_proxy/data/features.parquet"
        d = pd.read_parquet(path)
        if key:
            columns = [c for c in d.columns if c.startswith(key)]
            covered = set(d.index[d[columns].notna().any(axis=1)])
            extra = {}
        else:
            columns = list(d.select_dtypes(include="number"))
            flags = ["has_domain","has_ortholog","has_pan"]
            mask = d[flags].fillna(False).astype(bool)
            covered = set(d.loc[mask.any(axis=1), "gene_id"])
            extra = dict(channel_nonmissing=json.dumps({k:int(mask[k].sum()) for k in flags}))
        put(name,path,d.shape,len(covered & universe),source,"可用：注明覆盖/来源",
            "B73 v5，已映射","基因",note,feature_columns=" | ".join(columns),**extra,**numeric_info(d,columns))

    for name, file, url, note in [
        ("实验 Y2H 互作", "geo_y2h_edges.parquet", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE160288", "与INM论文PPI来源重叠；可使用二值边；分数列可缺失"),
        ("STRING 预测互作", "poretsky_b73_edges.parquet", "https://doi.org/10.1093/g3journal/jkae001", "综合证据通道不可拆；研究用途；不能称实验实测")]:
        path = FEAT / "ppi" / file
        d = pd.read_parquet(path)
        covered = (set(d.gene_a.dropna()) | set(d.gene_b.dropna())) & universe
        url = "https://gsajournals.figshare.com/articles/dataset/Supplemental_Material_for_Poretsky_et_al_2024/25301212" if name.startswith("STRING") else url
        put(name,path,d.shape,len(covered),url,"可用：二值邻接" if "Y2H" in name else "仅研究用途：来源审核",
            "B73 v5（Y2H 已严格映射）","边",note,
            **numeric_info(d,["original_score","normalized_score"]))

    seq = BASE/"sequences/sequences.jsonl"
    meta = json.loads((BASE/"sequences/manifest.json").read_text(encoding="utf-8-sig"))
    with seq.open(encoding="utf-8-sig") as f:
        example = json.loads(next(f))
    idx = next(x for x in output if x["feature"] == "序列索引")
    put("原始DNA/CDS/cDNA/蛋白序列",seq,(meta["counts"]["sequences"],len(example)),idx["v5_genes_covered"],
        "https://www.maizegdb.org/","可用：数值序列特征需派生","B73 v5 Zm00001eb.1","序列",
        "行数取同版本本地manifest；检查首条实际序列记录；v5覆盖取对应序列索引",
        feature_columns=" | ".join(example),channel_nonmissing=json.dumps(meta["counts"]))
    output.append(dict(feature="实测蛋白质丰度矩阵",path=NA,use_status="未确认本地可用",
        notes="源TPM翻译组及PPI是不同数据类型；未将其计为直接蛋白丰度。qTeller旧记录只有入口，MFS有23组织/条件的候选数据。"))
    output.append(dict(feature="独立共表达相关系数矩阵",path=NA,use_status="未确认独立矩阵",
        notes="已有INM的trans边和RNA表达矩阵；现有feature enrichment的coexpression仅有样品门控。"))
    return output

def mfs_inventory():
    paper = "https://doi.org/10.1093/database/baad078"
    records = [
        ("原始论文与数据字典说明", paper, "HTML/论文", NA, "论文与出版社内容已核对",
         "14,407基因级特征；序列、结构、RNA、蛋白丰度、染色质、变异统计、相关性及其他特征；B73 v5",
         "论文的特征数量不代表当前下载快照；未确认可下载基因全集行数及与本项目44,303的严格交集。"),
        ("站点特征字典", "https://mfs.maizegdb.org/feature_details", "网页", NA, "字典直连403；保留入口",
         "由论文链接确认入口；未取得独立可下载字典",
         "获取字段名、源accession、组织、计算方法和数据版本后逐列与INM核对"),
        ("官方选择性导出", "https://mfs.maizegdb.org/FAQ", "CSV/XLSX/PDF（表格）", NA, "FAQ确认下载界面",
         "Features中选择专题后使用Download Source或Download All；论文也说明按选定特征导出",
         "建议先导出小规模结构、染色质和蛋白丰度子集；下载文件名、大小及样本未实测"),
        ("Kaggle数据入口", "https://kaggle.com/datasets/332177dbd2271966f2291640acf6f7057bde915d939b3bf67545a5f24a0e3fe3", NA, NA,
         "论文数据可用性声明列出；未单独验证下载",
         "需要核对最新清单、版本、可用条款和API身份认证；无已验证的MFS公开批量API",
         "不将作者声明推定为当前可下载成功"),
        ("作者代码", "https://github.com/shatabdi123/MFS_Application", "GitHub", NA, "公开仓库打开成功",
         "README确认src与Modeling；使用MongoDB后端",
         "应用代码开放与数据接口公开是两回事；没有验证可直接用的公开数据API"),
        ("论文补充包", "https://pmc.ncbi.nlm.nih.gov/articles/PMC10634621/#sup1", "baad078_Supp ZIP", "约5 MB（PMC标注）",
         "PMC索引列出附件；未拉取包体",
         "辅助核查方法与样例；表内容和附录格式未验证","不作为全量特征文件"),
        ("优先试用特征块", "https://academic.oup.com/database/article/doi/10.1093/database/baad078/7374921", "待导出", NA,
         "论文确认公开类别；未实测文件",
         "qTeller RNA 172组织/条件，RNA/蛋白配对23条件；ATAC、甲基化、组蛋白和染色质状态；序列和结构",
         "优先补蛋白丰度、染色质。RNA/表达相关性和序列类与本地潜在重复。PS/CNV/SNP计数查是否复用评估群体。"),
    ]
    return [dict(resource=a,url=b,format=c,reported_file_size=d,verification_status=e,
                 scope_access_or_source=f,overlap_or_limit=g,genome_reference="B73 v5（论文）",
                 project_overlap_gene_count=NA, data_sample_status="未取得实际特征文件的样本",
                 label_leakage_rule="先剔除目标GWAS衍生列、目标注释和同一研究标签；核对NAM等群体和原始组学重用。")
            for a,b,c,d,e,f,g in records]

def eligibility(registry, atlas, gw, evidence, core_ids):
    study = defaultdict(list)
    for r in gw:
        if r["resource"] == "CUBIC Liu et al. 2020" and r["data_type"] in {"LD_defined_association_interval","QTL_interval"}:
            study[r["trait_key"]].append(r)
    rt = registry[registry.record_scope.eq("GWAS_EXTENSION")].copy()
    rt["acc"] = rt.trait_id.str.removeprefix("gwas:")
    salt = next(r for r in gw if r.get("trait_key") == "PPTO:0000577" and r["audit_scope"] == "ONTOLOGY_TERM")
    tbn = next(r for r in gw if r["resource"] == "历史弱种子原文核查" and r["trait_key"] == "TBN")
    primary = {"tassel_branch_number", "days_to_anthesis", "plant_height_mature", "ear_length",
               "kernel_number_per_ear", "ear_height", "salt_tolerance", "grain_oil_content"}
    result = []

    def put(trait, name, definition, d, g, cubic, tag, scope,
            weak="", note="", priority=False):
        cubic_rows = study.get(cubic, [])
        weak_ids = set(re.findall(GENE, weak))
        result.append(dict(trait_id=trait, trait_name=name, phenotype_definition=definition,
            registry_scope=scope, recommended_route=tag, priority=priority,
            atlas_term_count=d.trait_accession.nunique(), atlas_association_records=len(d),
            atlas_source_pmids=d.pmid.nunique(), atlas_v5_reported_gene_count=len(genes_in(d.mapped_candidate_gene_ids)),
            v01_G_records=len(g), v01_G_mapped_v5_gene_count=len(genes_in(g.gene_id_v5)),
            cubic_sQTL_records=sum(r["records"] for r in cubic_rows if r["data_type"]=="LD_defined_association_interval"),
            cubic_hQTL_records=sum(r["records"] for r in cubic_rows if r["data_type"]=="QTL_interval"),
            approved_exploratory_weak_genes=len(weak_ids), approved_exploratory_weak_gene_ids=" | ".join(sorted(weak_ids)),
            genomewide_summary_stats_with_matching_ld="未确认", independent_locus_eval="未准入",
            independent_locus_count=NA, assessment=note,
            evaluation_separation="以研究群体和共享试验为组，合并跨证据重叠位点后按组留出；测试关联不可用于特征、标签、选种或调参"))

    inverse = {v:k for k,v in CUBIC_CORE.items()}
    for t in registry[registry.record_scope.eq("CORE_INVENTORY")].itertuples():
        cur = t.trait_id
        terms = rt.loc[rt.canonical_trait_id.eq(cur), "acc"].tolist()
        if cur == "salt_tolerance":
            terms = sorted(set(terms) | {"PPTO:0000577"})
        d = atlas[atlas.trait_accession.isin(terms)]
        g = evidence[evidence.trait_id.eq(cur)]
        if cur in inverse:
            weakness = tbn["conservative_weak_seed_ids"] if cur == "tassel_branch_number" else ""
            route, note = "B_有作者区间_待映射", "有CUBIC作者区间。补同版本基因坐标、区间成员和严格v5映射；后续位点及群体隔离"
            if weakness:
                route = "C_当前可做探索弱种子_B待映射"
                note += "；另有4个核验通过的候选基因可探索"
            if cur == "plant_height_mature":
                note += "；29个历史种子已用作特征，不能作为独立答案"
        elif cur == "salt_tolerance":
            route, note, weakness = "C_探索弱种子", "原文阈值与唯一报告基因和坐标匹配的保守子集；需核实材料与测量细节，缺独立位点", salt["conservative_weak_seed_ids"]
        elif cur == "kernel_development":
            route, note, weakness = "D_待精确端点", "334个候选主要是粒重、粒宽、穗行数等不同端点；历史弱证据审计无可准入候选", ""
        elif len(d) or len(g):
            route, note, weakness = "C_候选待核验", "有遗传关联线索；先核原研究表型、显著性、基因归属和群体重用；当前无经该门槛批准的弱种子", ""
        else:
            route, note, weakness = "D_待数据", "本轮没有确认可用于该表型的基因级关联资源", ""
        put(cur, t.trait_name_zh, t.phenotype_definition, d, g, inverse.get(cur,""), route, "V01_CORE", weakness, note, cur in primary)
    for code, definition in CUBIC_TRAITS.items():
        if CUBIC_CORE.get(code) in core_ids:
            continue
        put(CUBIC_CORE.get(code, "cubic:" + code), code, definition, atlas.iloc[0:0], evidence.iloc[0:0],
            code, "B_有作者区间_待映射", "CUBIC_EXTENSION",
            note="保留独立端点；补同版本基因坐标和严格v5映射；不能与近义性状直接合并")
    return result

def main():
    sys.stdout.reconfigure(encoding="utf-8")
    if any((OUT / n).exists() for n in OUTPUTS):
        raise FileExistsError("已有准入结果，避免覆盖")
    registry = read(V1 / "trait_registry.csv")
    existing(V1 / "trait_source_manifest.csv")
    e = read(V1 / "gene_trait_evidence.csv", usecols=["trait_id", "unified_evidence_class", "gene_id_v5"])
    e = e[e.unified_evidence_class.eq("G")]
    core = set(registry.loc[registry.record_scope.eq("CORE_INVENTORY"), "trait_id"])
    assert len(core) == 25
    gw, atlas = atlas_inventory(registry)
    progress(f"Atlas 原表及映射联结核对完成：{len(atlas)} 行 / {atlas.trait_accession.nunique()} 个术语")
    gw.extend(cubic_inventory())
    gw.extend(gene_lists())
    gw.extend(curated_study_index())
    features = feature_inventory()
    resources = mfs_inventory()
    eligible = eligibility(registry, atlas, gw, e, core)
    assert len({r["trait_id"] for r in eligible}) == len(eligible)
    assert not any(r.get("genomewide_summary_stats") == "YES" for r in gw)
    assert all(r["independent_locus_eval"] == "未准入" for r in eligible)
    for name, records in zip(OUTPUTS, [gw, features, resources, eligible]):
        table = pd.DataFrame(records)
        table.to_csv(OUT / name, index=False, encoding="utf-8-sig", na_rep=NA)
        progress(f"{name}  {len(table)}行")
    summary = pd.DataFrame(eligible)
    progress(summary.loc[summary.priority,
        ["trait_name","recommended_route","atlas_v5_reported_gene_count","cubic_sQTL_records","cubic_hQTL_records",
         "approved_exploratory_weak_genes","independent_locus_eval"]].to_string(index=False))
    progress(pd.DataFrame(features)[["feature","data_rows","data_columns","v5_genes_covered","numeric_cells_missing_fraction"]].to_string(index=False))
    weak = summary[summary.approved_exploratory_weak_genes.gt(0)]
    progress(f"准入探索弱种子端点 {len(weak)}；基因跨端点去重 {len(genes_in(weak.approved_exploratory_weak_gene_ids))}；独立位点评价端点 0")

if __name__ == "__main__":
    main()


