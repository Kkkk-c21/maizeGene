"""Rebuild the read-only flowering evidence audit into a new directory."""
import argparse
import csv
import hashlib
import itertools
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

import pyarrow
import pyarrow.parquet as pq


SOURCE = Path(__file__).resolve().parent
TRAIT = "PPTO:0000155"
FLOWER = re.compile(r"flowering|anthesis|silking|tass[el]+ing|花期|开花|吐丝|抽雄|散粉", re.I)
ROSTER_URL = "https://github.com/hanlinqian/IntegrativeNetworkMap/blob/INM/Section5/data/traingene-34pos%2B34neg.txt"
INM_PMID, INM_DOI = "36581701", "10.1038/s41588-022-01262-1"


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    fields = list(dict.fromkeys(field for row in rows for field in row))
    with path.open("x", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fields)
        writer.writeheader()
        writer.writerows(rows)


def sha(path, kind="sha256"):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, kind).hexdigest()


def positive(value):
    return str(value).lower() in {"1", "true", "yes"}


def join(values):
    return ";".join(sorted(set(values) - {""}))


def workbook_labels(path):
    namespace = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with ZipFile(path) as book:
        strings = ["".join(item.itertext()) for item in ElementTree.fromstring(book.read("xl/sharedStrings.xml"))]
        sheet = ElementTree.fromstring(book.read("xl/worksheets/sheet1.xml"))
    result = {}
    for row in sheet.findall(".//m:row", namespace)[1:]:
        cells = {}
        for cell in row:
            ref, value = cell.get("r", ""), cell.findtext("m:v", namespaces=namespace)
            column = re.sub(r"\d", "", ref)
            if column in {"A", "B"} and value is not None:
                cells[column] = strings[int(value)] if cell.get("t") == "s" else value
        if cells:
            result[cells["B"]] = cells["A"]
    return result


def definitions(papers):
    rows = [
        ("DTA50_DAP", "Days to anthesis / 散粉开花", "播种至地块50%植株开始散粉", "日历天", "首发目标；另记长短日、地点年份、处理和材料；个体事件和热时分层"),
        ("DTT", "Days to tasseling / 抽雄", "播种或出苗至雄穗达到原文规定的可见或抽出阈值", "天；GDD单列", "保留起点和比例；与散粉分开"),
        ("DTS", "Days to silking / 吐丝", "至花丝露出并达到原文规定的地块比例", "天；GDD单列", "保留起点和比例；与DTA分开"),
        ("ASI", "Anthesis-silking interval / 散粉吐丝间隔", "同一小区及同一单位下DTS减DTA", "有符号天数或GDD", "单独任务；抽雄至吐丝间隔不等价"),
        ("FT_UNSPECIFIED", "Flowering time / 开花时间", "原文没有明确记录事件或阈值的上位表型", "原始单位", "仅检索，不进入首发标签"),
        ("FLORAL_TRANSITION_PROXY", "Floral transition proxy / 花转变代理", "生长点转换或最终叶数", "阶段或叶数", "机制证据单列，不替代日期"),
        ("PHOTOPERIOD_RESPONSE", "Photoperiod response / 光周期响应", "相同终点在长日和短日的差值或原文规定的响应量", "按原文", "不合并单一光周期下的DTA/DTS"),
    ]
    result = [dict(trait_id=a, original_trait=b, definition=c, unit=d, inclusion_rule=e, source="audit protocol") for a,b,c,d,e in rows]
    result[0]["source"] = papers["25714370"]["url"] + " (Methods and S1 File)"
    for pmid, paper in papers.items():
        result.append(dict(trait_id="ATLAS_ENDPOINT_PENDING", original_trait="days to flowering trait", definition=paper["endpoints"],
                           unit="retain primary units", inclusion_rule=paper["locus_review"], pmid=pmid, doi=paper["doi"],
                           source=paper["url"], population=paper["panel"], environment=paper["material_environment"]))
    return result


def build(project, output, roadmap):
    trait = project / "experiments/gene_trait_v1"
    atlas = trait / "external_gwas_audit"
    delivery = project / "maize_literature/01_数据/02_清洗数据/delivery_v1_0"
    paths = {
        "b73_v5_genes": project / "data/maizegdb/core/nodes_gene.csv",
        "cross_reference": project / "data/maizegdb/relationships/edges_gene_xref.csv",
        "features": project / "experiments/gene_function_v1/run_20261109_snapshot_proxy/data/features.parquet",
        "historical_roster": SOURCE / "inm_roster.txt", "historical_training_workbook": SOURCE / "inm_train.xlsx",
        "paper_review": SOURCE / "paper_review.json", "atlas_audit": atlas / "gwas_gene_mapping_audit.csv",
        "atlas_source_manifest": atlas / "gwas_source_manifest.json",
        "atlas_evidence_levels": atlas / "gwas_evidence_levels.csv",
        "literature_labels": delivery / "gene_trait_labels.csv", "literature_evidence": delivery / "gene_trait_evidence.csv",
        "literature_audit": trait / "trait_evidence_tiers.csv",
        "trait_readiness": trait / "trait_model_readiness.csv",
        "height_split": trait / "height_ranker_v0_1/split_manifest.csv",
        "height_ranker": trait / "height_ranker_v0_2/ranker.py",
        "height_config": trait / "height_ranker_v0_2/ranker_config.json",
        "height_manifest": trait / "height_ranker_v0_2/v0_2_run_manifest.json",
        "trait_registry": trait / "multi_trait_v0_3/ranking_registry.json",
    }
    if roadmap is not None:
        paths["roadmap_v1_2"] = roadmap
    review = json.loads(paths["paper_review"].read_text(encoding="utf-8"))
    papers = review["gwas"]
    genes = {row["gene_id"]: row for row in read_csv(paths["b73_v5_genes"])}
    xrefs = defaultdict(set)
    for row in read_csv(paths["cross_reference"]):
        if row["start_id"] in genes and row["type"] == "HAS_B73_VERSION_XREF":
            xrefs[row["end_id"].split(":", 1)[-1]].add(row["start_id"])

    def mapping(raw):
        candidates = {raw} if raw in genes else xrefs[raw]
        if len(candidates) == 1:
            return next(iter(candidates)), "unique", join(candidates)
        return "", "ambiguous" if candidates else "unmapped", join(candidates)

    roster = dict(line.split() for line in paths["historical_roster"].read_text(encoding="utf-8").splitlines() if line.strip())
    assert Counter(roster.values()) == {"1": 34, "0": 34}
    assert roster == workbook_labels(paths["historical_training_workbook"])
    historical_group = defaultdict(set)
    for original, label in roster.items():
        if resolved := mapping(original)[0]:
            historical_group[resolved].add(label)
    height_rows = read_csv(paths["height_split"])
    height = {row["gene_id"]: row["partition"] for row in height_rows}
    height_papers = defaultdict(set)
    for row in height_rows:
        for pmid in re.findall(r"(?<!\d)\d{7,9}(?!\d)", row["group_id"]):
            height_papers[pmid].add(row["partition"])
    height_config = json.loads(paths["height_config"].read_text(encoding="utf-8-sig"))
    height_manifest = json.loads(paths["height_manifest"].read_text(encoding="utf-8-sig"))
    assert height_manifest["feature_matrix"]["sha256"] == sha(paths["features"])
    for field in ("height_ranker", "height_config"):
        path = paths[field]
        assert height_manifest["code_and_config_sha256"][path.name] == sha(path)
    registry = json.loads(paths["trait_registry"].read_text(encoding="utf-8-sig"))
    assert all(entry["trait_id"] != TRAIT for entry in registry)
    literature_raw = [row for row in read_csv(paths["literature_evidence"]) if FLOWER.search(row["trait_original"] + " " + row["trait_normalized"])]
    literature_labels = [row for row in read_csv(paths["literature_labels"]) if FLOWER.search(row["trait_original"] + " " + row["trait_normalized"])]
    literature = [row for row in read_csv(paths["literature_audit"]) if FLOWER.search(row["audit_trait_name"] + " " + row["trait_normalized"])]
    literature_by_gene = defaultdict(list)
    for row in literature:
        if row["audit_b73_gene_id"] and positive(row["uniquely_mapped"]):
            literature_by_gene[row["audit_b73_gene_id"]].append(row)
    atlas_all = [row for row in read_csv(paths["atlas_audit"]) if row["trait_accession"] == TRAIT]
    priority = [row for row in atlas_all if positive(row["single_gene_intragenic_priority_candidate"])]
    gwas_genes = {row["b73_v5_gene_id"] for row in priority}
    assert set(papers) == {row["pmid"] for row in priority}
    locus = lambda row: (row["b73_v5_coordinate_chr"], int(row["b73_v5_coordinate_pos_1based"]))
    locus_counts = Counter(map(locus, priority))
    historical_positive = {gene for gene, labels in historical_group.items() if "1" in labels}
    historical_controls = {gene for gene, labels in historical_group.items() if "0" in labels}
    ambiguous_positive_candidates = {
        candidate for raw, label in roster.items() if label == "1" and mapping(raw)[1] == "ambiguous"
        for candidate in xrefs[raw]
    }
    seed_rows, map_rows, gwas_rows = [], [], []
    for row in priority:
        raw, gene, pmid = row["reported_gene_token"], row["b73_v5_gene_id"], row["pmid"]
        mapped, status, candidates = mapping(raw)
        # The Atlas audit includes reciprocal coordinates and additional MaizeGDB ID sources.
        if mapped and mapped != gene:
            raise ValueError(f"Atlas and local cross-reference disagree: {raw}")
        paper = papers[pmid]
        loc = locus(row)
        endpoint = review.get("gwas_row_endpoints", {}).get(row["study_reported_location_original"], "unresolved")
        gwas_rows.append(dict(row, paper_doi=paper["doi"], original_paper=paper["url"], original_panel=paper["panel"],
                              reviewed_environment=paper["material_environment"], paper_endpoints=paper["endpoints"],
                              row_endpoint=endpoint, source_phenology_locus_verified=endpoint != "unresolved",
                              effect_direction="unknown_without_signed_effect_and_phenotype",
                              physical_locus_b73_v5=f"{loc[0]}:{loc[1]}", rows_at_marker=locus_counts[loc],
                              ld_start="", ld_end="", ld_status="candidate_specific_ld_not_confirmed",
                              evidence_class="gwas_association_candidate", functional_validation_of_assignment="not_established",
                              historical_positive_overlap=gene in historical_positive, historical_control_overlap=gene in historical_controls,
                              historical_ambiguous_positive_candidate_overlap=gene in ambiguous_positive_candidates,
                              height_pmid_group_partitions=join(height_papers[pmid]),
                              height_partition=height.get(gene, ""), independent_validation="not_established",
                              independent_exclusion_reason="row_endpoint_or_population_or_LD_independence_unverified"))
        map_rows.append(dict(source="GWAS Atlas", source_record=row["source_tsv_line"], original_gene_id=raw,
                             b73_v5_gene_id=gene, status="unique_in_existing_audit", candidates=gene,
                             local_cross_reference_status=status, local_cross_reference_candidates=candidates,
                             basis=row["mapping_basis"], pmid=pmid))

    for original in dict.fromkeys([*roster, *review["function"]]):
        label = roster.get(original, "")
        gene, status, candidates = mapping(original)
        source = "INM training" if label else "targeted primary paper"
        record = review["function"].get(original)
        symbol, tier, endpoint, direction, experiment, pmid, doi, url = record or ("", "needs_review", "", "", "", "", "", "")
        if gene and not symbol:
            symbol = genes[gene]["symbol"]
        if label == "0":
            tier = "unlabeled"
        if tier == "strict_functional_positive" and not gene:
            tier = "needs_review"
        reason = ("historical_control_has_no_verified_negative_phenotype" if label == "0" else
                  f"mapping_{status}" if status != "unique" else
                  "single_gene_primary_evidence_or_specific_endpoint_unverified" if tier == "needs_review" else
                  "exact_DTA50_DAP_protocol_requires_original_methods_review")
        strict_endpoint = bool(review.get("dta50_dap_confirmed", {}).get(original)) and tier == "strict_functional_positive"
        if strict_endpoint:
            reason = "none_for_development_seed"
        matches = literature_by_gene[gene]
        seed_rows.append(dict(source=source, original_gene_id=original, original_training_label=label,
                              b73_v5_gene_id=gene, mapping_status=status, mapping_candidates=candidates, symbol=symbol,
                              source_roster_pmid=INM_PMID if label else "", source_roster_doi=INM_DOI if label else "",
                              roster_source=ROSTER_URL if label else "", original_pmid=pmid, original_doi=doi,
                              original_source=url, evidence_class=tier, endpoint=endpoint, effect_direction=direction,
                              primary_experiment_and_context=experiment, strict_dta50_dap=strict_endpoint,
                              original_inm_training_membership=bool(label), original_inm_validation_membership="unknown" if not label else "training_roster",
                              existing_literature_rows=join(row["evidence_record_id"] for row in matches),
                              existing_literature_pmids=join(row["pmid"] for row in matches),
                              gwas_priority_overlap=gene in gwas_genes, height_partition=height.get(gene, ""),
                              exclusion_reason=reason, independent_validation="not_established"))
        map_rows.append(dict(source=source, source_record=original, original_gene_id=original, b73_v5_gene_id=gene,
                             status=status, candidates=candidates, local_cross_reference_status=status,
                             local_cross_reference_candidates=candidates, basis="MaizeGDB explicit version cross-reference or exact v5 gene",
                             pmid=pmid or (INM_PMID if label else "")))
    for row in literature:
        gene = row["audit_b73_gene_id"]
        seed_rows.append(dict(source="MaizeGene literature audit", original_gene_id=row["original_resolved_gene_id"],
                              original_training_label=row["original_label"], b73_v5_gene_id=gene, symbol=row["gene_mention"],
                              mapping_status="unique" if positive(row["uniquely_mapped"]) else "unresolved", mapping_basis=row["audit_mapping_basis"],
                              original_pmid=row["pmid"], original_doi=row["doi"],
                              original_source=f"https://doi.org/{row['doi']}" if row["doi"] else
                                              f"https://pubmed.ncbi.nlm.nih.gov/{row['pmid']}/" if row["pmid"] else "",
                              evidence_class="needs_review", endpoint=row["trait_normalized"], effect_direction=row["audit_effect_direction"],
                              primary_experiment_and_context=row["supplemental_method"], previous_literature_audit_tier=row["evidence_tier"],
                              existing_literature_rows=row["evidence_record_id"], strict_dta50_dap=False,
                              gwas_priority_overlap=gene in gwas_genes, height_partition=height.get(gene, ""),
                              exclusion_reason=row["audit_reason_codes"], independent_validation="not_established"))

    independence = []
    for kind, field in [("paper", "pmid"), ("study", "study_id")]:
        for key in sorted({row[field] for row in priority}):
            subset = [row for row in priority if row[field] == key]
            pmid = subset[0]["pmid"]
            independence.append(dict(scope=kind, id_a=key, pmid_a=pmid, n_rows=len(subset),
                                     n_genes=len({row["b73_v5_gene_id"] for row in subset}), n_markers=len(set(map(locus, subset))),
                                     panel_a=papers[pmid]["panel"], environment_a=join(row["sampling_condition_original"] for row in subset),
                                     shared_material_status="see_within_paper_pairs",
                                     ld_status="candidate_specific_intervals_unconfirmed", independent_locus_count=""))
    for a, b in itertools.combinations(sorted({row["study_id"] for row in priority}), 2):
        sa, sb = ([row for row in priority if row["study_id"] == key] for key in (a, b))
        pa, pb = sa[0]["pmid"], sb[0]["pmid"]
        sites_a, sites_b = set(map(locus, sa)), set(map(locus, sb))
        shared_genes = {r["b73_v5_gene_id"] for r in sa} & {r["b73_v5_gene_id"] for r in sb}
        distances = [abs(apos-bpos) for ac,apos in sites_a for bc,bpos in sites_b if ac == bc]
        independence.append(dict(scope="study_pair", id_a=a, id_b=b, pmid_a=pa, pmid_b=pb,
                                 panel_a=papers[pa]["panel"], panel_b=papers[pb]["panel"],
                                 shared_exact_markers=len(sites_a & sites_b),
                                 shared_marker_ids=join(f"{chrom}:{pos}" for chrom, pos in sites_a & sites_b),
                                 shared_genes=len(shared_genes), shared_gene_ids=join(shared_genes),
                                 min_same_chr_distance_bp=min(distances) if distances else "",
                                 shared_material_status="shared_or_nested_panel" if pa == pb else "between_papers_accession_overlap_unknown",
                                 shared_phenotype_data_status="same_panel_repeat_or_pooled_measurement" if pa == pb else "unverified",
                                 ld_status="candidate_specific_intervals_unconfirmed", independent_locus_count=""))
    for site, count in sorted(locus_counts.items()):
        subset = [row for row in priority if locus(row) == site]
        independence.append(dict(scope="marker", id_a=f"{site[0]}:{site[1]}", pmid_a=join(row["pmid"] for row in subset),
                                 id_b=join(row["study_id"] for row in subset), n_rows=count,
                                 n_genes=len({row["b73_v5_gene_id"] for row in subset}), n_markers=1,
                                 ld_status="physical_marker_only", independent_locus_count=""))

    feature_rows = pq.read_table(paths["features"], columns=["gene_id", "has_domain", "has_ortholog", "has_pan"]).to_pylist()
    feature = {row["gene_id"]: row for row in feature_rows}
    assert len(feature) == len(feature_rows) == len(genes) == 44303 and set(feature) == set(genes)
    groups = {
        "strict_first_task_DTA50_DAP": {r["b73_v5_gene_id"] for r in seed_rows if r["strict_dta50_dap"]},
        "strict_functional_all_endpoints": {r["b73_v5_gene_id"] for r in seed_rows if r["evidence_class"] == "strict_functional_positive"},
        "historical_mapped_positive": historical_positive, "historical_mapped_unlabeled_control": historical_controls,
        "priority_GWAS": gwas_genes, "genome": set(feature),
    }
    coverage_rows = []
    for name, gene_set in groups.items():
        n = len(gene_set)
        values = Counter("+".join(m for m in ("domain", "ortholog", "pan") if feature[g]["has_"+m]) or "none" for g in gene_set)
        coverage_rows.append(dict(group=name, row_type="summary", n_genes=n, n_with_any=n-values["none"],
                                  **{f"{m}_{kind}": (count if kind == "count" else round(count/n, 8) if n else "")
                                     for m in ("domain", "ortholog", "pan")
                                     for count in [sum(bool(feature[g]["has_"+m]) for g in gene_set)]
                                     for kind in ("count", "fraction")},
                                  exact_coverage_patterns=json.dumps(values, sort_keys=True)))
        if name != "genome":
            coverage_rows.extend(dict(group=name, row_type="gene", **feature[g]) for g in sorted(gene_set))

    strict = groups["strict_functional_all_endpoints"]
    strict_dta = groups["strict_first_task_DTA50_DAP"]
    first = next(row for row in coverage_rows if row["group"] == "strict_first_task_DTA50_DAP")
    broad = next(row for row in coverage_rows if row["group"] == "strict_functional_all_endpoints")
    n_hist = sum(label == "1" and mapping(raw)[1] == "unique" for raw, label in roster.items())
    ambiguous = [raw for raw, label in roster.items() if label == "1" and mapping(raw)[1] != "unique"]
    n_lit_anchor = sum(positive(row["audit_reviewed_direct_anchor"]) for row in literature)
    repeat = sum(count > 1 for count in locus_counts.values())
    old_gwas_loci = {(r["b73_v4_chr_original"], r["b73_v4_pos_1based"]) for r in priority}
    strict_pmids = {r["original_doi"] or r["original_pmid"] for r in seed_rows if r["evidence_class"] == "strict_functional_positive"}
    marker_threshold_genes = {r["b73_v5_gene_id"] for r in priority if positive(r["passes_descriptive_p_le_5e_8"])}
    assumptions = [
        "Strict functional evidence is maize single-gene perturbation with an observed flowering or floral-transition endpoint; each original endpoint and context remains distinct.",
        "Exact DTA50_DAP requires explicit days after sowing/planting to the onset of pollen shed in half the plot, verified per source. DTA without the protocol does not pass.",
        "GWAS is admitted as association evidence only. Distinct positions do not establish LD independence. Missing signed effects remain unknown.",
        "Historical controls remain unlabeled. Historical INM positives and other disclosed evidence are not independent validation.",
        "No model scoring, inference, or training was run. No GO prediction outputs were used.",
    ]
    manifest = dict(project=str(project), audit_version="flowering_readiness_v0_1", python=sys.version.split()[0],
                    pyarrow=pyarrow.__version__, inputs={name: {"path": path.name if path.parent == SOURCE else str(path),
                                                              "bytes": path.stat().st_size, "sha256": sha(path)} for name, path in paths.items()},
                    source_identifiers={"INM_roster_url": ROSTER_URL, "INM_roster_git_blob_sha1": "464aa9442ea474aab0d5bc6d8075042707def602",
                                        "INM_workbook_url": "https://github.com/hanlinqian/IntegrativeNetworkMap/blob/INM/Section5/data/train.xlsx",
                                        "INM_release_DOI": "10.5281/zenodo.7263543"},
                    audited_height_ranker_config=height_config, algorithm=assumptions)
    stats = dict(inm_positive_rows=34, inm_positive_unique_mapping=n_hist, inm_unique_v5_genes=len(historical_positive),
                 inm_positive_unresolved=ambiguous, inm_control_unique_v5_genes=len(historical_controls),
                 gwas_rows=len(priority), gwas_priority_genes=len(gwas_genes), gwas_papers=len(papers),
                 gwas_studies=len({r["study_id"] for r in priority}), distinct_v4_markers=len(old_gwas_loci),
                 distinct_v5_markers=len(locus_counts), repeated_markers=repeat, verified_independent_loci=None,
                 rows_with_study_specific_ld_intervals=0, gwas_genes_p_le_5e_8=len(marker_threshold_genes),
                 historical_positive_gwas_overlap=sorted(historical_positive & gwas_genes),
                 historical_ambiguous_positive_candidate_gwas_overlap=sorted(ambiguous_positive_candidates & gwas_genes),
                 historical_control_gwas_overlap=sorted(historical_controls & gwas_genes),
                 gwas_rows_with_original_phenology_locus_match=sum(r["source_phenology_locus_verified"] for r in gwas_rows),
                 gwas_pmids_in_height_split_group=sorted(set(papers) & set(height_papers)),
                 literature_evidence_keyword_rows=len(literature_raw), literature_label_keyword_rows=len(literature_labels),
                 literature_audit_keyword_rows=len(literature), literature_reviewed_direct_anchors=n_lit_anchor,
                 strict_functional_genes_all_endpoints=len(strict), strict_functional_original_papers=len(strict_pmids),
                 strict_functional_historical_genes=len(strict & historical_positive), strict_DTA50_DAP_genes=len(strict_dta),
                 strict_independent_validation_genes=0)
    manifest["observed_statistics"] = stats
    output.mkdir(parents=True, exist_ok=False)
    files = {
        "flowering_trait_definition.csv": definitions(papers),
        "flowering_seed_review.csv": seed_rows,
        "flowering_gwas_evidence.csv": gwas_rows,
        "flowering_id_mapping.csv": map_rows,
        "flowering_ld_independence.csv": independence,
        "flowering_feature_coverage.csv": coverage_rows,
    }
    for name, rows in files.items():
        write_csv(output / name, rows)
    (output / "input_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    report = (SOURCE / "readiness_report_template.md").read_text(encoding="utf-8")
    report = report.format(**stats, historical_gwas_count=len(historical_positive & gwas_genes),
                           historical_control_gwas_count=len(historical_controls & gwas_genes),
                           broad_coverage=" / ".join(f"{broad[m+'_count']}/{broad['n_genes']}" for m in ("domain", "ortholog", "pan")),
                           first_coverage=" / ".join(f"{first[m+'_count']}/{first['n_genes']}" if first["n_genes"] else "不适用" for m in ("domain", "ortholog", "pan")))
    (output / "flowering_model_readiness.md").write_text(report, encoding="utf-8")
    for name in ["build_flowering_readiness.py", "paper_review.json", "readiness_report_template.md", "inm_roster.txt", "inm_train.xlsx"]:
        (output / name).write_bytes((SOURCE / name).read_bytes())
    with (output / "SHA256SUMS.txt").open("x", encoding="utf-8") as stream:
        for path in sorted(output.iterdir()):
            if path.name != "SHA256SUMS.txt":
                stream.write(f"{sha(path)}  {path.name}\n")
    print(json.dumps(stats, indent=2, ensure_ascii=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path(r"D:\cyq\maizeGene"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--roadmap-v1-2", type=Path)
    args = parser.parse_args()
    build(args.project.resolve(), args.output.resolve(), args.roadmap_v1_2)
