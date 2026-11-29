"""Index target GWAS evidence without exposing it as a model feature."""

from collections import Counter, defaultdict

import pandas as pd

from common import rows, write_csv


HEIGHT = "PPTO:0000126"
FLOWER = "PPTO:0000155"


def build_gwas(project, output, mapping):
    trait = project / "experiments/gene_trait_v1"
    atlas = trait / "external_gwas_audit/gwas_gene_mapping_audit.csv"
    phenology = trait / "flowering_readiness_v0_1/flowering_gwas_evidence.csv"
    release = trait / "external_gwas_audit/gwas_source_manifest.json"
    seed_path = trait / "height_ranker_v0_1/height_seed_genes.csv"
    height_evidence = trait / "height_ranker_v0_1/height_trait_evidence.csv"
    flower_seed = trait / "flowering_readiness_v0_1/flowering_seed_review.csv"
    papers = project / "maize_literature/01_数据/02_清洗数据/delivery_v1_0/papers_master.csv"
    all_gwas = [r for r in rows(atlas) if r["trait_accession"] in {HEIGHT, FLOWER}]
    want = {r["pmid"] for r in all_gwas if r["pmid"] and r["pmid"].isdigit()}
    known_papers = defaultdict(set)
    for r in rows(papers):
        if r["pmid"] in want:
            known_papers[r["pmid"]].add((r["doi"], r["year"]))
    review = {(r["source_tsv_line"], r["b73_v5_gene_id"]): r for r in rows(phenology)}
    seed_genes = {r["gene_id"]: r for r in rows(seed_path) if r["used_as_train_seed"] == "True"}
    if len(seed_genes) != 29:
        raise ValueError("Unexpected number of published height seeds")
    seed_studies, seed_pmids, seed_loci, seed_records, seed_populations = set(), set(), set(), set(), set()
    for r in rows(height_evidence):
        if r["gene_id"] not in seed_genes or r["evidence_id"] not in seed_genes[r["gene_id"]]["evidence_ids"].split("|"):
            continue
        seed_records.add(r["original_row"])
        seed_studies.add(r["study_id"])
        seed_pmids.add(r["pmid"].removeprefix("PMID:"))
        if r["population"]:
            seed_populations.add(r["population"].strip().casefold())
        if r["locus_chr_v5"] and r["locus_pos_v5"]:
            seed_loci.add((r["locus_chr_v5"].removeprefix("chr"), r["locus_pos_v5"]))
    if not seed_studies or not seed_loci:
        raise ValueError("Height GWAS training source linkage failed")
    records = []
    for r in all_gwas:
        target, gene, pmid = (r[k] for k in ("trait_accession", "b73_v5_gene_id", "pmid"))
        if gene and gene not in mapping.universe:
            raise ValueError(f"Noncanonical GWAS output: {gene}")
        audited = review.get((r["source_tsv_line"], gene), {})
        doipairs = known_papers[pmid]
        dois = {d for d, _ in doipairs if d}
        years = {y for _, y in doipairs if y}
        position = r["b73_v5_coordinate_pos_1based"]
        v5_chr = r["b73_v5_coordinate_chr"].removeprefix("chr")
        intragenic = r["single_gene_intragenic_priority_candidate"] == "True"
        records.append({
            "trait_id": target, "trait_definition": "株高，保留各研究测量定义" if target == HEIGHT else
                            "Atlas days to flowering umbrella; exact phenology endpoints separate",
            "verified_row_phenology": audited.get("row_endpoint", ""),
            "atlas_source_row": r["source_tsv_line"], "atlas_variant_id": r["atlas_gap_id"],
            "study_id": r["study_id"], "pmid": pmid,
            "doi": audited.get("paper_doi", "") or (next(iter(dois)) if len(dois) == 1 else ""),
            "publication_year": next(iter(years)) if len(years) == 1 else "",
            "publication_year_status": "bibliographic_year" if len(years) == 1 else "unresolved",
            "population": r["population_original"], "sample_size_original": r["sample_size_original"],
            "sampling_year": r["sampling_year_original"], "environment": r["environment_original"],
            "treatment": r["sampling_condition_original"], "lead_snp_reported": r["study_reported_location_original"],
            "reported_study_coordinate_build": r["atlas_ref_ver_original"],
            "atlas_normalized_assembly": "B73 RefGen_v4",
            "atlas_chr_v4": r["b73_v4_chr_original"], "atlas_pos_v4_1based": r["b73_v4_pos_1based"],
            "target_assembly": "Zm-B73-REFERENCE-NAM-5.0", "chr_v5": v5_chr, "position_v5_1based": position,
            "coordinate_mapping_status": r["b73_v5_coordinate_status"], "effect_allele": r["effect_allele_original"],
            "p_value": r["p_value_numeric"], "p_value_original": r["p_value_original"],
            "study_significance_status": r["study_significance_status"],
            "effect_size": None, "effect_size_status": "not_available_in_audited_association_sources",
            "reported_qtl": r["reported_qtl_original"], "ld_start": audited.get("ld_start") or None,
            "ld_end": audited.get("ld_end") or None, "ld_status": audited.get("ld_status", "no_verified_boundaries"),
            "candidate_gene": gene, "raw_gene_id": r["reported_gene_token"],
            "candidate_b73_v5_ids": r["candidate_b73_v5_gene_ids"], "mapping_status": r["gene_mapping_status"],
            "candidate_mapping_method": r["mapping_basis"], "gene_origin": r["gene_origin"],
            "evidence_tier": "B_statistical_intragenic_candidate" if intragenic else
                             "C_positional_or_reported_candidate" if gene else "statistical_variant_only_or_unresolved",
            "functional_validation_of_row": "not_established",
            "overlaps_height_seed_gene": gene in seed_genes,
            "overlaps_height_seed_source_row": r["source_tsv_line"] in seed_records,
            "overlaps_height_seed_study": bool(r["study_id"] and r["study_id"] in seed_studies),
            "overlaps_height_seed_pmid": bool(pmid and pmid in seed_pmids),
            "matches_height_seed_population_text": bool(r["population_original"] and r["population_original"].strip().casefold() in seed_populations),
            "overlaps_height_seed_v5_position": (v5_chr, position) in seed_loci,
            "model_feature_allowed": False, "feature_exclusion_reason": "target_trait_association_source_requires_fold_isolation",
        })
    write_csv(output / "data/gwas/target_trait_association_evidence.csv", records)
    validated = [{"gene_id": r["b73_v5_gene_id"], "trait": "MAIZEGENE:FLOWERING_BROAD", "pmid": r["original_pmid"],
                  "doi": r["original_doi"], "endpoint": r["endpoint"], "source": r["original_source"],
                  "context": r["primary_experiment_and_context"], "evidence_tier": "A_functional_perturbation"}
                 for r in rows(flower_seed) if r["evidence_class"] == "strict_functional_positive"]
    write_csv(output / "data/gwas/separate_functional_anchor_index.csv", validated)
    study = []
    covered = {}
    counts = {}
    for target in (HEIGHT, FLOWER):
        group = [r for r in records if r["trait_id"] == target]
        covered[target] = {r["candidate_gene"] for r in group if r["candidate_gene"]}
        counts[target] = {"records": len(group), "genes": len(covered[target]),
                          "p_values": sum(bool(r["p_value"]) for r in group),
                          "v5_coordinate_records": sum(bool(r["position_v5_1based"]) for r in group),
                          "doi_records": sum(bool(r["doi"]) for r in group),
                          "priority_rows": sum(r["evidence_tier"] == "B_statistical_intragenic_candidate" for r in group),
                          "studies": len({r["study_id"] for r in group if r["study_id"]}),
                          "confirmed_ld_records": sum(bool(r["ld_start"] and r["ld_end"]) for r in group),
                          "effect_size_records": 0,
                          "overlap_flags": dict(Counter(flag for r in group for flag in (
                              "overlaps_height_seed_gene", "overlaps_height_seed_source_row", "overlaps_height_seed_study",
                              "overlaps_height_seed_pmid", "matches_height_seed_population_text", "overlaps_height_seed_v5_position") if r[flag]))}
        for study_id in sorted({r["study_id"] for r in group}):
            subset = [r for r in group if r["study_id"] == study_id]
            join = lambda field: ";".join(sorted({r[field] for r in subset if r[field]}))
            study.append({"trait_id": target, "study_id": study_id, "n_records": len(subset),
                          "pmid": join("pmid"), "doi": join("doi"), "population": join("population"),
                          "sample_size_original": join("sample_size_original"), "sampling_year": join("sampling_year"),
                          "dependency_group_status": "same_Pmid_or_population_requires_joint_fold_mask"})
    write_csv(output / "data/gwas/study_dependencies.csv", study)
    return covered, counts, [atlas, phenology, release, seed_path, height_evidence, flower_seed, papers]
