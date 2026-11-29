from collections import Counter, defaultdict
import json
import re
import sys

import numpy as np
from catalog import *
from public_sources import external, RICE_KEYWORDS

sys.dont_write_bytecode=True

GENES=DATA/"core/nodes_gene.csv"
INDEX=FEATURES/"gene_index_coverage.csv"
REG=V1/"gene_trait_evidence.csv"
INTAKE=V2/"associated_traits_admission/associated_traits_record_audit.csv"
LABEL_ADMISSION=V2/"literature_genetics_joint_v1/literature_seed_admission.csv"
SPLITS=BENCH/"benchmark_splits.csv"
BENCH_LABELS=BENCH/"benchmark_labels.csv"
CUBIC=V2/"cubic_qtl_registry.csv"
CUBIC_MAP=V2/"cubic_qtl_gene_mapping.csv"
CUBIC_GROUP=V2/"cubic_evaluation_groups.csv"
ATLAS=EX/"gene_trait_v1/external_gwas_audit/gwas_evidence_levels.csv"
AUTH=M/"independent_benchmark_preparation_v1/positive_evidence_registry.csv"
FLOW=M/"flowering_A2_INM_fusion_v1/stage1_label_registry.csv"
FLOW_CURATED=FLOW.with_name("flowering_curated_positive_registry.csv")
DTA=M/"flowering_DTA_LOO_and_label_expansion_v1/task_B/DTA_expansion_evidence_registry.csv"
PH=M/"plant_height_prediction_v1/PH_evidence_registry.csv"
PREVIOUS=M/"kernel_TBN_evidence_weighted_optimization_v1/execution_20261127_v1/results"
K_SPLIT=M/"kernel_development_INM_v1/candidate_ranking_20261125_v1/validation/splits_100.json"
T_SPLIT=M/"tassel_branch_number_INM_v1/validation/splits_100.json"
GO_SPLIT=M/"GO_functional_ranking_full_v1/config/fixed_splits_with_mapping.json"
DTA_SPLIT=M/"flowering_DTA_LOO_and_label_expansion_v1/task_A/heldout_gene_ranks_5folds.csv"
KNOWN_SPLIT=M/"known_knowledge_retrieval_benchmark_v1/retrieval_positive_ranks.csv"
B73_OBO_JOIN="https://www.maizegdb.org/gene_center/gene"
ANCHOR="native Zm00001eb.1 or frozen reciprocal historical-ID crosswalk"
TRAIT_D={"kernel":"kernel_development","TBN":"tassel_branch_number"}
OUTPUTS=("gene_registry.csv","trait_registry.csv","trait_ontology_relations.csv","gene_trait_evidence.csv",
         "gene_trait_functional_labels.csv","gene_trait_genetic_labels.csv","cross_species_evidence.csv",
         "gene_feature_index.csv","trait_data_statistics.csv","source_manifest.csv")

def pmids(value):
    return set(re.findall(r"\b\d{6,10}\b",str(value)))

def rows(path, **kwargs):
    return rd(path,**kwargs).itertuples(index=False)

def core_files():
    return [GENES,INDEX,REG,INTAKE,LABEL_ADMISSION,SPLITS,BENCH_LABELS,CUBIC,CUBIC_MAP,CUBIC_GROUP,ATLAS,AUTH,FLOW,
            FLOW_CURATED,DTA,PH,PREVIOUS/"seed_admission.csv",
            *[PREVIOUS/f"{t}_complete_gene_evidence.csv" for t in TRAIT_D],K_SPLIT,T_SPLIT,GO_SPLIT,DTA_SPLIT,KNOWN_SPLIT,
            V1/"trait_registry.csv",V2/"cubic_trait_coverage_summary.csv",
            *[BASE/"embedding"/f for f in ("maize_gene_ids.txt","maize_gene_emb.npy","manifest.json")],
            *[FEATURES/f for f in ("expression_blocks.npz","go_idf_l2.npz","interpro_idf_l2.npz","inm_binary.npz","feature_dictionary.csv")],
            DATA/"supplementary/ortholog/edges_gene_ortholog.csv",
            DATA/"supplementary/xref/B73v4_to_B73v5_official.tsv",
            DATA/"supplementary/xref/B73v3_to_B73v4_official.tsv",
            BASE/"id_mapping/legacy_identity_lookup_audited.csv",
            *sorted(x for x in SNAP.iterdir() if x.is_file())]

class Registry:
    def __init__(self,traits):
        self.traits=traits
        self.data=[]
        self.source=Counter()

    def emit(self, sid, locator, trait, raw, v5, **extra):
        key=self.traits.add(trait)
        row=dict(evidence_id=f"{sid}:"+short_hash(locator,key,raw,v5),source_id=sid,source_locator=str(locator),
                 trait_id=key,gene_id_original=clean(raw),gene_id_v5=clean(v5),species="Zea mays",taxon_id="4577")
        row.update(extra)
        self.data.append(row)
        self.source[sid]+=1

    def frame(self):
        f=pd.DataFrame(self.data).fillna("")
        assert f.evidence_id.is_unique and not f.trait_id.eq("").any()
        defaults={"explicit_maize_functional_positive":False,"training_prior_allowed":False,
                  "external_increment":False,"verified_negative":False}
        for k,v in defaults.items():
            f[k]=f[k].map(yes) if k in f else v
        return f

def v01_category(r):
    cls=r.unified_evidence_class
    combined=(r.evidence_type+" "+r.label_role).casefold()
    if cls=="P":
        return "computational_prediction"
    if cls=="G":
        return "genetic_association"
    if cls=="F":
        return "functional_experiment"
    if re.search(r"^historical_author_positive|control_not_verified",r.label_role):
        return "historical_author_label"
    if cls=="K" and re.search(r"rna.seq|表达|expression|qpcr|coexpression",combined):
        return "expression_association"
    if cls=="K" and re.search(r"ortholog|同源|homology|homolog",combined):
        return "homology_inference"
    return "auxiliary_or_unresolved_knowledge"

def load_v01(reg,ident):
    for i,r in enumerate(rows(REG),2):
        g,mp = ident.locate(r.gene_id_original,r.gene_id_v5,yes(r.strict_v5_mapping))
        category=v01_category(r)
        refs=pipe(dois(r.doi)|dois(r.source_identifier)|dois(r.source_url))
        is_direct=category=="functional_experiment" and yes(r.allow_reliable_training_positive) and bool(refs)
        exclude=r.label_role in {"joint_targets_only","withhold_endpoint_mismatch","historical_author_positive"}
        is_direct=is_direct and not exclude
        train=is_direct and bool(g)
        reg.emit("v01_evidence",i,r.trait_id,r.gene_id_original,g,reported_v5=r.gene_id_v5,
                 original_trait_id=r.trait_id,original_phenotype=r.phenotype,gene_symbol=r.gene_symbol,
                 original_grade=r.original_evidence_grade,original_class=r.unified_evidence_class,evidence_type=r.evidence_type,
                 category=category,doi=refs,original_reference=r.source_identifier,source_url=r.source_url,original_source_file=r.source_file,
                 original_source_locator=r.source_record_locator,source_role=r.label_role,
                 mapping_status=mp,source_mapping_status=r.mapping_status,verification_status=r.verification_status,
                 label_polarity="observed_positive" if is_direct else "not_admitted_or_unknown",
                 explicit_maize_functional_positive=is_direct,training_prior_allowed=train,
                 prior_evaluation_scope=r.evaluation_scope,prior_evaluation_requested=r.allow_evaluation_positive,
                 knowledge_leakage_risk=r.knowledge_leakage_risk,prior_weak_feature_allowed=r.allow_weak_evidence_feature,
                 model_name=r.model_name,prior_prediction_score=r.score,prior_prediction_rank=r.rank,
                 association_unit="candidate_or_catalogue_item" if category=="genetic_association" else "",
                 provenance_note=r.notes)

def intake_data(reg,ident):
    previous=rd(LABEL_ADMISSION)
    previous=previous[previous.row_type.eq("intake_record")].set_index("record_id")
    a=rd(INTAKE)
    assert len(a)==413 and a.evidence_id.is_unique and set(a.evidence_id)==set(previous.index)
    for r in a.itertuples(index=False):
        old=previous.loc[r.evidence_id]
        t=reg.traits.add(r.canonical_endpoint_id,node_kind="literature_measured_endpoint",
                         trait_name_zh=r.trait_name_zh,trait_name_en=r.trait_as_reported,
                         original_trait_key_example=r.trait_key,intake_endpoint=True,source_namespace="AssociatedTraits_v02",
                         phenotype_definition=r.measurement_scope)
        alternative=r.related_v02_trait_id
        if clean(alternative) and alternative!=t:
            reg.traits.add(alternative)
            reg.traits.link(t,alternative,"related_trait_scope","intake_prior_crosswalk_preserve_endpoints","AssociatedTraits_v02")
        g,mp=ident.locate(r.old_ids_from_provider_basis,r.strict_gene_id_v5,yes(r.strict_v5_mapping))
        related=clean(r.b73_gene_id)
        if not yes(r.strict_v5_mapping):
            # The reported recipient being a syntactically valid v5 ID is insufficient.
            g,mp="","not_admitted_by_intake_identity_audit"
        is_g=r.assay_category=="genetic_association_or_allele_substitution"
        is_c=r.assay_category in {"physiological_or_context_rescue","multi_gene_interaction"}
        kind="genetic_association" if is_g else "context_or_joint_experiment" if is_c else "functional_experiment"
        reported_no=r.effect_outcome_class.startswith("no_") and not yes(r.has_reported_direct_intervention_effect)
        supported=(kind=="functional_experiment" and yes(r.training_quality_positive_any_role)
                   and yes(r.has_reported_direct_intervention_effect) and (bool(dois(r.doi)) or bool(pmids(r.pmid))))
        training=supported and bool(g) and yes(r.candidate_training_positive_exact_endpoint) and (
            yes(old.literature_functional_admitted) or yes(r.confirmed_v01_duplicate_assay))
        reg.emit("literature_413",r.evidence_id,t,r.old_ids_from_provider_basis or related,g,reported_v5=related,
                 original_trait_id=r.trait_key,original_phenotype=r.trait_as_reported,original_class=r.assay_category,
                 category=kind,gene_symbol=r.gene_as_reported,original_grade=r.review_status,evidence_type=r.method,
                 doi=pipe(dois(r.doi)),pmid=r.pmid,source_url=r.source_url,original_source_locator=r.source_locator,
                 original_source_record_id=r.source_csv_row,genetic_background=r.material,host_as_reported=r.experimental_host,
                 assay_condition=r.condition,intervention=r.intervention,control_as_reported=r.control,
                 effect_direction=r.effect_direction,effect_size=r.effect_size_source_text,original_outcome_class=r.effect_outcome_class,
                 condition_specific=r.context_specific,label_polarity="observed_no_difference" if reported_no else
                     "observed_positive" if supported else "not_admitted_or_unknown",
                 explicit_maize_functional_positive=supported,training_prior_allowed=training,
                 quarantined_reserve=yes(r.reserve_group_quarantined),previous_assay_duplicate=yes(r.confirmed_v01_duplicate_assay),
                 prior_new_admitted=yes(old.genuinely_new_functional_seed),source_mapping_status=r.b73_v5_mapping_audit_status,
                 mapping_status=mp,verification_status=r.review_status,source_role=r.use_scope,
                 association_unit="candidate_or_allelic_observation" if is_g else "",
                 knowledge_leakage_risk=r.knowledge_exposure_review)

def benchmark_history(reg,ident,b):
    for r in b.itertuples(index=False):
        if r.evidence_layer!="historical_label":
            continue
        g,mp=ident.locate(r.original_gene_id,r.gene_id_v5,bool(r.gene_id_v5))
        reg.emit("legacy_benchmark_label",r.label_id,r.trait_id,r.original_gene_id,g,reported_v5=r.gene_id_v5,
                 category="historical_author_label",evidence_type=r.label_role,original_grade=r.label_role,
                 doi=pipe(dois(r.doi)),pmid=r.pmid,original_phenotype=r.measurement,
                 original_source_file=r.source_file,original_source_locator=r.source_locator,source_role=r.label_role,
                 mapping_status=mp,source_mapping_status=r.mapping_status,source_component_id=r.source_component_id,
                 label_polarity="unlabelled_control" if "unlabelled_control" in r.label_role else "author_positive_not_reclassified",
                 knowledge_leakage_risk=r.leakage_risk)

def specific_history(reg,ident):
    for r in rows(AUTH):
        t=TRAIT_D[r.trait]
        g,s=ident.locate(r.original_gene_id,r.gene_id_v5,yes(r.strict_v5_mapping))
        proven=yes(r.single_gene_target_function_verified) and bool(dois(r.candidate_original_paper_DOI)|pmids(r.candidate_original_paper_PMID))
        reg.emit("INM_author_provenance",r.record_id,t,r.original_gene_id,g,reported_v5=r.gene_id_v5,gene_symbol=r.gene_symbol,
                 category="functional_experiment" if proven else "historical_author_label",mapping_status=s,
                 evidence_type=r.evidence_type_verified,original_grade=r.evidence_class,
                 original_phenotype=t,doi=pipe(dois(r.candidate_original_paper_DOI)),pmid=r.candidate_original_paper_PMID,
                 original_source_locator=r.author_label_table,original_reference=r.candidate_original_paper_title,
                 label_polarity="observed_positive" if proven else "author_positive_not_reclassified",
                 explicit_maize_functional_positive=proven,training_prior_allowed=False,
                 knowledge_leakage_risk=r.target_knowledge_risk_state)
    for r in rows(FLOW):
        g,mp=ident.locate(r.original_gene_id,r.current_strict_gene_id_v5,bool(r.current_strict_gene_id_v5 in ident.master))
        reg.emit("flowering_historical_cohort",r.cohort+"/"+r.original_gene_id,"flowering_time",r.original_gene_id,g,
                 reported_v5=r.current_strict_gene_id_v5,gene_symbol=r.symbol,category="historical_author_label",
                 source_role=r.cohort,original_label=r.original_author_label,evidence_type=r.prior_local_function_review_class,
                 original_phenotype=r.actual_reported_endpoint,doi=pipe(dois(r.modern_primary_DOI)),
                 pmid=r.modern_primary_PMID,source_url=r.modern_primary_URL,mapping_status=mp,
                 label_polarity="unlabelled_control" if r.original_author_label=="0" else "author_positive_not_reclassified")
    for r in rows(FLOW_CURATED):
        codes=parts(r.endpoint_codes)
        for code in codes or ["unresolved"]:
            t={"DTA":"days_to_anthesis","DTS":"days_to_silking","DTT":"days_to_tassel","DTP":"days_to_pollen_shed",
               "ASI":"anthesis_silking_interval","FLORAL_TRANSITION":"floral_transition"}.get(code.upper())
            if t is None:
                t="flowering_protocol:"+norm(code).replace(" ","_")
                reg.traits.add(t,node_kind="assay_reported_endpoint",trait_name_en=code,source_namespace="flowering_curation")
                reg.traits.link(t,"flowering_time","related_measurement","code_scope_retained","flowering_curation")
            g,mp=ident.locate(r.original_gene_id,r.gene_id_v5, r.gene_id_v5 in ident.master and yes(r.in_44303))
            proven=r.evidence_tier=="A" and yes(r.maize_intervention_verified) and yes(r.maize_target_phenotype_supported)
            admissible=proven and t=="days_to_anthesis" and yes(r.narrow_DTA_core_admitted)
            reg.emit("flowering_curated",r.original_gene_id+"/"+code,t,r.original_gene_id,g,gene_symbol=r.curated_symbol,
                     category="functional_experiment" if proven else "auxiliary_or_unresolved_knowledge",
                     original_phenotype=code,original_grade=r.evidence_tier,assay_condition=r.genetic_context,intervention=r.intervention,
                     evidence_type=r.phenotype_threshold_and_origin,doi=pipe(dois(r.primary_doi)),pmid=r.primary_pmid,
                     original_source_locator=r.source_locator,mapping_status=mp,source_url=r.selected_evidence_url,
                     label_polarity="observed_positive" if proven else "not_admitted_or_unknown",
                     explicit_maize_functional_positive=proven,training_prior_allowed=admissible,
                     knowledge_leakage_risk=r.GO_leakage_flag)
    for r in rows(DTA):
        g,mp=ident.locate(r.original_gene_id,r.gene_id_v5,yes(r.strict_v5_DTA_evidence_admitted))
        proven=yes(r.experiment_in_maize) and yes(r.DTA_direct_function_evidence)
        reg.emit("DTA_expansion",r.symbol+"/"+r.source_locator+"/"+r.record_kind,"days_to_anthesis" if proven else "flowering_time",
                 r.original_gene_id,g,gene_symbol=r.symbol,reported_v5=r.gene_id_v5,category="functional_experiment" if proven else "auxiliary_or_unresolved_knowledge",
                 original_phenotype=r.endpoint,original_grade=r.record_kind,assay_condition=r.measurement_definition,intervention=r.experiment,
                 evidence_type=r.functional_result,doi=pipe(dois(r.doi)),pmid=r.pmid,source_url=r.primary_url,mapping_status=mp,
                 label_polarity="observed_positive" if proven else "not_admitted_or_unknown",explicit_maize_functional_positive=proven,
                 training_prior_allowed=proven and yes(r.uniform_DTA50_pooling_permitted) and yes(r.strict_v5_DTA_evidence_admitted),
                 knowledge_leakage_risk=r.knowledge_independence)
    for r in rows(PH):
        admitted=yes(r.standard_mature_PH_primary_cohort_admitted)
        g,mp=ident.locate(r.gene_id_original,r.gene_id_v5,admitted)
        genetic="GWAS" in (r.evidence_class+" "+r.evidence_type).upper()
        grade=r.evidence_tier_current
        proven=admitted and bool(dois(r.source_doi_review)|pmids(r.source_pmid_review))
        t="plant_height_mature" if admitted else (r.trait_id or "plant_height_stage_unspecified")
        reg.emit("PH_historical_audit",r.audit_record_id or r.record_id,t,r.gene_id_original,g,
                 reported_v5=r.gene_id_v5,gene_symbol=r.gene_symbol,
                 category="functional_experiment" if proven else "genetic_association" if genetic else "auxiliary_or_unresolved_knowledge",
                 original_phenotype=r.PH_endpoint or r.trait,original_grade=grade,evidence_type=r.evidence_type,
                 doi=pipe(dois(r.source_doi_review)),pmid=r.source_pmid_review,source_url=r.primary_review_url or r.source_url,
                 mapping_status=mp,source_mapping_status=r.mapping_status,
                 association_unit="legacy_candidate_gene" if genetic else "",
                 reported_significance=r.P_value,association_study_id=r.study_id,assay_condition=r.condition,
                 intervention=r.functional_intervention,label_polarity="observed_positive" if proven else "not_admitted_or_unknown",
                 explicit_maize_functional_positive=proven,training_prior_allowed=proven)
    for code in TRAIT_D:
        p=PREVIOUS/f"{code}_complete_gene_evidence.csv"
        s=rd(PREVIOUS/"seed_admission.csv")
        eligible=set(s.loc[s.trait.eq(code)&s.admitted.map(yes),"gene_id_v5"])
        for r in rows(p):
            proven=r.gene_id_v5 in eligible and r.evidence_tier=="A1" and bool(dois(r.doi) or pmids(r.pmid))
            g,mp=ident.locate(r.original_gene_id,r.gene_id_v5,proven)
            reg.emit("prior_primary_seed_audit",code+"/"+r.evidence_id,TRAIT_D[code],r.original_gene_id,g,reported_v5=r.gene_id_v5,
                     gene_symbol=r.gene_symbol,category="functional_experiment" if proven else "auxiliary_or_unresolved_knowledge",
                     original_grade=r.evidence_tier,original_phenotype=r.target_endpoint,evidence_type=r.maize_functional_intervention,
                     doi=pipe(dois(r.doi)),pmid=r.pmid,source_url=r.source_URL,original_source_locator=r.source_locator,
                     original_reference=r.title,mapping_status=mp,explicit_maize_functional_positive=proven,
                     training_prior_allowed=proven,label_polarity="observed_positive" if proven else "not_admitted_or_unknown")

def genetics(reg,ident):
    atlas_count=0
    for r in rows(ATLAS):
        atlas_count+=1
        trait="gwas:"+r.trait_accession
        reg.traits.add(trait,trait_name_en=r.atlas_trait,source_namespace="GWAS_Atlas",atlas_321=True)
        candidate_ids={g for g in V5.findall(r.mapped_candidate_gene_ids) if g in ident.master}
        priority=set(V5.findall(r.priority_single_intragenic_gene_ids))
        common=dict(category="genetic_association",original_trait_id=r.trait_accession,original_phenotype=r.atlas_trait,
                    original_grade=r.evidence_level,pmid=r.pmid,source_role="reported_marker_catalogue",
                    source_url="https://ngdc.cncb.ac.cn/gwas/",association_study_id=r.study_id,
                    population=r.population_original,sample_size=r.sample_size_original,
                    environment=r.environment_original,association_unit="marker",
                    locus_id=r.atlas_gap_id,coordinate_original=f"{r.b73_v4_chr_original}:{r.b73_v4_pos_1based}",
                    coordinate_v5=f"{r.b73_v5_coordinate_chr}:{r.b73_v5_coordinate_pos_1based}" if r.b73_v5_coordinate_chr else "",
                    genome_release_as_reported=r.atlas_ref_ver_original,reported_significance=r.p_value_original,
                    original_statistic_status=r.study_significance_status,label_polarity="association_only_not_causal",
                    original_gene_cell=r.reported_gene_cell,
                    knowledge_leakage_risk="same study or LD region may share signals; no independent validation")
        reg.emit("GWAS_Atlas",r.source_tsv_line+"/marker",trait,"","",evidence_type="reported_association_marker",
                 mapping_status=r.b73_v5_coordinate_status,**common)
        for g in sorted(candidate_ids):
            extra={**common,"association_unit":"v5_marker_linked_gene","source_role":"candidate_localization_inherited"}
            reg.emit("GWAS_Atlas",r.source_tsv_line+"/candidate",trait,"",g,evidence_type=r.gene_origin,
                     mapping_status="native_v5_position_or_reported_gene_candidate",candidate_preferred_intragenic=g in priority,**extra)
    qtl=rd(CUBIC).set_index("qtl_id",drop=False)
    assert atlas_count==43015 and len(qtl)==776 and qtl.evaluation_group_id.nunique()==285
    for r in qtl.itertuples(index=False):
        trait="cubic:"+r.trait_author_code
        reg.emit("CUBIC_locus",r.qtl_id,trait,"","",category="genetic_association",source_role="author_QTL_interval",
                 original_trait_id=r.trait_author_code,original_phenotype=r.trait_definition,original_grade=r.threshold_consistency,
                 evidence_type=r.qtl_type,doi=r.publication_doi,source_url=r.source_url,
                 locus_id=r.qtl_id,original_source_record_id=r.qtl_original_id,region_group_id=r.evaluation_group_id,
                 population=r.study_population_group,association_study_id=r.publication_doi,association_unit="QTL",
                 genome_release_as_reported=r.assembly,coordinate_original=f"{r.chromosome}:{r.start_agpv3}-{r.end_agpv3}",
                 original_statistic_status=r.threshold_consistency,reported_significance=r.original_p or r.original_lrt,
                 effect_size=r.additive_effect,original_LRT=r.original_lrt,original_p=r.original_p,original_pve_percent=r.original_pve_percent,
                 mapping_status="locus_record_not_gene",label_polarity="association_only_not_causal",
                 knowledge_leakage_risk="same CUBIC study population; conservative overlap group")
    for n,r in enumerate(rows(CUBIC_MAP),2):
        g,mp=ident.locate(r.original_gene_id,r.gene_id_v5,r.mapping_status=="strict_reciprocal")
        trait="cubic:"+r.trait_author_code
        qr=qtl.loc[r.qtl_id]
        reg.emit("CUBIC_interval_gene",n,trait,r.original_gene_id,g,reported_v5=r.gene_id_v5,category="genetic_association",
                 source_role="gene_in_reported_association_interval",original_trait_id=r.trait_author_code,
                 original_phenotype=qr.trait_definition,original_grade=qr.threshold_consistency,
                 evidence_type=r.localization_evidence,doi=qr.publication_doi,source_url=qr.source_url,reported_significance=r.p or r.lrt,
                 association_unit="interval_candidate_gene",locus_id=r.qtl_id,original_source_record_id=r.qtl_original_id,
                 region_group_id=r.evaluation_group_id,population=qr.study_population_group,association_study_id=qr.publication_doi,
                 original_statistic_status=qr.threshold_consistency,original_LRT=r.lrt,original_p=r.p,original_pve_percent=r.pve_percent,
                 genome_release_as_reported=qr.assembly,coordinate_original=f"{r.chromosome}:{r.qtl_start_agpv3}-{r.qtl_end_agpv3}",
                 mapping_status=mp,source_mapping_status=r.mapping_status,ambiguous_target_gene_ids=r.candidate_v5_ids_for_audit,
                 effect_size=r.additive_effect,label_polarity="association_only_not_causal")

def frozen_holdouts(frozen,b,ident):
    kinds=frozen[frozen.row_type.eq("label_assignment")]
    test=kinds[kinds.assignment.str.startswith(("test","query_positive","omitted_unmapped"))]
    gids=set(test.gene_id_v5)&ident.master
    raw={x for s in test.original_gene_id for x in (V4.findall(s)+V3.findall(s))}
    labs=b.set_index("label_id",drop=False)
    p=labs.loc[test.label_id.unique()]
    group=set(test.source_component_id)-{"","NA"}
    group|=set(p.source_component_id)-{"","NA"}
    # Older flowering folds/holdouts are kept in the earlier source registry.
    f=rd(FLOW)
    historical=f[f.cohort.str.contains("hold|loo|test|validation|31|10",case=False,regex=True)]
    gids|=set(historical.current_strict_gene_id_v5)&ident.master
    raw.update(x for s in historical.original_gene_id for x in V4.findall(s)+V3.findall(s))
    # TBN controls are still unlabelled, but test control reuse across tasks is avoided.
    tc={g for record in json.loads(T_SPLIT.read_text(encoding="utf-8-sig")) for g in record.get("test_control_ids",[])}
    raw.update(tc)
    gids.update(ident.strict_old[g] for g in raw if g in ident.strict_old)
    reserves=b[b.source_group_quarantine.map(yes)|b.reserve_candidate.map(yes)]
    gids|=set(reserves.gene_id_v5)&ident.master
    group|=set(reserves.source_component_id)-{"","NA"}
    links=b[b.gene_id_v5.isin(gids)|b.source_component_id.isin(group)]
    group|=set(links.source_component_id)-{"","NA"}
    links=b[b.gene_id_v5.isin(gids)|b.source_component_id.isin(group)]
    gids|=set(links.gene_id_v5)&ident.master
    doomed=pd.concat([p,reserves,links],ignore_index=True)
    pubs={x for s in doomed.doi for x in dois(s)}
    pubs.update(x for s in historical.modern_primary_DOI for x in dois(s))
    pm={x for s in doomed.pmid for x in pmids(s)}
    pm.update(x for s in historical.modern_primary_PMID for x in pmids(s))
    t=test[test.scorable_in_frozen_space.map(yes)&test.gene_id_v5.isin(ident.master)]
    conditional={k:set(x.gene_id_v5) for k,x in t.groupby("trait_id")}
    return gids,raw,pubs,pm,group,conditional

def admit(f,b,frozen,ident):
    guards,raw_hold,pubs,pm,groups,conditional=frozen_holdouts(frozen,b,ident)
    known_components=defaultdict(set)
    for r in b[b.gene_id_v5.isin(ident.master)].itertuples(index=False):
        if clean(r.source_component_id):
            known_components[r.gene_id_v5].add(r.source_component_id)
    # Extend the same publication quarantine to imported assay records, including
    # records that were catalogued only after the unified benchmark was frozen.
    assays=f[(f.explicit_maize_functional_positive | f.category.isin(
              ["historical_author_label","curated_phenotype_annotation"])) &
              (f.doi.ne("") | f.pmid.ne(""))]
    links=[(r.gene_id_v5,dois(r.doi),pmids(r.pmid)) for r in assays.itertuples(index=False)]
    before=(-1,-1,-1)
    while before!=(len(guards),len(pubs),len(pm)):
        before=(len(guards),len(pubs),len(pm))
        for gene,papers,publications in links:
            if gene in guards or papers&pubs or publications&pm:
                if gene in ident.master:
                    guards.add(gene)
                pubs.update(papers)
                pm.update(publications)
    flags=[]
    split_ids=defaultdict(set)
    tv=frozen[frozen.assignment.str.startswith(("test","query_positive"))]
    for r in tv.drop_duplicates(["trait_id","gene_id_v5","benchmark_id"]).itertuples(index=False):
        if r.gene_id_v5 in ident.master:
            split_ids[r.trait_id,r.gene_id_v5].add(r.benchmark_id)
    f["frozen_evaluation_benchmarks"]=[pipe(split_ids[t,g]) for t,g in zip(f.trait_id,f.gene_id_v5)]
    for r in f.itertuples(index=False):
        gids=set(V4.findall(r.gene_id_original)+V3.findall(r.gene_id_original))
        # Publication and original ID checks are record-specific. Gene membership
        # is held globally across every task.
        reason=[]
        if r.gene_id_v5 in guards or gids&raw_hold:
            reason.append("frozen_test_gene_or_source_component_member")
        if dois(r.doi)&pubs:
            reason.append("frozen_test_paper_or_reserve_DOI")
        if pmids(r.pmid)&pm:
            reason.append("frozen_test_paper_or_reserve_PMID")
        if known_components[r.gene_id_v5]&groups:
            reason.append("frozen_test_connected_source_group")
        if yes(getattr(r,"quarantined_reserve",False)):
            reason.append("prior_reserve")
        flags.append(pipe(reason))
    f["holdout_quarantine_reasons"]=flags
    f["global_joint_train_positive"]=(f.explicit_maize_functional_positive & f.training_prior_allowed &
                                       f.gene_id_v5.isin(ident.master) & f.holdout_quarantine_reasons.eq(""))
    f["approved_independent_evaluation"]=False
    f["preserved_frozen_evaluation_member"]=f.frozen_evaluation_benchmarks.ne("")
    f["new_supervised_negative"]=False
    assert not f[f.global_joint_train_positive].gene_id_v5.isin(guards).any()
    return f,guards,conditional

def curate_keys(f):
    pairs=f[["trait_id","gene_id_v5"]].itertuples(index=False,name=None)
    f["gene_trait_pair_id"]=["GT:"+short_hash(t,g) if g else "" for t,g in pairs]
    # A comparable publication/gene/endpoint overlap is distinct from an exact duplicate assay.
    legacy=f[~f.external_increment & f.gene_id_v5.ne("")]
    pairset=set(zip(legacy.trait_id,legacy.gene_id_v5))
    alias={v:t for t,(v,k) in TO_LINKS.items() if k=="ontology_concept_match"}
    compare=[alias.get(t,t) if inc else t for t,inc in zip(f.trait_id,f.external_increment)]
    f["overlap_comparison_trait_id"]=compare
    statuses=[]
    old_pub_by_gene=defaultdict(set)
    for r in legacy[legacy.category.isin(["functional_experiment","historical_author_label"])].itertuples(index=False):
        old_pub_by_gene[r.gene_id_v5].update(dois(r.doi)|{"PMID:"+x for x in pmids(r.pmid)})
    for r in f.itertuples(index=False):
        if not r.external_increment:
            statuses.append("local_source_record")
        elif not r.gene_id_v5:
            statuses.append("no_strict_gene_pair_to_compare")
        elif (r.overlap_comparison_trait_id,r.gene_id_v5) in pairset:
            statuses.append("already_present_comparable_endpoint")
        elif old_pub_by_gene[r.gene_id_v5] & (dois(r.doi)|{"PMID:"+x for x in pmids(r.pmid)}):
            statuses.append("existing_gene_paper_endpoint_equivalence_unresolved")
        elif r.trait_id.startswith("TO:") and r.trait_id==r.overlap_comparison_trait_id:
            statuses.append("new_in_exact_ontology_namespace_crosswalk_pending")
        else:
            statuses.append("new_mapped_pair_in_comparable_trait_scope")
    f["external_pair_novelty_status"]=statuses
    natural=[]
    for r in f.itertuples(index=False):
        if r.category=="genetic_association":
            unit=r.locus_id or r.original_source_record_id or r.source_locator
            link=r.association_study_id or r.source_id
        elif r.category=="computational_prediction":
            unit=r.model_name
            link=r.source_id
        else:
            link=pipe(dois(r.doi)|{"PMID:"+x for x in pmids(r.pmid)}) or r.source_id
            unit=(r.intervention+" "+r.assay_condition+" "+r.source_locator) if not r.doi and not r.pmid else r.intervention+" "+r.assay_condition
        natural.append("OBS:"+short_hash(r.trait_id,r.gene_id_v5 or r.gene_id_original,r.category,link,unit))
    f["provenance_overlap_group_id"]=natural
    return f

def function_labels(f,conditional):
    d=f[f.explicit_maize_functional_positive & f.gene_id_v5.ne("")]
    result=[]
    for (t,g),x in d.groupby(["trait_id","gene_id_v5"],sort=True):
        write_allowed=x[x.global_joint_train_positive]
        result.append(dict(trait_id=t,gene_id_v5=g,label_type="direct_maize_functional_positive",
                     approved_training_global=not write_allowed.empty,approved_independent_evaluation=False,
                     prior_exact_endpoint_train_candidate=x.training_prior_allowed.any(),
                     appears_as_positive_in_frozen_benchmark=g in conditional.get(t,set()),
                     frozen_evaluation_benchmarks=pipe(v for s in x.frozen_evaluation_benchmarks for v in parts(s)),
                     evidence_ids=pipe(x.evidence_id),training_evidence_ids=pipe(write_allowed.evidence_id),
                     original_gene_ids=pipe(x.gene_id_original),original_grades=pipe(x.original_grade),
                     phenotype_examples=pipe(x.original_phenotype),doi=pipe(v for s in x.doi for v in dois(s)),
                     pmid=pipe(v for s in x.pmid for v in pmids(s)),source_groups=pipe(x.provenance_overlap_group_id),
                     quarantine_reasons=pipe(v for s in x.holdout_quarantine_reasons for v in parts(s)),
                     evidence_record_count=len(x),label_weight="not_assigned",evidence_hosts="maize"))
    return pd.DataFrame(result)

def genetic_labels(f):
    d=f[f.category.eq("genetic_association")].copy()
    d["eligible_weak_supervision_gene_candidate"]=(d.gene_id_v5.ne("") & d.holdout_quarantine_reasons.eq("") &
        ((d.source_id.eq("CUBIC_interval_gene") & d.original_statistic_status.eq("PASS")) |
         (d.source_id.eq("GWAS_Atlas") & d.original_statistic_status.str.startswith("passes_") &
          d.candidate_preferred_intragenic.map(yes))))
    d["causal_gene_confirmed_by_this_record"]=False
    columns=["evidence_id","trait_id","gene_id_v5","gene_id_original","source_id","source_locator","association_unit","locus_id",
             "region_group_id","association_study_id","population","sample_size","environment","coordinate_original","coordinate_v5",
             "genome_release_as_reported","original_grade","reported_significance","original_LRT","original_p","original_pve_percent",
             "original_statistic_status","association_unit","mapping_status","source_mapping_status","evidence_type","source_url",
             "doi","pmid","original_source_record_id","original_phenotype","holdout_quarantine_reasons",
             "eligible_weak_supervision_gene_candidate","approved_independent_evaluation","causal_gene_confirmed_by_this_record"]
    return d[list(dict.fromkeys(columns))]

def gene_and_feature_tables(g,ident,guards):
    from scipy import sparse
    x=rd(INDEX).rename(columns={"gene_id_v5":"gene_id"})
    assert len(x)==len(g)==44303 and x.gene_id.is_unique and set(x.gene_id)==ident.master
    assert x.gene_index.astype(int).tolist()==list(range(len(x)))
    assert g.gene_id.is_unique and g.annotation_release.unique().tolist()==["Zm00001eb.1"]
    columns=["gene_id","symbol","aliases","species","taxon_id","assembly","annotation_release",
             "chromosome","start","end","strand","transcript_id","source_id","dataset_release_id","quality_flags"]
    genes=g[columns].copy()
    src_back=defaultdict(set)
    for old,new in ident.strict_old.items():
        src_back[new].add(old)
    genes["legacy_strict_agpv4_ids"]=[pipe(y for y in src_back[v] if V4.fullmatch(y)) for v in genes.gene_id]
    genes["legacy_strict_agpv3_ids"]=[pipe(y for y in src_back[v] if V3.fullmatch(y)) for v in genes.gene_id]
    genes["legacy_crosswalk_source"]="official_v4_v5; official_v3_v4; prior_audited"
    genes["global_holdout_gene_or_connected_publication_member"]=genes.gene_id.isin(guards)
    gene_out=genes.rename(columns={"gene_id":"gene_id_v5"}).sort_values("gene_id_v5")
    blocks = [
        ("transcriptome","transcriptome_usable","INM_expression","transcriptome_log1p_l2"),
        ("translatome","translatome_usable","INM_expression","translatome_log1p_l2"),
        ("go","go_available","v5_GO","CSR row, IDF L2"),
        ("domain","domain_available","v5_InterPro","CSR row, IDF L2"),
        ("inm","inm_available","INM_induced_graph","CSR row and column"),
    ]
    z=np.load(FEATURES/"expression_blocks.npz")
    for k,n in [("transcriptome_log1p_l2",26),("translatome_log1p_l2",16)]:
        assert z[k].shape==(44303,n)
    for file,flag in [("go_idf_l2.npz","go_available"),("interpro_idf_l2.npz","domain_available"),
                      ("inm_binary.npz",None)]:
        m=sparse.load_npz(FEATURES/file).tocsr()
        assert m.shape[0]==44303
        if flag:
            np.testing.assert_array_equal(m.getnnz(axis=1)>0,x[flag].map(yes).to_numpy())
        else:
            assert m.shape[1]==44303
            actual=m.getnnz(axis=1)
            expected=x.inm_degree_induced_v5.astype(int).clip(lower=0)
            np.testing.assert_array_equal(actual,expected)
    for short,flag,sid,array in blocks:
        x[flag]=x[flag].map(yes)
        x[short+"_source_id"]=sid
        x[short+"_array"]=array
    x["any_molecular_feature"]=x[[q[1] for q in blocks]].any(axis=1)
    x["all_five_molecular_feature_blocks"]=x[[q[1] for q in blocks]].all(axis=1)
    emb=BASE/"embedding"
    eids=(emb/"maize_gene_ids.txt").read_text(encoding="utf-8-sig").splitlines()
    assert len(set(eids))==len(eids)==44303 and set(eids)==ident.master
    e=np.load(emb/"maize_gene_emb.npy",mmap_mode="r",allow_pickle=False)
    assert e.shape==(44303,768) and e.dtype==np.dtype("float32")
    idx={g:i for i,g in enumerate(eids)}
    x["embedding_row_index"]=x.gene_id.map(idx)
    x["embedding_source_id"]="archived_gene_card_embedding"
    x["embedding_risk"]="existing text may include target knowledge; do not use for strict knowledge isolation"
    x["feature_index_base"]=0
    return gene_out,x.rename(columns={"gene_id":"gene_id_v5"})

def train_components(labels):
    g=labels[labels.approved_training_global]
    indexed={}
    for r in g.itertuples(index=False):
        indexed[r.gene_id_v5]=dois(r.doi)|{"PMID:"+x for x in pmids(r.pmid)}
    # Connected components by shared paper across unique genes (an evidence
    # grouping diagnostic; it does not assert statistically independent studies).
    p={r:r for r in indexed}
    def root(k):
        while p[k]!=k:
            p[k]=p[p[k]]
            k=p[k]
        return k
    seen={}
    for key,refs in indexed.items():
        for v in refs:
            if v in seen:
                p[root(key)]=root(seen[v])
            else:
                seen[v]=key
    return len({root(i) for i in p})

def statistics(t,f,fl,gl,xx,x,conditional):
    coverage=x.set_index("gene_id_v5")
    arms={k:g for k,g in f.groupby("trait_id",sort=False)}
    fs={k:g for k,g in fl.groupby("trait_id",sort=False)}
    gs={k:g for k,g in gl.groupby("trait_id",sort=False)}
    xs={k:g for k,g in xx.groupby("trait_id",sort=False)}
    out=[]
    for r in t.itertuples(index=False):
        key=r.trait_id
        v=arms.get(key,f.iloc[:0])
        y=fs.get(key,fl.iloc[:0])
        z=gs.get(key,gl.iloc[:0])
        cross=xs.get(key,xx.iloc[:0])
        direct=set(y.gene_id_v5)-{""}
        train=set(y.loc[y.approved_training_global,"gene_id_v5"])-{""}
        genetic=set(z.gene_id_v5)-{""}
        projected=set(cross.gene_id_v5)-{""}
        externally=v[v.external_increment & v.gene_id_v5.ne("")]
        new=externally[externally.external_pair_novelty_status.eq("new_mapped_pair_in_comparable_trait_scope")]
        overlap=externally[externally.external_pair_novelty_status.eq("already_present_comparable_endpoint")]
        exact=set(coverage.index)&(direct|genetic|projected|
            set(v.loc[~v.category.isin(["computational_prediction","historical_author_label"]),"gene_id_v5"]))
        covered=coverage.loc[sorted(exact)] if exact else coverage.iloc[:0]
        fn=coverage.loc[sorted(train)] if train else coverage.iloc[:0]
        n_groups=train_components(y)
        readiness=("potential_shared_positive_unlabelled" if len(train)>=10 and n_groups>=3 else
                   "few_shot_development_only" if len(train)>=3 and n_groups>=2 else
                   "association_or_retrieval_only" if len(v) or len(cross) else "ontology_or_scope_only")
        out.append(dict(trait_id=key,trait_name_zh=r.trait_name_zh,trait_name_en=r.trait_name_en,node_kind=r.node_kind,
                        planned_24=r.planned_24,historical_25=r.historical_25,cubic_23=r.cubic_23,atlas_321=r.atlas_321,
                        evidence_records=len(v),functionally_verified_mapped_genes=len(direct),
                        functional_positive_unmapped_records=int((v.explicit_maize_functional_positive&v.gene_id_v5.eq("")).sum()),
                        curated_IMP_database_annotation_rows=int(v.category.eq("curated_phenotype_annotation").sum()),
                        genetic_association_records=len(z),genetic_associated_candidate_genes=len(genetic),
                        genetic_marker_or_qtl_records=int(z.association_unit.isin(["QTL","marker"]).sum()),
                        weak_association_gene_candidates=z.loc[z.eligible_weak_supervision_gene_candidate,"gene_id_v5"].nunique(),
                        historical_prediction_records=int(v.category.eq("computational_prediction").sum()),
                        author_label_records=int(v.category.eq("historical_author_label").sum()),
                        cross_species_evidence_rows=len(cross),cross_species_source_genes=cross.foreign_gene_id.nunique(),
                        maize_projected_orthology_candidate_genes=len(projected),
                        maize_projected_one_to_one_candidate_genes=cross.loc[cross.maize_orthology_status.eq("ortholog_one2one"),"gene_id_v5"].nunique(),
                        global_available_training_positive_genes=len(train),train_publication_components=n_groups,
                        historical_conditional_evaluation_positive_genes=len(conditional.get(key,set())),
                        approved_independent_evaluation_positive_genes=0,validated_negative_genes=0,
                        exact_endpoint_evidence_mapped_unique_genes=len(exact),
                        effective_molecular_feature_genes=int(covered.any_molecular_feature.sum()),
                        effective_molecular_feature_coverage=float(covered.any_molecular_feature.mean()) if len(covered) else np.nan,
                        train_any_feature_genes=int(fn.any_molecular_feature.sum()),
                        train_any_feature_coverage=float(fn.any_molecular_feature.mean()) if len(fn) else np.nan,
                        transcriptome_coverage=float(covered.transcriptome_usable.mean()) if len(covered) else np.nan,
                        translatome_coverage=float(covered.translatome_usable.mean()) if len(covered) else np.nan,
                        go_coverage=float(covered.go_available.mean()) if len(covered) else np.nan,
                        domain_coverage=float(covered.domain_available.mean()) if len(covered) else np.nan,
                        inm_coverage=float(covered.inm_available.mean()) if len(covered) else np.nan,
                        new_literature_admitted_genes_before_global_holdout=v.loc[v.prior_new_admitted.map(yes)&v.gene_id_v5.ne(""),"gene_id_v5"].nunique(),
                        novel_literature_gene_pairs_after_global_holdout=v.loc[v.prior_new_admitted.map(yes)&v.global_joint_train_positive,"gene_id_v5"].nunique(),
                        external_new_mapped_pair_comparable_scope_genes=new.gene_id_v5.nunique(),
                        external_already_present_comparable_scope_genes=overlap.gene_id_v5.nunique(),
                        external_mapped_gene_pairs_source_endpoint=externally.gene_id_v5.nunique(),
                        external_mapped_pairs_crosswalk_unresolved=externally.loc[externally.external_pair_novelty_status.str.contains("pending|unresolved"),"gene_id_v5"].nunique(),
                        records_without_verified_v5_gene=int(v.gene_id_v5.eq("").sum()),
                        unresolved_or_auxiliary_records=int(v.category.eq("auxiliary_or_unresolved_knowledge").sum()),
                        readiness=readiness,train_label_pooling_across_semantic_edges=False,
                        eligibility_scope="heuristic data-volume screen, training not run; no approved independent holdout",
                        coverage_denominator="distinct exact-endpoint mapped evidence genes plus orthology candidates; computational predictions excluded"))
    return pd.DataFrame(out)

def source_manifest(files,reg,cross,census,traits):
    rows=[]
    loc={
      "v01_evidence":(REG,"historical unified rows with evidence source and locator"),
      "literature_413":(INTAKE,"413 unchanged original observation rows; preserve evidence categories, contexts and PMID/DOI"),
      "legacy_benchmark_label":(BENCH_LABELS,"historical labels; not direct function without separate evidence"),
      "INM_author_provenance":(AUTH,"compiled original author cohorts; 62 kernel and 57 TBN"),
      "flowering_historical_cohort":(FLOW,"historical training/holdout roles remain separate; no sealed files opened"),
      "flowering_curated":(FLOW_CURATED,"audited flowering endpoints and assay evidence"),
      "DTA_expansion":(DTA,"DTA validation evidence; narrower harmonization admission retained"),
      "PH_historical_audit":(PH,"historical PH association and experiment audit"),
      "prior_primary_seed_audit":(PREVIOUS,"original admitted direct A1 subset plus deferred observations; both prior trait files"),
      "GWAS_Atlas":(ATLAS,"catalogue marker and pre-existing v5 candidate assignments; native endpoints; no causal assignment"),
      "CUBIC_locus":(CUBIC,"CUBIC paper and archived AGPv3 sQTL/hQTL"),
      "CUBIC_interval_gene":(CUBIC_MAP,"AGPv3 mapped interval candidates; strict v5 only where supported"),
      "Planteome_TO_maize":(SNAP/"planteome_to_annotations_v6.zip","gene IMP and maize QTL annotations; gene IDs and primary evidence still require adjudication"),
      "funRiceGenes_keywords":(SNAP/"funrice_keywords.tsv","foreign keyword-and-citation records projected via Compara when exact RAP accessions match"),
      "Planteome_TO_nonmaize":(SNAP/"planteome_to_annotations_v6.zip","recorded foreign-species gene annotations and optional rice-to-maize Compara projection"),
    }
    ver={
        "GWAS_Atlas":("project audited historical snapshot","https://ngdc.cncb.ac.cn/gwas/","database user terms and underlying study terms; no blanket grant inferred"),
        "CUBIC_locus":("original CUBIC archive","https://doi.org/10.1186/s13059-020-1930-x","publication is CC BY 4.0; preserve underlying data attribution"),
        "CUBIC_interval_gene":("original CUBIC archive and audited AGPv3 to v5 crosswalk","https://doi.org/10.1186/s13059-020-1930-x","publication CC BY 4.0; preserve attribution"),
        "INM_author_provenance":("author labels and evidence audit","https://doi.org/10.1038/s41588-022-01262-1","use original paper/GEO data terms"),
        "Planteome_TO_maize":("6.0 / Zenodo v2","https://doi.org/10.5281/zenodo.18637006","CC BY 4.0"),
        "Planteome_TO_nonmaize":("6.0 / Zenodo v2","https://doi.org/10.5281/zenodo.18637006","CC BY 4.0"),
        "funRiceGenes_keywords":("publisher snapshot 2026-11-28","https://funricegenes.github.io/","site CC BY-SA 3.0 CN; code license and publication rights differ"),
    }
    for k,(path,detail) in loc.items():
        a,b,c=ver.get(k,("frozen local source","","local research inputs; retain underlying source terms"))
        rows.append(dict(source_id=k,record_type="evidence_import",status="reused_or_used_for_evidence",
                    local_path=str(path),version=a,reference_url=b,license_or_terms=c,
                    imported_rows=int(reg.source[k] or cross.source_id.eq(k).sum()),notes=detail))
    for p,h in files.items():
        rows.append(dict(source_id="file:"+short_hash(str(p)),record_type="immutable_input",status="sha256_verified_before_and_after",
                    local_path=str(p),bytes=p.stat().st_size,sha256=h))
    fp=[
        ("INM_expression",FEATURES/"expression_blocks.npz","26 RNA and 16 Ribo libraries; stage/condition metadata in dictionary","https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199932"),
        ("v5_GO",FEATURES/"go_idf_l2.npz","GO weighted annotation; biological target leakage possible",B73_OBO_JOIN),
        ("v5_InterPro",FEATURES/"interpro_idf_l2.npz","InterPro weighted domain annotation; read matrix index",B73_OBO_JOIN),
        ("INM_induced_graph",FEATURES/"inm_binary.npz","lowconf B73 v5 strict mapped adjacency; immutable CSR", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199932"),
        ("archived_gene_card_embedding",BASE/"embedding/maize_gene_emb.npy","float32 44,303 x 768; order in same directory maize_gene_ids.txt; target knowledge risk",""),
        ("orthology_compara",DATA/"supplementary/ortholog/edges_gene_ortholog.csv","Compara transfer hypothesis only; preserve one-to-many/many-to-many cases","https://plants.ensembl.org/info/genome/compara/index.html"),
    ]
    for k,p,notes,url in fp:
        rows.append(dict(source_id=k,record_type="feature_reference",status="indexed_without_copy",
                    local_path=str(p),sha256=files.get(p,""),notes=notes,reference_url=url))
    for i,p in enumerate([SPLITS,K_SPLIT,T_SPLIT,GO_SPLIT,DTA_SPLIT,KNOWN_SPLIT,FLOW,CUBIC_GROUP],1):
        rows.append(dict(source_id=f"frozen_split_{i:02d}",record_type="frozen_split_reference",
                    status="preserved_in_place",local_path=str(p),sha256=files[p],
                    notes=("Join by benchmark_id, split_id and label_id. Gene/publication quarantine in global positive pool is in addition to, "
                           "and does not alter, any archived folds. CUBIC groups are conservative overlap groups.")))
    trail=json.loads((SNAP/"acquisition_receipts.json").read_text(encoding="utf-8"))
    access={
      "plant_trait_to.obo":("Trait Ontology",traits.versions.get("TO",""),"CC BY 4.0","parsed release OBO; trait concepts and hierarchy only"),
      "plant_ontology_po.obo":("Plant Ontology",traits.versions.get("PO",""),"CC BY 4.0","parsed release OBO; anatomy/development context only"),
      "funrice_gene.tsv":("funRiceGenes","snapshot 2026-11-28","site CC BY-SA 3.0 CN","RAP/MSU identity table; rice only"),
      "funrice_keywords.tsv":("funRiceGenes","snapshot 2026-11-28","site CC BY-SA 3.0 CN","snapshot has mixed text bytes; replacement for display text only, exact ASCII gene identifiers"),
      "funrice_references.tsv":("funRiceGenes","snapshot 2026-11-28","site CC BY-SA 3.0 CN; underlying article terms apply","title and journal metadata; no guaranteed DOI/PMID field"),
      "crop_gpa_known_associations.xlsx":("Crop-GPA 1.0","repository master snapshot","workbook-specific reuse terms unconfirmed","example workbook checked; no identifiable maize gene IDs; no training import"),
      "crop_gpa_trait_name.xlsx":("Crop-GPA 1.0","repository master snapshot","workbook-specific reuse terms unconfirmed","training trait vocabulary with exposure terms; excluded from maize phenotype labels"),
      "planteome_to_annotations_v6.zip":("Planteome","v6.0 January 2026 / Zenodo v2","CC BY 4.0","MD5 matches official; maize genes and QTL, nonmaize gene records; germplasm/PO archive not promoted to gene evidence"),
      "crop_gpa2_public_page.html":("Crop-GPA 2.0","release accompanying 2026 paper","article license not equivalent to data export terms","public UI available; code repository states full training data is absent, points to GWAS Atlas already imported; no validated maize bulk download"),
      "funplant_maize_public_page.html":("funPlantGenes","public database snapshot 2026-11-28","freely accessible; bulk data redistribution terms unconfirmed","public maize index page; no verified complete structured export or row-level assay catalogue obtained"),
      "maizegdb_classical_public_table.html":("MaizeGDB","B73 v5 annotation Zm00001eb.1","public data policy; source-specific terms apply","classical-gene endpoint rejected request (403); local MaizeGDB reference and official crosswalk reused"),
    }
    for r in trail:
        name,vers,license,notes=access[r["file"]]
        p=SNAP/r["file"]
        used=p.is_file()
        stats={}
        if used and r["file"]=="crop_gpa_known_associations.xlsx":
            z=pd.read_excel(p,header=None,dtype=str)
            stats={"snapshot_records_examined":len(z),"snapshot_maize_rows_confirmed":int(z.iloc[:,1].str.contains(r"Zm00001|GRMZM",regex=True,na=False).sum())}
        if used and r["file"]=="funplant_maize_public_page.html":
            text=p.read_text(encoding="utf-8-sig")
            stats={"snapshot_records_examined":text.count('class="card-description"'),
                   "snapshot_unique_native_v5_identifiers":len(set(V5.findall(text)))}
        rows.append(dict(source_id="public:"+r["file"],record_type="external_acquisition",database=name,version=vers,
                    status=r["status"],local_path=str(p) if used else "",reference_url=r["url"],
                    bytes=r.get("bytes"),sha256=r.get("sha256",""),license_or_terms=license,notes=notes,
                    acquisition_error=r.get("reason",""),**stats))
    extra_web=[
        ("Crop-GPA 1.0 original portal","https://crop-gpa.aielab.net","documented by 10.1038/s41540-024-00343-7; homepage timed out in web verification"),
        ("Crop-GPA 2.0 author code data statement","https://github.com/wxhdh/Crop-GPA-2.0","no full data in repo; recommends already reused GWAS Atlas. Paper DOI 10.1016/j.cj.2026.07.005"),
        ("funPlantGenes publication and data statement","https://pmc.ncbi.nlm.nih.gov/articles/PMC13477053/","uses MaizeGDB and funRiceGenes, so unverified bulk import would risk duplicated sources"),
        ("MaizeGDB data contribution","https://www.maizegdb.org/contribute_data","public data licence requested by MaizeGDB; retain per-source terms and citation"),
        ("Planteome ontology and annotation releases","https://planteome.org/documents","TO and PO distinct; GAF 2.1; legacy GitWeb link returns 410, verified Zenodo substitute used"),
    ]
    for title,url,note in extra_web:
        rows.append(dict(source_id=title,record_type="official_reference",status="verified_or_archive_route_identified",reference_url=url,notes=note))
    for k,count in census.items():
        rows.append(dict(source_id="source_census:"+k,record_type="snapshot_read_counts",status="counted",
                    **count,notes="observed file counts; no promotion of source annotations to functional labels"))
    return pd.DataFrame(rows)

def main():
    sys.stdout.reconfigure(encoding="utf-8")
    assert not any((OUT/f).exists() for f in OUTPUTS)
    inputs={p:digest(p) for p in core_files()}
    print("INPUT_FILES_SHA256",len(inputs),flush=True)
    traits=Traits()
    genes=rd(GENES)
    ident=Identity(genes)
    reg=Registry(traits)
    b=rd(BENCH_LABELS)
    frozen=rd(SPLITS)
    assert len(b)==44536
    assert frozen[frozen.row_type.eq("candidate_manifest")].shape[0]==439
    load_v01(reg,ident)
    intake_data(reg,ident)
    benchmark_history(reg,ident,b)
    specific_history(reg,ident)
    print("LOCAL_NON_LOCUS_SOURCES",dict(reg.source),flush=True)
    genetics(reg,ident)
    print("AFTER_GENETIC",dict(reg.source),flush=True)
    cross,census,orth=external(traits,ident,reg.emit)
    print("PUBLIC_READ",dict(census),"CROSS_RECORDS",len(cross),flush=True)
    t,relationships=traits.finalize()
    f=reg.frame()
    assert set(f.gene_id_v5)-{""}<=ident.master and set(f.trait_id)<=set(t.trait_id)
    assert set(cross.gene_id_v5)-{""}<=ident.master and set(cross.trait_id)<=set(t.trait_id)
    assert not f.verified_negative.any()
    # Normalize optional fields once. Source-specific observations remain in evidence rows.
    for k in ["intervention","assay_condition","candidate_preferred_intragenic","quarantined_reserve",
              "prior_new_admitted","original_source_record_id","locus_id","association_study_id",
              "region_group_id","source_mapping_status","original_statistic_status","effect_size","original_LRT","original_p",
              "original_pve_percent"]:
        if k not in f:
            f[k]=""
    f,guards,conditional=admit(f,b,frozen,ident)
    f=curate_keys(f)
    fl=function_labels(f,conditional)
    gl=genetic_labels(f)
    gr,index=gene_and_feature_tables(genes,ident,guards)
    s=statistics(t,f,fl,gl,cross,index,conditional)
    assert set(gr.gene_id_v5)==set(index.gene_id_v5)
    assert not fl.duplicated(["trait_id","gene_id_v5"]).any()
    assert fl[fl.approved_training_global].gene_id_v5.isin(guards).sum()==0
    assert not gl.approved_independent_evaluation.any() and not fl.approved_independent_evaluation.any()
    assert not cross.eligible_as_maize_functional_label.any()
    assert f.loc[f.global_joint_train_positive,"category"].eq("functional_experiment").all()
    assert t.planned_24.sum()==24 and t.historical_25.sum()==25 and t.cubic_23.sum()==23 and t.atlas_321.sum()==321
    assert set(s.trait_id)==set(t.trait_id)
    manifest=source_manifest(inputs,reg,cross,census,traits)
    assert inputs=={p:digest(p) for p in inputs}
    print("HISTORY_HASH_PASS",len(inputs),"GLOBAL_GUARDED_GENES",len(guards),"IMMUTABLE_FOLD_MANIFESTS",439,flush=True)
    for name,value in zip(OUTPUTS,[gr,t,relationships,f,fl,gl,cross,index,s,manifest]):
        write(name,value)
    print("TRAINING_PANEL",s[s.global_available_training_positive_genes.gt(0)][
          ["trait_id","global_available_training_positive_genes","train_publication_components","readiness"]].sort_values(
             "global_available_training_positive_genes",ascending=False).to_string(index=False),flush=True)
    print("COMPLETE",flush=True)

if __name__=="__main__":
    main()


