from pathlib import Path
import pandas as pd, numpy as np, re, sys, hashlib, json, datetime, itertools
sys.stdout.reconfigure(encoding="utf-8")
ROOT=Path(r"D:\cyq\maizeGene"); EXP=ROOT/"experiments/multi_trait_prediction_v1"; OUT=ROOT/"experiments/maize_trait_kg_v0_1"
SCRIPT_DIR=OUT/"scripts"; LOG_DIR=OUT/"logs"; SCRIPT_DIR.mkdir(exist_ok=True); LOG_DIR.mkdir(exist_ok=True)
LOG=LOG_DIR/"task2_evidence_build.log"
OUTPUTS=["trait_registry.csv","gene_trait_evidence.csv","gene_trait_summary.csv","trait_eligibility_summary.csv","trait_label_verification.csv","trait_label_statistics.csv","cross_trait_gene_overlap.csv","missing_literature_manifest.csv"]
if any((OUT/x).exists() for x in OUTPUTS): raise FileExistsError("Refusing to overwrite existing task2 outputs")
def log(x):
 with LOG.open("a",encoding="utf-8") as f:f.write(str(x)+"\n")
def rd(p): return pd.read_csv(p,encoding="utf-8-sig",low_memory=False)
def s(x): return "" if pd.isna(x) else str(x)
def truth(x): return str(x).strip().lower() in ("true","1","yes","y")
def stable(x): return hashlib.sha1(str(x).encode("utf-8")).hexdigest()[:12]
log("start "+datetime.datetime.now().isoformat())
inv=rd(OUT/"trait_inventory.csv"); man=rd(OUT/"trait_source_manifest.csv")
mat=rd(EXP/"trait_evidence/trait_evidence_matrix.csv")
er=rd(EXP/"trait_evidence/evidence_records.csv")
p1map=rd(EXP/"trait_evidence/p1_id_mapping.csv")
lit=rd(EXP/"trait_evidence/local_trait_evidence_summary.csv")
atlas=rd(EXP/"trait_evidence/local_gwas_trait_coverage.csv")
K=rd(EXP/"kernel_TBN_evidence_weighted_optimization_v1/weak_seed_execution_20261127_v2/results/kernel_complete_gene_evidence_registry.csv")
T=rd(EXP/"kernel_TBN_evidence_weighted_optimization_v1/weak_seed_execution_20261127_v2/results/TBN_complete_gene_evidence_registry.csv")
weak=rd(EXP/"kernel_TBN_evidence_weighted_optimization_v1/weak_seed_execution_20261127_v2/results/weak_seed_admission_all560.csv")
flower=rd(EXP/"flowering_A2_INM_fusion_v1/flowering_curated_positive_registry.csv")
PH=rd(EXP/"plant_height_prediction_v1/PH_evidence_registry.csv")
# Stable, explicit ontology of project-level traits. Related endpoints stay separate.
idmap={"干旱":"drought_tolerance","盐胁迫":"salt_tolerance","高温":"heat_tolerance_seedling","低温":"cold_tolerance_seedling",
"开花期":"flowering_time","株高":"plant_height_mature","根系发育":"root_development","穗长":"ear_length",
"穗粒数":"kernel_number_per_ear","百粒重":"hundred_kernel_weight","产量":"grain_yield",
"大斑病":"northern_leaf_blight_resistance","普通锈病":"common_rust_resistance","南方锈病":"southern_rust_resistance",
"玉米螟抗性":"corn_borer_resistance","淀粉含量":"grain_starch_content","籽粒蛋白质含量":"grain_protein_content","籽粒油分":"grain_oil_content",
"籽粒发育":"kernel_development","雄穗分枝数":"tassel_branch_number","穗位高":"ear_height",
"散粉期DTA":"days_to_anthesis","吐丝期DTS":"days_to_silking","抽雄时间":"days_to_tassel","散粉—吐丝间隔ASI":"anthesis_silking_interval"}
namezh={v:k for k,v in idmap.items()}
priority={"heat_tolerance_seedling","cold_tolerance_seedling","salt_tolerance","drought_tolerance","days_to_anthesis","tassel_branch_number","kernel_development","ear_length","kernel_number_per_ear","northern_leaf_blight_resistance","grain_starch_content","grain_oil_content"}
def tid(name):
 z=s(name).strip()
 if z in idmap:return idmap[z]
 aliases={"每行粒数":"kernel_number_per_row","kernel number per row":"kernel_number_per_row","kernel number per ear":"kernel_number_per_ear",
 "tassel branch number":"tassel_branch_number","days to flowering":"days_to_anthesis","days to anthesis":"days_to_anthesis","days to silking":"days_to_silking","days to tassel":"days_to_tassel","anthesis silking interval":"anthesis_silking_interval",
 "plant height":"plant_height_mature","ear height":"ear_height","kernel development":"kernel_development","flowering":"flowering_time"}
 if z in aliases:return aliases[z]
 return None
# registry: 25 scoped entries, one distinct kernel-number-per-row endpoint, plus all 73 literature and 321 GWAS terms as extension crosswalks.
reg=[]
for _,r in inv.iterrows():
 zh=s(r.trait_name_zh); rid=idmap.get(zh,tid(zh) or "unmapped:"+stable(zh))
 reg.append({"trait_id":rid,"canonical_trait_id":rid,"trait_name_zh":zh,"trait_name_en":s(r.trait_name_en),"synonyms":"","phenotype_definition":s(r.phenotype_definition),"trait_class":s(r.get("trait_id","")),"record_scope":"CORE_INVENTORY","crosswalk_status":"CORE_DEFINED","historical_trait_correspondence":zh,"priority_verification":rid in priority,"source_file":str(OUT/"trait_inventory.csv"),"source_record_locator":f"trait_inventory.csv:trait_id={r.trait_id}","mapping_note":s(r.count_caveat)})
reg.append({"trait_id":"kernel_number_per_row","canonical_trait_id":"","trait_name_zh":"每行粒数","trait_name_en":"kernel number per row","synonyms":"number of kernels per row","phenotype_definition":"每行籽粒数；与每穗总粒数及穗行数分别记录。","trait_class":"产量构成子性状","record_scope":"EVIDENCE_EXTENSION","crosswalk_status":"SEPARATE_ENDPOINT_NOT_MERGED","historical_trait_correspondence":"每行粒数P1证据记录","priority_verification":False,"source_file":str(EXP/"trait_evidence/evidence_records.csv"),"source_record_locator":"evidence_records.csv rows with trait=每行粒数","mapping_note":"不合并到kernel_number_per_ear。"})
# literature names are a discovery index, not training labels.
for j,r in lit.iterrows():
 nm=s(r.get("trait","")).strip()
 if not nm: nm="(missing trait label)"
 target=tid(nm)
 status="NAME_MATCH_ENDPOINT_REVIEW" if target else "UNRESOLVED"
 reg.append({"trait_id":"literature:"+stable(nm),"canonical_trait_id":target or "","trait_name_zh":nm,"trait_name_en":"","synonyms":"","phenotype_definition":"","trait_class":"literature-index extension","record_scope":"LITERATURE_EXTENSION","crosswalk_status":status,"historical_trait_correspondence":target or "待核实","priority_verification":False,"source_file":str(EXP/"trait_evidence/local_trait_evidence_summary.csv"),"source_record_locator":f"local_trait_evidence_summary.csv:row={j+2}","mapping_note":f"retrieval_rows={r.get('rows')}; mapped genes={r.get('unique_mapped_genes')}; paper IDs={r.get('papers_with_identifier')}; not a label table."})
atlas_map={"PPTO:0000448":("tassel_branch_number","EXACT_ENDPOINT"),
"PPTO:0000319":("ear_height","RELATED_ENDPOINT"),
"PPTO:0000155":("days_to_anthesis","RELATED_ENDPOINT_NEEDS_THRESHOLD_REVIEW"),
"PPTO:0000108":("days_to_silking","RELATED_ENDPOINT"),
"PPTO:0000343":("days_to_tassel","EXACT_ENDPOINT"),
"PPTO:0000104":("anthesis_silking_interval","EXACT_ENDPOINT"),
"PPTO:0000126":("plant_height_mature","ENDPOINT_REVIEW"),
"PPTO:0000117":("hundred_kernel_weight","EXACT_ENDPOINT_UNIT_REVIEW"),
"PPTO:0000305":("","1000-grain weight is distinct from 100-grain weight"),
"PPTO:0000112":("ear_length","RELATED_ENDPOINT_REVIEW"),
"PPTO:0000352":("kernel_number_per_ear","ENDPOINT_REVIEW_TOTAL_SCOPE"),
"PPTO:0000119":("kernel_number_per_row","EXACT_ENDPOINT"),
"PPTO:0000130":("grain_starch_content","EXACT_ENDPOINT_UNIT_REVIEW"),
"PPTO:0000732":("grain_starch_content","RELATED_ENDPOINT_UNIT_REVIEW"),
"PPTO:0000257":("grain_protein_content","ENDPOINT_REVIEW"),
"PPTO:0000353":("grain_oil_content","EXACT_ENDPOINT"),
"PPTO:0000389":("northern_leaf_blight_resistance","EXACT_PATHOGEN"),
"PPTO:0000106":("common_rust_resistance","EXACT_PATHOGEN"),
"PPTO:0000127":("drought_tolerance","RELATED_SEEDLING_SURVIVAL"),
"PPTO:0000344":("drought_tolerance","RELATED_DROUGHT_INDEX_NOT_EQUIVALENT"),
"PPTO:0000359":("corn_borer_resistance","BORER_SPECIES_REVIEW"),
"PPTO:0000721":("corn_borer_resistance","MEDITERRANEAN_BORER_NOT_GENERIC")}
for j,r in atlas.iterrows():
 acc=s(r.trait_accession); canonical,status=atlas_map.get(acc,("","UNRESOLVED"))
 reg.append({"trait_id":"gwas:"+acc,"canonical_trait_id":canonical,"trait_name_zh":"","trait_name_en":s(r.atlas_trait),"synonyms":"","phenotype_definition":"","trait_class":"GWAS Atlas extension","record_scope":"GWAS_EXTENSION","crosswalk_status":status,"historical_trait_correspondence":canonical or "待核实","priority_verification":False,"source_file":str(EXP/"trait_evidence/local_gwas_trait_coverage.csv"),"source_record_locator":f"local_gwas_trait_coverage.csv:row={j+2}; accession={acc}","mapping_note":f"records={r.records}; reported candidate genes={r.distinct_reported_candidate_b73_v5_genes}; studies={r.distinct_study_ids}; not causal labels."})
# Evidence table rows preserve provenance; strict mapping only where explicitly recorded.
ev=[]
def add(trait_id,gene_v5,orig_id,symbol,phen,grade,cat,etype,src,loc,source_id="",doi="",url="",map_status="unresolved",strict=False,train=False,eval_ok=False,weak=False,leak="POTENTIAL_OR_UNKNOWN",verify="UNVERIFIED",notes="",label_role="",model="",score="",rank=""):
 ev.append({"trait_id":trait_id,"gene_id_v5":gene_v5 if strict else "","gene_id_original":orig_id,"gene_symbol":symbol,"phenotype":phen,"original_evidence_grade":grade,"unified_evidence_class":cat,"evidence_type":etype,"source_file":str(src),"source_record_locator":loc,"source_identifier":source_id,"doi":doi,"source_url":url,"mapping_status":map_status,"strict_v5_mapping":bool(strict),"allow_reliable_training_positive":bool(train),"allow_evaluation_positive":bool(eval_ok),"evaluation_scope":"internal/historical only" if eval_ok else "not admitted","allow_weak_evidence_feature":bool(weak),"knowledge_leakage_risk":leak,"verification_status":verify,"label_role":label_role,"model_name":model,"score":score,"rank":rank,"notes":notes})
# P1 mapping supplemental may have resolved IDs absent in evidence row itself; join by evidence_id.
maps=p1map.drop_duplicates("evidence_id").set_index("evidence_id",drop=False)
for i,r in er.iterrows():
    evidence_id=s(r.evidence_id); mr=maps.loc[evidence_id] if evidence_id in maps.index else None
    gene_v5=s(r.b73_v5_gene_id)
    map_status=s(r.b73_v5_mapping_status)
    if not gene_v5 and mr is not None: gene_v5=s(mr.b73_v5_gene_id); map_status=s(mr.b73_v5_mapping_status)
    strict=(bool(gene_v5) and ("strict_reciprocal" in map_status or map_status=="strict_one_to_one"))
    original=s(r.gene_id)
    cat={"P1":"F","P2":"G","P3":"K"}.get(s(r.evidence_level),"U")
    status=s(r.status); p1=truth(r.strict_single_gene_p1)
    exact_count=s(r.count_decision).startswith("count_p1_single_gene") or s(r.count_decision)=="count_p1_favorable_allele_transgene_only"
    train=cat=="F" and p1 and exact_count and strict
    traitid=tid(r.trait)
    if not traitid: traitid="unmapped_trait:"+stable(r.trait)
    add(traitid,gene_v5,original,s(r.gene_symbol),s(r.claim),s(r.evidence_level),cat,s(r.validation_method),EXP/"trait_evidence/evidence_records.csv",f"CSV row {i+2}; evidence_id={evidence_id}",s(r.source_id),s(r.doi),s(r.source_url),map_status,strict,train,False,cat in ("G","K"),"DIRECT_TARGET_KNOWLEDGE_PRESENT_OR_POSSIBLE" if cat=="F" else "POSSIBLE","REVIEWED_SOURCE_RECORD" if status.lower() not in ("待核实","unresolved") else "NEEDS_REVIEW",s(r.count_reason),s(r.count_decision))
# Add positive labels from kernel/TBN author registries, preserving controls separately as U.
for traitid,d,path in [("kernel_development",K,EXP/"kernel_TBN_evidence_weighted_optimization_v1/weak_seed_execution_20261127_v2/results/kernel_complete_gene_evidence_registry.csv"),("tassel_branch_number",T,EXP/"kernel_TBN_evidence_weighted_optimization_v1/weak_seed_execution_20261127_v2/results/TBN_complete_gene_evidence_registry.csv")]:
 for i,r in d.iterrows():
  pos=truth(r.historical_author_positive); ctrl=truth(r.historical_weak_control)
  if not (pos or ctrl): continue
  v5=s(r.gene_id_v5); strict=truth(r.strict_reciprocal_INM_mapping) and bool(v5)
  usable=truth(r.usable_functional_positive) and "TARGET" in s(r.endpoint_scopes)
  cat="F" if pos and usable else "U"
  role="historical_author_positive" if pos else "author_control_not_verified_negative"
  train=cat=="F" and strict
  # These are pre-used development labels; do not claim independent evaluation.
  add(traitid,v5,s(r.original_gene_ids),s(r.gene_symbols),s(r.phenotype_endpoints),s(r.highest_evidence_tier),cat,"author historical label with evidence registry flags",path,f"CSV row {i+2}; gene_id_v5={v5}",s(r.source_identifiers),"","",s(r.get("mapping_status",r.get("strict_reciprocal_INM_mapping","unresolved"))),strict,train,False,False,"POTENTIAL_DIRECT_KNOWLEDGE_IN_HISTORICAL_FEATURES","AUTHOR_LABEL_RETAINED_NOT_INDEPENDENT",s(r.weak_control_definition) if ctrl else s(r.endpoint_scopes),role)
# Weak GWAS candidate set, not positives.
for i,r in weak.iterrows():
 traitid="kernel_development" if s(r.trait).lower().startswith("kernel") else "tassel_branch_number"
 v5=s(r.gene_id_v5); strict=truth(r.strict_common) and bool(v5)
 add(traitid,v5,s(r.gene_id_v4_strict),s(r.original_gene_ids),s(r.reported_endpoints),s(r.evidence_tier),"G","GWAS/QTL candidate with author nomination/endpoint evidence",EXP/"kernel_TBN_evidence_weighted_optimization_v1/weak_seed_execution_20261127_v2/results/weak_seed_admission_all560.csv",f"CSV row {i+2}; source_tsv_lines={r.source_tsv_lines}",s(r.PMID),s(r.DOI),s(r.source_url),s(r.decision),strict,False,False,True,"POTENTIAL_LABEL_OVERLAP_CHECKED","ASSOCIATION_ONLY_OR_PENDING",s(r.decision), "weak_association_candidate")
# Flowering curated registry: one broad flowering row; exact DTA rows only for the frozen narrow cohort.
fpath=EXP/"flowering_A2_INM_fusion_v1/flowering_curated_positive_registry.csv"
for i,r in flower.iterrows():
 v5=s(r.gene_id_v5); strict=bool(v5) and s(r.strict_mapping_status) in ("EXISTING_MAIZEMINE_STRICT_1TO1","OFFICIAL_MAIZEGDB_RECIPROCAL_1TO1_ABSENT_RAW_MAIZEMINE")
 tier=s(r.evidence_tier); supported=s(r.maize_target_phenotype_supported)=="YES"; cat="F" if tier=="A" and supported else ("K" if tier=="B" else "U")
 train=cat=="F" and strict
 evalok=truth(r.narrow_DTA_core_admitted) and strict
 common=dict(gene_v5=v5,orig_id=s(r.original_gene_id),symbol=s(r.curated_symbol),phen=s(r.endpoint_codes),grade=tier,cat=cat,etype=s(r.intervention),src=fpath,loc=f"CSV row {i+2}; source_locator={s(r.source_locator)}",source_id=s(r.primary_pmid),doi=s(r.primary_doi),url=s(r.selected_evidence_url),map_status=s(r.strict_mapping_status),strict=strict,train=train,eval_ok=evalok,weak=cat in ("K","U"),leak="DIRECT_TARGET_TEXT_AND_ANNOTATION_POSSIBLE",verify="CURATED_BY_EXISTING_FLOWERING_AUDIT",notes=s(r.admission_reason),label_role="historical_author_positive")
 add("flowering_time",**common)
 if evalok or "DTA" in s(r.endpoint_codes):
  add("days_to_anthesis",**common)
# PH evidence registry: keep all record-level evidence, never equate QTL/GWAS with causal gene.
ph_path=EXP/"plant_height_prediction_v1/PH_evidence_registry.csv"
for i,r in PH.iterrows():
 ec=s(r.evidence_class); cat="F" if ec=="A_direct_maize_function" else ("G" if ec.startswith("B_") else ("K" if ec.startswith("C_") else "U"))
 v5=s(r.gene_id_v5); strict=s(r.strict_network_mapping_status)=="strict_reciprocal_1to1" and bool(v5)
 allowed=cat=="F" and strict and truth(r.standard_mature_PH_primary_cohort_admitted)
 add("plant_height_mature",v5,s(r.gene_id_original),s(r.gene_symbol),s(r.PH_endpoint),s(r.evidence_tier_current),cat,s(r.evidence_type),ph_path,f"CSV row {i+2}; record_id={s(r.record_id)}",s(r.publication_id),s(r.source_doi_review),s(r.primary_review_url),s(r.strict_network_mapping_status),strict,allowed,False,cat in ("G","K"),"TARGET_KNOWLEDGE_PRESENT_OR_POSSIBLE" if cat=="F" else "POSSIBLE",s(r.validation_status),s(r.admission_reason),s(r.evidence_class))
# Historical prediction rows are P and are never labels.
kp=rd(EXP/"kernel_development_INM_v1/final_MaizeMine_mapping_20261125_v1/tables/MaizeGene_kernel_candidates_v5_final.csv")
for i,r in kp.iterrows():
 strict=s(r.mapping_status)=="strict_reciprocal_one_to_one" and bool(s(r.gene_id_b73v5))
 add("kernel_development",s(r.gene_id_b73v5),s(r.gene_id_original), "", "network candidate score", "historical_model_output","P",s(r.method_name),EXP/"kernel_development_INM_v1/final_MaizeMine_mapping_20261125_v1/tables/MaizeGene_kernel_candidates_v5_final.csv",f"CSV row {i+2}", "", "", "",s(r.mapping_status),strict,False,False,False,"MODEL_OUTPUT_NOT_BIOLOGICAL_EVIDENCE","HISTORICAL_PREDICTION_ONLY",s(r.validation_status),"historical_prediction","INM-N",r.association_score,r["rank"])
tp=rd(EXP/"tassel_branch_number_INM_v1/results/TBN_candidates_strict_v5.csv")
for i,r in tp.iterrows():
 strict=s(r.mapping_status)=="strict_reciprocal_one_to_one" and bool(s(r.gene_id_v5_strict))
 add("tassel_branch_number",s(r.gene_id_v5_strict),s(r.gene_id_v4),"","network and LR candidate scores","historical_model_output","P","INM-SD/LR historical output",EXP/"tassel_branch_number_INM_v1/results/TBN_candidates_strict_v5.csv",f"CSV row {i+2}","","","",s(r.mapping_status),strict,False,False,False,"MODEL_OUTPUT_NOT_BIOLOGICAL_EVIDENCE","HISTORICAL_PREDICTION_ONLY","scores are model outputs, not functional evidence","historical_prediction","INM-SD/LR",json.dumps({"SD":r.original_network_score,"LR":r.lr_score}),r.original_network_rank)
# Flowering five-model prediction output, strict join to existing candidate mapping.
f_pred_path=EXP/"flowering_reproduction/full_prediction_20261123/results/predresult_raw_five_models.csv"
fm=rd(EXP/"flowering_reproduction/original_candidate_v4_v5_mapping.csv").set_index("original_v4_gene_id")
fp=rd(f_pred_path)
for i,r in fp.iterrows():
 orig=s(r.Gene); mr=fm.loc[orig] if orig in fm.index else None
 v5=s(mr.b73_v5_gene_id) if mr is not None and s(mr.mapping_status)=="strict_reciprocal_one_to_one" else ""
 status=s(mr.mapping_status) if mr is not None else "no_mapping_record"
 scores={c:float(r[c]) if pd.notna(r[c]) else None for c in ["lrpredresult","svmpredresult","nnpredresult","baggingpredresult","xgbpredresult"]}
 add("flowering_time",v5,orig,"","five-model prediction scores","historical_model_output","P","LR/SVM/NN/Bagging/XGBoost",f_pred_path,f"CSV row {i+2}", "","","",status,bool(v5),False,False,False,"MODEL_OUTPUT_NOT_BIOLOGICAL_EVIDENCE","HISTORICAL_PREDICTION_ONLY","scores not used as evidence labels","historical_prediction","five models",json.dumps(scores,sort_keys=True),"")
# Build frames and summaries.
E=pd.DataFrame(ev)
# Exact gene summary; unmapped records keyed by original token/symbol, never force-map.
E["gene_key"]=E.apply(lambda r: r.gene_id_v5 if s(r.gene_id_v5) else "UNMAPPED:"+ (s(r.gene_id_original) or s(r.gene_symbol) or "unknown"),axis=1)
def joinuniq(v):
 z=sorted({s(x) for x in v if s(x)})
 return "|".join(z)
summ=[]
for (trait,gkey),g in E.groupby(["trait_id","gene_key"],dropna=False):
 summ.append({"trait_id":trait,"gene_key":gkey,"gene_id_v5":g.gene_id_v5.iloc[0] if s(g.gene_id_v5.iloc[0]) else "","original_gene_ids":joinuniq(g.gene_id_original),"gene_symbols":joinuniq(g.gene_symbol),"evidence_record_count":len(g),"evidence_classes":joinuniq(g.unified_evidence_class),"original_grades":joinuniq(g.original_evidence_grade),"source_files":joinuniq(g.source_file),"source_identifiers":joinuniq(g.source_identifier),"DOIs":joinuniq(g.doi),"phenotypes":joinuniq(g.phenotype),"evidence_types":joinuniq(g.evidence_type),"strict_v5_mapping":bool(s(g.gene_id_v5.iloc[0])),"allow_reliable_training_positive":bool(g.allow_reliable_training_positive.any()),"allow_evaluation_positive":bool(g.allow_evaluation_positive.any()),"has_weak_evidence":bool(g.allow_weak_evidence_feature.any()),"has_historical_prediction":bool(g.unified_evidence_class.eq("P").any()),"knowledge_leakage_risk":joinuniq(g.knowledge_leakage_risk),"verification_statuses":joinuniq(g.verification_status)})
S=pd.DataFrame(summ)
# 25 core traits and eligibility. Distinct genes are v5 IDs, unresolved token counts are separate.
stats=[]; elig=[]
for _,tr in inv.iterrows():
 zh=s(tr.trait_name_zh); trait=idmap.get(zh,tid(zh) or s(tr.trait_id)); g=E[E.trait_id.eq(trait)]
 def unq(cls):
  q=g[g.unified_evidence_class.eq(cls) & g.gene_id_v5.notna() & g.gene_id_v5.ne("")]
  return int(q.gene_id_v5.nunique())
 fgenes=unq("F"); ggenes=unq("G"); kg=unq("K"); pgenes=unq("P")
 train=int(g.loc[g.allow_reliable_training_positive,"gene_id_v5"].nunique())
 evaln=int(g.loc[g.allow_evaluation_positive,"gene_id_v5"].nunique())
 unresolved=int(((g.gene_id_v5.isna())|(g.gene_id_v5=="")).sum())
 # Some G counts are aggregate catalog counts with no individual gene records; report the inventory's count separately.
 assoc_report=tr.local_GWAS_reported_candidate_gene_sum_not_deduplicated
 pred_report=tr.model_prediction_candidate_count
 raw_p1=tr.functional_validation_gene_count_reported
 stats.append({"trait_id":trait,"trait_name_zh":zh,"P1_before_reported":raw_p1,"P2_before_reported":tr.GWAS_QTL_association_evidence_count_reported,"GWAS_candidates_reported_count":assoc_report,"F_unique_v5_genes_after":fgenes,"strict_reliable_training_positive_genes":train,"strict_evaluation_positive_genes":evaln,"G_unique_v5_genes_in_gene_level_records":ggenes,"K_unique_v5_genes_in_gene_level_records":kg,"P_unique_v5_model_prediction_genes":pgenes,"unresolved_evidence_records":unresolved,"historical_prediction_candidate_rows":pred_report,"independent_validation_cohort_available":False,"count_note":"GWAS aggregate candidate counts may be endpoint-related/non-deduplicated; gene-level rows only counted when ID is in source."})
 # network expansion condition: source exists, gene-level strict mapped functional positives and network data? Kernel/TBN/flower known lowconf coverage.
 network_ready=trait in {"kernel_development","tassel_branch_number","flowering_time"} and train>0
 retrieval="EXPLORATORY_AVAILABLE" if s(tr.phenotype_definition) else "NEEDS_DEFINITION"
 elig.append({"trait_id":trait,"trait_name_zh":zh,"strict_functional_positive_genes_v5":fgenes,"reliable_training_positive_genes_v5":train,"evaluation_positive_genes_v5":evaln,"genetic_association_candidates_reported":assoc_report,"indirect_knowledge_genes_v5":kg,"historical_prediction_genes_v5":pgenes,"strict_v5_mapping_status":s(tr.genome_version_and_ID_system),"supervised_training_eligibility":"BLOCKED_NO_VERIFIED_NEGATIVES_OR_CALIBRATED_PU_PROTOCOL","unsupervised_retrieval_eligibility":retrieval,"network_seed_expansion_eligibility":"CONDITIONAL_EXISTING_NETWORK_AND_STRICT_SEEDS" if network_ready else "BLOCKED_OR_CONDITIONAL_ID_AND_NETWORK_COVERAGE","independent_prediction_evaluation_eligibility":"NOT_AVAILABLE_NO_FROZEN_INDEPENDENT_COHORT","main_blocker":"No verified negative/background labels; target phenotype, mapping and source-isolated test labels incomplete.","notes":s(tr.model_entry_status)})
ST=pd.DataFrame(stats); EL=pd.DataFrame(elig)
# Gene-by-trait verification for selected first cohort, exclude P outputs, include source records and weak candidates.
priority_ids=priority
VER=E[E.trait_id.isin(priority_ids)&~E.unified_evidence_class.eq("P")].copy()
VER["priority_trait"]=True
# Cross-trait overlap on strict v5 gene IDs, by evidence class; only pairs with overlap.
pairs=[]
coreids=[idmap[s(x)] for x in inv.trait_name_zh if s(x) in idmap]
for a,b in itertools.combinations(coreids,2):
 A=E[(E.trait_id==a)&E.gene_id_v5.notna()&(E.gene_id_v5!="")]
 B=E[(E.trait_id==b)&E.gene_id_v5.notna()&(E.gene_id_v5!="")]
 sa=set(A.gene_id_v5); sb=set(B.gene_id_v5); shared=sa&sb
 if shared:
  pairs.append({"trait_id_a":a,"trait_id_b":b,"genes_a":len(sa),"genes_b":len(sb),"shared_gene_v5_count":len(shared),"shared_gene_v5_ids":"|".join(sorted(shared)),
   "shared_F_count":len(set(A.loc[A.unified_evidence_class.eq("F"),"gene_id_v5"])&set(B.loc[B.unified_evidence_class.eq("F"),"gene_id_v5"])),
   "shared_G_count":len(set(A.loc[A.unified_evidence_class.eq("G"),"gene_id_v5"])&set(B.loc[B.unified_evidence_class.eq("G"),"gene_id_v5"])),
   "shared_K_count":len(set(A.loc[A.unified_evidence_class.eq("K"),"gene_id_v5"])&set(B.loc[B.unified_evidence_class.eq("K"),"gene_id_v5"])),
   "shared_P_count":len(set(A.loc[A.unified_evidence_class.eq("P"),"gene_id_v5"])&set(B.loc[B.unified_evidence_class.eq("P"),"gene_id_v5"])),"interpretation":"Shared gene/evidence does not make trait endpoints interchangeable."})
OVER=pd.DataFrame(pairs,columns=["trait_id_a","trait_id_b","genes_a","genes_b","shared_gene_v5_count","shared_gene_v5_ids","shared_F_count","shared_G_count","shared_K_count","shared_P_count","interpretation"])
# Missing literature/evidence requests, using matrix's own gap/source records; no new download.
miss=[]
for _,tr in inv.iterrows():
 zh=s(tr.trait_name_zh); trait=idmap.get(zh,tid(zh) or s(tr.trait_id)); mrow=mat[mat["性状名称"].eq(zh)]
 mr=mrow.iloc[0] if len(mrow) else None; g=E[E.trait_id.eq(trait)]
 gaps=s(mr["主要数据缺口"]) if mr is not None else s(tr.count_caveat)
 refs=s(mr["来源_ID_URL"]) if mr is not None else joinuniq(g.source_url)
 p1_unmapped=int(g[(g.unified_evidence_class=="F")&((g.gene_id_v5.isna())|(g.gene_id_v5==""))].gene_symbol.nunique())
 if gaps or p1_unmapped or not bool(g.allow_evaluation_positive.any()):
  miss.append({"trait_id":trait,"trait_name_zh":zh,"missing_evidence_or_literature_need":gaps or "No trait-specific evidence gap entered; source reconciliation pending","unmapped_direct_function_symbols":p1_unmapped,"local_sources_found":joinuniq([joinuniq(g.source_identifier),refs]),"already_reviewed_sources":joinuniq(g.doi),"needed_source_type":"Original maize functional studies and phenotype-matched independent validation; for P2, original GWAS/QTL tables with candidate gene justification and mapping.","external_search_needed":"Not performed in this task; only initiate targeted search if local sources do not resolve the named gap.","priority":trait in priority})
# output tables
outputs={"trait_registry.csv":pd.DataFrame(reg),"gene_trait_evidence.csv":E,"gene_trait_summary.csv":S,"trait_eligibility_summary.csv":EL,"trait_label_verification.csv":VER,"trait_label_statistics.csv":ST,"cross_trait_gene_overlap.csv":OVER,"missing_literature_manifest.csv":pd.DataFrame(miss)}
for name,d in outputs.items():
 d.to_csv(OUT/name,index=False,encoding="utf-8-sig")
 log(f"wrote {name}: {len(d)} rows, {len(d.columns)} columns")
# basic QA
assert outputs["trait_registry.csv"].trait_id.is_unique
assert len(E)>0 and E.unified_evidence_class.isin(["F","G","K","P","U"]).all()
assert not E.loc[E.unified_evidence_class.eq("P"),"allow_reliable_training_positive"].any()
assert not E.loc[E.label_role.str.contains("author_control",na=False),"allow_reliable_training_positive"].any()
assert all((OUT/n).exists() for n in OUTPUTS)
log("QA: evidence rows="+str(len(E))+"; unique trait_registry IDs="+str(outputs["trait_registry.csv"].trait_id.nunique())+"; P rows="+str(int(E.unified_evidence_class.eq("P").sum())))
log("complete "+datetime.datetime.now().isoformat())
print("CORE_TRAITS",len(inv),"REGISTRY_ROWS",len(reg),"EVIDENCE_ROWS",len(E),"GENE_TRAIT_ROWS",len(S),"PRIORITY_VERIFICATION_ROWS",len(VER))
print("STATS",ST[["trait_id","F_unique_v5_genes_after","strict_reliable_training_positive_genes","strict_evaluation_positive_genes","G_unique_v5_genes_in_gene_level_records","K_unique_v5_genes_in_gene_level_records","P_unique_v5_model_prediction_genes","unresolved_evidence_records"]].to_string(index=False))
print("CROSS_TRAIT_OVERLAPS",len(OVER),"MISSING_LITERATURE_ROWS",len(miss))
