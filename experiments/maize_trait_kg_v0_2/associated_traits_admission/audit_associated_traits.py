from collections import defaultdict
from pathlib import Path
import hashlib
import re
import sys
import unicodedata

import pandas as pd

OUT = Path(__file__).resolve().parent
V2 = OUT.parent
EXP = V2.parent
ROOT = EXP.parent
V1 = EXP / "maize_trait_kg_v0_1"
MULTI = EXP / "multi_trait_prediction_v1"
SOURCE = OUT / "associated_traits_website_ready.csv"
BASE = ROOT / "data/maizegdb"
HISTORY = V1 / "gene_trait_evidence.csv"
SOURCE_SHA256 = "15981853ac926b0ba649a53ba0f893213b468d5e79d013c4ee867040f42060dd"
V5 = r"Zm00001eb[0-9]{6}"
OLD_ID = r"(?:Zm00001d[0-9]{6}|GRMZM[0-9]+G[0-9]+|AC[0-9]+(?:\.[0-9]+)?_FG[0-9]+)"
OUT_FILES = ("associated_traits_record_audit.csv", "associated_traits_endpoint_crosswalk.csv",
             "associated_traits_label_statistics.csv", "trait_modeling_eligibility_with_associated_traits.csv")

def read(path, **kwargs):
    return pd.read_csv(path, dtype=str, keep_default_na=False, encoding="utf-8-sig", **kwargs)

def norm(value):
    return re.sub(r"\s+", " ", unicodedata.normalize("NFKC", str(value)).strip().casefold())

def join(values):
    return " | ".join(sorted({str(x) for x in values if str(x)}))

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def citations(*values):
    result = set()
    for value in values:
        s = norm(value)
        for token in re.findall(r"10\.\d{4,9}/[-\w./();]+", s):
            result.add(token.rstrip(".,;"))
        if re.fullmatch(r"\d{5,9}", s):
            result.add("pmid:" + s)
        result.update("pmid:" + pmid for pmid in re.findall(r"pubmed\.ncbi\.nlm\.nih\.gov/(\d+)", s))
        result.update(re.findall(r"\bpmc\d+\b", s))
    return result

SYNONYMS = {
    "days_to_tasseling":"days_to_tassel", "days_to_pollen_shed":"days_to_anthesis",
    "100_kernel_weight":"hundred_kernel_weight", "10_kernel_width":"ten_kernel_width",
    "kernels_per_ear":"kernel_number_per_ear", "grain_number_per_ear":"kernel_number_per_ear",
    "kernel_starch_content":"grain_starch_content", "kernel_total_protein_content":"grain_protein_content",
    "kernel_weight_per_plant":"grain_yield_per_plant", "taproot_length":"primary_root_length",
    "drought_survival":"seedling_survival_after_drought", "seedling_survival_rate":"seedling_survival",
    "grain_weight_per_ear":"kernel_weight_per_ear", "vegetative_growth":"plant_growth_unspecified",
    "kernel_row_number":"kernel_row_number",
}
PARENTS = {
    "anthesis_thermal_time":"days_to_anthesis", "silking_thermal_time":"days_to_silking",
    "anthesis_first_event":"days_to_anthesis", "silking_first_event":"days_to_silking",
    "dta_or_flowering_event_unspecified":"flowering_time",
    "plant_height_stage_unspecified":"plant_height_mature", "plant_height_vegetative":"plant_height_mature",
    "seedling_survival_after_drought":"drought_tolerance", "chilling_leaf_electrolyte_leakage":"cold_tolerance_seedling",
    "cold_tolerance":"cold_tolerance_seedling", "chilling_tolerance":"cold_tolerance_seedling",
    "heat_stress_survival_rate":"heat_tolerance_seedling", "heat_injury_ratio":"heat_tolerance_seedling",
    "southern_corn_rust_symptoms":"southern_rust_resistance",
    "southern_corn_rust_pathogen_biomass":"southern_rust_resistance",
    "grain_yield_per_plant":"grain_yield", "grain_yield_per_row":"grain_yield",
    "grain_yield_per_area":"grain_yield",
    "root_dry_weight":"root_development", "total_root_length":"root_development",
    "endosperm_development":"kernel_development", "endosperm_starch_content":"grain_starch_content",
}
FLOWERING = {"days_to_anthesis","days_to_silking","days_to_tassel","anthesis_silking_interval",
             "flowering_time","anthesis_thermal_time","silking_thermal_time",
             "anthesis_first_event","silking_first_event","dta_or_flowering_event_unspecified","floral_transition"}

def phenotype(key, reported, context, result, evidence_id=""):
    text = norm(" ".join([reported,context,result]))
    k = SYNONYMS.get(key,key)
    scope = "保持原始测量定义；未明确的单位、阶段或阈值不补推"
    if k in ("days_to_anthesis","days_to_silking"):
        polarity = "anthesis" if k.endswith("anthesis") else "silking"
        if re.search(r"\bgdu\b|growing.degree|thermal time|积温|热时", text):
            return polarity + "_thermal_time", "积温终点；与日历天数分开"
        if re.search(r"首次散粉|首次吐丝|first pollen|first silk", text):
            return polarity + "_first_event", "首次事件；不可当作50%地块表型"
        if evidence_id in {"OCL1-K3","OCL1-K6"}:
            return "dta_or_flowering_event_unspecified", "综述字段写DTA；本记录只明确开花延迟，待确认散粉终点"
        if re.search(r"50\s*%|half of|半数", text):
            scope = "记录支持达到半数的阈值；起点按原文保留"
        else:
            scope = "散粉或吐丝日历事件族；起算日和50%阈值未统一"
    if k == "plant_height":
        if re.search(r"matur|成熟|成株", text):
            return "plant_height_mature", "成熟或成株；高度测量上界若未报告则待核"
        if re.search(r"\bvt\b|vegetative phenotype|营养生长期",text):
            return "plant_height_vegetative", "VT或营养生长阶段；与成熟株高分开"
        return "plant_height_stage_unspecified", "株高测量阶段未明确；不计入成熟株高"
    if k == "kernel_weight" and re.search(r"百粒|100.?kernel|100.?grain", text):
        return "hundred_kernel_weight", "明确按百粒计重"
    if k in {"grain_yield","grain_yield_per_plant"}:
        if re.search(r"per plant|g/plant|g plant|单株",text):
            return "grain_yield_per_plant", "按植株；不与单位面积产量合并"
        if re.search(r"hectare|kg\s*ha|per acre|bushel/acre|单位面积|公顷",text):
            return "grain_yield_per_area", "按面积；保留原单位与环境"
    if k == "relative_water_content" and re.search(r"leaf|叶片", text):
        return "leaf_relative_water_content", "叶片RWC"
    if k in ("seedling_survival","survival_rate","seedling_survival_after_drought"):
        if re.search(r"drought|recovery after water|rewater|water deficit|旱|停水|复水",text):
            return "seedling_survival_after_drought", "幼苗耐旱终点；复水和处理时长保留"
        if re.search(r"heat|高温|热胁迫",text):
            return "heat_stress_survival_rate", "高温处理存活"
    if k == "chilling_tolerance" and "leakage" in text:
        return "chilling_leaf_electrolyte_leakage", "低温电解质渗漏是测量终点"
    if k == "relative_electrical_conductivity" and re.search(r"chill|cold|低温",text):
        return "chilling_leaf_electrolyte_leakage", "低温相对电导率终点；原单位保留"
    if k == "starch_content" and re.search(r"kernel|grain|籽粒",text):
        return "grain_starch_content", "明确整粒样本；胚乳淀粉单列"
    if k == "protein_content" and re.search(r"kernel|grain|籽粒",text):
        return "grain_protein_content", "明确整粒样本"
    if k == "klason_lignin_content":
        if re.search(r"中脉|midrib",text):
            return "leaf_midrib_klason_lignin", "叶中脉"
        if re.search(r"stem|成熟茎",text):
            return "stem_klason_lignin", "成熟茎"
    if k == "pathogen_relative_biomass" and "南方锈病" in text:
        return "southern_corn_rust_pathogen_biomass", "病原菌定量终点；与外观症状分开"
    if k == "herbivore_larval_fresh_weight":
        if "草地贪夜蛾" in text or "fall armyworm" in text:
            return "fall_armyworm_larval_fresh_weight", "草地贪夜蛾"
        if "棉铃虫" in text or "helicoverpa" in text:
            return "cotton_bollworm_larval_fresh_weight", "棉铃虫"
    return k, scope

ASSOC = r"近等基因系等位基因比较|近等基因导入系|大刍草来源|ril88|表观等位变异|gwas|qtl|关联分析"
DIRECT = (r"crispr|cas9|mutan[ctg]|mutation|frameshift|knock.?out|knock.?down|loss.of.function"
          r"|overexpress|over.expres|rna.?i|interference|transgen|complement|nonsense"
          r"|insertion|stop.gain|premature stop|\bmu\b|\bems\b|\boe(?:[0-9-]|\b)|\bko(?:[0-9-]|\b)"
          r"|::|启动子驱动|突变|敲除|敲低|诱变|转基因|过表达|增表达|转座插入|纯合缺失|mu插入|互补|沉默|剂量|cmv-vigs")
MANUAL_DIRECT = {
    # Named mutant alleles established by the handoff's material, control, and
    # corresponding result/excerpt. Some method columns only name the assay.
    "CAO1-33571996-01","CAO1-33571996-02","CAO1-33571996-03","RDM4-32667993-01",
    "B119-ENB1-KW","MS25-33822021-6065","MS25-33822021-6057","PMTR1-WL",
    "MPK6-CR1","MPK6-CR2","MPK6-CR3","NRL1-YIELD-M","NRL1-LN-BIOMASS","FDL1-FUSION",
    "EMP12-673","EMP12-20","DEK41-DEV","DEK40-PCD","DEK701-CELLS","SUT1-HEIGHT",
    "HSF20-SURVIVAL","PCW1-1","PCW1-2","BCCP1-2","B119-EAD1-EARDEV",
    *{f"PHR1-MCAG034-{allele}-{measure}" for allele in (1,3) for measure in range(4)},
}
RESCUE = r"补救|救援|补硼|rescued|restored|complementation"
COMBO = r"double heterozygo|双突变|双敲|double mutant"

def assay(row):
    design = norm(" ".join([row.method, row.intervention]))
    context = norm(" ".join([row.condition, row.result_zh, row.source_excerpt]))
    direction = norm(row.effect_direction)
    is_negative_report = direction in {"no_significant_difference","no_obvious_difference",
                                        "no_substantial_difference","no_decrease_reported"}
    is_rescue = direction in {"rescued","restored"} or bool(re.search(RESCUE, design))
    multi = bool(re.search(COMBO, design))
    if is_rescue:
        category = "genetic_complementation" if re.search(r"complementation|互补",design) else "physiological_or_context_rescue"
    elif multi:
        category = "multi_gene_interaction"
    elif re.search(ASSOC, design):
        category = "genetic_association_or_allele_substitution"
    elif re.search(DIRECT, design) or row.evidence_id in MANUAL_DIRECT or bool(re.search(
            r"(b104|lh244|nd101|kn5585|a188)\s*(?:oe|过表达)|\bt[0123]\s*半合子|::|损毁|disruption",design)):
        category = "direct_intervention"
    else:
        category = "assay_requires_target_attribution_review"
    if is_negative_report:
        outcome = "no_significant_difference" if direction=="no_significant_difference" else "no_clear_difference_or_no_decrease_reported"
    elif is_rescue:
        outcome = "rescue_observed_or_context_comparison"
    elif re.search(r"descriptive comparison|未.*统计检验|未标.*显著|代表性(表型|观察)|代表性表型", context):
        outcome = "descriptive_or_mixed_result"
    else:
        outcome = "reported_effect"
    context_flag = bool(re.search(
        r"长日|短日|光周期|干旱|水分胁迫|停水|复水|正常供水|盐胁迫|高温|低温|补硼|光照|低磷|供磷|低氮|缺氮|\bln\b|"
        r"drought|salt stress|nacl|water stress|water deficit|al stress|chill|cold|heat|photoperiod|long day|short day|daylight|"
        r"密度|plants/m2|phosph|kno3|nh4no3|h\s*(光|暗)|供水",context))
    return category, outcome, context_flag

def mapping_resources():
    gene_path = BASE / "core/nodes_gene.csv"
    xref_path = BASE / "relationships/edges_gene_xref.csv"
    c = read(gene_path, usecols=["gene_id","symbol","aliases"])
    reference = set(c.gene_id)
    aliases = defaultdict(set)
    for r in c.itertuples():
        for a in [r.symbol, *r.aliases.split(";")]:
            if a.strip():
                aliases[norm(a)].add(r.gene_id)
    cross = defaultdict(set)
    reverse = defaultdict(set)
    x = read(xref_path, usecols=["start_id","end_id"])
    for r in x.itertuples():
        old = r.end_id.split(":",1)[-1]
        if re.fullmatch(OLD_ID,old,re.I):
            cross[norm(old)].add(r.start_id)
            version = "v4" if old.casefold().startswith("zm00001d") else "legacy"
            reverse[(r.start_id,version)].add(norm(old))
    official = defaultdict(set)
    official_reverse = defaultdict(set)
    path = BASE / "supplementary/xref/B73v4_to_B73v5_official.tsv"
    for a,b in pd.read_csv(path,sep="\t",header=None,dtype=str,keep_default_na=False).itertuples(index=False,name=None):
        for g in re.findall(V5,b):
            official[norm(a)].add(g)
            official_reverse[g].add(norm(a))
    return reference, aliases, cross, reverse, official, official_reverse, (gene_path,xref_path,path)

def map_row(row, maps):
    reference, aliases, cross, rev, official, official_rev, _ = maps
    identifier = row.b73_gene_id
    text = row.gene_mapping_basis + " " + row.gene_as_reported
    tokens = {norm(x) for x in re.findall(OLD_ID,text,re.I)}
    matches = [cross[x] | official[x] for x in sorted(tokens)]
    exact_alias = set()
    a_list = [row.gene_as_reported] + re.split(r"\s*/\s*|\s+\(", row.gene_as_reported)
    for a in a_list:
        exact_alias.update(aliases[norm(a.rstrip(") "))])
    combined = set().union(*matches) if matches else set()
    confirmed = []
    if identifier not in reference:
        return "not_in_local_v5_reference",False,join(tokens),join(combined),join(exact_alias)
    if combined and any(g and identifier not in g for g in matches):
        return "historical_id_conflicts_with_claim",False,join(tokens),join(combined),join(exact_alias)
    # Includes both provider xref and official table where available. A copy of the
    # reported v5 in the prose alone is insufficient evidence of a native paper ID.
    native = (row.gene_as_reported == identifier or
              bool(re.search(r"原(?:文|始研究|论文).{0,65}(?:给出.{0,12}(?:v5|zm00001eb)|直接列出\s*zm00001eb)|"
                             r"explicit b73 v5 locus in primary paper|作者 dataset s1.{0,100}zm00001eb|原文 zm00001d\d+\s*/\s*zm00001eb",
                             norm(row.gene_mapping_basis))) and
              not re.search(r"一对多|两重叠|alternative|另一模型",norm(row.gene_mapping_basis)))
    for token, candidates in zip(sorted(tokens), matches):
        version = "v4" if token.startswith("zm00001d") else "legacy"
        back = (official_rev[identifier] | rev[(identifier,version)]) if version=="v4" else rev[(identifier,version)]
        if candidates=={identifier} and back=={token}:
            confirmed.append(token)
    if combined-{identifier}:
        status,strict="xref_one_to_many_or_identity_unresolved",False
    elif confirmed:
        status,strict="reciprocal_unique_local_xref",True
    elif native:
        status,strict="paper_native_v5_reported_reference_confirmed",True
    elif combined=={identifier}:
        status,strict="unique_forward_xref_reciprocity_unconfirmed",False
    elif exact_alias=={identifier}:
        status,strict="unique_exact_alias_only",False
    elif exact_alias and identifier not in exact_alias:
        status,strict="alias_conflict_review",False
    elif identifier in exact_alias:
        status,strict="ambiguous_alias",False
    elif re.search(r"引物|primer|loc[0-9]|maizegdb|ncbi", norm(row.gene_mapping_basis)):
        status,strict="source_specific_mapping_not_independently_reproduced",False
    else:
        status,strict="reference_membership_only",False
    return status,strict,join(tokens),join(combined),join(exact_alias)

HISTORY_ENDPOINTS = {
    "DTA":"days_to_anthesis","DTP":"days_to_anthesis","DTS":"days_to_silking",
    "TASSEL_EMERGENCE":"days_to_tassel","FLOWERING_TIME_UNSPECIFIED":"flowering_time",
    "ANTHESIS_GDU":"anthesis_thermal_time","DTP_GDU_TESTED_NO_CHANGE":"anthesis_thermal_time",
    "SILKING_GDU":"silking_thermal_time","DTS_GDU_TESTED_NO_CHANGE":"silking_thermal_time",
    "LEAF_NUMBER":"total_leaf_number","FLORAL_TRANSITION":"floral_transition",
}

def history_data(maps):
    paths = [
        HISTORY,
        MULTI/"independent_benchmark_preparation_v1/positive_evidence_registry.csv",
        MULTI/"flowering_A2_INM_fusion_v1/stage1_label_registry.csv",
        MULTI/"flowering_A2_INM_fusion_v1/flowering_curated_positive_registry.csv",
        MULTI/"flowering_DTA_LOO_and_label_expansion_v1/task_B/DTA_expansion_evidence_registry.csv",
        MULTI/"plant_height_prediction_v1/PH_evidence_registry.csv",
        *[MULTI/"kernel_TBN_evidence_weighted_optimization_v1/weak_seed_execution_20261127_v2/results"/
          f"{name}_complete_gene_evidence_registry.csv" for name in ("kernel","TBN")],
    ]
    v1 = read(HISTORY, usecols=["trait_id","gene_id_v5","gene_id_original","gene_symbol",
        "phenotype","unified_evidence_class","doi","source_url","source_identifier",
        "strict_v5_mapping","allow_reliable_training_positive","allow_evaluation_positive",
        "source_file","source_record_locator","label_role"])
    reference, aliases, cross, _, official, _, _ = maps
    by_gene, by_symbol, all_pubs = defaultdict(list), defaultdict(list), set()
    dev_genes, dev_citations = set(), set()
    history = set()

    def register(g, symbol, orig, pub, trait, category, source, locator, dev=False, v1_row=False):
        gs = set(re.findall(V5,g))
        for x in re.findall(OLD_ID,orig,re.I):
            possible = cross[norm(x)] | official[norm(x)]
            if len(possible)==1:
                gs.update(possible)
        gs &= reference
        symbols = {norm(s.rstrip(") ")) for s in [symbol,*re.split(r"\s*/\s*|\s+\(",symbol)] if s.strip()}
        details = dict(genes=gs,symbols=symbols,pubs=pub,trait=trait,category=category,
                       source=source,locator=locator,v1=v1_row)
        for gene in gs:
            by_gene[gene].append(details)
        for symbol_key in symbols:
            by_symbol[symbol_key].append(details)
        all_pubs.update(pub)
        if dev:
            dev_genes.update(gs)
            dev_citations.update(pub)
        if v1_row and category=="F" and re.fullmatch(V5,g) and g in reference:
            history.add((trait,g))

    for r in v1.loc[v1.unified_evidence_class.ne("P")].itertuples():
        endpoints = {HISTORY_ENDPOINTS[t] for t in r.phenotype.split(";") if t in HISTORY_ENDPOINTS}
        if r.trait_id != "flowering_time" or not endpoints:
            endpoints.add(r.trait_id)
        for endpoint in endpoints:
            register(r.gene_id_v5,r.gene_symbol,r.gene_id_original,
                     citations(r.doi,r.source_url,r.source_identifier),endpoint,r.unified_evidence_class,
                     r.source_file,r.source_record_locator,
                     # Treat the existing evidence registry as known to development.
                     dev=True, v1_row=True)
    origin_scope = defaultdict(set)
    for r in v1.loc[v1.unified_evidence_class.eq("F") & v1.strict_v5_mapping.str.lower().eq("true")].itertuples():
        if r.gene_id_v5 in reference:
            origin_scope[r.trait_id].add(r.gene_id_v5)

    for r in read(paths[1]).itertuples():
        register(r.gene_id_v5,r.gene_symbol,r.original_gene_id,
                 citations(r.candidate_original_paper_DOI,r.candidate_original_paper_PMID,r.author_positive_label_source_DOI,
                           r.earliest_global_report_DOI,r.earliest_global_report_PMID,r.paper_URL),
                 r.trait,"HISTORICAL_DEVELOPMENT",str(paths[1]),r.record_id,dev=True)
    for r in read(paths[2]).itertuples():
        register(r.current_strict_gene_id_v5,r.symbol,r.original_gene_id,
                 citations(r.modern_primary_DOI,r.modern_primary_PMID,r.modern_primary_URL),
                 "flowering_time","HISTORICAL_DEVELOPMENT",str(paths[2]),r.cohort+" / "+r.original_gene_id,dev=True)
    for r in read(paths[3]).itertuples():
        register(r.gene_id_v5,r.curated_symbol,r.original_gene_id,
                 citations(r.primary_doi,r.primary_pmid,r.secondary_experimental_source_doi,
                           r.original_citation_doi,r.original_citation_pmid,r.selected_evidence_url),
                 "flowering_time","HISTORICAL_DEVELOPMENT",str(paths[3]),r.original_gene_id,dev=True)
    for r in read(paths[4]).itertuples():
        register(r.gene_id_v5,r.symbol,r.original_gene_id,citations(r.doi,r.pmid,r.primary_url),
                 "days_to_anthesis","HISTORICAL_DEVELOPMENT",str(paths[4]),r.source_locator,dev=True)
    for r in read(paths[5]).itertuples():
        if r.used_for_v02_seed_similarity.lower()=="true" or r.legacy_train29.lower()=="true":
            register(r.gene_id_v5,r.gene_symbol,r.gene_id_original,
                     citations(r.publication_id,r.source_url,r.source_doi_review,r.source_pmid_review),
                     "plant_height_mature","HISTORICAL_DEVELOPMENT",str(paths[5]),r.record_id,dev=True)
    for p in paths[6:]:
        cols=["trait","gene_id_v5","original_gene_ids","gene_symbols","source_identifiers",
              "historical_author_positive","historical_weak_control","M1_source_qualified_this_run",
              "weak_seed_current_admitted","weak_seed_current_source_DOI"]
        block=read(p,usecols=cols)
        flags=["historical_author_positive","historical_weak_control","M1_source_qualified_this_run","weak_seed_current_admitted"]
        used=block[block[flags].apply(lambda c:c.str.lower().eq("true")).any(axis=1)]
        for r in used.itertuples():
            register(r.gene_id_v5,r.gene_symbols,r.original_gene_ids,
                     citations(r.source_identifiers,r.weak_seed_current_source_DOI),r.trait,
                     "HISTORICAL_DEVELOPMENT",str(p),r.gene_id_v5 or r.original_gene_ids,dev=True)
    return by_gene,by_symbol,all_pubs,dev_genes,dev_citations,history,origin_scope,paths,v1

def family(k):
    return "flowering_time" if k in FLOWERING else PARENTS.get(k,k)

def audit(source, maps, history, network):
    by_gene,by_symbol,all_pubs,dev_genes,dev_pubs,old_pairs,_,_,_ = history
    rows = []
    context_groups = source.groupby(["b73_gene_id","doi","trait_key"],sort=False)
    context_variants = {k:g.condition.nunique()>1 for k,g in context_groups}
    null_and_effect = {k:g.effect_direction.str.startswith("no_").any() and
                       (~g.effect_direction.str.startswith("no_")).any() and g.condition.nunique()>1
                       for k,g in context_groups}
    seen = set()
    for i,r in enumerate(source.itertuples(index=False), start=2):
        status,strict,tokens,targets,alias_targets = map_row(r,maps)
        trait,scope = phenotype(r.trait_key,r.trait_as_reported,r.condition,r.result_zh,r.evidence_id)
        category,outcome,conditional = assay(r)
        condition_group=(r.b73_gene_id,r.doi,r.trait_key)
        differing_context=null_and_effect[condition_group]
        strict_gene=r.b73_gene_id if strict else ""
        pub=citations(r.doi,r.pmid,r.source_url)
        cands=list(by_gene[r.b73_gene_id])
        for symbol in [r.gene_as_reported,*re.split(r"\s*/\s*|\s+\(",r.gene_as_reported)]:
            for candidate in by_symbol[norm(symbol.rstrip(") "))]:
                # An exact-symbol candidate with discordant mapped IDs is review-only.
                if not candidate["genes"] or r.b73_gene_id in candidate["genes"]:
                    cands.append(candidate)
        old_candidates=[x for x in cands if x["v1"]]
        overlap_pubs=[x for x in old_candidates if x["pubs"] & pub]
        same_f=[x for x in overlap_pubs if x["category"]=="F"]
        same_endpoint=[x for x in same_f if x["trait"]==trait]
        similar_endpoint=[x for x in same_f if family(x["trait"])==family(trait)]
        exact_locator=[x for x in same_endpoint if norm(x["locator"])==norm(r.source_locator)]
        # The saved flowering review explicitly maps DTA to Fig. 2D and
        # DTS to Fig. 2E. Both intake rows reference the same panels.
        shared_cct9_panel=(r.evidence_id in {"FT-PILOT-001","FT-PILOT-002"} and
            any("DTA panelD; DTS panelE" in x["locator"] for x in same_endpoint))
        raw_sig=(r.b73_gene_id,trait,norm(r.doi),norm(r.source_locator),norm(r.material),
                 norm(r.condition),norm(r.method),norm(r.intervention),norm(r.control),
                 norm(r.effect_direction),norm(r.result_zh))
        repeated=raw_sig in seen
        seen.add(raw_sig)
        publication_seen=bool(pub & all_pubs)
        direct_effect=category=="direct_intervention" and outcome=="reported_effect" and r.experimental_host=="Zea mays"
        endpoint_limited=trait in {"dta_or_flowering_event_unspecified","plant_height_stage_unspecified","flowering_time"}
        if repeated:
            overlap="duplicate_observation_within_intake"
        elif exact_locator or shared_cct9_panel:
            overlap="same_source_locator_gene_endpoint"
        elif same_endpoint:
            overlap="same_gene_endpoint_publication_overlap_observation_not_proven_same"
        elif similar_endpoint:
            overlap="same_gene_publication_related_endpoint_review"
        elif same_f:
            overlap="same_gene_publication_other_endpoint"
        elif overlap_pubs:
            overlap="same_gene_publication_other_evidence_type"
        elif any(x["category"]=="F" and not x["pubs"] and family(x["trait"])==family(trait) for x in old_candidates):
            overlap="historical_functional_record_without_publication_overlap_unresolved"
        elif any(x["category"]=="F" and x["trait"]==trait for x in old_candidates):
            overlap="additional_publication_for_previously_known_gene_endpoint"
        else:
            overlap="no_matching_v01_functional_record_found"
        lit_link=bool(r.candidate_record_ids.strip())
        dev_gene=r.b73_gene_id in dev_genes
        shared_dev_pub=bool(pub & dev_pubs)
        # Positive status covers the exact endpoint and condition only. All such
        # assay-qualified labels can enter a future scoped development pool.
        train=(direct_effect and strict and not endpoint_limited and not repeated and
               r.review_status=="source_verified" and bool(r.source_locator and r.control and pub))
        novel=train and overlap in {"no_matching_v01_functional_record_found",
              "additional_publication_for_previously_known_gene_endpoint",
              "same_gene_publication_other_endpoint","same_gene_publication_other_evidence_type"}
        external_candidate=train and not dev_gene and not shared_dev_pub and not lit_link
        if external_candidate:
            evaluate="reserve_candidate_pending_feature_and_study_independence"
        elif train and (dev_gene or shared_dev_pub):
            evaluate="exclude_from_independent_pool_historical_gene_or_publication"
        elif train:
            evaluate="hold_literature_source_exposure_unresolved"
        else:
            evaluate="not_positive_under_admission_rule"
        # Preserve effects verbatim. The source does not have a numeric effect
        # column; avoid parsing p-values, sample counts, or treatment doses as effects.
        row=r._asdict()
        row.update(source_csv_row=i,canonical_endpoint_id=trait,related_v02_trait_id=family(trait),
                   measurement_scope=scope,assay_category=category,effect_outcome_class=outcome,
                   context_specific=conditional or context_variants[condition_group], effect_vs_null_by_condition=differing_context,
                   effect_size_source_text=r.result_zh, effect_size_excerpt=r.source_excerpt,
                   b73_v5_mapping_audit_status=status,strict_v5_mapping=strict,strict_gene_id_v5=strict_gene,
                   old_ids_from_provider_basis=tokens,local_xref_candidate_v5_ids=targets,
                   local_alias_candidate_v5_ids=alias_targets,
                   in_frozen_strict_lowconf=(strict_gene in network),
                   original_gene_trait_historical_function_pairs=(trait,r.b73_gene_id) in old_pairs,
                   history_v01_overlap_class=overlap,historical_same_gene_publication_evidence_locations=join(
                       [f"{x['source']} {x['locator']}" for x in overlap_pubs]),
                   v01_publication_seen=publication_seen, history_development_gene_seen=dev_gene,
                   history_development_publication_seen=shared_dev_pub,
                   source_candidate_record_ids_present=lit_link,
                   historical_development_index_hits=join([f"{x['source']} {x['locator']}"
                       for x in cands if x["pubs"]&pub or x["trait"]==trait]),
                   repeated_import_observation=repeated,has_reported_direct_intervention_effect=direct_effect,
                   confirmed_v01_duplicate_assay=bool(exact_locator or shared_cct9_panel),
                   candidate_training_positive_exact_endpoint=train and not external_candidate,
                   candidate_frozen_evaluation_reserve=external_candidate,
                   independent_evaluation_approved=False, training_quality_positive_any_role=train,
                   screened_new_function_observation_vs_v01=novel,
                   website_display_only=not train and category!="genetic_association_or_allele_substitution",
                   use_scope=evaluate if train else (
                       "genetic_related_evidence_not_functional_positive" if category=="genetic_association_or_allele_substitution"
                       else "context_support_or_display_pending"),
                   verified_negative=False,
                   knowledge_exposure_review="source citation, candidate IDs, historical gene or DOI are screening signals; static RAG/GO/INM independence not established")
        rows.append(row)
    frame = pd.DataFrame(rows)
    reserves=frame.loc[frame.candidate_frozen_evaluation_reserve]
    reserve_genes=set(reserves.b73_gene_id)
    reserve_dois=set(reserves.doi.map(norm))
    reserve_pmids=set(reserves.pmid)-{""}
    group=frame.b73_gene_id.isin(reserve_genes)|frame.doi.map(norm).isin(reserve_dois)|frame.pmid.isin(reserve_pmids)
    # Reserve related observations together even when an individual row failed
    # positive admission. This includes all roles and traits from that group.
    frame["reserve_group_quarantined"]=group
    frame.loc[group & frame.candidate_training_positive_exact_endpoint,"use_scope"]="held_out_with_reserve_gene_or_publication"
    frame.loc[group,"candidate_training_positive_exact_endpoint"]=False
    return frame

def build_statistics(d, history):
    _, _, _, _, _, normalized_pairs, old_map, _, v1 = history
    normalized = defaultdict(set)
    for endpoint,gene in normalized_pairs:
        normalized[endpoint].add(gene)
    outputs=[]
    for endpoint in sorted(set(d.canonical_endpoint_id)|set(old_map)|set(normalized)|set(v1.trait_id)):
        g=d.loc[d.canonical_endpoint_id.eq(endpoint)]
        prev=v1.loc[v1.trait_id.eq(endpoint)]
        old=normalized[endpoint]
        qualified=g.loc[g.training_quality_positive_any_role]
        new=set(qualified.strict_gene_id_v5)
        candidate=set(g.loc[g.candidate_training_positive_exact_endpoint,"strict_gene_id_v5"])
        reserve=set(g.loc[g.candidate_frozen_evaluation_reserve,"strict_gene_id_v5"])
        historic_train=set(prev.loc[prev.allow_reliable_training_positive.str.lower().eq("true"),"gene_id_v5"])-{""}
        existing_assays=qualified.loc[qualified.history_v01_overlap_class.str.startswith(("same_source_locator","same_gene_endpoint_publication"))]
        outputs.append(dict(canonical_endpoint_id=endpoint,related_v02_trait_id=family(endpoint),
            raw_trait_keys=join(g.trait_key),raw_names_zh=join(g.trait_name_zh),intake_evidence_records=len(g),
            intake_raw_gene_trait_pairs=len(g[["b73_gene_id","trait_key"]].drop_duplicates()),
            intake_deduplicated_observations=int((~g.repeated_import_observation).sum()),
            intake_claimed_unique_genes=g.b73_gene_id.nunique(),intake_strict_v5_genes=g.strict_gene_id_v5.replace("",pd.NA).nunique(),
            intake_n_unique_dois=g.doi.nunique(),direct_intervention_rows=int(g.assay_category.eq("direct_intervention").sum()),
            genetic_association_or_substitution_rows=int(g.assay_category.eq("genetic_association_or_allele_substitution").sum()),
            rescue_rows=int(g.assay_category.isin(["genetic_complementation","physiological_or_context_rescue"]).sum()),
            no_difference_or_no_decrease_rows=int(g.effect_outcome_class.str.startswith("no_").sum()),
            conditional_or_multicontext_rows=int(g.context_specific.sum()),
            v01_evidence_rows_before=len(prev),v01_function_rows_before=int(prev.unified_evidence_class.eq("F").sum()),
            v01_strict_function_genes_raw_label=len(old_map.get(endpoint,set())),
            v01_strict_function_genes_before=len(old),intake_quality_positive_genes=len(new),
            overlapping_strict_function_gene_endpoint_pairs=len(old & new),
            added_strict_function_gene_endpoint_pairs=len(new-old),
            strict_function_genes_after_dedup=len(old|new),
            prior_functional_publication_endpoint_overlap_records=len(existing_assays),
            confirmed_v01_duplicate_assay_rows=int(g.confirmed_v01_duplicate_assay.sum()),
            screened_new_functional_observation_rows=int(g.screened_new_function_observation_vs_v01.sum()),
            v01_training_positive_genes_before=len(historic_train),
            intake_train_candidates_dedup=len(candidate),
            added_training_candidates_after_gene_endpoint_dedup=len(candidate-historic_train),
            training_pool_after_dedup_descriptive=len(candidate|historic_train),
            intake_reserve_candidates_dedup=len(reserve),approved_independent_eval_genes=0,
            intake_train_genes_with_frozen_lowconf=g.loc[g.candidate_training_positive_exact_endpoint & g.in_frozen_strict_lowconf,"strict_gene_id_v5"].nunique(),
            strict_training_addition_ids=join(candidate-historic_train),reserve_gene_ids=join(reserve),
            notes="按端点内基因去重；未强行将条件或近端点合并为统一标签；合计跨端点会重复基因"))
    return pd.DataFrame(outputs)

def bridge_v02(stats):
    base=read(V2/"trait_modeling_eligibility.csv")
    linked = stats.drop(columns=["related_v02_trait_id"]).rename(columns={"canonical_endpoint_id":"trait_id"})
    d=base.merge(linked,on="trait_id",how="outer",validate="one_to_one",indicator="audited_scope")
    d["associated_trait_qualification"]=d.apply(
        lambda r: "沿用关联准入；新增直接功能证据仅作相应端点种子候选" if r["audited_scope"]=="both"
        else ("扩展测量端点；未审核独立GWAS位点" if r["audited_scope"]=="right_only" else "沿用原v0.2准入"),axis=1)
    d["followup"] = ("复用现有GWAS与多组学清单；CUBIC B路线仍需同版本区间映射和研究留出，"
                     "附加功能标签不改变关联位点的独立性")
    return d

def apply_resource_coverage(d, registry_path, atlas_path, go_path, domain_path):
    terms=read(registry_path)
    terms=terms.loc[terms.record_scope.eq("GWAS_EXTENSION") & terms.canonical_trait_id.ne("")]
    term_map=dict(zip(terms.trait_id.str.removeprefix("gwas:"),terms.canonical_trait_id))
    term_map["PPTO:0000577"]="salt_tolerance"
    atlas=read(atlas_path,usecols=["trait_accession","mapped_candidate_gene_ids","pmid"])
    wanted=set(d.strict_gene_id_v5)-{""}
    context=defaultdict(set)
    for r in atlas.loc[atlas.trait_accession.isin(term_map) & atlas.mapped_candidate_gene_ids.ne("")].itertuples():
        for gene in set(re.findall(V5,r.mapped_candidate_gene_ids)) & wanted:
            context[(term_map[r.trait_accession],gene)].add(r.trait_accession)
    d["atlas_related_trait_gene_overlap_terms"]=[
        join(context.get((r.canonical_endpoint_id,r.strict_gene_id_v5),set())|
             context.get((r.related_v02_trait_id,r.strict_gene_id_v5),set())) if r.strict_v5_mapping else "NA"
        for r in d.itertuples()]
    for p,name in [(go_path,"go"),(domain_path,"domain")]:
        observed=set(read(p,usecols=["start_id"]).start_id)
        d["local_"+name+"_coverage"]=d.strict_gene_id_v5.map(
            lambda g: "NA" if not g else ("covered" if g in observed else "no_record"))
    return d

def main():
    sys.stdout.reconfigure(encoding="utf-8")
    assert sha(SOURCE)==SOURCE_SHA256
    source=read(SOURCE)
    assert len(source)==413 and source.evidence_id.is_unique and source.b73_gene_id.nunique()==153
    assert source.trait_key.nunique()==144 and source.doi.nunique()==138
    assert len(source[["trait_key","b73_gene_id"]].drop_duplicates())==281
    maps=mapping_resources()
    # Use exactly the project’s frozen, source-audited lowconf intersection.
    nm=ROOT/"collaboration/MaizeGene_24Traits_Prediction_Base_v1/data/id_mapping/strict_common_identity_25289.csv"
    network=set(read(nm).gene_id_v5)
    history=history_data(maps)
    registry=V1/"trait_registry.csv"
    atlas=EXP/"gene_trait_v1/external_gwas_audit/gwas_evidence_levels.csv"
    go=BASE/"relationships/edges_gene_go.csv"
    domain=BASE/"relationships/edges_gene_domain.csv"
    watch=[SOURCE,*maps[-1],*history[-2],nm,V2/"trait_modeling_eligibility.csv",registry,atlas,go,domain]
    before={str(p):sha(p) for p in watch}
    d=audit(source,maps,history,network)
    d=apply_resource_coverage(d,registry,atlas,go,domain)
    s=build_statistics(d,history)
    linked=bridge_v02(s)
    keys=["trait_key","trait_name_zh","trait_as_reported","canonical_endpoint_id","related_v02_trait_id","measurement_scope"]
    cross=d.groupby(keys,sort=True,dropna=False).agg(
        source_rows=("evidence_id","size"),source_evidence_ids=("evidence_id",join)).reset_index()
    assert d[source.columns].equals(source) and d.evidence_id.is_unique
    assert not d.verified_negative.any() and not d.independent_evaluation_approved.any()
    assert not (d.candidate_training_positive_exact_endpoint & d.candidate_frozen_evaluation_reserve).any()
    reserved=d.loc[d.reserve_group_quarantined]
    train=d.loc[d.candidate_training_positive_exact_endpoint]
    assert not (set(reserved.b73_gene_id)&set(train.b73_gene_id) or set(reserved.doi)&set(train.doi))
    assert d.loc[d.training_quality_positive_any_role,"strict_v5_mapping"].all()
    assert s.intake_evidence_records.sum()==len(d)
    assert s.canonical_endpoint_id.is_unique and linked.trait_id.is_unique
    assert before=={str(p):sha(p) for p in watch}
    for filename, table in zip(OUT_FILES,[d,cross,s,linked]):
        output=OUT/filename
        if "--replace-derived" in sys.argv:
            tmp=output.with_suffix(".csv.new")
            table.to_csv(tmp,index=False,encoding="utf-8-sig",na_rep="NA",mode="x")
            tmp.replace(output)
        else:
            table.to_csv(output,index=False,encoding="utf-8-sig",na_rep="NA",mode="x")
        print(filename, len(table), "SHA256", sha(output))
    print("Immutable inputs SHA256:", before)
    print("Canonical endpoints:",d.canonical_endpoint_id.nunique())
    print("Canonical gene pairs (all reported IDs):",len(d[["canonical_endpoint_id","b73_gene_id"]].drop_duplicates()))
    print("Assay classes:",d.assay_category.value_counts().to_dict())
    print("Outcomes:",d.effect_outcome_class.value_counts().to_dict())
    print("Context specific:",int(d.context_specific.sum()),"condition-dependent reported effect/no-difference:",int(d.effect_vs_null_by_condition.sum()))
    print("Identity status:",d.b73_v5_mapping_audit_status.value_counts().to_dict())
    print("Historical overlap class:",d.history_v01_overlap_class.value_counts().to_dict())
    for key in ["strict_v5_mapping","has_reported_direct_intervention_effect","training_quality_positive_any_role",
                "candidate_training_positive_exact_endpoint","candidate_frozen_evaluation_reserve",
                "screened_new_function_observation_vs_v01","website_display_only"]:
        subset=d.loc[d[key]]
        print(key,len(subset),subset.b73_gene_id.nunique(),len(subset[["canonical_endpoint_id","b73_gene_id"]].drop_duplicates()))
    print("Strict after-dedup totals (gene-endpoint pairs):",s[
        ["v01_strict_function_genes_before","added_strict_function_gene_endpoint_pairs","strict_function_genes_after_dedup",
        "prior_functional_publication_endpoint_overlap_records"]].sum().to_dict())
    print(s.loc[s.intake_evidence_records.gt(0),["canonical_endpoint_id","intake_evidence_records",
        "intake_quality_positive_genes","added_strict_function_gene_endpoint_pairs"]].sort_values(
            "intake_evidence_records",ascending=False).head(20).to_string(index=False))

if __name__=="__main__":
    main()


