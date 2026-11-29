from collections import Counter, defaultdict
from pathlib import Path
import csv
import hashlib
import json
import re

import pandas as pd

OUT = Path(__file__).resolve().parent
EX = OUT.parent
PROJECT = EX.parent
M = EX / "multi_trait_prediction_v1"
V1 = EX / "maize_trait_kg_v0_1"
V2 = EX / "maize_trait_kg_v0_2"
BASE = PROJECT / "collaboration/MaizeGene_24Traits_Prediction_Base_v1/data"
DATA = PROJECT / "data/maizegdb"
SNAP = OUT / "source_snapshots"
BENCH = V2 / "unified_benchmark_v1"
FEATURES = V2 / "multiomics_ranking_v1/gene_multiomics_features"
V5 = re.compile(r"Zm00001eb\d{6}")
V4 = re.compile(r"Zm00001d\d{6}")
V3 = re.compile(r"GRMZM\d+G\d+")
DOI = re.compile(r"10\.\d{4,9}/[-\w./();]+",re.I)
META_DOIS = {"10.1038/s41588-022-01262-1"}  # seed-set author paper is not the assay DOI for each listed gene

GROUPS = {
 "architecture":("生长株型","Growth and architecture"),
 "reproduction":("生殖发育","Reproductive development"),
 "quality":("代谢品质","Metabolism and composition"),
 "nutrient_water":("养分水分","Nutrient and water use"),
 "abiotic":("非生物胁迫","Abiotic stress"),
 "biotic":("病虫害抗性","Biotic stress resistance"),
}

PLAN = {
 "plant_height":("株高","Plant height","architecture","Vertical plant height; maturity, landmark and unit must stay in the endpoint."),
 "leaf_angle_scope":("叶夹角","Leaf angle","architecture","Angle and reference axis must be specified; leaf identity and stage are retained."),
 "root_development":("根系发育","Root development","architecture","Root formation or development; separate morphology and biomass endpoints."),
 "leaf_senescence":("叶片衰老","Leaf senescence","architecture","Senescence of leaves; timing, greenness and chlorophyll are distinct measurements."),
 "flowering_time":("开花期","Flowering time","reproduction","Family of reproductive timing traits. DTA, DTS, DTT, ASI and thermal time use distinct endpoints."),
 "tassel_branch_number":("雄穗分枝数","Tassel branch number","reproduction","Branch count, retaining which branch order is counted and the assay protocol."),
 "ear_development":("雌穗发育","Ear development","reproduction","Female inflorescence development; related morphology and yield components remain separate."),
 "kernel_development":("籽粒发育","Kernel development","reproduction","Developmental effects on the kernel, embryo or endosperm; distinct from mature size and yield."),
 "starch_biosynthesis":("淀粉合成","Starch biosynthesis","quality","Biological process; measured starch content is a related, distinct endpoint."),
 "grain_protein_accumulation":("籽粒蛋白积累","Grain protein accumulation","quality","Deposition in grain; protein concentration or final content is a distinct endpoint."),
 "grain_oil_accumulation":("籽粒油脂积累","Grain oil accumulation","quality","Oil deposition; distinguish final concentration, total oil and individual lipids."),
 "photosynthesis":("光合作用","Photosynthesis","quality","Photosynthesis; rates, chlorophyll, photochemistry and assay conditions remain distinct."),
 "nitrogen_use_efficiency":("氮利用效率","Nitrogen use efficiency","nutrient_water","Efficiency measures depend on nitrogen input and the defined output; uptake is a distinct endpoint."),
 "phosphorus_acquisition_utilization":("磷吸收利用","Phosphorus acquisition and use","nutrient_water","Phosphorus uptake, transport, deficiency response and use efficiency remain distinct."),
 "potassium_uptake_transport":("钾吸收与转运","Potassium uptake and transport","nutrient_water","Potassium acquisition and transport, distinct from potassium concentration."),
 "water_use_efficiency":("水分利用效率","Water-use efficiency","nutrient_water","Output per water input or gas-exchange equivalent; distinguish instantaneous and whole-plant metrics."),
 "drought_tolerance":("抗旱","Drought tolerance","abiotic","Plant response to water limitation; retain stress phase, survival, biomass and yield endpoints separately."),
 "heat_tolerance":("耐热","Heat tolerance","abiotic","Heat response, with tissue, developmental stage, treatment and endpoint retained."),
 "cold_tolerance":("耐寒","Cold tolerance","abiotic","Cold response; chilling and freezing assays remain distinct."),
 "salt_tolerance":("耐盐","Salt tolerance","abiotic","Salinity response; concentration, ion, timing and measured endpoint remain separate."),
 "northern_leaf_blight_resistance":("大斑病","Northern leaf blight resistance","biotic","Resistance to Exserohilum turcicum; severity and response depend on assay/source."),
 "southern_rust_resistance":("南方锈病","Southern corn rust resistance","biotic","Response to Puccinia polysora; common rust is a different pathogen/trait."),
 "common_smut_resistance":("瘤黑粉病","Common smut resistance","biotic","Resistance to Ustilago maydis; distinct from head smut."),
 "fall_armyworm_resistance":("草地贪夜蛾","Fall armyworm resistance","biotic","Response to Spodoptera frugiperda; distinguish host injury, feeding and insect growth endpoints."),
}

# Direction is project endpoint -> broader topic. Every edge is semantics only.
PARENT = {}
for parent, children in {
 "plant_height": "plant_height_mature|plant_height_vegetative|plant_height_stage_unspecified|seedling_height",
 "leaf_angle_scope": "leaf_angle|mature_leaf_angle|juvenile_leaf_angle",
 "root_development": "root_dry_weight|root_fresh_weight|root_biomass|total_root_length|radicle_length|seedling_root_length|primary_root_length|root_network_area|lateral_root_primordia_density|deep_root_biomass|root_angle_opening|lateral_root_number|lateral_root_elongation|adventitious_root_number|root_cell_elongation|root_projected_area|root_surface_area|root_average_diameter|root_volume|root_tip_number|root_fork_number|root_crossing_number",
 "flowering_time": "days_to_anthesis|days_to_silking|days_to_tassel|anthesis_silking_interval|cubic:ATI|cubic:STI|anthesis_thermal_time|silking_thermal_time|floral_transition|dta_or_flowering_event_unspecified",
 "ear_development": "ear_length|ear_diameter|ear_weight|ear_height|kernel_row_number|kernel_number_per_ear|kernel_number_per_row|cubic:ED|cubic:EW|cubic:ERN|cubic:CW|cubic:LBT",
 "kernel_development": "endosperm_development|embryo_development|endosperm_dna_fragmentation|endosperm_cell_number|aleurone_layer_organization",
 "starch_biosynthesis": "grain_starch_content|endosperm_starch_content",
 "grain_protein_accumulation": "grain_protein_content",
 "grain_oil_accumulation": "grain_oil_content|grain_fat_content|triacylglycerol_content",
 "photosynthesis": "photosynthetic_rate|net_photosynthetic_rate|total_chlorophyll_content|chlorophyll_a_content|chlorophyll_b_content|chlorophyll_index",
 "drought_tolerance": "seedling_survival_after_drought|leaf_relative_water_content|detached_leaf_water_loss",
 "heat_tolerance": "heat_tolerance_seedling|heat_stress_survival_rate|pollen_fertility_under_heat|heat_injury_ratio",
 "cold_tolerance": "cold_tolerance_seedling|chilling_leaf_electrolyte_leakage|cold_wilting",
 "southern_rust_resistance": "southern_corn_rust_symptoms",
 "fall_armyworm_resistance": "fall_armyworm_larval_fresh_weight",
 "grain_yield": "grain_yield_per_plant|grain_yield_per_area|grain_yield_per_row|kernel_weight_per_ear|cubic:KWPE",
}.items():
    PARENT.update({c:parent for c in children.split("|")})

# The match criterion is explicit on each edge; ontology mappings never pool labels.
TO_LINKS = {
 "plant_height":("TO:0000207","ontology_concept_match"),
 "plant_height_mature":("TO:0000207","broader_ontology_trait"),
 "plant_height_stage_unspecified":("TO:0000207","broader_ontology_trait"),
 "leaf_angle_scope":("TO:0000206","ontology_concept_match"),
 "leaf_angle":("TO:0000206","broader_ontology_trait"),
 "tassel_branch_number":("TO:0000813","ontology_concept_match"),
 "drought_tolerance":("TO:0000276","ontology_concept_match"),
 "salt_tolerance":("TO:0006001","ontology_concept_match"),
 "grain_protein_content":("TO:0000490","broader_ontology_trait"),
 "root_development":("TO:0000985","related_ontology_trait"),
 "kernel_weight":("TO:0000181","related_ontology_trait"),
 "hundred_kernel_weight":("TO:0000181","related_ontology_trait"),
}
PO_LINKS = {
 "root_development":("PO:0009005","anatomical_context"),
 "leaf_angle_scope":("PO:0025034","anatomical_context"),
 "leaf_senescence":("PO:0025034","anatomical_context"),
 "tassel_branch_number":("PO:0009049","anatomical_context"),
 "ear_development":("PO:0009049","anatomical_context"),
 "days_to_silking":("PO:0006488","anatomical_context"),
 "kernel_development":("PO:0009010","anatomical_context"),
 "endosperm_development":("PO:0009089","anatomical_context"),
 "embryo_development":("PO:0009009","anatomical_context"),
 "endosperm_starch_content":("PO:0009089","anatomical_context"),
 "plant_height":("PO:0009006","anatomical_context"),
}

def rd(path,**kw):
    return pd.read_csv(path,dtype=str,keep_default_na=False,encoding="utf-8-sig",low_memory=False,**kw)

def yes(v):
    return str(v).casefold() in {"true","yes","1"}

def clean(v):
    t=str(v).strip()
    return "" if t.casefold() in {"na","nan","none","null","-","n/a","<na>"} else t

def parts(value):
    return [t for v in re.split(r"[|,;]",str(value)) if (t:=clean(v))]

def pipe(items):
    return "|".join(sorted({str(v) for v in items if clean(v)}))

def norm(s):
    return " ".join(re.findall(r"[a-z0-9]+",str(s).casefold()))

def dois(text):
    return {m.group(0).rstrip(".,;)").casefold() for m in DOI.finditer(str(text))} - META_DOIS

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def short_hash(*args):
    return hashlib.sha256("\x1f".join(map(str,args)).encode()).hexdigest()[:20]

def write(name, rows):
    path=OUT/name
    stage=path.with_suffix(".csv.new")
    frame=rows if isinstance(rows,pd.DataFrame) else pd.DataFrame(rows)
    frame.to_csv(stage,index=False,encoding="utf-8-sig",na_rep="NA",mode="x")
    stage.replace(path)
    print("SAVED",name,len(frame),digest(path),flush=True)

def read_obo(path):
    if not path.exists():
        return "",{}
    version=""
    sections={}
    row=None
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        if line.startswith("data-version:"):
            version=line.split(": ",1)[1]
        if line.startswith("["):
            row=defaultdict(list) if line=="[Term]" else None
            continue
        if row is None or ": " not in line:
            continue
        k,v=line.split(": ",1)
        row[k].append(v)
        if k=="id":
            assert v not in sections
            sections[v]=row
    return version,sections

class Traits:
    def __init__(self):
        self.rows={}
        self.edges=[]
        self.versions={}
        self.ont={}
        for ns,file in [("TO","plant_trait_to.obo"),("PO","plant_ontology_po.obo")]:
            version,terms=read_obo(SNAP/file)
            self.ont.update(terms)
            self.versions[ns]=version
        for n,(zh,en) in GROUPS.items():
            self.add("group:"+n,node_kind="upper_group",trait_name_zh=zh,trait_name_en=en,
                     trait_class=n,source_namespace="MaizeTraitKG_v03")
        for t,(zh,en,group,d) in PLAN.items():
            self.add(t,trait_name_zh=zh,trait_name_en=en,trait_class=group,phenotype_definition=d,
                     planned_24=True,node_kind="planned_trait_scope",source_namespace="MaizeTraitKG_v03")
            self.link(t,"group:"+group,"classified_under","project_scope","MaizeTraitKG_v03")
        local=rd(V1/"trait_registry.csv")
        assert local.record_scope.eq("CORE_INVENTORY").sum()==25
        assert local.record_scope.eq("GWAS_EXTENSION").sum()==321
        for r in local.itertuples(index=False):
            kind={"CORE_INVENTORY":"historical_trait_or_endpoint","GWAS_EXTENSION":"atlas_reported_phenotype",
                  "LITERATURE_EXTENSION":"historical_literature_scope","EVIDENCE_EXTENSION":"historical_evidence_endpoint"}.get(r.record_scope,"historical_scope")
            self.add(r.trait_id,node_kind=kind,trait_name_zh=r.trait_name_zh,trait_name_en=r.trait_name_en,
                     phenotype_definition=r.phenotype_definition,synonyms=r.synonyms,trait_class=r.trait_class,
                     source_namespace="GWAS_Atlas" if kind=="atlas_reported_phenotype" else "MaizeTraitKG_v01",
                     source_locator=r.source_record_locator,historical_25=r.record_scope=="CORE_INVENTORY",
                     atlas_321=r.record_scope=="GWAS_EXTENSION",prior_crosswalk_status=r.crosswalk_status,
                     original_canonical_id=r.canonical_trait_id,original_definition=r.phenotype_definition)
        for r in local.itertuples(index=False):
            if clean(r.canonical_trait_id) and r.canonical_trait_id!=r.trait_id:
                self.add(r.canonical_trait_id)
                self.link(r.trait_id,r.canonical_trait_id,"reported_crosswalk","source_pending_or_related",
                          "MaizeTraitKG_v01",r.crosswalk_status)
        cubic=rd(V2/"cubic_trait_coverage_summary.csv")
        assert len(cubic)==23
        for r in cubic.itertuples(index=False):
            t="cubic:"+r.trait_author_code.upper()
            self.add(t,node_kind="cubic_measured_endpoint",source_namespace="CUBIC",trait_name_zh=r.phenotype,
                     trait_name_en="CUBIC "+r.trait_author_code,phenotype_definition=r.phenotype,synonyms=r.trait_author_code,
                     cubic_23=True,source_locator=r.trait_author_code)
            if t!=r.trait_id:
                self.add(r.trait_id)
                self.link(t,r.trait_id,"measured_endpoint_in_trait_family","study_protocol_retained","CUBIC",
                          "CUBIC 50% threshold, timing origin, unit or assay definition retained in source")
        for local,maps in [(t,TO_LINKS) for t in TO_LINKS]+[(t,PO_LINKS) for t in PO_LINKS]:
            v,k=maps[local]
            if v in self.ont and self.ont[v].get("is_obsolete")!=["true"]:
                self.add(local)
                self.o_term(v)
                self.link(local,v,k,"verified_external_term_semantics_only","Planteome",
                          self.ont[v]["name"][0])
        self.exact_ontology_names()

    def add(self,key,**fields):
        if not clean(key):
            key="unresolved:unspecified_phenotype"
        if key not in self.rows:
            self.rows[key]={"trait_id":key}
        row=self.rows[key]
        for k,v in fields.items():
            if k in {"planned_24","historical_25","cubic_23","atlas_321","intake_endpoint"}:
                row[k]=bool(row.get(k,False) or v)
            elif clean(v) and not clean(row.get(k,"")):
                row[k]=v
        return key

    def o_term(self,k):
        r=self.ont.get(k,{})
        return self.add(k,node_kind="ontology_trait" if k.startswith("TO:") else "ontology_anatomy",
                        trait_name_en=r.get("name",[k])[0], source_namespace="Planteome",
                        phenotype_definition=r.get("def",[""])[0],
                        synonyms=pipe(x.split('"')[1] for x in r.get("synonym",[]) if '"' in x),
                        ontology_release=self.versions.get(k.split(":")[0],""),ontology_id=k)

    def link(self,a,b,kind,status,source,note=""):
        if a==b:
            return
        self.edges.append(dict(subject_trait_id=a,object_trait_id=b,relation_type=kind,
                               mapping_status=status,source_id=source,notes=note,
                               permits_label_propagation=False))

    def exact_ontology_names(self):
        names=defaultdict(set)
        for k,r in self.ont.items():
            if not k.startswith("TO:") or r.get("is_obsolete")==["true"]:
                continue
            for v in r.get("name",[])+[v.split('"')[1] for v in r.get("synonym",[]) if '" EXACT ' in v]:
                if norm(v):
                    names[norm(v)].add(k)
        visited=set(TO_LINKS)
        for t,r in list(self.rows.items()):
            if t in visited or not r.get("atlas_321") or not clean(r.get("trait_name_en","")):
                continue
            match=names.get(norm(r["trait_name_en"]),set())
            if len(match)==1:
                k=next(iter(match))
                self.o_term(k)
                self.link(t,k,"lexical_ontology_candidate","exact_name_only_protocol_unverified","Planteome")

    def finalize(self):
        for t in list(self.rows):
            if t in PARENT:
                p=PARENT[t]
                self.add(p)
                how="related_measurement" if t in {"grain_starch_content","endosperm_starch_content","grain_protein_content",
                      "grain_oil_content","ear_height","leaf_relative_water_content","detached_leaf_water_loss","grain_fat_content"} else "narrower_or_component_phenotype"
                self.link(t,p,how,"curated_scope_only","MaizeTraitKG_v03")
        # Include graph ancestors of terms actually used; don't register all PO anatomy as study phenotypes.
        queue=[t for t in self.rows if t in self.ont]
        seen=set()
        while queue:
            k=queue.pop()
            if k in seen:
                continue
            seen.add(k)
            r=self.ont[k]
            parents=[(p.split()[0],"is_a") for p in r.get("is_a",[])]
            parents.extend((p.split()[1],"part_of") for p in r.get("relationship",[]) if p.startswith("part_of "))
            for p,rel in parents:
                if p in self.ont and self.ont[p].get("is_obsolete")!=["true"]:
                    self.o_term(p)
                    self.link(k,p,rel,"ontology_asserted","Planteome",self.versions.get(k.split(":")[0],""))
                    queue.append(p)
        for k,r in self.rows.items():
            if not clean(r.get("node_kind","")):
                r["node_kind"]="project_reported_endpoint"
            if not clean(r.get("trait_name_en","")):
                r["trait_name_en"]=k.replace("_"," ")
                r["english_label_origin"]="identifier_rendering_pending_terminology_review"
            if not clean(r.get("phenotype_definition","")):
                r["phenotype_definition"]="Measurement definition remains source-specific or unverified."
            for flag in ("planned_24","historical_25","cubic_23","atlas_321","intake_endpoint"):
                r.setdefault(flag,False)
        edges=pd.DataFrame(self.edges).drop_duplicates(["subject_trait_id","object_trait_id","relation_type","source_id"])
        assert set(edges.subject_trait_id)|set(edges.object_trait_id)<=self.rows.keys()
        return pd.DataFrame(self.rows.values()).sort_values("trait_id"),edges.sort_values(["subject_trait_id","object_trait_id","relation_type"])

def reciprocal(path, source_pattern, target_pattern):
    f=defaultdict(set)
    b=defaultdict(set)
    with path.open(encoding="utf-8-sig") as stream:
        for row in csv.reader(stream,delimiter="\t"):
            if len(row)<2 or not source_pattern.fullmatch(row[0]):
                continue
            for q in parts(row[1]):
                if target_pattern.fullmatch(q):
                    f[row[0]].add(q)
                    b[q].add(row[0])
    ok={x:next(iter(ys)) for x,ys in f.items() if len(ys)==1 and len(b[next(iter(ys))])==1}
    return ok, f

class Identity:
    def __init__(self,g):
        self.master=set(g.gene_id)
        xref=DATA/"supplementary/xref"
        self.v4path=xref/"B73v4_to_B73v5_official.tsv"
        self.v3path=xref/"B73v3_to_B73v4_official.tsv"
        self.audited=BASE/"id_mapping/legacy_identity_lookup_audited.csv"
        self.v4,self.v4_candidates=reciprocal(self.v4path,V4,V5)
        self.v3,self.v3_candidates=reciprocal(self.v3path,V3,V4)
        a=rd(self.audited)
        self.prior={r.input_term:r.gene_id_v5 for r in a.itertuples(index=False)
                    if r.gene_id_v5 in self.master and "reciprocal" in r.mapping_rule}
        self.conflicts={k for k,v in self.prior.items() if k in self.v4 and self.v4[k]!=v}
        self.v4={k:v for k,v in self.v4.items() if k not in self.conflicts and v in self.master}
        self.v3_v5={x:self.v4[y] for x,y in self.v3.items() if y in self.v4}
        self.strict_old={**self.v4,**self.v3_v5}
        for k,v in self.prior.items():
            if k not in self.conflicts and k not in self.strict_old and (V4.fullmatch(k) or V3.fullmatch(k)):
                expected=self.v4_candidates.get(k,set()) if V4.fullmatch(k) else {
                    z for y in self.v3_candidates.get(k,set()) for z in self.v4_candidates.get(y,set())}
                if expected=={v}:
                    self.strict_old[k]=v

    def locate(self, raw, admitted="", audited=False, remap=False):
        r=clean(raw)
        a=clean(admitted)
        direct={x for x in V5.findall(r) if x in self.master}
        old=set(V4.findall(r)+V3.findall(r))
        direct.update(self.strict_old[z] for z in old if remap and z in self.strict_old)
        if audited and a in self.master:
            return ("","conflicting_source_and_reference") if direct and direct!={a} else (a,"strict_from_audited_source")
        if len(direct)==1 and not (old & self.conflicts):
            x=next(iter(direct))
            if any(len(self.v4_candidates.get(z,set())-{x}) and z not in self.strict_old for z in old):
                return "","ambiguous_legacy_reference"
            return x,"native_v5" if V5.search(r) else "strict_official_reciprocal_chain"
        return "","ambiguous_accessions" if len(direct)>1 else "unresolved_or_not_strict"

