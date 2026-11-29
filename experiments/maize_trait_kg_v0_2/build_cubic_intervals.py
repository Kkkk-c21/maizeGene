from pathlib import Path
from collections import defaultdict, Counter
from decimal import Decimal
from bisect import bisect_right
import gzip
import hashlib
import re
import sys

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = OUT.parent.parent
MULTI = ROOT / "experiments/multi_trait_prediction_v1"
V1 = ROOT / "experiments/maize_trait_kg_v0_1"
DATA = ROOT / "data/maizegdb"
SRC = MULTI / "flowering_reproduction/figure_reproduction_v1/references/ED9a_external"
GTF = OUT / "cubic_sources/Zea_mays.AGPv3.25.gtf.gz"
GTF_URL = "https://ftp.ebi.ac.uk/ensemblgenomes/pub/release-25/plants/gtf/zea_mays/Zea_mays.AGPv3.25.gtf.gz"
STUDY = "10.1186/s13059-020-1930-x"
STUDY_URL = "https://doi.org/" + STUDY
DATA_URL = "https://doi.org/10.6084/m9.figshare.12220367.v1"
GROUP = "CUBIC_1404_lines_24_founders_2014_5_sites_BLUP"
V4 = r"Zm00001d\d{6}"
V5 = r"Zm00001eb\d{6}"
ABSENT = {"", "na", "—", "nan", "-"}
CHRS = {str(n) for n in range(1,11)}
POSITIVE = {"true","1","yes"}
TRAITS = {
 "DTA":("days_to_anthesis","播种至约半数植株开始散粉的天数"),
 "TBN":("tassel_branch_number","只计一级雄穗分枝"),
 "PH":("plant_height_mature","地面至雄穗顶部垂直距离，精度0.5 cm；论文表型方法未单列成熟阈值"),
 "DTT":("days_to_tassel","播种至约半数植株抽雄的天数"),
 "DTS":("days_to_silking","播种至约半数植株吐丝的天数"),
 "ATI":("cubic:ATI","散粉与抽雄时间间隔"),
 "SAI":("anthesis_silking_interval","吐丝与散粉时间间隔"),
 "STI":("cubic:STI","吐丝与抽雄时间间隔"),
 "EH":("ear_height","地面至最高果穗着生节的垂直距离"),
 "ELL":("cubic:ELL","穗位叶直线长度"),"ELW":("cubic:ELW","穗位叶最大宽度"),
 "LNAE":("cubic:LNAE","穗位叶以上叶/节数，含穗位叶"),
 "LNBE":("cubic:LNBE","穗位叶以下叶/节数，不含穗位叶"),
 "TL":("cubic:TL","雄穗主轴直线长度"),"EW":("cubic:EW","穗重"),
 "ED":("cubic:ED","穗径"),"EL":("ear_length","穗长"),
 "ERN":("cubic:ERN","穗行数"),"KNPR":("kernel_number_per_row","每行粒数"),
 "KNPE":("kernel_number_per_ear","每穗粒数"),"KWPE":("cubic:KWPE","每穗籽粒重量"),
 "CW":("cubic:CW","穗轴重量"),"LBT":("cubic:LBT","秃尖长度"),
}
PRIORITY = ("DTA","TBN","PH")
OUTPUTS = ("cubic_qtl_registry.csv","cubic_qtl_gene_mapping.csv","cubic_evaluation_groups.csv",
           "cubic_trait_coverage_summary.csv","cubic_functional_evidence_overlap.csv")

def read(path, **kwargs):
    return pd.read_csv(path,dtype=str,keep_default_na=False,encoding="utf-8-sig",**kwargs)

def joined(items):
    return "|".join(sorted({str(x) for x in items if str(x)}))

def yes(value):
    return str(value).strip().casefold() in POSITIVE

def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""):
            h.update(block)
    return h.hexdigest()

def workbooks():
    output=[]
    for typ,count in [("s",355),("h",421)]:
        path=SRC/f"figshare_QTL information via {typ}GWAS.xlsx"
        data=pd.read_excel(path,header=1,dtype=str,keep_default_na=False)
        data.columns=data.columns.str.strip()
        peak="Peak SNP" if typ=="s" else "Peak bin"
        n=0
        for i,r in data.iterrows():
            chrom=str(r["Chr"]).strip()
            if r["Trait"] not in TRAITS:
                assert chrom not in CHRS, (typ,i,r["Trait"])
                continue
            assert chrom in CHRS and str(r[peak]).strip()
            a,b=Decimal(r["Start"]),Decimal(r["End"])
            assert 0<a<=b
            if typ=="s":
                m=re.fullmatch(r"chr(\d+)\.s_(\d+)",r[peak])
                assert m and m[1]==chrom and a<=Decimal(m[2])<=b,(i,r[peak],a,b)
            k,name=TRAITS[r["Trait"]]
            expected=Decimal(r["P" if typ=="s" else "LRT"])
            pass_cut=0 < expected <= Decimal("1.23e-8") if typ=="s" else expected >= Decimal("7.1")
            output.append(dict(trait_id=k,trait_author_code=r["Trait"],trait_definition=name,
                source_row_excel=i+3,qtl_id=f"CUBIC:{typ}QTL:{r['Trait']}:R{i+3:03d}",qtl_original_id=r[peak],
                qtl_type=typ+"QTL",chromosome=chrom,start_agpv3=str(a),end_agpv3=str(b),
                author_interval_bp=r["Interval"],assembly="B73 AGPv3 / Ensembl Plants 25",
                interval_definition=(
                  "svMLM peak SNP; author LD interval with possible boundary extension" if typ=="s" else
                  "founder IBD haplotype association; author associated bin interval"),
                original_p=r.get("P",""),original_lrt=r.get("LRT",""),original_pve_percent=r["PVE (%)"],
                additive_effect=r.get("Additive effect",""),normalized_additive_effect=r.get("Normalized additive effecta",""),
                author_threshold="P <= 1.23e-8" if typ=="s" else "LRT >= 7.1",
                threshold_consistency="PASS" if pass_cut else "VERIFY_ORIGINAL_REPORTED_STATISTIC",
                author_gene_count=r["Gene_counts"],original_type=r["Type"],
                original_gene_annotation=r["Genes"],original_reference=r["Reference"],
                source_workbook=str(path),publication_doi=STUDY,study_population_group=GROUP,
                source_url=DATA_URL,source_article=STUDY_URL,
                coordinate_policy="closed interval; retain original fractional endpoints and compare to integer GTF gene span"))
            n+=1
        assert n==count,(typ,n)
    assert len({r["qtl_id"] for r in output})==776
    order={k:i for i,k in enumerate(PRIORITY)}
    return sorted(output,key=lambda r:(order.get(r["trait_author_code"],3),r["trait_author_code"],r["qtl_type"],r["source_row_excel"]))

def annotation():
    spans={}
    exons=0
    with gzip.open(GTF,"rt",encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c,typ,feature,start,end,score,strand,phase,attrs=line.strip().split("\t",8)
            if c not in CHRS or feature!="exon":
                continue
            m=re.search(r'gene_id "([^"]+)"',attrs)
            assert m
            start,end=int(start),int(end)
            assert 0<start<=end
            key=(m[1],c,strand)
            if key in spans:
                lo,hi,class_set=spans[key]
                spans[key]=(min(lo,start),max(hi,end),class_set|{typ})
            else:
                spans[key]=(start,end,{typ})
            exons+=1
    by_chr=defaultdict(list)
    for (gene,c,strand),(a,b,types) in spans.items():
        by_chr[c].append((a,b,gene,strand,joined(types)))
    assert set(by_chr)==CHRS and 30000<len(spans)<60000 and exons>100000
    by_chr={c:sorted(g) for c,g in by_chr.items()}
    locations=Counter(key[0] for key in spans)
    print("Release-25 GTF exon records:",exons,"gene placements:",len(spans),"unique gene IDs:",len(locations))
    return by_chr,locations

X3=DATA/"supplementary/xref/B73v3_to_B73v4_official.tsv"
X4=DATA/"supplementary/xref/B73v4_to_B73v5_official.tsv"
EDGE=DATA/"relationships/edges_gene_xref.csv"
GENES=DATA/"core/nodes_gene.csv"

def official_table(path):
    pairs=defaultdict(set)
    reverse=defaultdict(set)
    for row in read(path,sep="\t",header=None).itertuples(index=False,name=None):
        assert len(row)==2
        for value in row[1].split(","):
            if value.strip().lower() not in ABSENT:
                pairs[row[0]].add(value.strip())
                reverse[value.strip()].add(row[0])
    return pairs,reverse

def identity(placements):
    a,ar=official_table(X3)
    b,br=official_table(X4)
    v5=set(read(GENES,usecols=["gene_id"]).gene_id)
    d=read(EDGE,usecols=["start_id","end_id","target_release"])
    direct,back=defaultdict(set),defaultdict(set)
    for r in d.loc[d.target_release.eq("B73v3")].itertuples(index=False):
        old=r.end_id.removeprefix("B73v3:")
        direct[old].add(r.start_id)
        back[r.start_id].add(old)
    mapped={}
    for old,n in placements.items():
        mid=a.get(old,set())
        targets=set().union(*(b.get(v,set()) for v in mid))
        direct_ids=direct.get(old,set())
        candidates=targets|direct_ids
        g=next(iter(candidates)) if len(candidates)==1 else ""
        strict_chain=(g and len(mid)==1 and ar.get(next(iter(mid)))=={old} and
                      b.get(next(iter(mid)))=={g} and br.get(g)==mid)
        strict_direct=g and direct_ids=={g} and back.get(g)=={old}
        if n!=1:
            status="multiple_gtf_gene_placements_review"
        elif not candidates:
            status="no_official_target"
        elif len(candidates)>1:
            status="multiple_or_disagreeing_v5_targets"
        elif g not in v5:
            status="target_absent_from_v5_universe"
        elif (mid and not strict_chain) or (direct_ids and not strict_direct):
            status="nonreciprocal_or_incomplete_official_chain"
        elif strict_chain or strict_direct:
            status="strict_reciprocal"
        else:
            status="unresolved"
        mapped[old]=(g if status=="strict_reciprocal" else "",status,joined(mid),joined(candidates))
    assert len([x[0] for x in mapped.values() if x[0]])==len({x[0] for x in mapped.values() if x[0]})
    return mapped,b,br

NETWORK=ROOT/"collaboration/MaizeGene_24Traits_Prediction_Base_v1/data/id_mapping/strict_common_identity_25289.csv"
GO=DATA/"relationships/edges_gene_go.csv"
DOMAIN=DATA/"relationships/edges_gene_domain.csv"
RNA=ROOT/"data/raw/GSE199932/GSE199932_slim-transcriptome.tpm.txt"
RIBO=ROOT/"data/raw/GSE199932/GSE199932_translatome.tpm.txt"

def feature_sets(b,br):
    sets={"inm":set(read(NETWORK,usecols=["gene_id_v5"]).gene_id_v5),
          "go":set(read(GO,usecols=["start_id"]).start_id),
          "domain":set(read(DOMAIN,usecols=["start_id"]).start_id)}
    for label,path in (("transcriptome",RNA),("translatome",RIBO)):
        d=read(path,sep="\t")
        has_values=np.isfinite(d.drop(columns="gene").apply(pd.to_numeric,errors="coerce")).any(axis=1)
        covered=set()
        for old in set(d.loc[has_values,"gene"]):
            targets=b.get(old,set())
            if len(targets)==1:
                g=next(iter(targets))
                if br.get(g)=={old}:
                    covered.add(g)
        sets[label]=covered
    return sets

def overlaps(qtl,annotation,identity,features):
    starts={c:[g[0] for g in records] for c,records in annotation.items()}
    rows=[]
    by_qtl=defaultdict(list)
    for q in qtl:
        c=q["chromosome"]
        lo,hi=Decimal(q["start_agpv3"]),Decimal(q["end_agpv3"])
        n=bisect_right(starts[c],hi)
        bound=annotation[c]
        for i in range(n):
            a,b,old,strand,kind=bound[i]
            if b<lo:
                continue
            g,state,mid,choices=identity[old]
            row=dict(trait_id=q["trait_id"],trait_author_code=q["trait_author_code"],qtl_id=q["qtl_id"],
                qtl_original_id=q["qtl_original_id"],qtl_type=q["qtl_type"],chromosome=c,
                qtl_start_agpv3=q["start_agpv3"],qtl_end_agpv3=q["end_agpv3"],p=q["original_p"],lrt=q["original_lrt"],
                pve_percent=q["original_pve_percent"],additive_effect=q["additive_effect"],qtl_source_row=q["source_row_excel"],
                original_gene_id=old,agpv3_gene_start=a,agpv3_gene_end=b,gene_strand=strand,annotation_biotype=kind,
                gene_id_v5=g,gene_v4_candidate_ids=mid,candidate_v5_ids_for_audit=choices,mapping_status=state,
                localization_evidence="AGPv3.25 GTF exon-derived gene body overlaps closed QTL interval",
                fully_contained=a>=lo and b<=hi,overlap_candidate_is_causal=False,
                **{f"{k}_coverage":g in v if g else "NA_UNMAPPED" for k,v in features.items()})
            rows.append(row)
            by_qtl[q["qtl_id"]].append(row)
    return rows,by_qtl

def groups(qtls,byq):
    parent=list(range(len(qtls)))
    def root(x):
        while parent[x]!=x:
            parent[x]=parent[parent[x]]
            x=parent[x]
        return x
    def union(a,b):
        a,b=root(a),root(b)
        if a!=b:
            parent[max(a,b)]=min(a,b)
    coords=defaultdict(list)
    indexes=defaultdict(list)
    links=[]
    for i,q in enumerate(qtls):
        c=q["chromosome"]
        a,b=Decimal(q["start_agpv3"]),Decimal(q["end_agpv3"])
        for j,lo,hi in coords[c]:
            if a<=hi and lo<=b:
                union(i,j)
                other=qtls[j]
                links.append((i,j,q["trait_id"]==other["trait_id"],q["qtl_type"]!=other["qtl_type"]))
        coords[c].append((i,a,b))
        k=q["qtl_id"]
        for r in byq[k]:
            indexes["old:"+r["original_gene_id"]].append(i)
            for v5 in r["candidate_v5_ids_for_audit"].split("|"):
                if v5:
                    indexes["possible_v5:"+v5].append(i)
    for ids in indexes.values():
        for i in ids[1:]:
            union(ids[0],i)
    comps=defaultdict(list)
    for i,q in enumerate(qtls):
        comps[root(i)].append(i)
    # Stable IDs ordered by original chromosome/position, never by signal.
    sorted_comps=sorted(comps.items(),key=lambda item:min(
        (int(qtls[i]["chromosome"]),Decimal(qtls[i]["start_agpv3"]),qtls[i]["qtl_id"]) for i in item[1]))
    group_of={}
    group_rows=[]
    for i,(component,items) in enumerate(sorted_comps,start=1):
        group_id=f"CUBIC-REGION-{i:04d}"
        block=[qtls[j] for j in items]
        names={r["qtl_id"] for r in block}
        for q in block:
            group_of[q["qtl_id"]]=group_id
        overlap=[x for x in links if root(x[0])==component]
        group_rows.append(dict(evaluation_group_id=group_id,qtl_count=len(block),
              qtl_ids=joined(names),trait_ids=joined(q["trait_id"] for q in block),
              chromosome=joined(q["chromosome"] for q in block),
              original_coordinate_spans=joined(f"{q['chromosome']}:{q['start_agpv3']}-{q['end_agpv3']}" for q in block),
              coordinate_overlap_pairs=len(overlap),cross_trait_coordinate_overlap_pairs=sum(not x[2] for x in overlap),
              same_trait_s_h_overlap_pairs=sum(x[2] and x[3] for x in overlap),
              multi_trait=len({q["trait_id"] for q in block})>1,
              shared_gene_keys_n=sum(len(set(ids))>1 and root(ids[0])==component for ids in indexes.values()),
              population_holdout_group=GROUP,statistically_independent=False,
              split_policy="keep region and its candidate genes together; entire study is a single external-population group"))
    for ids in indexes.values():
        assert len({root(i) for i in ids})==1
    return group_of,group_rows,links

INTAKE=OUT/"associated_traits_admission/associated_traits_record_audit.csv"
HIST=V1/"gene_trait_evidence.csv"
FLOW=MULTI/"flowering_A2_INM_fusion_v1/flowering_curated_positive_registry.csv"
PH=MULTI/"plant_height_prediction_v1/PH_evidence_registry.csv"
BENCH=MULTI/"independent_benchmark_preparation_v1/positive_evidence_registry.csv"
FLOW_DEV=MULTI/"flowering_DTA_LOO_and_label_expansion_v1/task_A/core_DTA5_frozen.csv"

def functional(qtls,mapping,ident):
    wanted={q["trait_id"] for q in qtls}
    seen=defaultdict(list)
    alternative=defaultdict(set)
    by_pair=defaultdict(list)
    native_v5={item[0] for item in ident.values() if item[0]}
    for r in mapping:
        t=r["trait_id"]
        if r["gene_id_v5"]:
            by_pair[(t,r["gene_id_v5"])].append(r)
        for g in r["candidate_v5_ids_for_audit"].split("|"):
            if g and not r["gene_id_v5"]:
                alternative[(t,g)].add(r["qtl_id"])
    old=read(HIST)
    prior_used=set()
    for r in read(BENCH).itertuples(index=False):
        if yes(r.previously_used_network_positive_seed) or r.gene_id_v5:
            if r.gene_id_v5:
                prior_used.add(r.gene_id_v5)
    for r in read(FLOW_DEV).itertuples(index=False):
        prior_used.add(r.gene_id_v5)
    for r in read(PH).itertuples(index=False):
        if yes(r.used_for_v02_seed_similarity) or yes(r.legacy_train29):
            prior_used.add(r.gene_id_v5)

    def add(t,g,origin,symbol,locator,doi,phenotype,scope,source,approved=False,reserved=False,history_exposure=""):
        if t not in wanted or not re.fullmatch(V5,g):
            return
        hit=by_pair.get((t,g),[])
        ambiguous=alternative.get((t,g),set())
        if hit:
            pos="inside_strict"
        elif ambiguous or g not in native_v5:
            pos="ambiguous_interval_membership_or_no_strict_v3_identity"
        else:
            pos="outside_all_intervals_for_trait"
        paper=STUDY in doi.casefold()
        used=g in prior_used
        if paper or used or yes(history_exposure):
            candidate="overlap_with_CUBIC_or_historical_development"
        elif reserved and scope=="exact_endpoint":
            candidate="pre_reserved_review_shared_material_and_features"
        else:
            candidate="not_screened_for_source_or_phenotype_independence"
        row=dict(trait_id=t,gene_id_v5=g,original_gene_id=origin,gene_symbol=symbol,
                 source_file=str(source),source_record_locator=locator,doi=doi,
                 measured_phenotype=phenotype,endpoint_compatibility=scope,
                 position_status=pos,qtl_ids=joined(x["qtl_id"] for x in hit),
                 evaluation_group_ids=joined(x["evaluation_group_id"] for x in hit),
                 ambiguous_possible_qtl_ids=joined(ambiguous),
                 evidence_from_cubic_original_study=paper,
                 historical_development_cohort_member=used,
                 earlier_evidence_audit_reports_historical_exposure=history_exposure or "NA",
                 confirmed_formal_training_in_prior_registry=approved,
                 later_isolation_candidate_status=candidate,independent_evaluation_approved=False,
                 interval_overlap_is_not_causal=True)
        seen[(t,g)].append(row)

    for r in read(INTAKE).itertuples(index=False):
        if not (yes(r.strict_v5_mapping) and yes(r.training_quality_positive_any_role)):
            continue
        t=r.canonical_endpoint_id
        t={"kernel_weight_per_ear":"cubic:KWPE","ear_weight":"cubic:EW",
            "ear_diameter":"cubic:ED","kernel_row_number":"cubic:ERN"}.get(t,t)
        scope="exact_endpoint"
        if t in {"days_to_anthesis","days_to_silking","days_to_tassel"}:
            if not (re.search(r"50\s*%|half of|半数",r.measurement_scope,re.I) and
                    re.search(r"播种|sow",r.trait_as_reported+" "+r.condition+" "+r.result_zh,re.I)):
                scope="same_endpoint_family_measurement_protocol_unconfirmed"
        if t in {"plant_height_mature","tassel_branch_number"} and not re.search(
            r"一级|primary (lateral |tassel )?branch|top of the tassel|雄穗顶", 
            r.trait_as_reported+" "+r.condition+" "+r.result_zh+" "+r.source_excerpt,re.I):
            scope="same_endpoint_family_measurement_protocol_unconfirmed"
        add(t,r.strict_gene_id_v5,r.old_ids_from_provider_basis,r.gene_as_reported,
            r.evidence_id+" / "+r.source_locator,r.doi,r.trait_as_reported,scope,INTAKE,
            reserved=yes(r.candidate_frozen_evaluation_reserve),
            history_exposure=str(yes(r.history_development_gene_seen) or yes(r.history_development_publication_seen)))
    for r in old.loc[old.unified_evidence_class.eq("F") & old.strict_v5_mapping.map(yes)
                     & old.allow_reliable_training_positive.map(yes)].itertuples(index=False):
        scope="same_endpoint_family_measurement_protocol_unconfirmed" if r.trait_id in {
            "days_to_anthesis","days_to_silking","days_to_tassel","plant_height_mature","tassel_branch_number"} else "exact_endpoint"
        add(r.trait_id,r.gene_id_v5,r.gene_id_original,r.gene_symbol,r.source_record_locator,
            r.doi,r.phenotype,scope,HIST,approved=True)
    # The curated flowering register contains DTA, DTS and DTT observations.
    # Restrict to historical tier A, exact calendar event, and an identified DOI.
    codes={"DTA":"days_to_anthesis","DTP":"days_to_anthesis","DTS":"days_to_silking","TASSEL_EMERGENCE":"days_to_tassel"}
    for r in read(FLOW).itertuples(index=False):
        if r.evidence_tier!="A" or not yes(r.maize_intervention_verified) or not r.primary_doi:
            continue
        if not r.gene_id_v5 or not yes(r.in_44303):
            continue
        for code in r.endpoint_codes.split(";"):
            if code not in codes or not re.search(r"\bday|天",r.endpoint_unit,re.I):
                continue
            t=codes[code]
            if t=="days_to_anthesis" and not yes(r.narrow_DTA_core_admitted):
                continue
            scope=("exact_endpoint" if re.search(r"50\s*%|half of|半数",r.phenotype_threshold_and_origin,re.I)
                   and re.search(r"sow|播种",r.phenotype_threshold_and_origin,re.I) else
                   "same_endpoint_family_measurement_protocol_unconfirmed")
            add(t,r.gene_id_v5,r.original_gene_id,r.curated_symbol,r.source_locator,r.primary_doi,
                code+"; "+r.endpoint_unit+"; "+r.phenotype_threshold_and_origin,scope,FLOW,
                approved=yes(r.narrow_DTA_core_admitted),history_exposure="True")
    return [r for rows in seen.values() for r in rows],seen

FEATURES=("inm","transcriptome","translatome","go","domain")

def counts(rows):
    old={r["original_gene_id"] for r in rows}
    mapped={r["gene_id_v5"] for r in rows if r["gene_id_v5"]}
    output=dict(agpv3_gene_count=len(old),strict_v5_gene_count=len(mapped),
                retained_without_strict_v5=len(old)-len(mapped),
                strict_v5_fraction_of_agpv3=len(mapped)/len(old) if old else None)
    for f in FEATURES:
        covered=len({r["gene_id_v5"] for r in rows if r[f+"_coverage"] is True})
        output[f+"_gene_count"]=covered
        output[f+"_fraction_of_strict_v5"]=covered/len(mapped) if mapped else None
        output[f+"_missing_strict_v5_gene_count"]=len(mapped)-covered
    observed={r["gene_id_v5"] for r in rows if r["gene_id_v5"] and r["direct_function_evidence"]}
    exact={r["gene_id_v5"] for r in rows if r["gene_id_v5"] and r["exact_protocol_function_evidence"]}
    output["functional_genes_within_endpoint_family"]=len(observed)
    output["functional_genes_exact_endpoint_protocol"]=len(exact)
    output["functional_fraction_of_strict_v5"]=len(observed)/len(mapped) if mapped else None
    output["functional_region_count"]=len({r["evaluation_group_id"] for r in rows if r["direct_function_evidence"]})
    return output

def main():
    sys.stdout.reconfigure(encoding="utf-8")
    if any((OUT/name).exists() for name in OUTPUTS):
        raise FileExistsError("已有正式输出；不覆盖")
    sources=[GTF,X3,X4,EDGE,GENES,NETWORK,GO,DOMAIN,RNA,RIBO,INTAKE,HIST,FLOW,PH,BENCH,FLOW_DEV,
        SRC/"figshare_QTL information via sGWAS.xlsx",SRC/"figshare_QTL information via hGWAS.xlsx",
        SRC/"cubic_publisher.html",SRC/"cubic_figshare_gwas_metadata.json"]
    initial={p:digest(p) for p in sources}
    print("AGPv3.25 GTF source:",GTF_URL,"bytes",GTF.stat().st_size)
    for p,h in initial.items():
        print("INPUT SHA256",h,p)
    qtls=workbooks()
    gtf,placements=annotation()
    ident,b,br=identity(placements)
    feats=feature_sets(b,br)
    priority=[q for q in qtls if q["trait_author_code"] in PRIORITY]
    mapping,byq=overlaps(priority,gtf,ident,feats)
    print("Priority intersections:",[(t,sum(q["trait_author_code"]==t for q in priority),
          sum(r["trait_author_code"]==t for r in mapping)) for t in PRIORITY])
    assert all(any(r["trait_author_code"]==t and r["gene_id_v5"] for r in mapping) for t in PRIORITY)
    later,later_byq=overlaps([q for q in qtls if q["trait_author_code"] not in PRIORITY],gtf,ident,feats)
    mapping.extend(later)
    byq.update(later_byq)
    group_of,components,linked=groups(qtls,byq)
    for r in mapping:
        r["evaluation_group_id"]=group_of[r["qtl_id"]]
    evidence,lookup=functional(qtls,mapping,ident)
    for r in mapping:
        hits=lookup.get((r["trait_id"],r["gene_id_v5"]),[])
        r["direct_function_evidence"]=bool(hits)
        r["exact_protocol_function_evidence"]=any(x["endpoint_compatibility"]=="exact_endpoint" for x in hits)
        r["any_cubic_study_functional_source"]=any(x["evidence_from_cubic_original_study"] for x in hits)
    assignment=defaultdict(list)
    for r in mapping:
        assignment[r["evaluation_group_id"]].append(r)
    for component in components:
        s=counts(assignment[component["evaluation_group_id"]])
        component.update(s)
    by_trait=defaultdict(list)
    for r in mapping:
        by_trait[r["trait_id"]].append(r)
    for q in qtls:
        q["evaluation_group_id"]=group_of[q["qtl_id"]]
        q.update(counts(byq[q["qtl_id"]]))
        q["agpv3_fully_contained_gene_count"]=len({r["original_gene_id"] for r in byq[q["qtl_id"]] if r["fully_contained"]})
        q["gene_count_difference_from_author"]=q["agpv3_gene_count"]-int(Decimal(q["author_gene_count"]))
        q["annotation_path"]=str(GTF)
        q["annotation_url"]=GTF_URL
    summary=[]
    for code,(key,definition) in TRAITS.items():
        qt=[q for q in qtls if q["trait_id"]==key]
        l=[x for x in linked if qtls[x[0]]["trait_id"]==qtls[x[1]]["trait_id"]==key and x[3]]
        block=by_trait[key]
        covering=counts(block)
        labels=[r for r in evidence if r["trait_id"]==key]
        c=dict(trait_id=key,trait_author_code=code,phenotype=definition,
            sQTL_count=sum(q["qtl_type"]=="sQTL" for q in qt),hQTL_count=sum(q["qtl_type"]=="hQTL" for q in qt),
            evaluation_region_groups=len({q["evaluation_group_id"] for q in qt}),
            same_trait_s_h_coordinate_overlap_pairs=len(l),
            covered_groups_with_strict_v5=len({r["evaluation_group_id"] for r in block if r["gene_id_v5"]}),
            direct_function_genes=joined(r["gene_id_v5"] for r in block if r["direct_function_evidence"]),
            functional_genes_outside_all_trait_intervals=len({r["gene_id_v5"] for r in labels if r["position_status"]=="outside_all_intervals_for_trait"}),
            functional_genes_interval_status_unresolved=len({r["gene_id_v5"] for r in labels if r["position_status"].startswith("ambiguous")}),
            descriptive_interval_ranking_ready=bool(covering["strict_v5_gene_count"] and covering["inm_gene_count"]),
            independent_prediction_evaluation_ready=False,
            independent_evaluation_block="one CUBIC population; s/h reuse CUBIC; group independence not established by LD; assay provenance and bench independence require review",
            **covering)
        summary.append(c)
    report=pd.DataFrame(summary)
    assert len(qtls)==776 and len(report)==23 and sum(x["qtl_count"] for x in components)==len(qtls)
    assert not pd.DataFrame(mapping).duplicated(["qtl_id","original_gene_id","chromosome","agpv3_gene_start","gene_strand"]).any()
    for g in {r["gene_id_v5"] for r in mapping if r["gene_id_v5"]}:
        assert g.startswith("Zm00001eb")
    assert all(digest(p)==h for p,h in initial.items()),"A source changed during the run"
    for name,records in zip(OUTPUTS,[qtls,mapping,components,summary,evidence]):
        path=OUT/name
        pd.DataFrame(records).to_csv(path,index=False,encoding="utf-8-sig",na_rep="NA",mode="x")
        print("OUTPUT",len(records),digest(path),path)
    print("Total interval groups:",len(components),"multi-trait",sum(r["multi_trait"] for r in components))
    print("Annotation-count exact matches:",
          sum(q["gene_count_difference_from_author"]==0 for q in qtls),"/",len(qtls))
    print("Statistic consistency flags:",Counter(q["threshold_consistency"] for q in qtls))
    names=["trait_author_code","sQTL_count","hQTL_count","evaluation_region_groups","agpv3_gene_count",
           "strict_v5_gene_count","inm_fraction_of_strict_v5","transcriptome_fraction_of_strict_v5",
           "translatome_fraction_of_strict_v5","go_fraction_of_strict_v5","domain_fraction_of_strict_v5",
           "functional_genes_within_endpoint_family","functional_genes_exact_endpoint_protocol","functional_region_count"]
    print(report[names].to_string(index=False,float_format=lambda x:f"{x:.3f}"))

if __name__=="__main__":
    main()


