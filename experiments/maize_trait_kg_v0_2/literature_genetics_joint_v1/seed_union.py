from pathlib import Path
from collections import defaultdict
import hashlib
import itertools
import re
import sys

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import linear_sum_assignment
from scipy.stats import rankdata

OUT=Path(__file__).resolve().parent
V2=OUT.parent
EXP=V2.parent
MULTI=EXP/"multi_trait_prediction_v1"
PARENT=V2/"multiomics_ranking_v1"
sys.path.insert(0,str(PARENT))
from build_features import FEATURES,digest
from rank_regions import inputs,membership_matrix,safe_mean,compare,top,ranks,percentile

INTAKE=V2/"associated_traits_admission/associated_traits_record_audit.csv"
STAT=V2/"associated_traits_admission/associated_traits_label_statistics.csv"
OLD=EXP/"maize_trait_kg_v0_1/gene_trait_evidence.csv"
QTL=V2/"cubic_qtl_registry.csv"
QGENE=V2/"cubic_qtl_gene_mapping.csv"
DTA=MULTI/"flowering_DTA_LOO_and_label_expansion_v1/task_B/DTA_expansion_evidence_registry.csv"
DTA_PRIOR=MULTI/"flowering_A2_INM_fusion_v1/stage1_label_registry.csv"
KERNEL_R=MULTI/"kernel_TBN_evidence_weighted_optimization_v1/weak_seed_execution_20261127_v2/results/kernel_complete_gene_evidence_registry.csv"
TBN_R=KERNEL_R.with_name("TBN_complete_gene_evidence_registry.csv")
L0_K=MULTI/"GO_A2_INM_fusion_validation_v1/kernel_A2_INM_fusion.csv"
L0_T=L0_K.with_name("TBN_A2_INM_fusion.csv")
MODE=("N","T","R","G","D")
FILE_ADMISSION="literature_seed_admission.csv"
RESULTS=("method_comparison.csv","trait_specificity_comparison.csv","gene_level_rank_changes.csv")
# Trait definitions with a CUBIC author endpoint present, without substituting proxies.
G_COMPAT={"days_to_anthesis":"calendar event family; sowing/50% harmonization pending",
    "plant_height_mature":"height family; CUBIC height landmark and intake maturity protocol not fully harmonized",
    "ear_length":"ear length", "ear_height":"ear height from ground",
    "kernel_number_per_ear":"total kernels per ear","kernel_number_per_row":"kernels per row",
    "days_to_silking":"calendar silking event family; measurement threshold unconfirmed",
    "days_to_tassel":"calendar tassel emergence family; measurement threshold unconfirmed",
    "anthesis_silking_interval":"anthesis to silking interval; measurement protocol unconfirmed",
    "tassel_branch_number":"primary tassel branching family"}
PRIMARY_CUBIC={"ear_length","ear_height","days_to_anthesis","plant_height_mature"}
TOPK=(50,100,500,1000)
IDENT=r"Zm00001eb\d{6}"
REFERENCE_DOIS={"10.1038/s41588-022-01262-1","10.1038/s41467-023-41022-1"}

def rd(path,**kw):
    return pd.read_csv(path,encoding="utf-8-sig",keep_default_na=False,dtype=str,low_memory=False,**kw)

def yes(x):
    return str(x).lower() in {"true","yes","1"}

def join(x):
    return "|".join(sorted({str(v) for v in x if str(v)}))

def citations(*x):
    return {p.rstrip(".,") for v in x for p in re.findall(r"10\.\d{4,9}/[-\w./();]+",str(v).lower())}

def eligible_frozen_sources():
    files=[INTAKE,STAT,OLD,QTL,QGENE,DTA,DTA_PRIOR,KERNEL_R,TBN_R,L0_K,L0_T,
        *sorted(FEATURES.glob("*"))]
    return {p:digest(p) for p in files}

def save(df,path):
    df.to_csv(path,index=False,encoding="utf-8-sig",na_rep="NA",mode="x")
    print("SAVED",path.name,len(df),digest(path),flush=True)

def kernels_prior(path):
    fields=["gene_id_v5","historical_author_positive","M1_source_qualified_this_run","usable_functional_positive"]
    d=rd(path,usecols=fields)
    return set(d.loc[d.historical_author_positive.map(yes)|d.M1_source_qualified_this_run.map(yes),"gene_id_v5"])-{""}

def admission():
    a=rd(INTAKE)
    stats=rd(STAT)
    old=rd(OLD,usecols=["trait_id","gene_id_v5","doi","source_identifier","source_file","source_record_locator",
                        "gene_symbol","phenotype","unified_evidence_class","strict_v5_mapping",
                        "allow_reliable_training_positive","allow_evaluation_positive"])
    assert len(a)==413 and a.evidence_id.is_unique
    old=old[old.unified_evidence_class.eq("F") & old.strict_v5_mapping.map(yes) & old.gene_id_v5.str.fullmatch(IDENT)]
    older={(x.trait_id,x.gene_id_v5) for x in old.itertuples(index=False)}
    dev={ "kernel_development":kernels_prior(KERNEL_R),"tassel_branch_number":kernels_prior(TBN_R)}
    flower=rd(DTA)
    older_dta=set(flower.loc[flower.DTA_direct_function_evidence.map(yes),"gene_id_v5"])-{""}
    author=rd(DTA_PRIOR)
    dev["days_to_anthesis"]=older_dta | set(author.loc[
        author.original_author_label.eq("1"),"current_strict_gene_id_v5"])-{""}
    reserved=a[a.reserve_group_quarantined.map(yes)]
    reserved_genes=set(reserved.b73_gene_id)-{""}
    reserved_pubs=set().union(*(citations(x) for x in reserved.doi))
    rows=[]
    for r in a.itertuples(index=False):
        g,t=r.strict_gene_id_v5,r.canonical_endpoint_id
        case=bool(r.confirmed_v01_duplicate_assay=="True")
        v1=(t,g) in older or yes(r.original_gene_trait_historical_function_pairs)
        previous=g in dev.get(t,set())
        hold=yes(r.reserve_group_quarantined) or g in reserved_genes or bool(citations(r.doi)&reserved_pubs)
        quality=yes(r.training_quality_positive_any_role) and yes(r.strict_v5_mapping)
        vetted=(yes(r.candidate_training_positive_exact_endpoint) and quality and bool(citations(r.doi))
                and not hold and not case)
        fresh=vetted and not v1 and not previous
        reasons=[]
        if hold: reasons.append("held_out_gene_or_source_quarantine")
        if v1 or case: reasons.append("already_v01_functional_gene_endpoint_or_documented_repeat")
        if previous: reasons.append("historical_same_trait_development_gene")
        if not quality: reasons.append("functional_assay_or_strict_mapping_not_admitted")
        if not citations(r.doi): reasons.append("citation_unverified")
        rows.append(dict(row_type="intake_record",trait_id=t,source_layer="literature",record_id=r.evidence_id,
            gene_id_v5=g,reported_gene_id_v5=r.b73_gene_id,symbol=r.gene_as_reported,doi=r.doi,pmid=r.pmid,
            measured_endpoint=r.trait_as_reported,measurement_scope=r.measurement_scope,condition=r.condition,
            effect_direction=r.effect_direction,mapping_status=r.b73_v5_mapping_audit_status,source_file=str(INTAKE),
            source_locator=f"{r.source_csv_row} / {r.source_locator}",prior_same_trait_functional=v1,
            prior_same_trait_development_gene=previous,novel_relative_v01=bool(vetted and not v1),
            genuinely_new_functional_seed=fresh,literature_functional_admitted=vetted,
            same_observation_previously_entered=case,quarantine_group=hold,
            approval_for_independent_evaluation=False,
            reserve_candidate=yes(r.candidate_frozen_evaluation_reserve),
            provisional_DTA50_scope="not_harmonized" if t=="days_to_anthesis" else "",
            admission_notes="|".join(reasons)))
    for r in old.itertuples(index=False):
        pubs=citations(r.doi,r.source_identifier)-REFERENCE_DOIS
        hold=r.gene_id_v5 in reserved_genes or bool(pubs&reserved_pubs)
        vetted=bool(pubs and yes(r.allow_reliable_training_positive) and not hold)
        if r.trait_id=="days_to_anthesis" and r.gene_symbol.casefold()=="phyb1":
            vetted=False # separate conditional double-background evidence
        rows.append(dict(row_type="historical_function_record",trait_id=r.trait_id,source_layer="literature",
            gene_id_v5=r.gene_id_v5,symbol=r.gene_symbol,doi=join(pubs),
            measured_endpoint=r.phenotype,source_file=str(OLD),source_locator=r.source_file+" :: "+r.source_record_locator,
            mapping_status="strict_v5_from_v01",prior_same_trait_functional=True,prior_same_trait_development_gene=True,
            genuinely_new_functional_seed=False,literature_functional_admitted=vetted,
            quarantine_group=hold,approval_for_independent_evaluation=False,
            admission_notes="functional v0.1 source with primary DOI" if vetted else "not previously admitted for training, missing primary DOI, or conditional/quarantined"))
    # The main comparison needs the same seed admission rule independent of ranking outcomes.
    core=pd.DataFrame(rows)
    intake=core[core.row_type.eq("intake_record")]
    fresh=intake[intake.genuinely_new_functional_seed]
    raw_counts=fresh.groupby("trait_id").gene_id_v5.nunique().to_dict()
    ranked=sorted(raw_counts,key=lambda t:(-raw_counts[t],t))
    selected=set(ranked[:6]) | {t for t in PRIMARY_CUBIC if raw_counts.get(t,0)>=2}
    summaries=[]
    for t in sorted(set(stats.canonical_endpoint_id)|set(core.trait_id)):
        d=intake[intake.trait_id.eq(t)]
        h=core[core.trait_id.eq(t)&core.literature_functional_admitted]
        new=raw_counts.get(t,0)
        sums=dict(row_type="trait_summary",trait_id=t,selected_for_ranking=t in selected,intake_rows=len(d),
            original_admitted_relation_count=d.loc[d.literature_functional_admitted | d.same_observation_previously_entered.eq(True),"gene_id_v5"].nunique(),
            novel_v01_dedup=d.loc[d.novel_relative_v01,"gene_id_v5"].nunique(),
            genuine_new_dedup=new,all_reliable_literature_seeds=h.gene_id_v5.nunique(),
            new_gene_v5_list=join(d.loc[d.genuinely_new_functional_seed,"gene_id_v5"]),
            historical_admitted_training_genes=h.loc[h.row_type.eq("historical_function_record"),"gene_id_v5"].nunique(),
            reserve_candidate_n=d.loc[d.reserve_candidate,"gene_id_v5"].nunique(),
            cubic_phenotype_compatibility=G_COMPAT.get(t,"no admitted matching CUBIC endpoint"),
            evaluation_status="no approved isolated test labels or historical A2 reconstruction on an aligned fold",
            admission_notes="selected six most new seeds plus >=2 for prespecified CUBIC counterparts" if t in selected else
                 ("skip no genuinely new seed" if new==0 else "admitted seeds recorded; outside the predefined priority panel"))
        summaries.append(sums)
    allrows=pd.concat([core,pd.DataFrame(summaries)],ignore_index=True)
    assert not allrows.loc[allrows.row_type.ne("trait_summary") & allrows.quarantine_group.eq(True),
                           "literature_functional_admitted"].any()
    save(allrows,OUT/FILE_ADMISSION)
    print(pd.DataFrame(summaries).query("selected_for_ranking")[
        ["trait_id","novel_v01_dedup","genuine_new_dedup","all_reliable_literature_seeds","reserve_candidate_n"]].to_string(index=False),flush=True)
    print("NEW_TOTAL",len(fresh[["trait_id","gene_id_v5"]].drop_duplicates()),fresh.gene_id_v5.nunique(),
          "RESERVE",len(reserved_genes),flush=True)

def lit_groups(df,lookup):
    g={}
    for r in df.itertuples(index=False):
        if r.gene_id_v5 not in lookup:
            continue
        g.setdefault(r.gene_id_v5,set()).update(citations(r.doi))
    seen={}
    # Join different studies if their seed lists share a gene.
    for gene,p in g.items():
        seen[gene]={gene}
    doi=defaultdict(list)
    for gene,p in g.items():
        for identifier in p:
            doi[identifier].append(gene)
    for group in doi.values():
        joined=set().union(*(seen[i] for i in group))
        for i in joined:
            seen[i]=joined
    unique=sorted({tuple(sorted(x)) for x in seen.values()})
    return {f"paper_component_{j+1:03d}":np.array([lookup[i] for i in a],dtype=int) for j,a in enumerate(unique)}

def measure_by_group(x,avail,pools,own,excluded_support_groups,network=False):
    """Equal groups, equal genes within each group. Correct only targets in own forbidden component."""
    w,n=membership_matrix(pools,avail)
    names=list(pools)
    active=n>0
    if not active.any():
        return np.full(len(avail),np.nan)
    w=w[:,active].tocsr()
    names=np.asarray(names,dtype=object)[active]
    union=np.asarray(w.mean(axis=1)).ravel().astype(np.float32)
    if network:
        score=np.asarray(x@union).ravel().astype(float)
    else:
        score=np.asarray(x@(union@x if isinstance(x,np.ndarray) else x.T@union)).ravel().astype(float)
    if excluded_support_groups:
        for j,name in enumerate(names):
            loc=np.flatnonzero(own==name)
            if not len(loc):
                continue
            if len(names)==1:
                score[loc]=np.nan
                continue
            weights=w[:,j].toarray().ravel()
            if network:
                piece=x[loc]@weights
            else:
                centroid=(weights@x) if isinstance(x,np.ndarray) else x.T@weights
                piece=x[loc]@centroid
            score[loc]=(score[loc]*len(names)-np.asarray(piece).ravel())/(len(names)-1)
    return np.where(avail,score,np.nan)

def net_enrichment(mats,obs,pools,own,strata,blocked,use_regions):
    """Analytic expectation of the N2 matched uniform null. Coverage+degree strata as v1."""
    used=set(i for ids in pools.values() for i in ids)
    available=obs["N"] & ~np.isin(np.arange(len(own)),list(used|blocked))
    kept={}
    null_weights={}
    roots={}
    dropped=0
    for label,ids in pools.items():
        s=ids[obs["N"][ids]]
        parts=defaultdict(list)
        for i in s:
            parts[strata[i]].append(i)
        refs=[]
        coefficients=[]
        retained=[]
        for k,matched in parts.items():
            bg=roots.setdefault(k,np.flatnonzero((strata==k)&available)) if k not in roots else roots[k]
            if not len(bg):
                dropped+=len(matched)
                continue
            retained.extend(matched)
            refs.extend(bg.tolist())
            coefficients.extend([len(matched)/len(bg)]*len(bg))
        kept[label]=np.asarray(retained,dtype=int)
        null_weights[label]=(np.asarray(refs,dtype=int),np.asarray(coefficients,dtype=np.float32),len(retained))
    observed=measure_by_group(mats["N"],obs["N"],kept,own,use_regions,network=True)
    act=[label for label,(_,_,denom) in null_weights.items() if denom]
    if not len(act):
        return np.full(len(own),np.nan),observed,np.full(len(own),np.nan),dropped
    total=np.zeros(len(own),dtype=np.float32)
    for label in act:
        ids,values,n=null_weights[label]
        total[ids]+=values/n
    ex=np.asarray(mats["N"]@(total/len(act))).astype(float)
    if use_regions:
        for label in act:
            loc=np.flatnonzero(own==label)
            if not len(loc):
                continue
            if len(act)==1:
                ex[loc]=np.nan
                continue
            ids,w,n=null_weights[label]
            val=np.asarray(mats["N"][loc][:,ids]@(w/n)).ravel()
            ex[loc]=(ex[loc]*len(act)-val)/(len(act)-1)
    ex=np.where(obs["N"],ex,np.nan)
    return observed-ex,observed,ex,dropped

def general_scores(mats,obs,pools,own,strata,excluded,regional):
    if not pools:
        return None
    a={}
    a["N2"],a["N2_observed"],a["N2_null"],a["unmatched_network_support"] = net_enrichment(
        mats,obs,pools,own,strata,excluded,regional)
    for key in ("T","R","G","D"):
        a[key]=measure_by_group(mats[key],obs[key],pools,own,regional)
    a["expression"]=safe_mean(np.stack([a["T"],a["R"]]),axis=0)
    a["function"]=safe_mean(np.stack([a["G"],a["D"]]),axis=0)
    return a

def genetic(q,g,lookup,protected):
    valid=set(q.loc[q.threshold_consistency.eq("PASS"),"qtl_id"])
    g=g[g.qtl_id.isin(valid)&g.gene_id_v5.isin(lookup)&~g.gene_id_v5.isin(protected)]
    all_groups={}
    for t,rows in g.groupby("trait_id"):
        all_groups[t]={key:np.array(sorted({lookup[i] for i in r.gene_id_v5}),dtype=int)
                       for key,r in rows.groupby("evaluation_group_id",sort=True)}
    return all_groups

def profile(ids,obs,counts):
    return np.r_[np.log1p(len(ids)),*[obs[k][ids].mean() for k in MODE],
                 np.bincount(counts[ids],minlength=11)/len(ids)]

def match_references(target,other,obs,bands,unique_regions=False):
    if not target or not other:
        return {},[]
    by_name=defaultdict(list)
    for trait,pools in other.items():
        for group,ids in pools.items():
            if not len(ids):
                continue
            by_name[group if unique_regions else f"{trait}::{group}"].append((trait,group,ids,profile(ids,obs,bands)))
    labels=sorted(target)
    names=sorted(by_name)
    if len(names)<len(labels):
        return {},[]
    picks={}
    mat=np.zeros((len(labels),len(names)))
    for i,key in enumerate(labels):
        a=profile(target[key],obs,bands)
        def distance(b):
            delta=np.abs(a-b[3])
            return float(delta[0]+delta[1:6].mean()+delta[6:].sum()/2)
        for j,name in enumerate(names):
            choice=min(by_name[name],key=lambda b:(distance(b),b[0],b[1]))
            mat[i,j]=distance(choice)
            picks[(i,j)]=choice
    top_rows,top_cols=linear_sum_assignment(mat)
    output={}
    log=[]
    for i,j in zip(top_rows,top_cols):
        trait,gr,ids,p=picks[i,j]
        key=gr if unique_regions else trait+"::"+gr
        output[key]=ids
        log.append((labels[i],trait,gr,len(target[labels[i]]),len(ids),mat[i,j]))
    return output,log

def sigpool(series):
    return set().union(*(citations(x) for x in series))

def family(t):
    if t in {"days_to_anthesis","days_to_silking","days_to_tassel","anthesis_silking_interval",
             "cubic:ATI","cubic:STI","flowering_time"}:
        return "flowering"
    if t in {"plant_height_mature","ear_height","leaf_angle","cubic:ELL","cubic:ELW","cubic:LNAE","cubic:LNBE"}:
        return "architecture"
    if t in {"hundred_kernel_weight","grain_yield_per_plant","kernel_development","kernel_number_per_ear",
             "kernel_number_per_row","cubic:KWPE","cubic:ERN","cubic:EW"}:
        return "kernel_or_yield"
    return t

def alternate_literature(t,ref,summary,d,lookup,degree,obs,forbidden,dedup_new=False):
    eligible=[]
    for alt in summary:
        if alt==t or family(t)==family(alt):
            continue
        rows=d[d.trait_id.eq(alt)&~d.gene_id_v5.isin(forbidden["genes"])]
        rejected=rows.doi.map(lambda s:bool(citations(s)&forbidden["dois"])).astype(bool)
        rows=rows.loc[~rejected]
        if dedup_new:
            rows=rows.loc[rows.genuinely_new_functional_seed.map(yes).astype(bool)]
        eligible.append(rows)
    out={}
    if eligible:
        combined=pd.concat(eligible,ignore_index=True)
        gene_trait=combined.groupby("gene_id_v5").trait_id.agg(join).to_dict()
        rev={i:g for g,i in lookup.items()}
        # Build paper components across all foreign traits once. A shared
        # gene or source paper cannot then occupy multiple reference slots.
        for key,ids in lit_groups(combined,lookup).items():
            label=join(gene_trait[rev[i]] for i in ids)
            out.setdefault(label,{})[key]=ids
    return match_references(ref,out,obs,degree)

def source_has_data(d):
    if d is None:
        return None
    return np.isfinite(np.stack([d["N2"],d["expression"],d["function"]])).sum(axis=0)>=2

def score_ranks(d,allowed):
    if d is None:
        return None
    v=np.stack([percentile(np.where(allowed,d[k],np.nan)) for k in ("N2","expression","function")])
    s=safe_mean(v,axis=0)
    return np.where((np.isfinite(v).sum(axis=0)>=2)&allowed,s,np.nan)

def select_common(blocks,baseline,with_old):
    mask=np.ones(len(baseline),dtype=bool)
    for a in blocks:
        if a is not None:
            mask &= source_has_data(a)
    if with_old:
        mask &= np.isfinite(baseline)
    return mask

def combine_arms(arms,mask,old):
    # All percentiles used in each arm are computed on the same candidate set.
    H=percentile(np.where(mask,old,np.nan))
    lit,new,gen=[score_ranks(arms.get(k),mask) for k in ("lit","new","gen")]
    out={}
    if np.isfinite(H).any():
        out["L0"]=H
        if new is not None:
            out["L1"]=np.where(np.isfinite(H)&np.isfinite(new),(H+new)/2,np.nan)
    if lit is not None:
        out["L2"]=lit
    if gen is not None:
        out["L3"]=gen
        if lit is not None:
            out["L4"]=np.where(np.isfinite(lit)&np.isfinite(gen),(lit+gen)/2,np.nan)
    return out

def compare_at_budget(a,b,k):
    r=compare(a,b,k)
    vals=np.isfinite(a)&np.isfinite(b)
    r["mean_rank_score_difference"]=float((a[vals]-b[vals]).mean()) if vals.any() else np.nan
    r["n_new_in_topK_vs_control"]=r["top_baseline_n"]-r["top_intersection_n"]
    r["budget_rule"]="tie-inclusive membership; exact K boundary cases may include >K; boundary probabilities additionally provided at gene level"
    # Fractional boundary weighting holds the exact expected shortlist budget.
    def masses(x):
        lo=ranks(x,"min")
        hi=ranks(x,"max")
        return np.nan_to_num(np.clip((k-lo+1)/(hi-lo+1),0,1))
    x,y=masses(np.where(vals,a,np.nan)),masses(np.where(vals,b,np.nan))
    r["exact_budget_baseline_mass"]=x.sum()
    r["exact_budget_comparator_mass"]=y.sum()
    r["fractional_topK_intersection_mass"]=np.minimum(x,y).sum()
    return r

def collect_panel():
    adm=rd(OUT/FILE_ADMISSION)
    plan=adm[adm.row_type.eq("trait_summary") & adm.selected_for_ranking.map(yes)]
    selected=plan.sort_values("trait_id").trait_id.tolist()
    lit=adm[adm.literature_functional_admitted.map(yes)].copy()
    fresh=lit[lit.genuinely_new_functional_seed.map(yes)]
    return adm,plan,selected,lit,fresh

def historical(t,lookup):
    path={"kernel_development":L0_K,"tassel_branch_number":L0_T}.get(t)
    a=np.full(len(lookup),np.nan)
    h={k:a.copy() for k in ("A2","INM")}
    if path is None:
        return a,h,"UNAVAILABLE_NO_ENDPOINT_MATCHED_FULL_HISTORICAL_A2_INM"
    s=rd(path,usecols=["gene_id_v5","fusion_score","A2_score","INM_original_score","known_all_seed_positive"])
    assert s.gene_id_v5.is_unique
    s=s[s.gene_id_v5.isin(lookup)&~s.known_all_seed_positive.map(yes)]
    idx=[lookup[i] for i in s.gene_id_v5]
    a[idx]=pd.to_numeric(s.fusion_score,errors="coerce")
    for name,col in [("A2","A2_score"),("INM","INM_original_score")]:
        h[name][idx]=pd.to_numeric(s[col],errors="coerce")
    return a,h,"AVAILABLE_EXPLORATORY_STATIC_LABEL_EXPOSURE"

def loci_by_gene(cubic,lookup):
    own=np.full(len(lookup),"",dtype=object)
    for r in cubic[["evaluation_group_id","candidate_v5_ids_for_audit"]].drop_duplicates().itertuples(index=False):
        for gene in r.candidate_v5_ids_for_audit.split("|"):
            if gene not in lookup:
                continue
            j=lookup[gene]
            assert own[j] in ("",r.evaluation_group_id)
            own[j]=r.evaluation_group_id
    return own

def arms_scores(pools,features,own,strata,protected):
    mats,obs=features
    return {name:general_scores(mats,obs,bag,own,strata,protected,name=="gen") if bag else None
            for name,bag in pools.items()}

def reference_rows(trait,layer,source,plan):
    return [dict(row_type="reference_match",trait_id=trait,evidence_layer=layer,reference_role=source,
        target_support_group=g,foreign_trait=v,foreign_support_group=h,target_genes=n,foreign_genes=m,
        matching_cost=c,reference_scope="label-free match based on size, coverage, and degree deciles")
        for g,v,h,n,m,c in plan]

def run_rankings():
    if any((OUT/f).exists() for f in RESULTS):
        raise FileExistsError("Result already exists")
    before=eligible_frozen_sources()
    before[OUT/FILE_ADMISSION]=digest(OUT/FILE_ADMISSION)
    for p,h in before.items():
        print("INPUT_SHA256",h,p,flush=True)
    adm,plan,selected,lit,fresh=collect_panel()
    idx,order,lookup,mats,obs,degree=inputs()
    cuts=np.quantile(degree[obs["N"]],np.linspace(.1,.9,9))
    bands=np.searchsorted(cuts,degree,side="right")+1
    bands[~obs["N"]]=0
    strata=sum(obs[k].astype(int)*(1<<i) for i,k in enumerate(MODE))*11+bands
    q=rd(QTL)
    g=rd(QGENE,usecols=["trait_id","qtl_id","evaluation_group_id","gene_id_v5","candidate_v5_ids_for_audit"])
    own=loci_by_gene(g,lookup)
    protected=set(adm.loc[adm.quarantine_group.map(yes),"reported_gene_id_v5"])-{""}
    protected_idx={lookup[i] for i in protected if i in lookup}
    all_traits=[]
    contrast=[]
    temporary=OUT/"gene_level_rank_changes.csv.new"
    if temporary.exists():
        raise FileExistsError("Preserved partial gene ranking exists")
    for trait in selected:
        rows=lit[lit.trait_id.eq(trait)]
        new=fresh[fresh.trait_id.eq(trait)]
        assert new.gene_id_v5.nunique()>0
        seed_genes=set(rows.gene_id_v5)
        new_seeds=set(new.gene_id_v5)
        prior=adm[adm.trait_id.eq(trait)&adm.prior_same_trait_development_gene.map(yes)]
        historical_known=set(prior.gene_id_v5)-{""}
        if trait=="kernel_development":
            historical_known.update(kernels_prior(KERNEL_R))
        excluded=seed_genes|historical_known|protected
        blocked={lookup[i] for i in excluded if i in lookup}
        source=genetic(q,g,lookup,excluded)
        window=source.get(trait,{}) if trait in G_COMPAT else {}
        sets={"lit":lit_groups(rows,lookup),"new":lit_groups(new,lookup),"gen":window}
        # Both control branches preserve target gene and publication separation.
        # Exclude foreign functional genes used as references from BOTH ranked lists.
        lit_alt,lp=alternate_literature(trait,sets["lit"],selected,lit,lookup,bands,obs,
            {"genes":excluded,"dois":sigpool(rows.doi)})
        new_alt,np_=alternate_literature(trait,sets["new"],selected,lit,lookup,bands,obs,
            {"genes":excluded,"dois":sigpool(rows.doi)},dedup_new=True)
        clean_groups=set(q.loc[q.trait_id.eq(trait),"evaluation_group_id"])
        foreign_gen={key:{r:ids for r,ids in bag.items() if r not in clean_groups}
                     for key,bag in source.items() if family(key)!=family(trait)}
        gen_alt,gp=match_references(window,foreign_gen,obs,bands,unique_regions=True)
        for gp_ in gen_alt:
            assert gp_ not in clean_groups
        controls={"lit":lit_alt,"new":new_alt,"gen":gen_alt}
        contrast+=reference_rows(trait,"literature","all_reliable",lp)
        contrast+=reference_rows(trait,"literature","new_only",np_)
        contrast+=reference_rows(trait,"genetic","weak_association_bags_only",gp)
        old,historical_parts,hist_status=historical(trait,lookup)
        candidate_mask=np.array([i not in excluded for i in order])
        native=arms_scores(sets,(mats,obs),own,strata,blocked)
        alternate=arms_scores(controls,(mats,obs),own,strata,blocked)
        with_old=np.isfinite(old).any()
        actual_compare=[native["lit"],native["gen"]]
        if with_old:
            actual_compare.append(native["new"])
        native_common=candidate_mask & select_common(actual_compare,old,with_old)
        assert native_common.any()
        # A separate matched pair universe for the substitution contrast keeps
        # all independently scored arms on identical target/comparator indices.
        relevant=[alternate[k] for k in ("lit","gen") if native[k] is not None and alternate[k] is not None]
        if with_old and alternate["new"] is not None:
            relevant.append(alternate["new"])
        both=native_common & select_common(relevant,old,with_old)
        flip_defined={"L2":bool(lit_alt),"L3":bool(gen_alt),"L4":bool(lit_alt and gen_alt),"L1":bool(new_alt and with_old)}
        # Control-side literature seed genes are removed only from the additional
        # swap comparison. Native ranking remains the prespecified main cohort.
        foreign_lit={i for block in ([lit_alt,new_alt] if with_old else [lit_alt]) for ids in block.values() for i in ids}
        if foreign_lit:
            both[list(foreign_lit)]=False
        native_scores=combine_arms(native,native_common,old)
        assert all(np.isfinite(v).sum()==native_common.sum() for v in native_scores.values())
        pa=combine_arms(native,both,old)
        pb=combine_arms(alternate,both,old)
        assert all(set(ids).isdisjoint(protected_idx) for p in (sets["lit"],sets["new"]) for ids in p.values())
        assert all(set(ids).isdisjoint(blocked) for ids in window.values())
        qtl_selected=q[q.trait_id.eq(trait)&q.threshold_consistency.eq("PASS")]
        manifest_plan=plan[plan.trait_id.eq(trait)].iloc[0]
        genetic_gene_count=len(set().union(*(set(ids) for ids in window.values())))
        base=dict(trait_id=trait,admission_scope=G_COMPAT.get(trait,"exact literature endpoint"),
            candidate_universe_44303=len(order),all_arms_common_candidates=int(native_common.sum()),
            common_swap_candidates=int(both.sum()),new_true_literature_seeds=len(new_seeds),
            all_literature_seeds=len(seed_genes),literature_source_groups=len(sets["lit"]),
            genetic_region_bags=len(window),genetic_region_support_genes=genetic_gene_count,
            genetic_source_qtls=len(qtl_selected) if window else 0,
            genetic_label_role="possible regional candidates, never functional positives",
            excluded_seed_or_quarantine_genes=int((~candidate_mask).sum()),
            evaluation_status="EXPLORATORY_NO_LEGAL_MATCHED_TEST_SET",
            n_test_positives=0,Recall_at_50=np.nan,Recall_at_100=np.nan,Recall_at_500=np.nan,Recall_at_1000=np.nan)
        for name in ("L0","L1","L2","L3","L4"):
            reason=""
            if name in ("L0","L1"):
                reason=hist_status
            if name in ("L3","L4") and not window:
                reason="NO_PHENOTYPE_MATCHED_ADMITTED_GENETIC_BAGS"
            c=dict(base,row_type="arm_status",method=name,
                status="COMPUTED_EXPLORATORY" if name in native_scores else "NOT_COMPARABLE_OR_BLOCKED",
                availability_reason=reason)
            if name in ("L1","L2","L3","L4"):
                key={"L1":"new","L2":"lit","L3":"gen","L4":"gen"}[name]
                c["N2_pruned_unmatchable_support"]=native[key]["unmatched_network_support"] if native[key] is not None else np.nan
            all_traits.append(c)
            if name in native_scores and flip_defined.get(name,False) and name in pb and both.any():
                for k in TOPK:
                    stats=compare_at_budget(pa[name],pb[name],k)
                    contrast.append(dict(base,row_type="substitution",method=name,control="replace_support_phenotype",
                        **stats))
        for layer,label in [("lit","L2"),("new","L1_increment"),("gen","L3")]:
            if native[layer] is None or alternate[layer] is None or (layer=="new" and not with_old):
                continue
            for channel in ("N2","expression","function"):
                x,y=[v[layer][channel] for v in (native,alternate)]
                ok=both&np.isfinite(x)&np.isfinite(y)
                contrast.append(dict(base,row_type="paired_source_score",method=label,evidence_layer=layer,
                    channel=channel,common_channel_scored=int(ok.sum()),
                    mean_self_score=float(x[ok].mean()) if ok.any() else np.nan,
                    mean_replacement_score=float(y[ok].mean()) if ok.any() else np.nan,
                    mean_self_minus_replacement=float((x[ok]-y[ok]).mean()) if ok.any() else np.nan,
                    fraction_candidates_with_larger_self_score=float((x[ok]>y[ok]).mean()) if ok.any() else np.nan))
        reference="L0" if "L0" in native_scores else "L2"
        for m,v in native_scores.items():
            if m!=reference:
                for k in TOPK:
                    all_traits.append(dict(base,row_type="rank_change",method=m,comparator=reference,
                        **compare_at_budget(v,native_scores[reference],k)))
        for a,b in [("L4","L2"),("L4","L3")]:
            if reference==b or a not in native_scores or b not in native_scores:
                continue
            for k in TOPK:
                all_traits.append(dict(base,row_type="rank_change",method=a,comparator=b,**compare_at_budget(native_scores[a],native_scores[b],k)))
        data={"trait_id":trait,"gene_id_v5":order,"trait_reference_method":reference,
              "in_common_candidate_space":native_common,
              "in_swap_candidate_space":both,"inm_degree":np.where(obs["N"],degree,np.nan),
              "candidate_status":np.where(candidate_mask,np.where(native_common,"RANKED","ABSTAIN_OR_OUTSIDE_HISTORICAL_COMMON_UNIVERSE"),"EXCLUDED_FUNCTIONAL_SEED_OR_QUARANTINE"),
              "frozen_candidate_region":own,
              "genetic_bag_member_source_not_functional_label":np.isin(np.arange(len(order)),[i for a in window.values() for i in a]),
              "historical_A2_score":np.where(candidate_mask,historical_parts["A2"],np.nan),
              "historical_INM_score":np.where(candidate_mask,historical_parts["INM"],np.nan)}
        for k,v in native.items():
            for field in ("N2","expression","function"):
                data[k+"_"+field]=np.where(candidate_mask,v[field],np.nan) if v is not None else np.nan
        for m in ("L0","L1","L2","L3","L4"):
            v=native_scores.get(m)
            data[m+"_score"]=v if v is not None else np.nan
            data[m+"_rank_tied"]=ranks(v) if v is not None else np.nan
            data[m+"_rank_gain_vs_trait_reference"]=(ranks(native_scores[reference])-ranks(v) if v is not None else np.nan)
            data[m+"_swap_comparator_rank"]=(ranks(pb[m]) if m in pb and flip_defined.get(m,False) else np.nan)
            data[m+"_swap_target_rank"]=(ranks(pa[m]) if m in pa and flip_defined.get(m,False) else np.nan)
        assert not (set(np.flatnonzero(native_common))&blocked)
        pd.DataFrame(data).to_csv(temporary,index=False,mode="a",header=not temporary.exists(),
                                 encoding="utf-8-sig",na_rep="NA",float_format="%.9g")
        print("RANKED",trait,"new",len(new_seeds),"literature",len(seed_genes),"genetic",len(window),genetic_gene_count,
              "same_candidates",int(native_common.sum()),"arms",sorted(native_scores),"swap",int(both.sum()),flush=True)
    assert before=={p:digest(p) for p in before}
    save(pd.DataFrame(all_traits),OUT/RESULTS[0])
    save(pd.DataFrame(contrast),OUT/RESULTS[1])
    temporary.rename(OUT/RESULTS[2])
    print("SAVED",RESULTS[2],len(selected)*len(order),digest(OUT/RESULTS[2]),
          "UNMODIFIED_INPUTS",len(before),flush=True)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    if sys.argv[1:] == ["--admit"]:
        admission()
    elif sys.argv[1:] == ["--rank"]:
        run_rankings()
    else:
        raise SystemExit("Use --admit or --rank")

if __name__=="__main__":
    main()

