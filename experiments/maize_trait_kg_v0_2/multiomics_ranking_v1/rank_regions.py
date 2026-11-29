from collections import defaultdict
import hashlib
import itertools
import json
import re
import sys

import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.stats import rankdata

from build_features import OUT,V02,FEATURES,CUBIC,read,digest,rows_normalized

CONFIG=OUT/"ranking_config.json"
METHODS=("B0","B1","B2_raw","B2","B3","B4_raw","B4","B5")
DATA_FILES=("regional_candidate_scores.csv","trait_ranking_summary.csv",
            "functional_gene_rankings.csv","ranking_sensitivity_analysis.csv")
PRIMARY="archive_all"
FILTERED="exclude_hqtl_lrt_below_7_1"

def mask(d,col):
    return d[col].str.casefold().eq("true").to_numpy()

def join(values):
    return "|".join(sorted({str(x) for x in values if str(x)}))

def safe_mean(a,axis):
    ok=np.isfinite(a)
    n=ok.sum(axis=axis)
    x=np.where(ok,a,0).sum(axis=axis)
    return np.divide(x,n,out=np.full_like(x,np.nan,dtype=float),where=n>0)

def combine(*stack):
    return safe_mean(np.stack(stack),axis=0)

def ranks(values,method="average"):
    ok=np.isfinite(values)
    x=np.full(len(values),np.nan)
    x[ok]=rankdata(-values[ok],method=method)
    return x

def percentile(values):
    n=np.isfinite(values).sum()
    return (n-ranks(values))/(n-1) if n>1 else np.where(np.isfinite(values),0.5,np.nan)

def corr(x,y):
    ok=np.isfinite(x)&np.isfinite(y)
    if ok.sum()<3:
        return np.nan
    a,b=rankdata(x[ok]),rankdata(y[ok])
    if np.ptp(a)==0 or np.ptp(b)==0:
        return np.nan
    return float(np.corrcoef(a,b)[0,1])

def top(values,k):
    n=np.isfinite(values).sum()
    minima=ranks(values,"min")
    return set(np.flatnonzero(minima<=min(k,n)))

def compare(a,b,k):
    common=np.isfinite(a)&np.isfinite(b)
    x,y=np.where(common,a,np.nan),np.where(common,b,np.nan)
    first,second=top(x,k),top(y,k)
    return dict(common_scored=int(common.sum()),spearman_common=corr(x,y),
        topk=k,top_baseline_n=len(first),top_variant_n=len(second),
        top_intersection_n=len(first&second),
        top_tie_inclusive_jaccard=len(first&second)/len(first|second) if first|second else np.nan)

def fscore(scores,config):
    branches=["B2","B3","B4"]
    p=np.stack([percentile(scores[m]) for m in branches])
    w=np.array([config["fusion_weights"][m] for m in branches])[:,None]
    valid=np.isfinite(p)
    can=valid.sum(axis=0)>=config["fusion_min_branches"]
    weighted=np.where(valid,p*w,0).sum(axis=0)
    return np.divide(weighted,(valid*w).sum(axis=0),out=np.full(len(can),np.nan),where=can)

def inputs():
    g=read(FEATURES/"gene_index_coverage.csv")
    order=g.gene_id_v5.tolist()
    assert list(map(int,g.gene_index))==list(range(len(order))) and len(set(order))==44303
    z=np.load(FEATURES/"expression_blocks.npz")
    net=sp.load_npz(FEATURES/"inm_binary.npz")
    degree=np.maximum(0,g.inm_degree_induced_v5.astype(int).to_numpy())
    inv=np.divide(1,np.sqrt(degree),out=np.zeros(len(order)),where=degree>0).astype(np.float32)
    corrected=net.multiply(inv[:,None]).multiply(inv[None,:]).tocsr()
    obs={k:mask(g,col) for k,col in {"N":"inm_available","T":"transcriptome_usable",
                  "R":"translatome_usable","G":"go_available","D":"domain_available"}.items()}
    mats={"N0":net,"N":corrected,"T":z["transcriptome_log1p_l2"],"R":z["translatome_log1p_l2"],
          "G":sp.load_npz(FEATURES/"go_idf_l2.npz"),"D":sp.load_npz(FEATURES/"interpro_idf_l2.npz"),
          "G0":rows_normalized(sp.load_npz(FEATURES/"go_binary.npz")),
          "D0":rows_normalized(sp.load_npz(FEATURES/"interpro_binary.npz"))}
    lookup={x:i for i,x in enumerate(order)}
    return g,order,lookup,mats,obs,degree

def qtl_tables():
    q,m,g,e=[read(path) for path in CUBIC]
    q["peak_bp"]=np.nan
    for i,r in q.loc[q.qtl_type.eq("sQTL")].iterrows():
        p=re.fullmatch(r"chr(\d+)\.s_(\d+)",r.qtl_original_id)
        assert p and p[1]==r.chromosome and float(r.start_agpv3)<=int(p[2])<=float(r.end_agpv3)
        q.loc[i,"peak_bp"]=int(p[2])
    lrt=pd.to_numeric(q.original_lrt,errors="coerce")
    q["lower_lrt_flag"]=q.qtl_type.eq("hQTL") & lrt.lt(CONFIG_VALUES["minimum_hqtl_lrt"])
    assert q.lower_lrt_flag.sum()==71 and q.qtl_id.is_unique
    assert g.evaluation_group_id.nunique()==285
    assert set(m.qtl_id)<=set(q.qtl_id)
    assert set(m.loc[m.gene_id_v5.ne(""),"mapping_status"])=={"strict_reciprocal"}
    assert m.groupby("original_gene_id").evaluation_group_id.nunique().max()==1
    assert m.loc[m.gene_id_v5.ne("")].groupby("gene_id_v5").evaluation_group_id.nunique().max()==1
    return q,m,g,e

def make_candidates(m,q,scenario,lookup):
    q=q if scenario==PRIMARY else q.loc[~q.lower_lrt_flag]
    m=m.loc[m.qtl_id.isin(q.qtl_id)].merge(q[["qtl_id","peak_bp","lower_lrt_flag",
                "gene_count_difference_from_author","agpv3_gene_count"]],on="qtl_id",validate="many_to_one")
    m["lo"]=m.agpv3_gene_start.astype(int)
    m["hi"]=m.agpv3_gene_end.astype(int)
    m["lead_distance"]=np.maximum(np.maximum(m.lo-m.peak_bp,m.peak_bp-m.hi),0)
    result=[]
    for (group,old),rows in m.groupby(["evaluation_group_id","original_gene_id"],sort=True):
        row=rows.iloc[0]
        lead=rows.loc[rows.lead_distance.notna()].sort_values(["lead_distance","qtl_id"],kind="stable")
        assert rows.gene_id_v5.nunique()==1
        best=lead.iloc[0] if len(lead) else None
        result.append(dict(evaluation_group_id=group,original_gene_id=old,gene_id_v5=row.gene_id_v5,
            index=lookup.get(row.gene_id_v5,-1),qtl_ids=join(rows.qtl_id),lead_sQTL_ids=join(lead.qtl_id),
            member_qtl_candidate_counts=join(f"{r.qtl_id}:{r.agpv3_gene_count}" for r in rows.itertuples()),
            nearest_lead_id=best.qtl_original_id if best is not None else "",
            nearest_lead_bp=best.peak_bp if best is not None else np.nan,
            nearest_lead_distance_bp=best.lead_distance if best is not None else np.nan,
            chromosome=row.chromosome,gene_start_agpv3=row.lo,gene_end_agpv3=row.hi,
            mapping_status=row.mapping_status,low_lrt_member_qtl=bool(rows.lower_lrt_flag.any()),
            gene_count_mismatch_member_qtl=rows.gene_count_difference_from_author.ne("0").any()))
    c=pd.DataFrame(result)
    if c.empty:
        return c
    c["region_candidate_count"]=c.groupby("evaluation_group_id").original_gene_id.transform("size")
    c["region_strict_v5_count"]=c.groupby("evaluation_group_id")["index"].transform(lambda x:(x>=0).sum())
    return c

def members(c):
    return {group:rows.loc[rows["index"].ge(0),"index"].to_numpy(dtype=int)
            for group,rows in c.groupby("evaluation_group_id",sort=True)}

def membership_matrix(support,obs):
    n=len(obs)
    sizes=np.array([obs[ids].sum() for ids in support.values()],dtype=int)
    rr,cc,dd=[],[],[]
    for j,ids in enumerate(support.values()):
        usable=ids[obs[ids]]
        if len(usable):
            rr.extend(usable.tolist()); cc.extend([j]*len(usable)); dd.extend([1/len(usable)]*len(usable))
    return sp.csr_matrix((np.fromiter(dd,dtype=np.float32),(np.array(rr,dtype=int),np.array(cc,dtype=int))),
                         shape=(n,len(sizes))),sizes

def contributions(c,support,mats,observation):
    own=c.evaluation_group_id.to_numpy()
    names=np.array(list(support))
    same=(own[:,None]==names[None,:])
    ids=c["index"].to_numpy(int)
    known=ids>=0
    ind=ids[known]
    values={}
    for modality in ("N","T","R","G","D"):
        o=observation[modality]
        weight, sizes=membership_matrix(support,o)
        for algo in (modality,modality+"0") if modality in {"N","G","D"} else (modality,):
            M=mats[algo]
            if modality=="N":
                x=(M[ind]@weight).toarray()
            elif sp.issparse(M):
                x=(M[ind]@(M.T@weight)).toarray()
            else:
                centers=weight.T@M
                x=M[ind]@centers.T
            allowed=o[ind,None] & (sizes[None,:]>0) & ~same[known]
            output=np.full((len(ids),len(sizes)),np.nan,dtype=np.float32)
            output[known]=np.where(allowed,x,np.nan)
            assert np.isnan(output[same]).all()
            values[algo]=output
    branches=dict(B2_raw=values["N0"],B2=values["N"],B3=combine(values["T"],values["R"]),
                  B4_raw=combine(values["G0"],values["D0"]),B4=combine(values["G"],values["D"]))
    return branches,values

def seeded_baseline(trait,group,gene,seed):
    token=f"{seed}|{trait}|{group}|{gene}".encode("utf-8")
    return (int.from_bytes(hashlib.sha256(token).digest()[:7],"big")>>3)/(1<<53)

def report_support(c,values,sub,support,mats,obs,degree,order,config):
    names=list(support)
    c["scoring_branch_count"]=sum(c[m+"_score"].notna().astype(int) for m in ("B2","B3","B4"))
    for m in ("B2","B3","B4"):
        arr=sub[m]
        c[m+"_other_regions_available"]=np.isfinite(arr).sum(axis=1)
        c[m+"_positive_support_regions_n"]=(arr>0).sum(axis=1)
        c[m+"_positive_support_groups"]=[join(names[i] for i in np.flatnonzero(row>0)) for row in arr]
        c[m+"_strongest_support_group"]=[names[int(np.nanargmax(row))] if np.any(row>0) else "" for row in arr]
    net=mats["N"]
    region_of={i:g for g,ids in support.items() for i in ids}
    eligible={g:int(obs["N"][ids].sum()) for g,ids in support.items()}
    best_edges=[]
    for i,gr in zip(c["index"],c.evaluation_group_id):
        if i<0:
            best_edges.append(""); continue
        row=net.getrow(i)
        ranked=[]
        for j,raw in zip(row.indices,row.data):
            sg=region_of.get(j)
            if sg and sg!=gr:
                contribution=float(raw)/eligible[sg]
                ranked.append((contribution,order[j],sg))
        ranked.sort(key=lambda item:(-item[0],item[1]))
        best_edges.append("|".join(f"{gene}@{gr}:INM_lowconf_undirected:{s:.7g}"
                                  for s,gene,gr in ranked[:config["top_support_genes"]]))
    c["B2_top_support_gene_edges"]=best_edges
    for branch,modalities in [("B3",("T","R")),("B4",("G","D"))]:
        result=[]
        for i,gr in zip(c["index"],c[branch+"_strongest_support_group"]):
            if i<0 or not gr:
                result.append(""); continue
            partners=support[gr]
            sims=[]
            for modality in modalities:
                M=mats[modality]
                if not obs[modality][i]:
                    sims.append(np.full(len(partners),np.nan)); continue
                p=(M[partners]@M[i].T).toarray().ravel() if sp.issparse(M) else M[partners]@M[i]
                sims.append(np.where(obs[modality][partners],p,np.nan))
            per_gene=combine(*sims)
            ordered=sorted(((v,order[j]) for j,v in zip(partners,per_gene) if v>0),key=lambda x:(-x[0],x[1]))
            result.append("|".join(f"{g}@{gr}:{v:.6g}" for v,g in ordered[:config["top_support_genes"]]))
        c[branch+"_top_support_genes"]=result
    return c

def rank_trait(c,trait,support,mats,obs,degree,index_df,order,config,verbose=True):
    branches,sub=contributions(c,support,mats,obs)
    c=c.copy()
    c["B0_score"]=[seeded_baseline(trait,g,x,config["seed"]) for g,x in zip(c.evaluation_group_id,c.original_gene_id)]
    c["B1_score"]=-c.nearest_lead_distance_bp
    for k,b in branches.items():
        c[k+"_score"]=safe_mean(b,axis=1)
    c["B5_score"]=np.nan
    for group,idx in c.groupby("evaluation_group_id").groups.items():
        idx=list(idx)
        c.loc[idx,"B5_score"]=fscore({k:c.loc[idx,k+"_score"].to_numpy(float) for k in ("B2","B3","B4")},config)
        for method in METHODS:
            v=c.loc[idx,method+"_score"].to_numpy(float)
            n=np.isfinite(v).sum()
            c.loc[idx,method+"_rank"]=ranks(v)
            c.loc[idx,method+"_n_scored"]=n
            c.loc[idx,method+"_percentile_top_is_1"]=percentile(v)
    ii=c["index"].to_numpy(int)
    for col in index_df.columns:
        if col in {"gene_id_v5","gene_index"}:
            continue
        d=index_df[col].to_numpy(object)[ii]
        c[col]=np.where(ii>=0,d,"")
    c["B5_status"]=np.where(ii<0,"ABSTAIN_NO_STRICT_V5",
                       np.where(c.B5_score.notna(),"SCORED","ABSTAIN_INSUFFICIENT_USABLE_BRANCHES_OR_OTHER_REGIONS"))
    if verbose:
        c=report_support(c,sub,branches,support,mats,obs,degree,order,config)
    return c,branches


def leave_one_region(c,blocks,support,trait,config):
    rows=[]
    c["loo_B5_rank_min"]=np.nan
    c["loo_B5_rank_max"]=np.nan
    c["loo_B5_scored_removals"]=0
    for group,loc in c.groupby("evaluation_group_id").groups.items():
        loc=np.array(loc)
        baseline=c.loc[loc,"B5_score"].to_numpy(float)
        before={k:blocks[k][loc] for k in ("B2","B3","B4")}
        variants=[]
        for j,other in enumerate(support):
            if other==group or not any(np.isfinite(x[:,j]).any() for x in before.values()):
                continue
            keep=np.arange(len(support))!=j
            score=fscore({k:safe_mean(v[:,keep],axis=1) for k,v in before.items()},config)
            remaining=ranks(score)
            variants.append(remaining)
            rows.append(dict(analysis_type="remove_one_support_region",trait_author_code=trait,scenario=PRIMARY,
                             evaluation_group_id=group,removed_support_group=other,method="B5",
                             baseline_scored=np.isfinite(baseline).sum(),variant_scored=np.isfinite(score).sum(),
                             **compare(baseline,score,config["top_k_stability"])))
        if variants:
            a=np.stack(variants)
            n=np.isfinite(a).sum(axis=0)
            lo=np.where(n>0,np.where(np.isfinite(a),a,np.inf).min(axis=0),np.nan)
            hi=np.where(n>0,np.where(np.isfinite(a),a,-np.inf).max(axis=0),np.nan)
            c.loc[loc,"loo_B5_rank_min"]=lo
            c.loc[loc,"loo_B5_rank_max"]=hi
            c.loc[loc,"loo_B5_scored_removals"]=n
    return c,rows

def sensitivity(c,z,trait,config):
    rows=[]
    groups={g:x for g,x in z.groupby("evaluation_group_id")}
    for region,a in c.groupby("evaluation_group_id"):
        b=groups.get(region,z.iloc[:0])
        paired=a.merge(b,on=["original_gene_id","evaluation_group_id"],suffixes=("_all","_filter"),
                       validate="one_to_one")
        for method in METHODS:
            x=paired[method+"_score_all"].to_numpy(float)
            y=paired[method+"_score_filter"].to_numpy(float)
            rows.append(dict(analysis_type="exclude_low_lrt_hqtl",trait_author_code=trait,scenario=FILTERED,
                evaluation_group_id=region,method=method,baseline_candidates=len(a),variant_candidates=len(b),
                baseline_scored=a[method+"_score"].notna().sum(),variant_scored=b[method+"_score"].notna().sum(),
                lost_candidates=len(a)-len(paired),**compare(x,y,config["top_k_stability"])))
    return rows

def diagnostics(c,trait,scenario,config,degree,obs):
    rows=[]
    med=[]
    hub=np.quantile(degree[obs["N"]],0.9)
    for region,group in c.groupby("evaluation_group_id"):
        deg=pd.to_numeric(group.inm_degree_induced_v5,errors="coerce").to_numpy(dtype=float,copy=True)
        deg[deg<0]=np.nan
        entry=dict(evaluation_group_id=region,trait_author_code=trait,scenario=scenario,
                   baseline_candidates=len(group),region_size=len(group))
        features={}
        for method in ("B0","B1","B2_raw","B2","B3","B4_raw","B4","B5"):
            raw=group[method+"_score"].to_numpy(float)
            used=np.isfinite(raw)&np.isfinite(deg)
            trim=top(np.where(used,raw,np.nan),config["top_k_stability"])
            fraction=(np.sum(deg[list(trim)]>=hub)/len(trim)) if trim else np.nan
            back=float((deg[used]>=hub).mean()) if used.any() else np.nan
            rows.append(dict(entry,analysis_type="within_region_degree_bias",method=method,
                             degree_score_spearman=corr(deg,raw),top_hub_fraction=fraction,
                             scored_hub_fraction=back,global_induced_degree_p90=hub))
            features[method]=float(safe_mean(raw,axis=0))
        fusion=group.B5_score.to_numpy(float)
        med.append(dict(size=len(group),**features,max_B5=np.nanmax(fusion) if np.isfinite(fusion).any() else np.nan))
        for a,b in itertools.combinations(("B2","B3","B4"),2):
            rows.append(dict(entry,analysis_type="branch_complementarity",method=f"{a}:{b}",
                **compare(group[a+"_score"].to_numpy(),group[b+"_score"].to_numpy(),config["top_k_complementarity"])))
    d=pd.DataFrame(med)
    for method in ("B2_raw","B2","B3","B4_raw","B4","B5","max_B5"):
        rows.append(dict(analysis_type="region_size_association",trait_author_code=trait,scenario=scenario,
            method=method,regions_n=int(d[method].notna().sum()),
            region_size_score_spearman=corr(d["size"].to_numpy(),d[method].to_numpy())))
    return rows

def matched_null(c,trait,support,mats,obs,degree,config):
    """Fixed target candidates; replace support candidates with matched genome background."""
    active=obs["N"]
    cuts=np.quantile(degree[active],np.linspace(0.1,0.9,9))
    band=np.searchsorted(cuts,degree,side="right")+1
    band[~active]=0
    code=sum(obs[key].astype(int)*(1<<i) for i,key in enumerate(("N","T","R","G","D")))
    key=code*11+band
    target_ids={i for ids in support.values() for i in ids}
    needed=defaultdict(list)
    for g,ids in support.items():
        for k in key[ids]:
            needed[k].append(g)
    pools={k:np.array([j for j in np.flatnonzero(key==k) if j not in target_ids]) for k in needed}
    if any(len(pools[k])<len(recipients) for k,recipients in needed.items()):
        return [dict(analysis_type="matched_support_null",trait_author_code=trait,scenario=PRIMARY,
            status="BLOCKED_INSUFFICIENT_EXACT_MATCH_STRATUM",replicates=0)]
    rng=np.random.default_rng(config["seed"]+sum(map(ord,trait)))
    sim=defaultdict(list)
    regions=list(c.groupby("evaluation_group_id").groups.items())
    for r in range(config["matched_null_replicates"]):
        groups={g:[] for g in support}
        for k,recipients in needed.items():
            sample=rng.choice(pools[k],size=len(recipients),replace=False)
            for g,j in zip(recipients,sample):
                groups[g].append(j)
        groups={g:np.array(ids,dtype=int) for g,ids in groups.items()}
        assert all(len(groups[g])==len(support[g]) for g in support)
        assert not target_ids.intersection(j for ids in groups.values() for j in ids)
        matrix,_=contributions(c,groups,mats,obs)
        for method in ("B2_raw","B2","B3","B4_raw","B4"):
            values=safe_mean(matrix[method],axis=1)
            for region,b in regions:
                sim[(region,method)].append(float(safe_mean(values[b],axis=0)))
    result=[]
    for (region,method),values in sim.items():
        b=next(idx for g,idx in regions if g==region)
        current=float(safe_mean(c.loc[b,method+"_score"].to_numpy(float),axis=0))
        vals=np.array(values)
        ok=np.isfinite(vals)
        expected=float(safe_mean(vals,axis=0))
        result.append(dict(analysis_type="matched_support_null",trait_author_code=trait,scenario=PRIMARY,
            evaluation_group_id=region,method=method,replicates=int(ok.sum()),
            status="OK" if ok.any() else "NO_COMPARABLE_SCORES",
            observed_region_mean=current,matched_null_mean=expected,observed_minus_null=current-expected,
            descriptive_null_replicates_below_observed=int(((vals<current)&ok).sum()),
            matching="same support-region strict candidate count and per-gene availability plus induced-degree decile; distinct background genes"))
    return result

def functional_rows(c,e,trait,scenario):
    records=[]
    for (key,v5),label in e.groupby(["trait_id","gene_id_v5"],sort=False):
        hit=c.loc[c.gene_id_v5.eq(v5)]
        if hit.empty:
            continue
        for r in hit.to_dict("records"):
            for method in METHODS:
                records.append(dict(trait_author_code=trait,trait_id=key,gene_id_v5=v5,
                    symbol=join(label.gene_symbol),doi=join(label.doi),source_locators=join(label.source_record_locator),
                    endpoint_compatibility=join(label.endpoint_compatibility),
                    evidence_possibly_historical=bool(label.historical_development_cohort_member.str.lower().eq("true").any() or
                        label.earlier_evidence_audit_reports_historical_exposure.str.lower().eq("true").any()),
                    evaluation_group_id=r["evaluation_group_id"],scenario=scenario,
                    qtl_ids=r["qtl_ids"],member_qtl_candidate_counts=r["member_qtl_candidate_counts"],
                    method=method,score=r[method+"_score"],midrank=r[method+"_rank"],
                    n_scored=r[method+"_n_scored"],n_region_candidates=r["region_candidate_count"],
                    rank_percentile_top_is_1=r[method+"_percentile_top_is_1"],
                    quality_control="descriptive documented function; no independent test"))
    return records

def summary_row(c,q,trait,scenario,func,sens):
    result=dict(trait_id=q.trait_id.iloc[0] if len(q) else "",trait_author_code=trait,scenario=scenario,
        total_qtls=len(q),sQTLs=q.qtl_type.eq("sQTL").sum(),hQTLs=q.qtl_type.eq("hQTL").sum(),
        archived_low_lrt_included=q.lower_lrt_flag.sum(),
        regions_in_registry=q.evaluation_group_id.nunique(),regions_with_candidates=c.evaluation_group_id.nunique(),
        candidates=len(c),strict_candidates=c.gene_id_v5.ne("").sum(),
        candidates_outside_strict_v5=c.gene_id_v5.eq("").sum(),
        functional_genes=len({row["gene_id_v5"] for row in func}),
        independent_evaluation=False)
    for k in METHODS:
        result[k+"_candidates_scored"]=int(c[k+"_score"].notna().sum())
        result[k+"_scored_regions"]=c.loc[c[k+"_score"].notna(),"evaluation_group_id"].nunique()
    for col in ["inm_available","transcriptome_usable","translatome_usable","go_available","domain_available"]:
        result[col+"_n"]=int(c[col].astype(str).str.lower().eq("true").sum())
    for trigger,method,var,out in [
        ("remove_one_support_region","B5","spearman_common","loo_B5_median_spearman"),
        ("remove_one_support_region","B5","top_tie_inclusive_jaccard","loo_B5_median_top10_jaccard"),
        ("exclude_low_lrt_hqtl","B5","spearman_common","threshold_B5_median_spearman"),
        ("exclude_low_lrt_hqtl","B5","top_tie_inclusive_jaccard","threshold_B5_median_top10_jaccard")]:
        values=[row[var] for row in sens if row["analysis_type"]==trigger and row["method"]==method and np.isfinite(row.get(var,np.nan))]
        result[out]=float(np.median(values)) if values else np.nan
    return result

def main():
    sys.stdout.reconfigure(encoding="utf-8")
    global CONFIG_VALUES
    CONFIG_VALUES=json.loads(CONFIG.read_text(encoding="utf-8-sig"))
    config=CONFIG_VALUES
    if any((OUT/name).exists() for name in DATA_FILES):
        raise FileExistsError("Refusing to overwrite existing ranking outputs")
    index,order,lookup,mats,observation,degree=inputs()
    q,m,g,e=qtl_tables()
    tracks=[*CUBIC,CONFIG,*FEATURES.glob("*")]
    original={str(path):digest(path) for path in tracks}
    priority=config["priority"]
    traits=priority+sorted(set(q.trait_author_code)-set(priority))
    tables=[]
    summaries=[]
    all_func=[]
    all_sens=[]
    for trait in traits:
        part=m.loc[m.trait_author_code.eq(trait)]
        qt=q.loc[q.trait_author_code.eq(trait)]
        tkey=qt.trait_id.iloc[0]
        evidence=e.loc[e.trait_id.eq(tkey)&e.position_status.eq("inside_strict")]
        results={}
        scenario_sense={}
        extras=[]
        for scenario in (PRIMARY,FILTERED):
            c=make_candidates(part,qt,scenario,lookup)
            support=members(c)
            a,blocks=rank_trait(c,trait,support,mats,observation,degree,index,order,config)
            if scenario==PRIMARY:
                a,review=leave_one_region(a,blocks,support,trait,config)
                extras.extend(review)
                if trait in config["matched_null_traits"]:
                    extras.extend(matched_null(a,trait,support,mats,observation,degree,config))
            scenario_sense[scenario]=diagnostics(a,trait,scenario,config,degree,observation)
            a.insert(0,"scenario",scenario)
            a.insert(0,"trait_author_code",trait)
            a.insert(0,"trait_id",tkey)
            label_set=set(evidence.gene_id_v5)
            a["functional_evidence_for_reporting_only"]=a.gene_id_v5.isin(label_set)
            results[scenario]=a
        extras.extend(sensitivity(results[PRIMARY],results[FILTERED],trait,config))
        extras.extend(scenario_sense[PRIMARY]+scenario_sense[FILTERED])
        all_sens.extend(extras)
        for scenario,c in results.items():
            freq=functional_rows(c,evidence,trait,scenario)
            all_func.extend(freq)
            qsc=qt if scenario==PRIMARY else qt.loc[~qt.lower_lrt_flag]
            summaries.append(summary_row(c,qsc,trait,scenario,freq,extras))
            sort=c.sort_values(["evaluation_group_id","B5_rank","original_gene_id"],na_position="last")
            tables.append(sort.drop(columns="index"))
        print("TRAIT_SCORED",trait,"candidates",len(results[PRIMARY]),
              "B5",results[PRIMARY].B5_score.notna().sum(),
              "after_LRT_filter",len(results[FILTERED]),"B5",results[FILTERED].B5_score.notna().sum(),flush=True)
        if trait==priority[-1]:
            for table in tables:
                assert not (~table.B5_score.isna() & table.gene_id_v5.eq("")).any()
            print("PRIORITY_TECHNICAL_CHECK_PASS; expanding unchanged rules",flush=True)
    frame=pd.concat(tables,ignore_index=True)
    summary=pd.DataFrame(summaries)
    func=pd.DataFrame(all_func)
    sense=pd.DataFrame(all_sens)
    assert len(traits)==23 and not frame.duplicated(["scenario","trait_author_code","evaluation_group_id","original_gene_id"]).any()
    assert np.allclose(frame.loc[frame.B1_score.notna(),"B1_score"],-frame.loc[frame.B1_score.notna(),"nearest_lead_distance_bp"])
    assert frame.loc[frame.gene_id_v5.eq(""),["B2_score","B3_score","B4_score","B5_score"]].isna().all().all()
    assert len(summary)==46 and frame.B0_score.notna().all()
    assert original=={str(path):digest(path) for path in tracks}
    for n,d in zip(DATA_FILES,[frame,summary,func,sense]):
        d.to_csv(OUT/n,index=False,encoding="utf-8-sig",na_rep="NA",mode="x")
        print("OUTPUT",n,len(d),digest(OUT/n),flush=True)
    (OUT/"ranking_input_hashes.json").write_text(json.dumps(original,ensure_ascii=False,indent=2),encoding="utf-8")
    print("RANKING_SUMMARY")
    print(summary[["trait_author_code","scenario","candidates","strict_candidates",*[k+"_candidates_scored" for k in METHODS]]].to_string(index=False))

if __name__=="__main__":
    main()


