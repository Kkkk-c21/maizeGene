from collections import defaultdict
from pathlib import Path
import hashlib
import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.optimize import linear_sum_assignment

OUT=Path(__file__).resolve().parent
PARENT=OUT.parent
sys.path.insert(0,str(PARENT))
from build_features import FEATURES,V02,digest
from rank_regions import inputs,membership_matrix,ranks,percentile,corr,safe_mean,combine,top

TRAITS=("DTA","TBN","PH")
SEED=20261128
START_DRAWS=20
EXTENDED_DRAWS=100
MAX_SECONDS_FOR_20=75
FILES=("trait_specificity_comparison.csv","network_bias_correction.csv",
       "expression_specificity_comparison.csv","method_comparison.csv")
OLD={"N0":"B2_raw_score","N1":"B2_score","E0":"B3_score","B4":"B4_score","B5":"B5_score"}
B={"B2":"N1","B3":"E0","B4":"B4","B5":"B5"}
MODE=("N","T","R","G","D")
NEAR={"DTA":{"DTA","DTT","DTS","ATI","SAI","STI"},
      "TBN":{"TBN","TL"},"PH":{"PH","EH"}}

def arr(x):
    return np.asarray(x,dtype=float)

def union(values):
    return np.unique(np.concatenate(values)) if values else np.empty(0,dtype=int)

def load():
    cols=["trait_author_code","scenario","evaluation_group_id","gene_id_v5","original_gene_id",
          "B1_score","B2_raw_score","B2_score","B3_score","B4_score","B5_score"]
    scores=pd.read_csv(PARENT/"regional_candidate_scores.csv",usecols=cols,low_memory=False)
    scores=scores[scores.scenario.eq("archive_all")].copy()
    q=pd.read_csv(V02/"cubic_qtl_registry.csv",usecols=["trait_author_code","evaluation_group_id"])
    assert scores.trait_author_code.nunique()==23 and q.evaluation_group_id.nunique()==285
    assert scores.groupby("original_gene_id").evaluation_group_id.nunique().max()==1
    assert scores.dropna(subset=["gene_id_v5"]).groupby("gene_id_v5").evaluation_group_id.nunique().max()==1
    f=pd.read_csv(PARENT/"functional_gene_rankings.csv",usecols=["trait_author_code","scenario",
                   "method","gene_id_v5","symbol","endpoint_compatibility"])
    f=f[f.scenario.eq("archive_all") & f.method.eq("B5")]
    m=pd.read_csv(V02/"cubic_qtl_gene_mapping.csv",usecols=["evaluation_group_id","candidate_v5_ids_for_audit"])
    candidates=defaultdict(set)
    for row in m.dropna().itertuples(index=False):
        candidates[row.evaluation_group_id].update(row.candidate_v5_ids_for_audit.split("|"))
    return scores,q,f,candidates

def corrected_expression(x,observed):
    x=x.astype(np.float32)
    center=x[observed].mean(axis=0)
    a=np.where(observed[:,None],x-center,0)
    norm=np.linalg.norm(a,axis=1)
    assert (norm[observed]>1e-9).all()
    return np.divide(a,norm[:,None],out=np.zeros_like(a),where=norm[:,None]>0)

def group_index(frame,lookup):
    frame=frame.reset_index(drop=True).copy()
    frame["idx"]=frame.gene_id_v5.map(lookup).fillna(-1).astype(int)
    sizes=frame.groupby("evaluation_group_id").size().to_dict()
    arrays={name:g.loc[g.idx.ge(0),"idx"].to_numpy(dtype=int)
            for name,g in frame.groupby("evaluation_group_id",sort=True)}
    return frame,arrays,sizes

def profile(ids,total,obs,band):
    # Match mapped size, original size, coverage rates and network degree frequencies.
    n=max(len(ids),1)
    return np.r_[np.log1p(len(ids)),np.log1p(total),
                 [obs[k][ids].sum()/n for k in MODE],np.bincount(band[ids],minlength=11)/n]

def profile_cost(a,b):
    z=np.abs(a-b)
    return float(z[0]+0.5*z[1]+z[2:7].mean()+z[7:].sum()/2)

def foreign_match(trait,self_groups,self_sizes,all_groups,all_sizes,q,obs,band,forbidden):
    own=set(q.loc[q.trait_author_code.eq(trait),"evaluation_group_id"])
    foreign=defaultdict(list)
    for (other,region),ids in all_groups.items():
        if region not in own and other not in NEAR[trait] and len(ids) and not forbidden.intersection(ids):
            foreign[region].append((other,ids,all_sizes[(other,region)],profile(ids,all_sizes[(other,region)],obs,band)))
    slots=list(self_groups)
    candidates=sorted(foreign)
    assert len(candidates)>=len(slots)
    cost=np.zeros((len(slots),len(candidates)))
    pick={}
    for i,slot in enumerate(slots):
        a=profile(self_groups[slot],self_sizes[slot],obs,band)
        for j,region in enumerate(candidates):
            values=foreign[region]
            k=min(range(len(values)),key=lambda k:(profile_cost(a,values[k][3]),values[k][0]))
            cost[i,j]=profile_cost(a,values[k][3])
            pick[i,j]=values[k]
    i,j=linear_sum_assignment(cost)
    comparison={}
    plan=[]
    for a,b in zip(i,j):
        slot,region=slots[a],candidates[b]
        other,ids,total,p=pick[a,b]
        assert not forbidden.intersection(ids)
        comparison[slot]=ids
        src=profile(self_groups[slot],self_sizes[slot],obs,band)
        plan.append(dict(row_type="T1_match",trait=trait,analysis="assigned_foreign_reference",target_region=slot,
            foreign_trait=other,foreign_region=region,reference_cost=cost[a,b],
            self_support_v5=len(self_groups[slot]),foreign_support_v5=len(ids),
            self_support_original_candidates=self_sizes[slot],foreign_support_original_candidates=total,
            mean_abs_feature_coverage_gap=float(np.abs(src[2:7]-p[2:7]).mean()),
            network_degree_histogram_total_variation=float(np.abs(src[7:]-p[7:]).sum()/2)))
    assert len(comparison)==len(self_groups) and len(set(r["foreign_region"] for r in plan))==len(self_groups)
    assert len(union(list(comparison.values())))==sum(map(len,comparison.values()))
    return comparison,plan

def build_null(trait,support,strata,forbidden,order):
    requests=defaultdict(list)
    for group,ids in support.items():
        for i in ids:
            requests[strata[i]].append((group,i))
    eligible=np.ones(len(order),dtype=bool)
    eligible[list(forbidden)]=False
    pools={k:np.flatnonzero((strata==k)&eligible) for k in requests}
    plan=[]
    removal=set()
    for k,requests_for_stratum in requests.items():
        if len(pools[k])<len(requests_for_stratum):
            remove_n=len(requests_for_stratum)-len(pools[k])
            # A fixed hash chooses any necessary subset without score/label access.
            stable=sorted(requests_for_stratum,key=lambda item:hashlib.sha256(
                f"{SEED}/{trait}/{item[0]}/{order[item[1]]}".encode()).hexdigest())
            for group,i in stable[:remove_n]:
                removal.add(i)
                plan.append(dict(row_type="T2_match",trait=trait,analysis="unsupported_exact_stratum_removed_from_both_reference_pools",
                     target_region=group,removed_support_gene=order[i],stratum=int(k),
                     needed=len(requests_for_stratum),available=len(pools[k])))
    kept={group:ids[~np.isin(ids,list(removal))] for group,ids in support.items()}
    distribution={k:[g for g,i in req if i not in removal] for k,req in requests.items()}
    assert all(len(v)<=len(pools[k]) for k,v in distribution.items())
    return kept,distribution,pools,plan

def draw(distribution,pools,names,excluded,rng):
    block={group:[] for group in names}
    for k,requests in distribution.items():
        if requests:
            sampled=rng.choice(pools[k],size=len(requests),replace=False)
            for name,i in zip(requests,sampled):
                block[name].append(i)
    support={g:np.asarray(x,dtype=int) for g,x in block.items()}
    assert not excluded.intersection(union(list(support.values())))
    return support

def compute(frame,support,mats,obs,degree):
    own=frame.evaluation_group_id.to_numpy()
    names=list(support)
    same=own[:,None]==np.asarray(names)[None,:]
    ids=frame.idx.to_numpy(int)
    known=ids>=0
    ind=ids[known]
    assert len(ind)==len(set(ind))
    block={}
    for key,variants in {"N":("N0","N"),"T":("T","Tc"),"R":("R","Rc"),
                         "G":("G",),"D":("D",)}.items():
        o=obs[key]
        w,sizes=membership_matrix(support,o)
        available=o[ind,None] & (sizes[None,:]>0) & ~same[known]
        for variant in variants:
            X=mats[variant]
            if key=="N":
                x=(X[ind]@w).toarray()
            elif sp.issparse(X):
                x=(X[ind]@(X.T@w)).toarray()
            else:
                x=X[ind]@(w.T@X).T
            a=np.full((len(ids),len(names)),np.nan,dtype=float)
            a[known]=np.where(available,x,np.nan)
            assert np.isnan(a[same]).all()
            block[variant]=a
        if key=="N":
            # Degree-preserving configuration-model approximation on the induced graph.
            sqrt=np.sqrt(degree.astype(float))
            expect=sqrt[ind,None]*(w.T@sqrt)[None,:]/degree.sum()
            a=block["N"].copy()
            a[known]-=np.where(available,expect,np.nan)
            block["N3"]=a
    regions=frame.groupby("evaluation_group_id").indices
    result={key:safe_mean(val,axis=1) for key,val in {
        "N0":block["N0"],"N1":block["N"],"N3":block["N3"],"E1":block["T"],"E2":block["R"],
        "E0":combine(block["T"],block["R"]),"E4":combine(block["Tc"],block["Rc"]),
        "B4":combine(block["G"],block["D"])}.items()}
    result["B5"]=fuse(result,regions,["N1","E0","B4"])
    return result

def fuse(scores,regions,keys):
    out=np.full(len(scores[keys[0]]),np.nan)
    for loc in regions.values():
        p=np.stack([percentile(scores[k][loc]) for k in keys])
        out[loc]=np.where(np.isfinite(p).sum(axis=0)>=2,safe_mean(p,axis=0),np.nan)
    return out

def compare(a,b,scores_comparable=True):
    valid=np.isfinite(a)&np.isfinite(b)
    m=int(valid.sum())
    x,y=a[valid],b[valid]
    d={k:np.nan for k in ["mean_T0","mean_control","mean_gain","standardized_gain",
                          "paired_gene_win_fraction","spearman"]}
    d.update(common_scored=m,T0_scored=int(np.isfinite(a).sum()),control_scored=int(np.isfinite(b).sum()))
    if m:
        delta=x-y
        d.update(mean_T0=x.mean(),mean_control=y.mean(),spearman=corr(x,y))
        if scores_comparable:
            scale=np.sqrt((x.var()+y.var())/2)
            d.update(mean_gain=delta.mean(),standardized_gain=delta.mean()/scale if scale>1e-15 else np.nan,
                     paired_gene_win_fraction=((delta>1e-12).sum()+0.5*(np.abs(delta)<=1e-12).sum())/m)
        else:
            d.update(mean_T0=np.nan,mean_control=np.nan)
    for k in (5,10):
        if m==0:
            d[f"top{k}_intersection_n"]=0
            d[f"top{k}_jaccard"]=np.nan
            d[f"top{k}_overlap_rate"]=np.nan
            continue
        i,j=top(x,k),top(y,k)
        d[f"top{k}_intersection_n"]=len(i&j)
        d[f"top{k}_jaccard"]=len(i&j)/len(i|j)
        d[f"top{k}_overlap_rate"]=len(i&j)/min(len(i),len(j))
    return d

def comparison_rows(trait,frame,A,C,methods,control,rep=None):
    rows=[]
    for region,loc in frame.groupby("evaluation_group_id").indices.items():
        for name,key in methods.items():
            b=C[key] if key in C else C["T3"]
            rows.append(dict(row_type="region_comparison",trait=trait,target_region=region,method=name,
                control=control,replicate=rep,target_candidates=len(loc),
                **compare(A[key][loc],b[loc],control!="T3_degree_only")))
    return rows

def rng_for(trait,rep):
    return np.random.default_rng(np.random.SeedSequence([SEED,TRAITS.index(trait),rep]))

def degree_vector(frame,degree,obs):
    ids=frame.idx.to_numpy(int)
    return np.where((ids>=0)&obs["N"][ids],degree[ids],np.nan)

def add_calibrated(self_score,foreign_score,trimmed,null,regions):
    a,b=dict(self_score),dict(foreign_score)
    for key,raw in [("N2","N1"),("E3","E0")]:
        a[key]=trimmed[raw]-null[raw]
        b[key]=foreign_score[raw]-null[raw]
    for out in (a,b):
        out["J1"]=fuse(out,regions,["N3","E4","B4"])
        out["J2"]=fuse(out,regions,["N2","E3","B4"])
    return a,b

def score_table(trait,c,score_sets,methods,group):
    d=pd.DataFrame({"row_type":"candidate_scores","trait":trait,"target_region":c.evaluation_group_id,
                    "gene_id_v5":c.gene_id_v5,"original_gene_id":c.original_gene_id,
                    "inm_degree":group})
    for tag,sc in score_sets.items():
        for key in methods:
            if key not in sc:
                continue
            a=sc[key]
            d[tag+"_"+key+"_score"]=a
            rank=np.full(len(a),np.nan)
            for loc in c.groupby("evaluation_group_id").indices.values():
                rank[loc]=ranks(a[loc])
            d[tag+"_"+key+"_midrank"]=rank
    return d

def compact_stats(rows,kind,control,minimum_common=6):
    d=pd.DataFrame([x for x in rows if x["row_type"]==kind and x.get("control")==control])
    d=d[d.common_scored.ge(minimum_common)]
    result=[]
    for (trait,method),z in d.groupby(["trait","method"],sort=True):
        # One row per region for T1/T3 and one row per region/draw for T2.
        # Collapse draws within region before describing variation across regions.
        per=z.groupby("target_region")[["mean_gain","standardized_gain","spearman","top5_jaccard","top10_jaccard"]].median()
        g=per.mean_gain.dropna()
        a=per.standardized_gain.dropna()
        result.append(dict(row_type="trait_summary",trait=trait,method=method,control=control,
            compared_regions=len(per),regions_with_score_delta=len(g),
            regions_positive_mean_gain=int((g>1e-12).sum()),
            fraction_regions_positive_score_gain=(g>1e-12).mean() if len(g) else np.nan,
            median_region_mean_gain=per.mean_gain.median() if len(g) else np.nan,
            median_region_standardized_gain=a.median() if len(a) else np.nan,
            median_region_spearman=per.spearman.dropna().median(),
            median_top5_jaccard=per.top5_jaccard.median(),median_top10_jaccard=per.top10_jaccard.median(),
            minimum_common_scored=minimum_common))
    return result

def save_table(name,rows,candidates=()):
    tables=[pd.DataFrame(rows),*candidates]
    d=pd.concat(tables,ignore_index=True,sort=False)
    path=OUT/name
    d.to_csv(path,index=False,na_rep="NA",encoding="utf-8-sig",mode="x")
    print("SAVED",name,len(d),digest(path),flush=True)
    return d

def run_task1(scores,q,f,candidate_ids,index,order,lookup,mats,obs,degree,band,strata):
    all_groups={}
    all_sizes={}
    for trait,c in scores.groupby("trait_author_code",sort=True):
        _,groups,sizes=group_index(c,lookup)
        for g,x in groups.items():
            all_groups[(trait,g)]=x
            all_sizes[(trait,g)]=sizes[g]
    results={}
    rows=[]
    candidate_rows=[]
    for trait in TRAITS:
        started=time.monotonic()
        c,support,sizes=group_index(scores[scores.trait_author_code.eq(trait)]
                                     .sort_values(["evaluation_group_id","original_gene_id"]),lookup)
        target_group_ids=set(q.loc[q.trait_author_code.eq(trait),"evaluation_group_id"])
        forbidden={lookup[g] for region in target_group_ids for g in candidate_ids[region] if g in lookup}
        forbidden.update(union(list(support.values())))
        alt,matching=foreign_match(trait,support,sizes,all_groups,all_sizes,q,obs,band,forbidden)
        self_score=compute(c,support,mats,obs,degree)
        foreign_score=compute(c,alt,mats,obs,degree)
        # The pre-existing B5 is the reporting reference for the original
        # support set. Verify its four native score inputs before reusing it.
        for k in ("N0","N1","E0","B4"):
            assert np.allclose(self_score[k],c[OLD[k]].to_numpy(float),rtol=3e-6,atol=1e-8,equal_nan=True), (trait,k)
        for k,orig in OLD.items():
            self_score[k]=c[orig].to_numpy(float)
        t3=degree_vector(c,degree,obs)
        rows.extend(matching)
        rows.extend(comparison_rows(trait,c,self_score,foreign_score,B,"T1_other_traits"))
        rows.extend(comparison_rows(trait,c,self_score,{"T3":t3},B,"T3_degree_only"))
        kept,distribution,pools,nullplan=build_null(trait,support,strata,forbidden,order)
        rows.extend(nullplan)
        assert all(len(kept[g])<=len(support[g]) for g in kept)
        trimmed=compute(c,kept,mats,obs,degree)
        accum={k:np.zeros(len(c)) for k in trimmed}
        counts={k:np.zeros(len(c),dtype=int) for k in trimmed}
        null_start=time.monotonic()
        want=START_DRAWS
        n=0
        while n<want:
            background=draw(distribution,pools,support,forbidden,rng_for(trait,n))
            assert all(len(background[g])==len(kept[g]) for g in support)
            assert len(union(list(background.values())))==sum(map(len,background.values()))
            val=compute(c,background,mats,obs,degree)
            for k,a in val.items():
                finite=np.isfinite(a)
                accum[k]+=np.where(finite,a,0)
                counts[k]+=finite
            rows.extend(comparison_rows(trait,c,trimmed,val,B,"T2_matched_random",n+1))
            n+=1
            if n==START_DRAWS and time.monotonic()-null_start<MAX_SECONDS_FOR_20:
                want=EXTENDED_DRAWS
            if n==START_DRAWS:
                print("T2",trait,"first draws",n,"expands to",want,"seconds",round(time.monotonic()-null_start,1),flush=True)
        null={k:np.divide(v,counts[k],out=np.full(len(c),np.nan),where=counts[k]>0) for k,v in accum.items()}
        rows.extend(comparison_rows(trait,c,trimmed,null,B,"T2_matched_random_mean"))
        groups=c.groupby("evaluation_group_id").indices
        a,b=add_calibrated(self_score,foreign_score,trimmed,null,groups)
        tag={"T0":self_score,"T1":foreign_score,"T0_matched":trimmed,"T2_mean":null}
        rows.extend(functional_rows(trait,c,f,tag,B))
        rows.extend(functional_rows(trait,c,f,{"T3":{"T3":t3}},{"degree":"T3"}))
        candidate_rows.append(score_table(trait,c,tag,list(B.values()),t3))
        print("T1",trait,"candidates",len(c),"regions",len(support),"foreign_traits",
              sorted({z["foreign_trait"] for z in matching}),"T2 removed",len(nullplan),
              "draws",n,"seconds",round(time.monotonic()-started,1),flush=True)
        rows.append(dict(row_type="design_summary",trait=trait,target_candidates=len(c),target_regions=len(support),
            null_draws=n,excluded_target_region_genes=len(forbidden),
            removed_unmatchable_support_genes=len(nullplan),random_seed=SEED,
            near_traits_excluded="|".join(sorted(NEAR[trait])),
            notes="T1 uses distinct regions outside all target-trait groups. T2 uses equal-sized non-contiguous pseudo-regions with exactly matched coverage pattern and degree decile; any shortage removed from both reference pools. T3 degree comparisons use ranks only."))
        a["B1"]=c.B1_score.to_numpy(float)
        b["B1"]=a["B1"].copy()
        a["T3"]=t3
        b["T3"]=t3
        results[trait]=(c,a,b,trimmed,null,n,t3)
    for k in ("T1_other_traits","T2_matched_random_mean","T2_matched_random","T3_degree_only"):
        rows.extend(compact_stats(rows,"region_comparison",k))
    save_table(FILES[0],rows,candidate_rows)
    return results

def high_rank_reuse(results):
    rows=[]
    for x,y in (("DTA","TBN"),("DTA","PH"),("TBN","PH")):
        for m in ("N0","N1","N2","N3","T3"):
            flags=[]
            for t in (x,y):
                c,a,b,_,_,_,_=results[t]
                valid=set(c.loc[np.isfinite(a[m]),"gene_id_v5"])
                tops=set()
                for loc in c.groupby("evaluation_group_id").indices.values():
                    tops.update(c.gene_id_v5.iloc[loc[list(top(a[m][loc],5))]])
                flags.append((valid,tops))
            common=flags[0][0]&flags[1][0]
            shared=flags[0][1]&flags[1][1]&common
            rows.append(dict(row_type="cross_trait_repeated_high_rank",trait=x,other_trait=y,method=m,
                common_scored=len(common),top5_in_both=len(shared),top5_in_both_gene_ids="|".join(sorted(shared)),
                comparison_population="shared strictly mapped genes; cross-phenotype reuse is descriptive, permits pleiotropy"))
    return rows

def run_task2(results,f):
    rows=[]
    crows=[]
    methods={k:k for k in ("N0","N1","N2","N3","T3")}
    for trait,(c,a,b,t,n,reps,degree) in results.items():
        for gr,loc in c.groupby("evaluation_group_id").indices.items():
            d=degree[loc]
            for k in methods:
                for condition,scores in [("T0",a),("T1",b)]:
                    z=scores[k][loc]
                    finite=np.isfinite(z)&np.isfinite(d)
                    rows.append(dict(row_type="degree_association",trait=trait,target_region=gr,
                        method=k,control=condition,target_candidates=len(loc),scored=int(np.isfinite(z).sum()),
                        abstain_fraction=1-np.isfinite(z).mean(),degree_spearman=corr(d,z),
                        degree_comparison_n=int(finite.sum())))
        rows+=comparison_rows(trait,c,a,b,methods,"T1_other_traits")
        rows+=comparison_rows(trait,c,t,n,{k:k for k in ("N0","N1","N3")},"T2_matched_random_mean")
        rows+=functional_rows(trait,c,f,{"T0":a,"T1":b},methods)
        crows.append(score_table(trait,c,{"T0":a,"T1":b},methods,degree))
    rows+=high_rank_reuse(results)
    rows+=compact_stats(rows,"region_comparison","T1_other_traits")
    rows+=compact_stats(rows,"region_comparison","T2_matched_random_mean")
    d=pd.DataFrame([r for r in rows if r["row_type"]=="degree_association"])
    for (trait,m,condition),z in d.groupby(["trait","method","control"]):
        reasonable=z[z.degree_comparison_n.ge(6)]
        rows.append(dict(row_type="degree_summary",trait=trait,method=m,control=condition,
             compared_regions=reasonable.degree_spearman.notna().sum(),
             median_degree_spearman=reasonable.degree_spearman.dropna().median(),
             scored=int(z.scored.sum()),target_candidates=int(z.target_candidates.sum()),
             abstain_fraction=1-z.scored.sum()/z.target_candidates.sum()))
    save_table(FILES[1],rows,crows)
    return rows

def run_task3(results,f,samples):
    methods={k:k for k in ("E0","E1","E2","E3","E4")}
    rows=[]
    crows=[]
    for r in samples.itertuples(index=False):
        rows.append(dict(row_type="sample_metadata",method=r.block,sample_id=r.feature_id,
            source_file=r.source_file,measurement="TPM",normalization=r.transform,original_label=r.sample_or_missingness_definition,
            tissue_weight="unweighted; labels do not establish phenotype-specific developmental/time alignment"))
    for trait,(c,a,b,trimmed,null,reps,degree) in results.items():
        rows+=comparison_rows(trait,c,a,b,methods,"T1_other_traits")
        base={k:trimmed[k] for k in ("E0","E1","E2","E4")}
        bg={k:null[k] for k in base}
        rows+=comparison_rows(trait,c,base,bg,{k:k for k in base},"T2_matched_random_mean")
        tag={"T0":a,"T1":b,"T0_matched":trimmed,"T2_mean":null}
        rows+=functional_rows(trait,c,f,tag,methods)
        crows.append(score_table(trait,c,tag,methods,degree))
    for k in ("T1_other_traits","T2_matched_random_mean"):
        rows+=compact_stats(rows,"region_comparison",k)
    save_table(FILES[2],rows,crows)
    return rows

def run_task4(results,f):
    methods={"B1":"B1",**B,**{k:k for k in ("N0","N1","N2","N3","E0","E1","E2","E3","E4","J1","J2")}}
    rows=[]
    crows=[]
    for trait,(c,a,b,trimmed,null,reps,degree) in results.items():
        rows+=comparison_rows(trait,c,a,b,methods,"T1_other_traits")
        rows+=functional_rows(trait,c,f,{"T0":a,"T1":b},methods)
        for label,k in methods.items():
            n=int(np.isfinite(a[k]).sum())
            rows.append(dict(row_type="method_coverage",trait=trait,method=label,
                scored=n,target_candidates=len(c),scored_fraction=n/len(c),
                abstain_fraction=1-n/len(c)))
        crows.append(score_table(trait,c,{"T0":a,"T1":b},sorted(set(methods.values())),degree))
    stats=compact_stats(rows,"region_comparison","T1_other_traits")
    rows+=stats
    tab=pd.DataFrame(stats).set_index(["trait","method"])
    covers={(r["trait"],r["method"]):r["scored"] for r in rows if r["row_type"]=="method_coverage"}
    # Predefined evidence bar. It uses target/foreign contrasts, coverage, and
    # never the ranks of the small functional evidence set.
    for m,old in [("N2","N1"),("N3","N1"),("E1","E0"),("E2","E0"),("E3","E0"),
                  ("E4","E0"),("J1","B5"),("J2","B5")]:
        successes=0
        safe=True
        for t in TRAITS:
            p=tab.loc[t,m]
            q=tab.loc[t,old]
            gap=p.median_region_standardized_gain-q.median_region_standardized_gain
            adequacy=covers[t,m]/covers[t,old]
            if p.fraction_regions_positive_score_gain>=2/3 and p.median_region_standardized_gain>=0.1 and gap>=0.05 and adequacy>=0.9:
                successes+=1
            if not (np.isfinite(gap) and gap>=-0.05 and adequacy>=0.9):
                safe=False
        rows.append(dict(row_type="decision",method=m,comparator=old,
            evidence_pass_traits=successes,meets_predeclared_three_trait_development_bar=bool(successes>=2 and safe),
            rule=">=2 traits: >=2/3 regions with positive delta, standardized gain >=0.1 and gain increment >=0.05; no trait loses >0.05 or drops below 90% of baseline coverage",
            scope="development only; related traits and same CUBIC population share regions/biology"))
    save_table(FILES[3],rows,crows)
    return rows

def display(rows,kind,cols):
    d=pd.DataFrame([r for r in rows if r["row_type"]==kind])
    print(d[cols].to_string(index=False,float_format=lambda x:f"{x:.4f}"),flush=True)

def main():
    sys.stdout.reconfigure(encoding="utf-8")
    if any((OUT/f).exists() for f in FILES):
        raise FileExistsError("Refusing to overwrite existing task outputs")
    paths=[PARENT/"regional_candidate_scores.csv",PARENT/"functional_gene_rankings.csv",
           V02/"cubic_qtl_registry.csv",V02/"cubic_qtl_gene_mapping.csv",V02/"cubic_evaluation_groups.csv",
           *[p for p in FEATURES.iterdir() if p.is_file()]]
    before={p:digest(p) for p in paths}
    for p,h in before.items():
        print("INPUT_SHA256",h,p,flush=True)
    index,order,lookup,mats,obs,degree=inputs()
    samples=pd.read_csv(FEATURES/"feature_dictionary.csv")
    samples=samples[samples.block.isin(["transcriptome","translatome"])]
    assert samples.groupby("block").size().to_dict()=={"transcriptome":26,"translatome":16}
    print("EXPRESSION_SAMPLES",list(samples.groupby("block").feature_id.apply(list).items()),flush=True)
    for k in ("T","R"):
        mats[k+"c"]=corrected_expression(mats[k],obs[k])
    scores,q,f,candidate_ids=load()
    cuts=np.quantile(degree[obs["N"]],np.linspace(.1,.9,9))
    band=np.searchsorted(cuts,degree,side="right")+1
    band[~obs["N"]]=0
    pattern=sum(obs[k].astype(int)*(1<<i) for i,k in enumerate(MODE))
    strata=pattern*11+band
    results=run_task1(scores,q,f,candidate_ids,index,order,lookup,mats,obs,degree,band,strata)
    r2=run_task2(results,f)
    r3=run_task3(results,f,samples)
    r4=run_task4(results,f)
    assert all(digest(p)==h for p,h in before.items())
    display(r2,"degree_summary",["trait","method","control","median_degree_spearman","scored","abstain_fraction"])
    display(r4,"decision",["method","comparator","evidence_pass_traits","meets_predeclared_three_trait_development_bar"])
    print("UNMODIFIED_INPUTS",len(before),"DONE",flush=True)

def functional_rows(trait,frame,lists,scores,methods):
    rows=[]
    for r in lists.loc[lists.trait_author_code.eq(trait)].itertuples(index=False):
        loc=np.flatnonzero(frame.gene_id_v5.eq(r.gene_id_v5).to_numpy())
        if len(loc)!=1:
            continue
        i=loc[0]
        target_region=frame.evaluation_group_id.iloc[i]
        idx=np.flatnonzero(frame.evaluation_group_id.eq(target_region).to_numpy())
        j=np.flatnonzero(idx==i)[0]
        for condition,arrays in scores.items():
            for label,key in methods.items():
                if key not in arrays:
                    continue
                a=arrays[key][idx]
                rows.append(dict(row_type="functional_case",trait=trait,target_region=target_region,
                    method=label,control=condition,known_gene=r.gene_id_v5,symbol=r.symbol,
                    endpoint_compatibility=r.endpoint_compatibility,candidate_score=a[j],
                    candidate_midrank=ranks(a)[j],candidate_percentile=percentile(a)[j],
                    target_candidates=len(idx),candidate_rank_denominator=int(np.isfinite(a).sum())))
    return rows

if __name__=="__main__":
    main()

