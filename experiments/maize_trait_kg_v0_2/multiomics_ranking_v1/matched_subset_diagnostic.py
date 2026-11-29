from collections import defaultdict
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from build_features import OUT,digest
from rank_regions import CONFIG,PRIMARY,inputs,contributions,safe_mean,matched_null,members

def main():
    sys.stdout.reconfigure(encoding="utf-8")
    config=json.loads(CONFIG.read_text(encoding="utf-8-sig"))
    _,order,lookup,mats,obs,degree=inputs()
    f=OUT/"regional_candidate_scores.csv"
    s=OUT/"ranking_sensitivity_analysis.csv"
    original_hash=digest(f)
    select=["scenario","trait_author_code","evaluation_group_id","gene_id_v5",
            "B2_score","B2_raw_score","B3_score","B4_score","B4_raw_score"]
    d=pd.read_csv(f,usecols=select,low_memory=False).dropna(subset=["gene_id_v5"])
    d=d[d.scenario.eq(PRIMARY)]
    active=obs["N"]
    cuts=np.quantile(degree[active],np.linspace(0.1,0.9,9))
    band=np.searchsorted(cuts,degree,side="right")+1
    band[~active]=0
    code=sum(obs[k].astype(int)*(1<<i) for i,k in enumerate(("N","T","R","G","D")))
    strat=code*11+band
    added=[]
    for trait in config["matched_null_traits"]:
        c=d[d.trait_author_code.eq(trait)].reset_index(drop=True).copy()
        c["index"]=c.gene_id_v5.map(lookup).astype(int)
        support=members(c)
        target_ids=set(c["index"])
        bins=defaultdict(list)
        for ids in support.values():
            for i in ids:
                bins[strat[i]].append(i)
        available=np.bincount(strat[~np.isin(np.arange(len(order)),list(target_ids))])
        unmatchable=set()
        for k,ids in bins.items():
            supply=int(available[k]) if k<len(available) else 0
            if supply>=len(ids):
                continue
            # A collapsed stratum with no possible background match. Both
            # analyses are conditioned on the same remaining support pool.
            if supply!=0:
                raise ValueError(f"{trait}: partial stratum shortage requires separate design")
            unmatchable.update(ids)
        assert len(unmatchable)==1
        narrowed={g:ids[~np.isin(ids,list(unmatchable))] for g,ids in support.items()}
        retained=target_ids-unmatchable
        for i in unmatchable:
            assert not any(strat[x]==strat[i] for x in retained)
        observed,_=contributions(c,narrowed,mats,obs)
        for m in ("B2_raw","B2","B3","B4_raw","B4"):
            c[m+"_score"]=safe_mean(observed[m],axis=1)
        out=matched_null(c,trait,narrowed,mats,obs,degree,config)
        assert out and all(r["status"] in {"OK","NO_COMPARABLE_SCORES"} for r in out)
        for row in out:
            row["matching_scheme"]="strict matched support subset; all target candidates retained"
            row["unmatchable_support_genes_removed"]=len(unmatchable)
            row["unmatchable_support_gene_ids"]="|".join(order[i] for i in sorted(unmatchable))
        added.extend(out)
        print("MATCHED_SUBSET",trait,"removed_support",*[order[i] for i in unmatchable],
              "scored_region_method_rows",sum(x["status"]=="OK" for x in out),flush=True)
    a=pd.DataFrame(added)
    assert not a.duplicated(["trait_author_code","evaluation_group_id","method"]).any()
    existing=pd.read_csv(s,low_memory=False,float_precision="round_trip")
    assert not existing.status.eq("OK").any(), "Refusing to duplicate optional results"
    combined=pd.concat([existing,a],ignore_index=True)
    tmp=s.with_suffix(".csv.new")
    combined.to_csv(tmp,index=False,encoding="utf-8-sig",na_rep="NA",mode="x")
    assert digest(f)==original_hash
    tmp.replace(s)
    print("UPDATED_SENSITIVITY",len(combined),digest(s))

if __name__=="__main__":
    main()

