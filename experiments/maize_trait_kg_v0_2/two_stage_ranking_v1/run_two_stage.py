from pathlib import Path
from itertools import combinations
from collections import defaultdict
import hashlib
import pickle
import sys

sys.dont_write_bytecode = True
OUT = Path(__file__).resolve().parent
PRIOR = OUT.parent / "unified_model_evaluation_v1"
sys.path.insert(0, str(PRIOR))

from run_evaluation import (
    BENCH, FUSION, GO, KS, TRAITS, FrozenData, col_ids, json_read, measure_bounds,
    measure_by_group, net_enrichment, read, safe_mean, sha,
)

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from build_features import rows_normalized

PICK_SALT = "MaizeTraitKG/two_stage_ranking_v1/boundary/20261128"
STABILITY = "Both traits: mean delta > 0 and wins > losses at both K=50 and K=100 vs original A2."
BASELINE = ("A2","GO+Domain","N2","INM")
STAGES = ("GO+Domain500>A2","GO+Domain1000>A2","A2+GO+Domain_joint500>RRF","N2_500>A2")
MASKED = ("GO-only_without_target_GO", "GO+Domain_without_target_GO")
ABLATED = ("GO+Domain","GO-only","Domain-only",*MASKED)
FILES = ("two_stage_comparison.csv","feature_ablation.csv","candidate_recall_ceiling.csv","gene_level_rank_changes.csv")
SCOPE = "current_annotation_conditional_known_positive_recovery"
CONFIG = {
    "evaluation": "frozen K2 INM common universe per split; 100 folds per trait",
    "single_budgets": [500, 1000, 500],
    "joint": "500 slots; initial 250 per source; interleave unused tails (A2 first) until 500 unique",
    "joint_rerank": "within-shortlist average tied ranks; equal RRF, k=60; missing GO+Domain contributes zero",
    "boundary": "score descending; at exact ties use ascending SHA256(salt + '/' + strict v5 ID)",
    "salt": PICK_SALT,
    "stability": STABILITY,
}


def write_file(filename, rows):
    target = OUT / filename
    pending = target.with_suffix(".csv.new")
    pd.DataFrame(rows).to_csv(pending, index=False, na_rep="NA", encoding="utf-8-sig", mode="x")
    pending.replace(target)
    print("SAVED", target, len(rows), sha(target), flush=True)


def fixed_order(scores, key):
    finite = np.flatnonzero(np.isfinite(scores))
    return finite[np.lexsort((key[finite],-scores[finite]))]


def joint_shortlist(a, g, k):
    nq = k // 2
    order = dict.fromkeys(np.concatenate([a[:nq],g[:nq]]))
    for i in range(nq,max(len(a),len(g))):
        if len(order) >= k:
            break
        if i < len(a):
            order[a[i]] = None
        if len(order) >= k:
            break
        if i < len(g):
            order[g[i]] = None
    return np.array(list(order),dtype=int)


def rerank(scores, selected, second=None):
    out = np.full(len(scores),np.nan)
    assert len(np.unique(selected))==len(selected) and np.isfinite(scores[selected]).all()
    if second is None:
        out[selected] = scores[selected]
    else:
        g = second[selected]
        fin = np.isfinite(g)
        aux = np.zeros(len(g))
        aux[fin] = .5 / (60 + rankdata(-g[fin],method="average"))
        out[selected] = .5 / (60 + rankdata(-scores[selected],method="average")) + aux
    return out


def hit_prob(lo,hi,k):
    return np.nan_to_num(np.clip((k-lo+1)/(hi-lo+1),0.,1.))


def summary_and_folds(folds, keys, measures):
    df = pd.DataFrame(folds)
    totals = []
    for key,z in df.groupby(keys,sort=True,dropna=False):
        row = dict(zip(keys,key),row_type="summary",fold_count=len(z))
        for c in measures:
            a = z[c].dropna()
            row[c] = a.mean()
            if c.startswith("delta_Recall"):
                row[f"{c}_win"] = int(a.gt(1e-12).sum())
                row[f"{c}_tie"] = int(a.abs().le(1e-12).sum())
                row[f"{c}_loss"] = int(a.lt(-1e-12).sum())
        totals.append(row)
    return df, totals


def add_distinct(totals, genes, key):
    pos = pd.DataFrame(genes)
    for r in totals:
        where = np.ones(len(pos),bool)
        for c in key:
            where &= pos[c].eq(r[c]).to_numpy()
        q = pos[where & pos.mapped_test]
        r["distinct_mapped_test_positive"] = q.gene_id_v5.nunique()
        for k in KS:
            r[f"distinct_definite_hits@{k}"] = q.loc[q[f"top{k}_status"].eq("yes"),"gene_id_v5"].nunique()
            r[f"distinct_possible_hits@{k}"] = q.loc[q[f"hit_probability@{k}"].gt(0),"gene_id_v5"].nunique()


def hash_input_files(d):
    features = OUT.parent / "multiomics_ranking_v1/gene_multiomics_features"
    inputs = [
        BENCH/"benchmark_splits.csv", BENCH/"benchmark_labels.csv", PRIOR/"gene_level_evaluation.csv",
        PRIOR/"grouped_benchmark_comparison.csv", PRIOR/"historical_benchmark_comparison.csv",
        PRIOR/"run_evaluation.py", FUSION/"audit/output_hashes.json", d.identity_path,
        GO/"config/fixed_protocol.json", GO/"cache/base.pkl", GO/"cache/BP_metadata.pkl",
        GO/"audit/GO_ID_resolution.csv", features/"feature_dictionary.csv",
        *[features/f for f in ["gene_index_coverage.csv","go_idf_l2.npz","interpro_idf_l2.npz","inm_binary.npz"]],
        OUT.parent/"literature_genetics_joint_v1/seed_union.py",
    ]
    return {p:sha(p) for p in inputs}


def target_go(d):
    protocol = json_read(GO/"config/fixed_protocol.json")
    roots = protocol["direct_GO_roots"]
    assert roots["kernel"] and not roots["TBN"]
    base = pickle.loads((GO/"cache/base.pkl").read_bytes())
    meta = pickle.loads((GO/"cache/BP_metadata.pkl").read_bytes())
    aliases = read(GO/"audit/GO_ID_resolution.csv")
    aliases = aliases[aliases.original_GO_ID.ne("NA")].drop_duplicates(["original_GO_ID","canonical_GO_ID"])
    assert aliases.original_GO_ID.is_unique
    canon = aliases.set_index("original_GO_ID").canonical_GO_ID.to_dict()
    root_ids = {i for i,k in enumerate(meta["terms"]) if k in set(roots["kernel"])}
    assert len(root_ids)>0
    targeted = {meta["terms"][i] for i,p in enumerate(meta["ancestors"]) if p & root_ids}
    targeted.update(roots["kernel"])
    fd = read(OUT.parent/"multiomics_ranking_v1/gene_multiomics_features/feature_dictionary.csv")
    fd = fd[fd.block.eq("GO")].copy()
    go = d.mats["G"]
    ii = fd.column_index.astype(int)
    assert sorted(ii)==list(range(go.shape[1]))
    ids = fd.feature_id.map(lambda term:canon.get(term,term))
    dropped = ii[ids.isin(targeted)].to_numpy()
    assert len(dropped)>0
    keep = np.setdiff1d(np.arange(go.shape[1]),dropped)
    masked = rows_normalized(go[:,keep])
    affected = np.asarray(go[:,dropped].getnnz(axis=1)>0)
    after_present = masked.getnnz(axis=1)>0
    rawindex={g:i for i,g in enumerate(base["genes"])}
    flags = np.asarray(base["targetflags"]["kernel"],dtype=bool)[[rawindex[g] for g in d.order]]
    assert flags.shape==affected.shape
    assert np.all(np.asarray(masked.getnnz(axis=1)>0)<=d.obs["G"])
    print("TARGET_GO_DROP",len(dropped),"annotated genes affected",int(affected.sum()),
          "historical mask agreement",int((flags==affected).sum()),"of",len(flags),flush=True)
    return masked, after_present, flags, affected, "|".join(roots["kernel"]),len(dropped)


def legacy_rows():
    gz = pd.read_csv(PRIOR/"gene_level_evaluation.csv",low_memory=False,usecols=[
        "trait_id","split_id","protocol","method","label_id","pos_candidate_covered","score","rank_lo","rank_hi",
    ])
    subset = gz[gz.protocol.eq("historical_frozen_inm_common") & gz.method.isin(["A2","INM","legacy_seeds_GO_DOMAIN","legacy_seeds_N2"])]
    groups = dict(tuple(subset.groupby(["trait_id","split_id","method"],sort=False)))
    assert len(groups)==800 and not subset.duplicated(["trait_id","split_id","method","label_id"]).any()
    return groups


def ceiling_row(base,kind,method,k,selected,tests,candidate_ids):
    chosen = np.sort(selected)
    hit = np.isin(tests,chosen)
    recall = float(hit.mean())
    return dict(base,row_kind=kind,source=method,requested_candidate_count=k,actual_candidate_count=len(chosen),
                not_shortlisted_fraction=1-len(chosen)/base["frozen_candidate_count"],recall_ceiling_mapped=recall,
                recall_ceiling_original=float(hit.sum()/base["original_test_positive"]),
                ceiling_hit_count=int(hit.sum()),hit_gene_ids="|".join(sorted(candidate_ids[tests[hit]])))


def candidate_rows(context, ordering, vectors, tests, ids, gates):
    rows = []
    for k in (500,1000):
        take = {key:rank[:k] for key,rank in ordering.items()}
        hits = {a:set(np.intersect1d(arr,tests)) for a,arr in take.items()}
        for m, picked in take.items():
            q = ceiling_row(context,"single_route",m,k,picked,tests,ids)
            reordered = vectors[m][picked]
            cutoff = min(reordered) if len(reordered) else np.nan
            finite = int(np.isfinite(vectors[m]).sum())
            score_tie_size = int(np.count_nonzero(vectors[m]==cutoff))
            slots = int(np.count_nonzero(reordered==cutoff))
            tie_positive = int(np.count_nonzero(vectors[m][tests]==cutoff))
            sure = int(np.count_nonzero(vectors[m][tests]>cutoff))
            lower = sure + max(0,tie_positive-(score_tie_size-slots))
            upper = sure + min(tie_positive,slots)
            expected = sure + tie_positive * slots / score_tie_size if score_tie_size else 0.
            others = {r for label,z in hits.items() if label!=m for r in z}
            q.update(score_abstention_fraction=1-finite/len(ids),cutoff_score=cutoff,boundary_tie_size=score_tie_size,
                     boundary_tie_slots=slots,boundary_tie_test_positive=tie_positive,
                     ceiling_eligible_tie_lower=lower/len(tests),ceiling_eligible_tie_upper=upper/len(tests),
                     tie_expected_recall=expected/len(tests),
                     complementary_hit_count=len(hits[m]-others),
                     complementary_hit_gene_ids="|".join(sorted(ids[list(hits[m]-others)])))
            assert lower<=q["ceiling_hit_count"]<=upper
            rows.append(q)
        for first,second in combinations(BASELINE,2):
            union = np.union1d(take[first],take[second])
            q = ceiling_row(context,"pair_union","|".join([first,second]),k,union,tests,ids)
            q.update(intersection_candidate_count=len(np.intersect1d(take[first],take[second])),
                     intersection_hit_count=len(hits[first]&hits[second]),
                     left_only_positive_count=len(hits[first]-hits[second]),
                     right_only_positive_count=len(hits[second]-hits[first]),
                     extra_hits_vs_best_member=len(hits[first]|hits[second])-max(len(hits[first]),len(hits[second])))
            rows.append(q)
        union = np.unique(np.concatenate(list(take.values())))
        q = ceiling_row(context,"all_routes_union","all4",k,union,tests,ids)
        q.update(extra_hits_vs_best_member=q["ceiling_hit_count"]-max(map(len,hits.values())))
        rows.append(q)
    for m,(idx,k) in gates.items():
        rows.append(ceiling_row(context,"stage1_shortlist",m,k,idx,tests,ids))
    return rows


def metric_row(ctx,m,z,tests,recip):
    low,high,n = measure_bounds(z,tests)
    valid = np.isfinite(low)
    rr = np.zeros(len(low))
    l,h = low[valid].astype(int),high[valid].astype(int)
    rr[valid] = (recip[h]-recip[l-1])/(h-l+1)
    row = dict(ctx,method=m,actual_ranked_candidate_count=n,unranked_candidate_fraction=1-n/len(z),
               scored_test_positive=int(valid.sum()),positive_score_coverage=float(valid.mean()),MRR=float(rr.mean()))
    for k in KS:
        nh=hit_prob(low,high,k).sum()
        row[f"Recall@{k}"] = nh/len(tests)
        row[f"raw_denominator_Recall@{k}"] = nh/ctx["original_test_positive"]
    return row,low,high,rr


def ablation_strata(ctx,m,flags,lo,hi,rr):
    if flags is None:
        return []
    rows = []
    for value in (False,True):
        mask = flags==value
        if not mask.any():
            continue
        row = dict(ctx,method=m,row_kind="fixed_GO_exposure_stratum",GO_exposure=str(value).lower(),
                   stratum_positive_n=int(mask.sum()),MRR=float(rr[mask].mean()),
                   positive_score_coverage=float(np.isfinite(lo[mask]).mean()))
        for k in KS:
            row[f"Recall@{k}"]=float(hit_prob(lo[mask],hi[mask],k).mean())
        rows.append(row)
    return rows


def verify_prior(groups,ctx,m,test_labels,lo,hi,scores):
    source = {"A2":"A2","INM":"INM","GO+Domain":"legacy_seeds_GO_DOMAIN","N2":"legacy_seeds_N2"}
    p = groups[ctx["trait_id"],ctx["split_id"],source[m]].set_index("label_id")
    assert len(p)==ctx["original_test_positive"]
    p = p.loc[test_labels]
    assert p.pos_candidate_covered.all()
    for got,k in [(lo,"rank_lo"),(hi,"rank_hi"),(scores,"score")]:
        np.testing.assert_allclose(got,p[k].to_numpy(float),rtol=1e-12,atol=1e-13,equal_nan=True)


def stage_fold(d,m,archives,old,mask,reciprocal,allkeys):
    train,test,cand = d.split(m)
    code = m.benchmark_id.split(":")[1]
    n = int(m.split_id.rsplit("_",1)[1])
    cache = Path(m.score_cache_path)
    expected = archives[cache.relative_to(FUSION).as_posix()]
    assert sha(cache)==m.cache_sha256==expected
    with np.load(cache,allow_pickle=False) as v:
        assert np.array_equal(cand,d.common[v["candidate_common_indices"]])
        a2,original_inm = v["A2"],v["INM"]
    assert np.isfinite(a2).all() and np.isfinite(original_inm).all()
    ids = np.asarray([d.order[i] for i in cand])
    mapped = test[test.assignment.eq("test")]
    tests = np.searchsorted(cand,d.ids(mapped.gene_id_v5))
    assert np.array_equal(ids[tests],mapped.gene_id_v5.to_numpy())
    assert len(tests)>0 and set(ids).isdisjoint(col_ids(train))
    ctx = dict(trait_id=m.trait_id,benchmark_id=m.benchmark_id,split_id=m.split_id,scope=SCOPE,
               frozen_candidate_count=len(cand),mapped_test_positive=len(tests),original_test_positive=len(test))
    pool={"training_pool":d.ids(sorted(col_ids(train)))}
    go = measure_by_group(d.mats["G"],d.obs["G"],pool,d.own,False)[cand]
    domain = measure_by_group(d.mats["D"],d.obs["D"],pool,d.own,False)[cand]
    gd = safe_mean(np.stack([go,domain]),axis=0)
    n2 = net_enrichment(d.mats,d.obs,pool,d.own,d.strata,d.null_quarantine,False)[0][cand]
    scores = dict(zip(BASELINE,[a2,gd,n2,original_inm]))
    key = allkeys[cand]
    sorted_idx = {a:fixed_order(z,key) for a,z in scores.items()}
    gate = {STAGES[0]:(sorted_idx["GO+Domain"][:500],500),
            STAGES[1]:(sorted_idx["GO+Domain"][:1000],1000),
            STAGES[2]:(joint_shortlist(sorted_idx["A2"],sorted_idx["GO+Domain"],500),500),
            STAGES[3]:(sorted_idx["N2"][:500],500)}
    for name,(idx,k) in gate.items():
        assert len(idx)<=k and len(idx)>0
        scores[name] = rerank(a2,idx,gd if name==STAGES[2] else None)
    ceiling = candidate_rows(ctx,sorted_idx,scores,tests,ids,gate)
    scores.update({"GO-only":go,"Domain-only":domain})
    flags = None
    if code=="kernel":
        mg,present,flag,affected,roots,drop = mask
        x = measure_by_group(mg,present,pool,d.own,False)[cand]
        scores[MASKED[0]]=x
        scores[MASKED[1]]=safe_mean(np.stack([x,domain]),axis=0)
        flags = flag[cand][tests]
        impacted = affected[cand][tests]
    comparison,ablation,gene=[],[],[]
    orig_map = {r.label_id:i for i,r in enumerate(mapped.itertuples(index=False))}
    a2_lo,a2_hi,_ = measure_bounds(a2,tests)
    g0_lo,g0_hi,_ = measure_bounds(gd,tests)
    first_ceiling = {z["source"]:z for z in ceiling if z["row_kind"]=="stage1_shortlist"}
    for name,z in scores.items():
        r,lo,hi,rr = metric_row(ctx,name,z,tests,reciprocal)
        r["stage_1_ceiling_mapped"] = first_ceiling[name]["recall_ceiling_mapped"] if name in first_ceiling else r["positive_score_coverage"]
        for k in KS:
            r[f"delta_Recall@{k}_vs_A2"] = r[f"Recall@{k}"]-hit_prob(a2_lo,a2_hi,k).mean()
        if name in BASELINE:
            verify_prior(old,ctx,name,mapped.label_id,lo,hi,z[tests])
        if name in (*BASELINE,*STAGES):
            assert all(r[f"Recall@{k}"]<=r["stage_1_ceiling_mapped"]+1e-12 for k in KS)
            comparison.append(r)
        if name in ABLATED:
            ar = dict(r,row_kind="feature_ablation",GO_exposure="all",
                      target_GO_mask_columns_dropped=mask[-1] if name in MASKED else 0,
                      target_GO_mask_root_ids=mask[-2] if name in MASKED else "",
                      stratum_positive_n=len(tests),
                      knowledge_isolated=False)
            for k in KS:
                ar[f"delta_Recall@{k}_vs_GO_Domain"] = r[f"Recall@{k}"]-hit_prob(g0_lo,g0_hi,k).mean()
            ablation.append(ar)
        if name in (*ABLATED,"A2",*STAGES):
            ablation.extend(ablation_strata(ctx,name,flags,lo,hi,rr))
        for x in test.itertuples(index=False):
            i = orig_map.get(x.label_id,-1)
            present = i>=0
            r0,r1 = (lo[i],hi[i]) if present else (np.nan,np.nan)
            scored = np.isfinite(r0)
            mid = (r0+r1)/2
            a2mid = (a2_lo[i]+a2_hi[i])/2 if present else np.nan
            zrow = dict(ctx,method=name,label_id=x.label_id,gene_id_original=x.original_gene_id,gene_id_v5=x.gene_id_v5,
                        gene_symbol=d.labels.at[x.label_id,"gene_symbol"],mapped_test=present,scored=bool(scored),
                        stage_1_shortlisted=bool(scored) if name in STAGES and present else None,
                        direct_target_GO_historical=bool(flags[i]) if present and flags is not None else None,
                        target_GO_present_in_raw_feature_columns=bool(impacted[i]) if present and flags is not None else None,
                        final_score=z[tests[i]] if present else np.nan,rank_lo=r0,rank_hi=r1,midrank=mid,
                        original_A2_midrank=a2mid,midrank_change_vs_A2=mid-a2mid,
                        expected_reciprocal_rank=rr[i] if present else np.nan)
            for k in KS:
                zrow[f"hit_probability@{k}"] = float(hit_prob(np.array([r0]),np.array([r1]),k)[0]) if present else np.nan
                zrow[f"top{k}_status"] = ("mapping_outside_benchmark" if not present else "unranked" if not scored
                     else "yes" if r1<=k else "boundary_tie" if r0<=k else "no")
            gene.append(zrow)
    if n%25==0:
        print("COMPLETED",code,n,"candidate_count",len(cand),flush=True)
    return comparison,ablation,ceiling,gene


def run():
    print("FROZEN_CONFIG",CONFIG,flush=True)
    assert not any((OUT/f).exists() for f in FILES)
    d = FrozenData()
    prev = hash_input_files(d)
    for p,h in prev.items():
        print("INPUT_SHA256",h,p,flush=True)
    previous = legacy_rows()
    archives = {k.replace("\\","/"):v for k,v in json_read(FUSION/"audit/output_hashes.json").items()}
    mask = target_go(d)
    folds = d.manifests[d.manifests.benchmark_id.str.startswith("K2:") &
                        d.manifests.trait_id.isin(TRAITS.values())]
    assert len(folds)==200
    assert set(folds.groupby("trait_id").split_id.nunique())=={100}
    harmonic = np.r_[0.,np.cumsum(1/np.arange(1,len(d.order)+1,dtype=float))]
    keys = np.array([hashlib.sha256((PICK_SALT+"/"+g).encode()).hexdigest() for g in d.order])
    assert len(set(keys))==len(keys)
    comparison,ablation,candidate,genes = [],[],[],[]
    for m in folds.sort_values(["split_id","trait_id"]).itertuples(index=False):
        c,a,p,g = stage_fold(d,m,archives,previous,mask,harmonic,keys)
        comparison.extend(c)
        ablation.extend(a)
        candidate.extend(p)
        genes.extend(g)
    assert len(comparison)==1600 and len(candidate)==5200
    summary_keys = ["trait_id","method"]
    measures = ["actual_ranked_candidate_count","unranked_candidate_fraction","scored_test_positive",
                "positive_score_coverage","stage_1_ceiling_mapped","MRR"]
    measures.extend(y for k in KS for y in (f"Recall@{k}",f"raw_denominator_Recall@{k}",f"delta_Recall@{k}_vs_A2"))
    fc,sc = summary_and_folds(comparison,summary_keys,measures)
    add_distinct(sc,genes,summary_keys)
    robust = defaultdict(set)
    for r in sc:
        if r["method"] in STAGES and all(r[f"delta_Recall@{k}_vs_A2"]>1e-12 and
                r[f"delta_Recall@{k}_vs_A2_win"]>r[f"delta_Recall@{k}_vs_A2_loss"] for k in (50,100)):
            robust[r["method"]].add(r["trait_id"])
    for r in sc:
        r["stable_win_both_traits"] = bool(robust[r["method"]]==set(TRAITS.values())) if r["method"] in STAGES else None
        r["stability_rule"]=STABILITY
        r["scope"]=SCOPE
    fa,sa = summary_and_folds(ablation,["trait_id","method","row_kind","GO_exposure"],
                             ["MRR","positive_score_coverage","stratum_positive_n",*[f"Recall@{k}" for k in KS]])
    ablation_wide = [dict(x,row_type="fold") for x in fa.to_dict("records")]
    for row in sa:
        row["scope"]=SCOPE
        row["knowledge_isolated"]=False
        row["mask_policy_note"]="masked kernel GO only: freeze IDF of retained terms; re-normalize surviving rows; Domain/A2 current inputs unchanged"
        if row["row_kind"]=="feature_ablation":
            baseline = next(other for other in sa if other["trait_id"]==row["trait_id"] and
                            other["method"]=="GO+Domain" and other["row_kind"]=="feature_ablation")
            for k in KS:
                row[f"delta_Recall@{k}_vs_GO_Domain"]=row[f"Recall@{k}"]-baseline[f"Recall@{k}"]
    fp,sp = summary_and_folds(candidate,["trait_id","row_kind","source","requested_candidate_count"],
        ["actual_candidate_count","not_shortlisted_fraction","score_abstention_fraction","recall_ceiling_mapped",
         "recall_ceiling_original","ceiling_hit_count","boundary_tie_size","boundary_tie_slots","ceiling_eligible_tie_lower",
         "ceiling_eligible_tie_upper","tie_expected_recall","complementary_hit_count","intersection_candidate_count",
         "intersection_hit_count","left_only_positive_count","right_only_positive_count","extra_hits_vs_best_member"])
    for z in sp:
        q = fp[(fp.trait_id.eq(z["trait_id"]))&(fp.source.eq(z["source"]))&
               (fp.row_kind.eq(z["row_kind"]))&(fp.requested_candidate_count.eq(z["requested_candidate_count"]))]
        z["actual_candidate_count_min"]=int(q.actual_candidate_count.min())
        z["actual_candidate_count_max"]=int(q.actual_candidate_count.max())
        z["distinct_hits"]=len({g for value in q.hit_gene_ids for g in value.split("|") if g})
        unique=q.get("complementary_hit_gene_ids",pd.Series("",index=q.index)).fillna("")
        z["distinct_unique_to_single_route"]=len({g for value in unique for g in value.split("|") if g}) if z["row_kind"]=="single_route" else np.nan
        z["scope"]=SCOPE
    sets = d.manifests[d.manifests.benchmark_id.str.startswith("S:")]
    assert len(sets)==32
    not_run = [dict(row_type="not_executable",trait_id=t,method="two_stage_source_grouped",grouped_available_folds=int(n),
                    reason="archive has positive-only summaries and grouped INM/N2 ranks; no legal full-candidate A2 or GO+Domain scores; A2 cards/GO not target-isolated")
               for t,n in sets.groupby("trait_id").size().items() if t in TRAITS.values()]
    not_run.append(dict(row_type="not_executable",trait_id="all_7_traits",method="two_stage_source_grouped",grouped_available_folds=32,
                        reason="only kernel and TBN are in scope; no full-candidate legal grouped stage1/A2 scores; no rebuild"))
    not_mask = dict(row_type="not_executable",trait_id=TRAITS["TBN"],method="target_GO_mask",
                    reason="no exact TBN GO target roots in frozen ontology audit; broad inflorescence terms retained as indirect")
    assert prev=={p:sha(p) for p in prev}
    print("UNCHANGED_HISTORICAL_INPUTS",len(prev),flush=True)
    assert len(genes)==(17*12+11*10)*100
    assert not pd.DataFrame(genes).duplicated(["trait_id","split_id","method","label_id"]).any()
    write_file(FILES[0],sc+fc.assign(row_type="fold").to_dict("records")+not_run)
    write_file(FILES[1],sa+ablation_wide+[not_mask])
    write_file(FILES[2],sp+fp.assign(row_type="fold").to_dict("records"))
    write_file(FILES[3],genes)
    print("STABILITY",dict(robust),flush=True)


if __name__=="__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    run()

