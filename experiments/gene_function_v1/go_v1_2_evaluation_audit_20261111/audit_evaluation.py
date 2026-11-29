"""Reaggregate frozen counts and audit held-out feature overlap without fitting models."""
from collections import defaultdict
from hashlib import file_digest, sha256
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

PROJECT=Path("D:/cyq/maizeGene")
BASE=PROJECT/"experiments/gene_function_v1/go_v1_2"
OUT=Path(__file__).resolve().parent
GROUPS={"none","Domain","Ortholog","Pan","Domain+Ortholog","Domain+Pan","Ortholog+Pan","Domain+Ortholog+Pan"}
KS=(10,20,50,100)


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream,"sha256").hexdigest()


def rank_baselines(bundle, part, seed, term):
    ids=part["indices"]
    n=len(ids)
    token=sha256(f"{seed}/global/joint/{part['fold']}/{part['branch']}/{term}".encode()).digest()
    order=np.random.default_rng(int.from_bytes(token[:8],"little")).permutation(n)
    counts=np.diff(bundle["matrices"]["domain"].indptr)[ids]
    return {"random":order,"known_GO_count_train_only":order,
            "domain_count":order[np.argsort(-counts[order],kind="stable")]}


def summary(frame, seed=20261111):
    results=[]
    for keys, group in frame.groupby(["branch","method","k"],sort=True):
        terms=group.groupby("term")[["hits","positive_pairs"]].sum()
        recalls=(terms.hits/terms.positive_pairs).to_numpy()
        draws=np.random.default_rng(seed).integers(len(terms),size=(400,len(terms)))
        lo,hi=np.quantile(recalls[draws].mean(axis=1),[.025,.975])
        results.append(dict(zip(("branch","method","k"),keys),terms=len(terms),
                            positive_pairs=int(terms.positive_pairs.sum()),hits=int(terms.hits.sum()),
                            macro_recall=float(recalls.mean()),micro_recall=terms.hits.sum()/terms.positive_pairs.sum(),
                            macro_ci95_low=lo,macro_ci95_high=hi))
    return pd.DataFrame(results)


def check_overlap(matrix, queries, references, self_exclude=False):
    sub=(matrix[queries]@matrix[references].T).tocsr()
    if self_exclude:
        coo=sub.tocoo()
        keep=queries[coo.row]!=references[coo.col]
        from scipy import sparse
        sub=sparse.csr_matrix((coo.data[keep],(coo.row[keep],coo.col[keep])),shape=sub.shape)
    return np.diff(sub.indptr)>0


def main():
    frozen=json.loads((BASE/"freeze/prediction_freeze.json").read_text(encoding="utf-8"))
    assert all(digest(BASE/key)==value for key,value in frozen["files_sha256"].items())
    metrics=pd.read_csv(BASE/"evaluation/metrics.csv")
    cov=pd.read_csv(BASE/"evaluation/coverage.csv")
    query=pd.read_parquet(BASE/"evaluation/query_recall_counts.parquet")
    data=query[query.direction.eq("GO_to_Gene")]
    cfg=json.loads((BASE/"config/model_config.json").read_text(encoding="utf-8"))
    bundle=joblib.load(BASE/"audit/feature_bundle.joblib")
    genome_index={gene:i for i,gene in enumerate(bundle["genes"])}
    assert set(data.stratum)-{"each_group_topK"}<=GROUPS
    cols=["scheme","fold","branch","query"]
    eligible=data[data.model.eq("random") & data.stratum.isin(GROUPS)][cols+["stratum","positives"]]
    counts=cov[cov.method.eq("fusion")].rename(columns={"coverage_group":"stratum"})
    eligible=eligible.merge(counts[cols[:3]+["stratum","candidate_genes"]],on=cols[:3]+["stratum"],validate="many_to_one")
    assert eligible.candidate_genes.gt(0).all()
    for k in KS:
        eligible[f"slots_at_{k}"]=eligible.candidate_genes.clip(upper=k)
    roll=eligible.groupby(cols,as_index=False).agg(
        groups_with_known_positives=("stratum","size"),
        searched_pool_size=("candidate_genes","sum"),
        **{f"baseline_slots_at_{k}":(f"slots_at_{k}","sum") for k in KS})
    fold_pool=counts.groupby(cols[:3]).candidate_genes.sum().rename("total_fold_candidate_pool")
    roll=roll.merge(fold_pool,on=cols[:3],validate="many_to_one")
    roll.to_csv(OUT/"original_budget_by_term_fold.csv",index=False)
    scored_bounds=[]
    for method,coverage in cov.groupby("method"):
        merge=eligible.merge(coverage[cols[:3]+["coverage_group","scored_genes"]].rename(
            columns={"coverage_group":"stratum"}),on=cols[:3]+["stratum"],validate="many_to_one")
        merge["upper_bound_at_50"]=merge.scored_genes.clip(upper=50)
        upper=merge.groupby(cols).upper_bound_at_50.sum()
        scored_bounds.extend({"scheme":s,"branch":b,"method":method,"maximum_candidate_count_upper_bound":int(n)}
             for (s,b),n in upper.groupby(level=["scheme","branch"]).max().items())
    pd.DataFrame(scored_bounds).to_csv(OUT/"original_model_top50_upper_bounds.csv",index=False)
    metrics[metrics.direction.eq("GO_to_Gene") & metrics.stratum.isin(GROUPS)].to_csv(
        OUT/"coverage_group_metrics.csv",index=False)

    # Joint held-out positive scores exist in only one coverage group. This
    # makes stored per-term hit counts exactly recoverable for a fold-wide list.
    assert cov[(cov.scheme=="joint") & cov.method.isin(["domain","fusion"]) &
               cov.coverage_group.ne("Domain")].scored_genes.eq(0).all()
    assert cov[(cov.scheme=="joint") & cov.method.isin(["rice","wheat","ortholog","pan"])].scored_genes.eq(0).all()
    joint=data[(data.scheme=="joint") & data.stratum.eq("each_group_topK")]
    labels=bundle["labels"]
    measured=[]
    for (fold,branch,term), sub in joint.groupby(["fold","branch","query"]):
        ids=np.array(sorted(i for i,f in bundle["assignments"]["joint"].items() if f==fold))
        positions={i:j for j,i in enumerate(ids)}
        positives={positions[i] for i in labels[(labels.namespace==branch) & (labels.GO_id==term)].row if i in positions}
        assert sub.positives.eq(len(positives)).all()
        for method,order in rank_baselines(bundle,dict(indices=ids,fold=fold,branch=branch),cfg["seed"],term).items():
            for k in KS:
                measured.append((branch,term,method,k,len(positives),len(positives&set(order[:k]))))
        for row in sub[~sub.model.isin(["random","domain_count","known_GO_count_train_only"])].itertuples(index=False):
            for j,k in enumerate(KS):
                measured.append((branch,term,row.model,k,len(positives),int(getattr(row,f"hit{j}"))))
    frame=pd.DataFrame(measured,columns=["branch","term","method","k","positive_pairs","hits"])
    result=summary(frame)
    result.insert(0,"scope","joint_foldwide_single_topK_abstentions_unranked")
    result.to_csv(OUT/"joint_foldwide_single_topk.csv",index=False)
    pd.DataFrame([{"scope":"genomewide_44303","fusion":"NOT_EVALUABLE","reason":"no calibrated cross-group order or independent genome-wide test"},
                  {"scope":"other_development_folds_multi_group","fusion":"NOT_EVALUABLE","reason":"no calibrated cross-group order and no saved per-pair OOF scores"},
                  {"scope":"joint_each_fold","fusion":"EVALUABLE_WITH_ABSTENTIONS","reason":"only one positively ranked group per branch and fold"}]).to_csv(
                      OUT/"global_ranking_status.csv",index=False)

    raw_orth=pd.read_csv(PROJECT/"data/maizegdb/supplementary/ortholog/edges_gene_ortholog.csv",
                        usecols=["start_id","evidence_id"])
    raw_coverage={k:set(raw_orth.loc[raw_orth.evidence_id.str.contains(k),"start_id"].map(genome_index).dropna())
                  for k in ("rice","wheat")}
    audit=[]
    for scheme,assignment in bundle["assignments"].items():
        for fold in sorted(set(assignment.values())):
            train=np.array(sorted(i for i,f in assignment.items() if f!=fold))
            ids=np.array(sorted(i for i,f in assignment.items() if f==fold))
            matrices=bundle["matrices"]
            any_train={k:check_overlap(m,ids,train) for k,m in matrices.items()}
            for branch in cfg["branches"]:
                refs=np.array(sorted(labels[(labels.namespace==branch)&labels.row.isin(train)].row.unique()))
                held_pos=labels[(labels.namespace==branch)&labels.row.isin(ids)].row.unique()
                branch_any={}
                for mode,m in matrices.items():
                    after=np.diff(m.indptr)[ids]>0
                    before=np.isin(ids,list(raw_coverage[mode])) if mode in raw_coverage else after
                    shared=check_overlap(m,ids,refs)
                    branch_any[mode]=shared
                    has_calibration=check_overlap(m,train,refs,self_exclude=True).any()
                    scored=int(cov[(cov.scheme==scheme)&(cov.fold==fold)&(cov.branch==branch)&(cov.method==mode)].scored_genes.sum())
                    assert int(shared.sum())==scored
                    audit.append(dict(scheme=scheme,fold=fold,branch=branch,mode=mode,heldout_genes=len(ids),
                        has_raw_feature=int(before.sum()),passes_feature_gate=int(after.sum()),
                        shares_feature_with_any_training_gene=int(any_train[mode].sum()),
                        shares_feature_with_branch_positive_training_gene=int(shared.sum()),
                        with_raw_domain_among_heldout_branch_positive=int(np.sum(np.diff(matrices["domain"].indptr)[held_pos]>0)),
                        heldout_branch_positive_genes=len(held_pos),
                        training_positive_calibration_possible=bool(has_calibration),frozen_scored_genes=scored))
                observed=cov[(cov.scheme==scheme)&(cov.fold==fold)&(cov.branch==branch)&(cov.method=="ortholog")].scored_genes.sum()
                assert int((branch_any["rice"]|branch_any["wheat"]).sum())==observed
    pd.DataFrame(audit).to_csv(OUT/"training_neighbor_diagnostics.csv",index=False)
    print("All frozen hashes, same-denominator folds and sparse neighbor checks verified.")


if __name__=="__main__":
    main()

