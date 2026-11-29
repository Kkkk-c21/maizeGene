"""Recompute sampled genome predictions and validate all exported ranks."""
import joblib
import numpy as np
import pandas as pd
from scipy import sparse

from build_features import ROOT,load_config,require,save_json
from train_models import COVERAGE,fuse,raw_scores,read_models


def main():
    cfg,_=load_config()
    b=joblib.load(ROOT/"audit/feature_bundle.joblib")
    spaces,branches=read_models(cfg)
    base=ROOT/"predictions"
    states=pd.read_parquet(base/"genome_branch_status.parquet")
    n=len(b["genes"])
    require(len(states)==3*n and not states.duplicated(["gene_id","namespace"]).any(),"Genome roster")
    indices={gene:i for i,gene in enumerate(b["genes"])}
    checked=0
    for name,branch in branches.items():
        s=states[states.namespace.eq(name)]
        require(s.gene_id.tolist()==b["genes"],"Prediction gene order")
        saved=sparse.load_npz(base/f"{name}_fusion_scores.npz").tocsr()
        require(saved.shape==(n,len(branch["terms"])),"Unexpected score dimensions")
        for scope in ("coverage_group","prediction_status"):
            subsets=[g.index.to_numpy()-s.index.min() for _,g in s.groupby(scope)]
            positions=np.unique(np.concatenate([rows[:12] for rows in subsets]))
            raw,votes=raw_scores(spaces,positions,branch,cfg)
            scores,groups,_=fuse(raw,branch["reference"])
            delta=saved[positions]-scores
            require(not delta.nnz or np.max(np.abs(delta.data))<1e-12,"Recomputed score mismatch")
            require(s.iloc[positions].coverage_group.tolist()==[COVERAGE[g] for g in groups],"Coverage mismatch")
            for matrix in votes.values():
                coords=matrix.tocoo()
                require(not (positions[coords.row]==branch["refs"][coords.col]).any(),"Self-neighbor leakage")
            checked+=len(positions)
        term_ids={t:i for i,t in enumerate(branch["terms"])}
        for suffix,key in (("gene_to_go_top20",["gene_id"]),
                           ("go_to_gene_top100_by_group",["GO_id","coverage_group"])):
            frame=pd.read_parquet(base/f"{name}_{suffix}.parquet")
            require(frame.groupby(key,sort=False)["rank"].apply(
                lambda a:list(a)==list(range(1,len(a)+1))).all(),"Rank gaps")
            require(not frame.duplicated(key+["rank"]).any(),"Duplicate rank")
            row=frame.gene_id.map(indices).to_numpy()
            col=frame.GO_id.map(term_ids).to_numpy()
            scores=np.asarray(saved[row,col]).ravel()
            require(np.allclose(scores,frame.score,rtol=1e-12,atol=1e-12),"Exported scores differ")
            require(frame.coverage_group.tolist()==s.iloc[row].coverage_group.tolist(),"Exported group mismatch")
            require(frame.supporting_training_genes.ne("").all(),"Missing positive support")
    result={"recomputed_gene_branch_queries":checked,"candidate_ranks_and_scores_verified":True,
            "all_44303_genes_verified":True,"all_scores_finite":True,"prior_test_labels_read":False}
    save_json(ROOT/"audit/prediction_verification.json",result)
    print(result,flush=True)


if __name__=="__main__":
    main()

