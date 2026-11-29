"""Derive descriptive diagnostics from the existing v1.2 outputs."""
from collections import Counter
import json
import pandas as pd

from build_features import ROOT,load_config,save_json


def main():
    cfg,_=load_config()
    base=ROOT/"predictions"
    stats=pd.read_parquet(base/"genome_branch_status.parquet")
    records=[]
    for branch in cfg["branches"]:
        data=pd.read_parquet(base/f"{branch}_gene_to_go_top20.parquet")
        records.append(data[data.snapshot_unannotated])
    unknown=pd.concat(records,ignore_index=True)
    unknown.to_parquet(base/"unannotated_gene_candidates.parquet",index=False)
    subset=stats[stats.snapshot_unannotated]
    flags=subset.groupby("gene_id").agg(scored_branches=("candidate_terms",lambda s:s.gt(0).sum()),
        max_active_modalities=("coverage_group",lambda s:max(0 if x=="none" else x.count("+")+1 for x in s)),
        raw_input_available=("raw_coverage_group",lambda s:s.ne("none").any())).reset_index()
    flags.to_csv(base/"unannotated_gene_status.csv",index=False)
    support=unknown.support_modalities.str.count(r"\|")+1
    consensus=unknown[support.gt(1)]
    save_json(base/"unannotated_summary.json",{
        "gene_count":len(flags),"scored_genes":int(flags.scored_branches.gt(0).sum()),
        "no_input_features":int((~flags.raw_input_available).sum()),
        "has_input_but_abstains":int((flags.raw_input_available&flags.scored_branches.eq(0)).sum()),
        "maximum_active_modality_counts":{str(k):int(v) for k,v in flags.max_active_modalities.value_counts().items()},
        "ranked_pairs":len(unknown),"multimodal_consensus_pairs":len(consensus),
        "multimodal_consensus_genes":int(consensus.gene_id.nunique()),
    })
    eval_dir=ROOT/"evaluation"
    q=pd.read_parquet(eval_dir/"query_recall_counts.parquet")
    q=q[q.branch.eq("CC")&q.direction.eq("GO_to_Gene")&q.stratum.eq("each_group_topK")]
    hits=q.groupby(["scheme","model","query"])[["positives","hit0","hit1","hit2","hit3"]].sum().reset_index()
    for i,k in enumerate(cfg["go_k"]):
        hits[f"recall_at_{k}"]=hits[f"hit{i}"]/hits.positives
    hits.rename(columns={"query":"GO_id"}).to_csv(eval_dir/"cc_per_term_metrics.csv",index=False)
    freq=pd.read_csv(eval_dir/"fold_vocabulary.csv")
    freq=freq[freq.branch.eq("CC")].groupby(["scheme","fold"]).train_positive_genes.agg(
        ["size","sum","min","median","max"]).reset_index()
    freq.to_csv(eval_dir/"cc_training_frequency_distribution.csv",index=False)
    print("Unknown diagnostics and CC per-term metrics generated.",flush=True)


if __name__=="__main__":
    main()

