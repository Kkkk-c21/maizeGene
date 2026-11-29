"""Evaluate a future externally curated, separately locked positive cohort once."""
import argparse
from datetime import datetime,timezone
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import re

import joblib
import numpy as np
import pandas as pd
from scipy import sparse

from build_features import ROOT,EXPERIMENTS,V1,digest,read_json,require,save_json,load_config
from evaluate_models import bootstrap_macro,rank_indices


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--custodian-receipt",required=True,type=Path)
    parser.add_argument("--labels",required=True,type=Path)
    parser.add_argument("--confirm-independent-custodian",required=True,choices=["YES"])
    args=parser.parse_args()
    receipt=read_json(args.custodian_receipt)
    required=("custodian_identity","custodian_contact","cohort_version","label_sha256","prediction_freeze_sha256")
    require(all(receipt.get(k) for k in required),"Incomplete custodian receipt")
    require(receipt.get("externally_held_and_not_previously_used") is True and
            receipt.get("labels_curated_without_predictions") is True and
            receipt.get("source_material_and_family_independence_verified") is True,
            "Custodian did not attest source, material and family independence")
    require(not any(x.resolve().is_relative_to(EXPERIMENTS.resolve())
                    for x in (args.labels,args.custodian_receipt)),"Custody files must be external to the model project")
    require(args.labels.suffix.lower()==".csv" and re.fullmatch(r"[a-f0-9]{64}",receipt["label_sha256"]),
            "Expected an externally held CSV and a registered SHA256")
    freeze_path=ROOT/"freeze/prediction_freeze.json"
    require(digest(freeze_path)==receipt["prediction_freeze_sha256"],"Prediction freeze differs from receipt")
    freeze=read_json(freeze_path)
    require(all(digest(ROOT/name)==value for name,value in freeze["files_sha256"].items()),
            "Frozen asset has changed")
    historic=set()
    for role in ("train","validation","test"):
        historic.update(pd.read_csv(V1/f"splits/{role}_gene_ids.csv").gene_id)
    pilot=pd.read_csv(EXPERIMENTS/"external_goa_pilot/independent_test_eligibility.csv",
                      usecols=["gene_id","eligible"])
    historic.update(pilot.loc[pilot.eligible,"gene_id"])
    cfg,_=load_config()
    out=ROOT/"external_evaluation"
    out.mkdir(exist_ok=True)
    with (out/"one_shot_claim.json").open("x",encoding="utf-8") as stream:
        json.dump(dict(claimed_utc=datetime.now(timezone.utc).isoformat(),cohort=receipt["cohort_version"],
                       label_sha256=receipt["label_sha256"]),stream)
    # A claim exists before the only read of the registered external label file.
    content=args.labels.read_bytes()
    require(sha256(content).hexdigest()==receipt["label_sha256"],"External label hash differs")
    records=list(csv.DictReader(io.StringIO(content.decode("utf-8-sig"))))
    data=pd.DataFrame(records)
    require({"gene_id","GO_id","namespace","PMID","evidence_code","family_group","independence_status"}<=set(data),
            "Missing label/provenance fields")
    require(len(data)>0 and not (set(data.gene_id)&historic) and
            data.independence_status.eq("STRICT_INDEPENDENT_VERIFIED").all() and
            data.PMID.str.fullmatch(r"PMID:[1-9][0-9]*").all() and data.family_group.ne("").all() and
            data.evidence_code.isin({"EXP","IDA","IMP","IPI","IGI","IEP","HTP","HDA","HMP","HGI","HEP"}).all() and
            data.namespace.isin(cfg["branches"]).all(),
            "Cohort has ineligible records")
    data=data.drop_duplicates(["gene_id","GO_id","namespace"])
    states=pd.read_parquet(ROOT/"predictions/genome_branch_status.parquet")
    genes=states[states.namespace.eq(cfg["branches"][0])].gene_id.tolist()
    rowidx={g:i for i,g in enumerate(genes)}
    require(set(data.gene_id)<=set(rowidx),"Unknown gene in cohort")
    rows=[]
    for branch in cfg["branches"]:
        gold=data[data.namespace.eq(branch)]
        if gold.empty:
            continue
        model=joblib.load(ROOT/f"models/multimodal/{branch}.joblib")
        matrix=sparse.load_npz(ROOT/f"predictions/{branch}_fusion_scores.npz").tocsr()
        terms={t:i for i,t in enumerate(model["terms"])}
        require(set(gold.GO_id)<=set(terms),"Term outside frozen vocabulary")
        by_group=states[states.namespace.eq(branch)].coverage_group.to_numpy()
        scorable=np.diff(matrix.indptr)>0
        for direction,ks in (("Gene_to_GO",cfg["gene_k"]),("GO_to_Gene_each_coverage_group",cfg["go_k"])):
            observations=[]
            if direction=="Gene_to_GO":
                for gene,part in gold.groupby("gene_id"):
                    i=rowidx[gene]
                    lo,hi=matrix.indptr[i:i+2]
                    ix=rank_indices(matrix.indices[lo:hi],matrix.data[lo:hi])
                    pos={terms[t] for t in part.GO_id}
                    require(part.family_group.nunique()==1,"Inconsistent family-group ID")
                    observations.append((part.family_group.iloc[0],len(pos),[r for r,j in enumerate(ix,1) if j in pos]))
            else:
                transposed=matrix.tocsc()
                for term,part in gold.groupby("GO_id"):
                    j=terms[term]
                    lo,hi=transposed.indptr[j:j+2]
                    ix=transposed.indices[lo:hi]
                    values=transposed.data[lo:hi]
                    pos={rowidx[g] for g in part.gene_id}
                    ranks=[]
                    for group in sorted(set(by_group[ix])):
                        mask=by_group[ix]==group
                        order=rank_indices(ix[mask],values[mask])
                        ranks.extend(r for r,i in enumerate(order,1) if i in pos)
                    observations.append((term,len(pos),ranks))
            for k in ks:
                stats=pd.DataFrame([(group,n,sum(r<=k for r in found)) for group,n,found in observations],
                                   columns=["cluster","positive_pairs","hits"])
                stats["recall"]=stats.hits/stats.positive_pairs
                low,high=bootstrap_macro(stats,cfg["seed"],cfg["bootstrap_repeats"])
                rows.append(dict(branch=branch,direction=direction,k=k,positives=int(stats.positive_pairs.sum()),
                                 macro_recall=float(stats.recall.mean()),micro_recall=stats.hits.sum()/stats.positive_pairs.sum(),
                                 macro_ci95_low=low,macro_ci95_high=high,
                                 scorable_cohort_genes=int(sum(scorable[rowidx[g]] for g in set(gold.gene_id))),
                                 cohort_genes=int(gold.gene_id.nunique())))
    pd.DataFrame(rows).to_csv(out/"metrics.csv",index=False,mode="x")
    save_json(out/"receipt.json",dict(cohort=receipt["cohort_version"],evaluation="consumed_once",
                                      metrics_sha256=digest(out/"metrics.csv")))
    print("Consumed registered external labels once.",flush=True)


if __name__=="__main__":
    main()

