
"""Score the frozen trait request, or query a published run."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
from scipy.sparse import csr_matrix

from common import (PLAN, PRED, CHECKSUM, MODALITIES, BASELINES, rows, write_rows,
                    read_json, verified_lock, sha, check, bar)

def sparse_features(feature_sets):
    ids, ind, ptr = {}, [], [0]
    for features in feature_sets:
        for feature in set(features):
            ind.append(ids.setdefault(feature,len(ids)))
        ptr.append(len(ind))
    return csr_matrix((np.ones(len(ind),dtype=np.float64),ind,ptr),shape=(len(feature_sets),len(ids)))

def jaccard(feature_sets, train):
    x = sparse_features(feature_sets)
    intersection = (x @ x[train].T).toarray()
    count = x.getnnz(axis=1)
    both = (count[:,None]>0)&(count[train][None,:]>0)
    union = count[:,None] + count[train][None,:] - intersection
    return np.divide(intersection,union,out=np.zeros_like(intersection),where=union>0), both

def ortholog_scores(matrix, taxa, train):
    n = len(matrix["gene_id"])
    scores, valid = np.zeros((n,len(train))), np.zeros((n,len(train)),dtype=np.uint8)
    for taxon in taxa:
        prefix = "ortholog_"+taxon+"_"
        names = ("count","one2one","one2many","many2many","identity_mean","identity_max","identity_sd")
        data = np.asarray([matrix[prefix+x] for x in names],dtype=np.float64).T
        present = (data[:,0]>0) & np.isfinite(data).all(axis=1)
        data[~present]=0
        data[:,:4]=np.log1p(data[:,:4])/np.log(101)
        data[:,4:]/=100
        norms = np.linalg.norm(data,axis=1)
        unit = np.divide(data,norms[:,None],out=np.zeros_like(data),where=norms[:,None]>0)
        shared = present[:,None]&present[train][None,:]
        scores += np.clip(unit @ unit[train].T,0,1)*shared
        valid += shared
    return np.divide(scores,valid,out=np.zeros_like(scores),where=valid>0), valid>0

def top_neighbors(sim, comparable, train, genes, k):
    comparable[train,np.arange(len(train))]=False
    sortable=np.where(comparable,sim,-1)
    order=np.argsort(-sortable,axis=1,kind="stable")[:,:k]
    val=np.take_along_axis(sortable,order,axis=1)
    valid=val>=0
    counts=valid.sum(axis=1)
    score=np.divide(np.maximum(val,0).sum(axis=1),counts,out=np.full(len(genes),np.nan),where=counts>0)
    support=["|".join(f"{genes[train[j]]}:{v:.8f}" for j,v in zip(ix,vs) if v>0)
             for ix,vs in zip(order,val)]
    return score,support,counts,comparable.sum(axis=1)

def rank_values(scores,genes,mask=None):
    order=[i for i,x in enumerate(scores) if np.isfinite(x) and (mask is None or mask[i])]
    order.sort(key=lambda i:(-scores[i],genes[i]))
    rank=np.zeros(len(genes),dtype=np.int64)
    lo=np.zeros_like(rank)
    hi=np.zeros_like(rank)
    a=0
    while a<len(order):
        b=a+1
        while b<len(order) and scores[order[b]]==scores[order[a]]:
            b+=1
        ix=order[a:b]
        rank[ix]=np.arange(a+1,b+1)
        lo[ix]=a+1
        hi[ix]=b
        a=b
    return rank,lo,hi

def format_value(x, decimals):
    return f"{x:.{decimals}f}" if np.isfinite(x) else ""

def freeze(run):
    lock=verified_lock(run)
    request=read_json(run/PLAN)
    config=request["config"]
    p=Path(request["feature_matrix"]["path"])
    check(p,request["feature_matrix"]["sha256"])
    if any((run/f).exists() for f in (PRED,CHECKSUM,"height_feature_coverage.csv")):
        raise FileExistsError("Frozen run already has predictions")
    f=pq.read_table(p).to_pydict()
    genes=f["gene_id"]
    idx={g:i for i,g in enumerate(genes)}
    train=np.array([idx[g] for g in request["train_gene_ids"]])
    if not len(train):
        raise ValueError("Empty training seeds")
    domain,domain_valid=jaccard(f["domains"],train)
    pan,pan_valid=jaccard(f["pan_groups"],train)
    totals=np.array(f["pan_member_models"],dtype=float)
    larger=np.maximum(totals[:,None],totals[train][None,:])
    smaller=np.minimum(totals[:,None],totals[train][None,:])
    pan=(pan + np.divide(smaller,larger,out=np.zeros_like(pan),where=larger>0))/2
    taxa=sorted(k.split("_")[1] for k in f if k.startswith("ortholog_") and k.endswith("_count"))
    ortho,ortho_valid=ortholog_scores(f,taxa,train)
    k=config["k_neighbors"]
    parts={m:top_neighbors(s,valid,train,genes,k) for m,s,valid in
           (("domain",domain,domain_valid),("ortholog",ortho,ortho_valid),("pan",pan,pan_valid))}
    stack=np.array([parts[m][0] for m in MODALITIES])
    weights=np.array([config["weights"][m] for m in MODALITIES])[:,None]
    available=np.isfinite(stack)
    denominators=(available*weights).sum(axis=0)
    fusion=np.divide((np.nan_to_num(stack,nan=0)*weights).sum(axis=0),denominators,
                     out=np.full(len(genes),np.nan),where=available.sum(axis=0)>=config["min_modalities"])
    d=config["tie_score_decimal_places"]
    # Integer hash prefix is represented exactly as a float for stable, label-free random scores.
    random=np.array([int(hashlib.sha256(f"{config['random_seed']}|{g}".encode()).hexdigest()[:13],16)
                     for g in genes],dtype=np.float64)
    scores={m:np.round(parts[m][0],d) for m in MODALITIES}
    scores.update(fusion=np.round(fusion,d),random=random)
    ranks={m:rank_values(scores[m],genes) for m in BASELINES}
    train_ids=set(request["train_gene_ids"])
    def coverage(i,g):
        return {"gene_id":g,"trait_id":config["trait_id"],
                "has_domain":f["has_domain"][i],"has_ortholog":f["has_ortholog"][i],"has_pan":f["has_pan"][i],
                "scored_modalities":bar(m for m in MODALITIES if np.isfinite(scores[m][i])),
                "domain_signatures":bar(f["domains"][i]),"pan_group_ids":bar(f["pan_groups"][i]),
                "pan_member_models":f["pan_member_models"][i],
                **{k:f[k][i] for k in f if k.startswith("ortholog_")},
                **{m+"_comparable_seed_count":int(parts[m][3][i]) for m in MODALITIES}}
    write_rows(run/"height_feature_coverage.csv",(coverage(i,g) for i,g in enumerate(genes)))
    def result(i,g):
        contributors = bar(seed.split(":")[0] for m in MODALITIES for seed in parts[m][1][i].split("|") if seed)
        avail = bar(m for m in MODALITIES if np.isfinite(scores[m][i]))
        return {
            "gene_id":g, "trait_id":config["trait_id"], "rank":int(ranks["fusion"][0][i]) or "",
            **{m+"_score":format_value(scores[m][i],0 if m=="random" else d) for m in BASELINES},
            **{m+"_rank":int(ranks[m][0][i]) or "" for m in BASELINES},
            "fusion_tie_first_rank":int(ranks["fusion"][1][i]) or "",
            "fusion_tie_last_rank":int(ranks["fusion"][2][i]) or "",
            **{m+"_supporting_seeds":parts[m][1][i] for m in MODALITIES},
            **{m+"_neighbors_used":int(parts[m][2][i]) for m in MODALITIES},
            "supporting_seed_genes":contributors,"feature_coverage":avail,
            "prediction_status":"scored" if avail else "abstained_no_comparable_features",
            "training_seed_self_excluded":g in train_ids,
            "feature_source":"feature_matrix in height_input_manifest.json; exact values in height_feature_coverage.csv",
        }
    write_rows(run/PRED,(result(i,g) for i,g in enumerate(genes)))
    receipt={"prediction_sha256":sha(run/PRED),"test_lock_sha256":sha(run/"final_test_lock.json"),
             "feature_coverage_sha256":sha(run/"height_feature_coverage.csv"),"prediction_rows":len(genes)}
    with (run/CHECKSUM).open("x",encoding="ascii",newline="\n") as f:
        f.write(f"{receipt['prediction_sha256']}  {PRED}\n")
        f.write(f"{receipt['test_lock_sha256']}  final_test_lock.json\n")
        f.write(f"{receipt['feature_coverage_sha256']}  height_feature_coverage.csv\n")
    print(json.dumps(receipt,indent=2))

def query(args):
    run=args.run.resolve()
    manifest=read_json(run/"height_input_manifest.json")
    config=manifest["model_config"]
    predictions=run/"height_predictions_all_genes.csv"
    if args.mode=="trait":
        if args.trait.casefold() not in {s.casefold() for s in config["trait_aliases"]}:
            raise SystemExit("Trait not modeled in this run. Available: "+config["trait_name"])
        file=run/"height_novel_candidates.csv" if args.novel else predictions
        import itertools
        for r in itertools.islice(rows(file),args.top):
            print(json.dumps({k:r[k] for k in ("gene_id","rank","trait_id","fusion_score","feature_coverage","evidence_status","prediction_status","supporting_seed_genes")},ensure_ascii=False))
        return
    alias_info=manifest["inputs"]["feature_aliases"]
    path=Path(alias_info["path"])
    check(path,alias_info["sha256"])
    aliases=pq.read_table(path).to_pydict()
    key=args.gene.casefold()
    matches={g for a,g in zip(aliases["alias"],aliases["gene_id"]) if a.casefold()==key}
    for row in rows(predictions):
        if row["gene_id"].casefold()==key:
            matches={row["gene_id"]}
            break
    if len(matches)!=1:
        raise SystemExit("Gene unknown or ambiguous: "+", ".join(sorted(matches)))
    result=next(r for r in rows(predictions) if r["gene_id"] in matches)
    print(json.dumps(result,ensure_ascii=False,indent=2))
    if args.evidence:
        fields=next(r for r in rows(run/"height_feature_coverage.csv") if r["gene_id"] in matches)
        print(json.dumps(fields,ensure_ascii=False,indent=2))
        support=set(result["supporting_seed_genes"].split("|"))
        for r in rows(run/"height_trait_evidence.csv"):
            if r["gene_id"] in matches or (r["gene_id"] in support and r["notes"]=="weak_GWAS_seed_candidate"):
                print(json.dumps(r,ensure_ascii=False))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="mode",required=True)
    freeze_cli=sub.add_parser("freeze")
    for command in (freeze_cli, t:=sub.add_parser("trait"),g:=sub.add_parser("gene")):
        command.add_argument("--run",type=Path,required=True)
    t.add_argument("trait")
    t.add_argument("--top",type=int,default=20)
    t.add_argument("--novel",action="store_true")
    g.add_argument("gene")
    g.add_argument("--evidence",action="store_true")
    args=parser.parse_args()
    if args.mode=="freeze":
        freeze(args.run.resolve())
    else:
        query(args)

if __name__=="__main__":
    main()
