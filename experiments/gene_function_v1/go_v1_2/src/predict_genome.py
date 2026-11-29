"""Predict all canonical B73 v5 genes and preserve exact-coverage ranks."""
import json
import joblib
import numpy as np
import pandas as pd
from scipy import sparse

from build_features import ROOT, load_config, require, save_json
from evaluate_models import rank_indices
from train_models import COVERAGE, MODES, active, fuse, raw_scores, read_models

LABELS={"domain":"Domain","rice":"Ortholog","wheat":"Ortholog","pan":"Pan"}
TOP_GENE=20
TOP_TERM=100


def support(bundle, b, votes, i, selected):
    all_matches={}
    features=bundle["matrices"]
    refs=b["refs"]
    for mode,v in votes.items():
        a,z=v.indptr[i:i+2]
        ix=v.indices[a:z]
        ix=ix[np.lexsort((refs[ix],-v.data[a:z]))]
        matrix=features[mode]
        a,z=matrix.indptr[i:i+2]
        query_features=set(matrix.indices[a:z])
        for reference in ix:
            gold=b["labels"]
            a,z=gold.indptr[reference:reference+2]
            terms=selected.intersection(gold.indices[a:z])
            if not terms:
                continue
            global_ref=refs[reference]
            a,z=matrix.indptr[global_ref:global_ref+2]
            overlap=sorted(query_features.intersection(matrix.indices[a:z]))
            if not overlap:
                continue
            key=bundle["feature_keys"][mode]
            for term in terms:
                entries=all_matches.setdefault((mode,term),[])
                if len(entries)<3:
                    entries.append((bundle["genes"][global_ref],[key[j] for j in overlap[:12]]))
    return all_matches


def pair_record(bundle,b,branch,raw,groups,version,i,term,rank,score,evidence):
    sources={mode:evidence.get((mode,term),[]) for mode in MODES}
    references=sorted({r for pairs in sources.values() for r,_ in pairs})
    def tokens(*modes):
        return "|".join(sorted({s for mode in modes for _,hits in sources[mode] for s in hits}))
    return dict(gene_id=bundle["genes"][i],GO_id=b["terms"][term],
                GO_name=bundle["term_names"].get(b["terms"][term]),namespace=branch,
                rank=rank,score=float(score),coverage_group=COVERAGE[groups[i]],
                domain_score=float(raw["domain"].get(term,0)) or None,
                ortholog_score=float(raw["ortholog"].get(term,0)) or None,
                pan_score=float(raw["pan"].get(term,0)) or None,
                support_modalities="|".join(sorted({LABELS[mode] for mode in MODES if sources[mode]})),
                supporting_domains=tokens("domain"),supporting_ortholog_genes=tokens("rice","wheat"),
                supporting_pan_families=tokens("pan"),supporting_training_genes="|".join(references),
                supporting_training_by_modality=json.dumps({mode:[g for g,_ in refs] for mode,refs in sources.items()},
                                                           sort_keys=True,separators=(",",":")),
                snapshot_unannotated=bool(bundle["unknown"][i]),model_version=version)


def sparse_row(m,i):
    a,z=m.indptr[i:i+2]
    return m.indices[a:z],m.data[a:z]


def predict_branch(bundle,cfg,spaces,b,branch,out):
    queries=np.arange(len(bundle["genes"]))
    raw,votes=raw_scores(spaces,queries,b,cfg)
    score,groups,_=fuse(raw,b["reference"])
    evidence_votes={mode:v for mode,v in votes.items()
                    if len(b["reference"]["ortholog" if mode in ("rice","wheat") else mode])}
    score.sort_indices()
    require(np.isfinite(score.data).all() and (score.data>0).all() and (score.data<=1+1e-12).all(),"Invalid fusion")
    sparse.save_npz(out/f"{branch}_fusion_scores.npz",score)
    for mode,v in votes.items():
        sparse.save_npz(out/f"{branch}_{mode}_training_votes.npz",v)
    term_scores=score.tocsc()
    term_lists=[]
    selected_by_gene={}
    for j,term in enumerate(b["terms"]):
        a,z=term_scores.indptr[j:j+2]
        ids,values=term_scores.indices[a:z],term_scores.data[a:z]
        for code in COVERAGE:
            if code==0:
                continue
            mask=groups[ids]==code
            rows=rank_indices(ids[mask],values[mask])[:TOP_TERM]
            for rank,i in enumerate(rows,1):
                i=int(i)
                selected_by_gene.setdefault(i,{})[j]=(rank,None)
    gene_lists=[]
    for i in np.flatnonzero(groups):
        ix,values=sparse_row(score,i)
        ordered=rank_indices(ix,values)[:TOP_GENE]
        selected=selected_by_gene.pop(i,{})
        for rank,j in enumerate(ordered,1):
            j=int(j)
            selected[j]=(selected.get(j,(None,None))[0],rank)
        # Keep evidence trace attached to each ranked pair in both orientations.
        ev=support(bundle,b,evidence_votes,i,set(selected))
        raw_rows={m:dict(zip(*sparse_row(raw[m],i))) for m in ("domain","ortholog","pan")}
        fused_row=dict(zip(ix,values))
        for j,(term_rank,gene_rank) in selected.items():
            record=pair_record(bundle,b,branch,raw_rows,groups,cfg["version"],i,j,
                               gene_rank or term_rank,fused_row[j],ev)
            require(bool(record["supporting_training_genes"]),"Positive candidate without supporting reference")
            if gene_rank is not None:
                gene_lists.append(record)
            if term_rank is not None:
                term_lists.append({**record,"rank":term_rank})
    pd.DataFrame(gene_lists).sort_values(["gene_id","rank"]).to_parquet(
        out/f"{branch}_gene_to_go_top20.parquet",index=False)
    pd.DataFrame(term_lists).sort_values(["GO_id","coverage_group","rank"]).to_parquet(
        out/f"{branch}_go_to_gene_top100_by_group.parquet",index=False)
    raw_presence={k:active(v) for k,v in bundle["matrices"].items()}
    raw_mask=raw_presence["domain"]+2*(raw_presence["rice"]|raw_presence["wheat"])+4*raw_presence["pan"]
    raw_score_presence=active(raw["domain"])|active(raw["ortholog"])|active(raw["pan"])
    status=np.select(
        [groups==7,groups>0,raw_mask==0,raw_score_presence],
        ["candidate_full_modalities","candidate_partial_modalities","abstain_no_input_features",
         "abstain_calibration_unavailable"],
        default="abstain_no_supported_training_neighbor",
    )
    return pd.DataFrame({"gene_id":bundle["genes"],"namespace":branch,
        "coverage_group":[COVERAGE[int(code)] for code in groups],
        "raw_coverage_group":[COVERAGE[int(code)] for code in raw_mask],
        "prediction_status":status,"snapshot_unannotated":bundle["unknown"],
        "candidate_terms":np.diff(score.indptr),"model_version":cfg["version"]})


def main():
    cfg,_=load_config()
    bundle=joblib.load(ROOT/"audit/feature_bundle.joblib")
    spaces,branches=read_models(cfg)
    out=ROOT/"predictions"
    out.mkdir(exist_ok=False)
    states=[]
    for branch,b in branches.items():
        status=predict_branch(bundle,cfg,spaces,b,branch,out)
        states.append(status)
        print(branch,"scored",int(status.candidate_terms.gt(0).sum()),flush=True)
    status=pd.concat(states,ignore_index=True)
    status.to_parquet(out/"genome_branch_status.parquet",index=False)
    summaries=[]
    for scope,subset in (("all",status),("snapshot_unannotated",status[status.snapshot_unannotated])):
        for (branch,group,state),grouped in subset.groupby(["namespace","coverage_group","prediction_status"]):
            summaries.append((scope,branch,group,state,len(grouped)))
    pd.DataFrame(summaries,columns=["scope","namespace","coverage_group","prediction_status","genes"]).to_csv(
        out/"genome_coverage_summary.csv",index=False)
    known=status.groupby("gene_id").candidate_terms.max()
    unknown=known.loc[np.array(bundle["unknown"])]
    save_json(out/"prediction_manifest.json",{
        "genome_genes":len(known),"scored_any_branch":int(known.gt(0).sum()),
        "snapshot_unannotated_genes":len(unknown),"unannotated_scored_any_branch":int(unknown.gt(0).sum()),
        "GO_to_Gene_rank_scope":"one GO term within one exact branch coverage group",
        "Gene_to_GO_rank_scope":"one gene and one GO branch",
        "source_tier":"filtered_snapshot_proxy","score_is_probability":False,
    })


if __name__=="__main__":
    main()

