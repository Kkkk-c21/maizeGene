"""Fold-local positive-only nearest-neighbor models and calibrated fusion."""
from pathlib import Path
import joblib
import numpy as np
from scipy import sparse

from build_features import ROOT, load_config, require, save_json

MODES=("domain","rice","wheat","pan")
COVERAGE={0:"none",1:"Domain",2:"Ortholog",3:"Domain+Ortholog",4:"Pan",
          5:"Domain+Pan",6:"Ortholog+Pan",7:"Domain+Ortholog+Pan"}
MODEL_DIRS={"domain":"domain","rice":"ortholog","wheat":"ortholog","pan":"pan"}


def binary(x):
    result=x.copy()
    result.data[:]=1
    return result


def degrees(matrix, train):
    return np.bincount(matrix[train].indices,minlength=matrix.shape[1]).astype(float)


def fit_spaces(bundle, train):
    spaces={}
    for key, x in bundle["matrices"].items():
        df=degrees(x,train)
        if key=="domain":
            weights=np.where(df>0,1+np.log((1+len(train))/(1+df)),0)
            space=x.multiply(weights).tocsr()
            space.eliminate_zeros()
            spaces[key]=(space,np.asarray(space.sum(axis=1)).ravel(),weights)
        elif key=="pan":
            weights=np.where(df>0,1/np.sqrt(bundle["pan_size"]*np.maximum(df,1)),0)
            space=x.multiply(weights).tocsr()
            space.eliminate_zeros()
            spaces[key]=(space,None,weights)
        else:
            weights=np.divide(1.,np.sqrt(df),out=np.zeros_like(df),where=df>0)
            space=x.multiply(weights).tocsr()
            norm=np.sqrt(np.asarray(space.power(2).sum(axis=1)).ravel())
            reciprocal=np.divide(1.,norm,out=np.zeros_like(norm),where=norm>0)
            space=space.multiply(reciprocal[:,None]).tocsr()
            space.eliminate_zeros()
            spaces[key]=(space,None,weights)
    return spaces


def branch_labels(bundle, train, branch):
    labels=bundle["labels"]
    sub=labels[labels.namespace.eq(branch)&labels.row.isin(train)]
    refs=np.array(sorted(sub.row.unique()),dtype=int)
    terms=sorted(set(sub.GO_id))
    require(len(terms)>0,"Fold has no branch vocabulary")
    ref_idx={v:i for i,v in enumerate(refs)}
    term_idx={v:i for i,v in enumerate(terms)}
    m=sparse.csr_matrix((np.ones(len(sub)),(sub.row.map(ref_idx),sub.GO_id.map(term_idx))),
                        shape=(len(refs),len(terms)))
    return dict(refs=refs,terms=terms,labels=m,frequency=np.asarray(m.sum(axis=0)).ravel())


def neighbors(space, queries, refs, mode, cfg):
    x,mass,_=space
    # For weighted binary Jaccard count each intersection weight once.
    if mode=="domain":
        reference=binary(x[refs]).T.tocsr()
    elif mode=="pan":
        reference=binary(x[refs]).T.tocsr()
    else:
        reference=x[refs].T.tocsr()
    chunks=[]
    for start in range(0,len(queries),cfg["batch"]):
        q=queries[start:start+cfg["batch"]]
        overlaps=(x[q]@reference).tocsr()
        rows,columns,data=[],[],[]
        for i,gene in enumerate(q):
            a,b=overlaps.indptr[i:i+2]
            idx=overlaps.indices[a:b]
            values=overlaps.data[a:b]
            keep=(refs[idx]!=gene)&(values>0)
            idx,values=idx[keep],values[keep]
            if not len(idx):
                continue
            if mode=="domain":
                values=values/(mass[gene]+mass[refs[idx]]-values)
            order=np.lexsort((refs[idx],-values))[:cfg["k"]]
            selected=values[order]
            confidence=min(1.,float(selected.max())) if mode=="pan" else 1.
            rows.extend([i]*len(order))
            columns.extend(idx[order])
            data.extend(selected/selected.sum()*confidence)
        chunks.append(sparse.csr_matrix((data,(rows,columns)),shape=(len(q),len(refs))))
    return sparse.vstack(chunks,format="csr")


def active(m):
    return np.diff(m.indptr)>0


def mix_species(rice,wheat):
    count=active(rice).astype(int)+active(wheat).astype(int)
    scale=np.divide(1.,count,out=np.zeros(len(count),dtype=float),where=count>0)
    return ((rice+wheat).multiply(scale[:,None])).tocsr()


def raw_scores(spaces, queries, branch, cfg):
    votes={mode:neighbors(spaces[mode],queries,branch["refs"],mode,cfg) for mode in MODES}
    result={k:(v@branch["labels"]).tocsr() for k,v in votes.items()}
    result["ortholog"]=mix_species(result["rice"],result["wheat"])
    for mat in result.values():
        mat.sort_indices()
        require(np.isfinite(mat.data).all() and (mat.data>0).all(),"Invalid positive scores")
    return result,votes


def mid_percentile(scores, reference):
    if not len(reference):
        return np.empty(0,dtype=float)
    lo=np.searchsorted(reference,scores,side="left")
    hi=np.searchsorted(reference,scores,side="right")
    return (lo+hi)/(2*len(reference))


def calibrated(mat, reference):
    result=mat.copy()
    if not len(reference):
        result.data[:]=0
    else:
        result.data=mid_percentile(result.data,reference)
        # A positive score below the minimum train score occupies the bottom
        # positive bin, separate from absent votes.
        result.data=np.maximum(result.data,0.5/len(reference))
    result.eliminate_zeros()
    return result


def fuse(raw, reference):
    keys=("domain","ortholog","pan")
    values=[calibrated(raw[k],reference[k]) for k in keys]
    indicators=[active(x).astype(int) for x in values]
    count=sum(indicators)
    group=indicators[0]+2*indicators[1]+4*indicators[2]
    scale=np.divide(1.,count,out=np.zeros(len(count),dtype=float),where=count>0)
    return (sum(values[1:],values[0]).multiply(scale[:,None])).tocsr(),group,dict(zip(keys,values))


def fit(bundle, train, cfg):
    spaces=fit_spaces(bundle,train)
    branches={}
    for name in cfg["branches"]:
        b=branch_labels(bundle,train,name)
        # The calibration distribution is made only from training queries.
        # Their own label row is excluded from votes.
        train_scores,_=raw_scores(spaces,train,b,cfg)
        b["reference"]={key:np.sort(train_scores[key].data) for key in ("domain","ortholog","pan")}
        branches[name]=b
    return spaces,branches


def write_models(bundle, cfg):
    train=bundle["dev"]
    spaces,branches=fit(bundle,train,cfg)
    model=ROOT/"models"
    for name,folder in MODEL_DIRS.items():
        dest=model/folder
        dest.mkdir(parents=True,exist_ok=True)
        joblib.dump(spaces[name],dest/f"{name}.joblib",compress=3)
    fusion=model/"multimodal"
    fusion.mkdir(parents=True,exist_ok=True)
    for key,b in branches.items():
        joblib.dump(b,fusion/f"{key}.joblib",compress=3)
    save_json(model/"fit_manifest.json",{
        "training_genes":len(train),"fixed_k":cfg["k"],"source_tier":"filtered_snapshot_proxy",
        "model_version":cfg["version"],"branches":{
            key:{"terms":len(b["terms"]),"positive_pairs":int(b["labels"].nnz),"references":len(b["refs"]),
                 "calibration_entries":{m:len(v) for m,v in b["reference"].items()}} for key,b in branches.items()},
    })
    print("Final development model fitted to",len(train),"genes",flush=True)


def read_models(cfg):
    root=ROOT/"models"
    spaces={key:joblib.load(root/folder/f"{key}.joblib") for key,folder in MODEL_DIRS.items()}
    branches={key:joblib.load(root/"multimodal"/f"{key}.joblib") for key in cfg["branches"]}
    return spaces,branches


if __name__=="__main__":
    cfg,_=load_config()
    write_models(joblib.load(ROOT/"audit/feature_bundle.joblib"),cfg)

