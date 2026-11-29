from __future__ import annotations
import argparse, csv, hashlib, json, math, re, sys, traceback
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import rankdata

BASE=Path(r"D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_TBN_evidence_weighted_optimization_v1")
ROOT=BASE/"sequential_optimization_v2"
RUN=BASE/"execution_20261127_v1"
RANK=RUN/"rankings"
SPLITS=RUN/"config"/"historical_splits_unchanged.json"
CORPUS=ROOT/"inputs"/"embedding_texts_common25289_eval_scope.jsonl"
VEC=ROOT/"embeddings"
OUT=ROOT/"results"
STOP={"and","or","the","of","in","to","for","a","an","with","by"}
TOK_RE=re.compile(r"[a-z]+")

def read_csv(path):
    with path.open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
def write_csv(path, rows, fields):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction="ignore");w.writeheader();w.writerows(rows)
def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(4*1024*1024),b""):h.update(b)
    return h.hexdigest()
def bm25_index(docs):
    token_docs=[]; df=Counter(); total_len=0
    for text in docs:
        toks=[x for x in TOK_RE.findall(str(text).lower()) if x not in STOP]
        c=Counter(toks); token_docs.append(c); total_len+=len(toks)
        df.update(c.keys())
    avg=total_len/max(len(docs),1)
    return token_docs,df,avg
def bm25_scores(index, query):
    token_docs,df,avg=index; terms=sorted(set(x for x in TOK_RE.findall(query.lower()) if x not in STOP))
    n=len(token_docs); out=np.zeros(n,dtype=np.float32)
    k1,b=1.2,.75
    for t in terms:
        d=df.get(t,0)
        if d==0:continue
        idf=math.log(1+(n-d+.5)/(d+.5))
        for i,c in enumerate(token_docs):
            tf=c.get(t,0)
            if tf:
                dl=sum(c.values())
                out[i]+=idf*(tf*(k1+1))/(tf+k1*(1-b+b*dl/max(avg,1e-12)))
    return out
def expected_recall(scores, positives, k):
    scores=np.asarray(scores); positives=np.asarray(positives,dtype=bool); n=int(positives.sum())
    if n==0:return float("nan")
    total=0.
    for s in scores[positives]:
        greater=np.count_nonzero(scores>s); equal=np.count_nonzero(scores==s)
        total+=min(1.,max(0.,(k-greater)/max(equal,1)))
    return total/n
def rank_scores(scores):
    return rankdata(-np.asarray(scores,dtype=np.float64),method="average")
def percentile_scores(scores):
    # Larger is better; ties receive their average position percentile.
    r=rank_scores(scores); n=len(r)
    return 1-(r-.5)/max(n,1)
def rrf_scores(score_list, zero_signal=None):
    out=np.zeros(len(score_list[0]),dtype=np.float64)
    for j,s in enumerate(score_list):
        rr=rank_scores(s)
        c=1/(60+rr)
        if zero_signal is not None and zero_signal[j] is not None:
            c=np.where(np.asarray(zero_signal[j]),c,0.)
        out+=c/len(score_list)
    return out
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--fold-limit",type=int,default=0)
    ap.add_argument("--pilot-pair",action="store_true")
    ap.add_argument("--prefix",default="retrieval_complementarity")
    a=ap.parse_args()
    records=[json.loads(x) for x in CORPUS.open(encoding="utf-8") if x.strip()]
    ids=[r["gene_id_v5"] for r in records]
    if len(ids)!=len(set(ids)):raise ValueError("duplicate corpus v5 IDs")
    identity=read_csv(RANK/"common_gene_identity_order.csv")
    common_ids=[r["gene_id_v5"] for r in identity]
    if ids!=common_ids:raise ValueError(f"corpus/common order mismatch: {len(ids)} vs {len(common_ids)}; first={[(i,ids[i],common_ids[i]) for i in range(min(len(ids),len(common_ids))) if ids[i]!=common_ids[i]][:3]}")
    id2i={g:i for i,g in enumerate(ids)}
    qmeta=json.loads((ROOT/"audit"/"retrieval_queries_minilm.json").read_text(encoding="utf-8"))
    qvec=np.load(VEC/"retrieval_queries_minilm.npy",allow_pickle=False)
    if list(qvec.shape)!=[10,384] or qmeta["shape"]!=[10,384]:raise ValueError("unexpected query embedding shape")
    full=np.load(VEC/"minilm_full_eval_scope_e0.npy",mmap_mode="r",allow_pickle=False)
    structured=np.load(VEC/"minilm_full_eval_scope_e2.npy",mmap_mode="r",allow_pickle=False)
    field_names=["function_description","GO_terms","expression_records"]
    fields={name:np.load(VEC/f"field_full_{name}.npy",mmap_mode="r",allow_pickle=False) for name in field_names}
    mask=np.load(VEC/"field_full_mask.npy",allow_pickle=False).astype(bool)
    if full.shape!=(len(ids),384) or structured.shape!=full.shape:raise ValueError("full embedding ID/shape mismatch")
    if mask.shape!=(len(ids),3):raise ValueError(f"field mask shape mismatch {mask.shape}")
    sem={
      "E1_direct_kernel":full@qvec[0],"E1_direct_TBN":full@qvec[5],
      "E3_direct_kernel":structured@qvec[0],"E3_direct_TBN":structured@qvec[5],
    }
    for nm,mat in fields.items():
        sem[f"FIELD_{nm}_direct_kernel"]=mat@qvec[0]
        sem[f"FIELD_{nm}_direct_TBN"]=mat@qvec[5]
        # Preserve unavailable feature as NaN, never turn missing into a zero score.
        col=field_names.index(nm)
        for tr in ["kernel","TBN"]:
            key=f"FIELD_{nm}_direct_{tr}"
            sem[key]=np.asarray(sem[key],dtype=np.float32)
            sem[key][~mask[:,col]]=np.nan
    # BM25 lexical routes use the exact fixed stoplist/tokenizer and k1/b from prior protocol.
    idx_full=bm25_index([r["E0_plain_text"] for r in records])
    idx_go=bm25_index(["; ".join(r.get("GO_terms") or []) for r in records])
    qtexts=qmeta["queries"]
    bm={}
    for qi,q in enumerate(qtexts):
        bm[f"BM25_full_q{qi}"]=bm25_scores(idx_full,q)
        bm[f"BM25_GO_q{qi}"]=bm25_scores(idx_go,q)
    # Mechanism consensus values: mean within-candidate percentile over four frozen queries.
    for tr,offset in [("kernel",0),("TBN",5)]:
        qids=range(offset+1,offset+5)
        for name,arr in [("E1",full),("E3",structured)]:
            vals=np.column_stack([arr@qvec[qi] for qi in qids])
            sem[f"{name}_mechanism_{tr}"]=vals.mean(axis=1)
        for nm,mat in fields.items():
            col=field_names.index(nm); vals=np.column_stack([mat@qvec[qi] for qi in qids])
            vals[~mask[:,col],:]=np.nan
            sem[f"FIELD_{nm}_mechanism_{tr}"]=vals
        for kind in ["full","GO"]:
            vals=[]
            for qi in qids:
                s=bm[f"BM25_{kind}_q{qi}"]
                # A query with no lexical overlap carries no BM25 signal.
                if np.max(s)<=0: vals.append(np.zeros(len(ids),dtype=np.float32))
                else: vals.append(s)
            bm[f"BM25_{kind}_mechanism_{tr}"]=np.column_stack(vals)
    splits=json.loads(SPLITS.read_text(encoding="utf-8"))
    if a.pilot_pair:
        first={}
        for sp in splits:first.setdefault(sp["trait"],sp)
        splits=[first[t] for t in ["kernel","TBN"] if t in first]
    if a.fold_limit:splits=splits[:a.fold_limit*2]
    per=[]; posrows=[]
    rank_cache={}
    for sp in splits:
        trait=sp["trait"]; rep=int(sp["repeat"]); offset=0 if trait=="kernel" else 5
        test=[g for g in sp["test_v5"] if g in id2i]
        train={g for g in sp["train_v5"] if g in id2i}
        npz=RANK/f"{trait}_{rep:03d}_complete_common_scores.npz"
        if not npz.exists():raise FileNotFoundError(npz)
        z=np.load(npz,allow_pickle=False)
        cand=np.asarray(z["candidate_common_indices"],dtype=int)
        if cand.size!=len(np.unique(cand)) or np.any(cand<0) or np.any(cand>=len(ids)):raise ValueError(f"bad candidate indices {npz}")
        cids=[ids[i] for i in cand]
        if train.intersection(cids):raise ValueError(f"training seed leaked in candidate set {trait}/{rep}")
        test_in=[g for g in test if g in set(cids)]
        if len(test_in)!=len(test):raise ValueError(f"test positives missing from candidate set {trait}/{rep}: {set(test)-set(test_in)}")
        labels=np.isin(cand,[id2i[g] for g in test_in])
        if int(labels.sum())!=len(test_in):raise ValueError("duplicate or missing test labels after index mapping")
        n=len(cand)
        method_scores={}
        method_scores["A2_historical"]=np.asarray(z["M1U_diagnostic_A2"],dtype=np.float64)
        method_scores["E1_direct"]=sem[f"E1_direct_{trait}"][cand].astype(np.float64)
        method_scores["E3_direct"]=sem[f"E3_direct_{trait}"][cand].astype(np.float64)
        # Direct fields; unavailable values share one tied bottom score.
        field_score={}
        for nm in field_names:
            x=sem[f"FIELD_{nm}_direct_{trait}"][cand].astype(np.float64)
            if np.isnan(x).any():
                finite=x[np.isfinite(x)]
                bottom=(finite.min()-1.0) if finite.size else -2.
                x=np.where(np.isfinite(x),x,bottom)
            field_score[nm]=x
            method_scores[f"FIELD_{nm}_direct"]=x
        for kind in ["full","GO"]:
            method_scores[f"BM25_{kind}_direct"]=bm[f"BM25_{kind}_q{offset}"][cand].astype(np.float64)
        # Mechanism routes use mean percentile per query, calculated inside exact fold candidate set.
        mech_route={}
        for name,arr in [("E1",full),("E3",structured)]:
            vals=np.column_stack([arr[cand]@qvec[qi] for qi in range(offset+1,offset+5)])
            pc=np.column_stack([percentile_scores(vals[:,j]) for j in range(4)])
            mech_route[name]=pc.mean(axis=1)
            method_scores[f"{name}_mechanism"]=mech_route[name]
        for nm,mat in fields.items():
            col=field_names.index(nm); vals=np.column_stack([mat[cand]@qvec[qi] for qi in range(offset+1,offset+5)])
            vals[~mask[cand,col],:]=np.nan
            pcs=[]
            for j in range(4):
                v=vals[:,j]
                finite=np.isfinite(v)
                pc=np.zeros(n,dtype=np.float64)
                if finite.any():
                    pc[finite]=percentile_scores(v[finite])
                    if (~finite).any(): pc[~finite]=0.
                pcs.append(pc)
            x=np.mean(np.column_stack(pcs),axis=1)
            mech_route[f"FIELD_{nm}"]=x
            method_scores[f"FIELD_{nm}_mechanism"]=x
        for kind in ["full","GO"]:
            vals=np.asarray(bm[f"BM25_{kind}_mechanism_{trait}"][cand],dtype=np.float64)
            pcs=[]
            for j in range(4):
                v=vals[:,j]
                if np.max(v)<=0:pcs.append(np.zeros(n,dtype=np.float64))
                else:pcs.append(percentile_scores(v))
            x=np.mean(np.column_stack(pcs),axis=1)
            bmroute=x
            method_scores[f"BM25_{kind}_mechanism"]=bmroute
            mech_route[f"BM25_{kind}"]=bmroute
        # Fixed equal-rank RRF, k=60. A lexical no-hit route contributes zero.
        for mode in ["direct","mechanism"]:
            if mode=="direct":
                pairs=[("E3_direct", "BM25_full_direct"),("E3_direct","BM25_GO_direct")]
                triple=("E3_direct","BM25_full_direct","BM25_GO_direct")
                scoremap={k:method_scores[k] for k in method_scores if k.endswith("_direct")}
                zero_full=[np.asarray(method_scores["BM25_full_direct"]>0)]
                zero_go=[np.asarray(method_scores["BM25_GO_direct"]>0)]
            else:
                pairs=[("E3_mechanism","BM25_full_mechanism"),("E3_mechanism","BM25_GO_mechanism")]
                triple=("E3_mechanism","BM25_full_mechanism","BM25_GO_mechanism")
            for left,right in pairs:
                zeros=[None, (method_scores[right]>0)]
                method_scores[f"RRF_{mode}_{right.split('_')[1]}"]=rrf_scores([method_scores[left],method_scores[right]],zeros)
            zeros=[None,(method_scores[triple[1]]>0),(method_scores[triple[2]]>0)]
            method_scores[f"RRF_{mode}_E3_BM25_GO"]=rrf_scores([method_scores[x] for x in triple],zeros)
        for method,scores in method_scores.items():
            recalls={k:expected_recall(scores,labels,k) for k in [50,100,500,1000]}
            per.append({"trait":trait,"repeat":rep,"method":method,**{"Recall@"+str(k):v for k,v in recalls.items()},"candidate_n":n,"test_positive_n":int(labels.sum()),"effective_scored_positive_n":len(test_in)})
            # one row per method/fold with additional diagnostics in separate columns compactly
            ranks=rank_scores(scores)
            for j,g in enumerate(test_in):
                ix=id2i[g]; loc=np.flatnonzero(cand==ix)
                if not len(loc):continue
                loc=int(loc[0]); gt=np.count_nonzero(scores>scores[loc]); eq=np.count_nonzero(scores==scores[loc])
                lo=gt+1; hi=gt+eq
                posrows.append({"trait":trait,"repeat":rep,"method":method,"gene_id_v5":g,"rank_lo":lo,"rank_hi":hi,"rank_average":(lo+hi)/2,"candidate_n":n,"direct_target_answer_leakage_caveat":"current annotation/text may contain target knowledge"})
    # Long per-round input to wide summary.
    fields_out=["trait","repeat","method","K","Recall","candidate_n","test_positive_n","effective_scored_positive_n"]
    normalized=[]
    for r in per:
        for k in [50,100,500,1000]:
            normalized.append({"trait":r["trait"],"repeat":r["repeat"],"method":r["method"],"K":k,"Recall":r[f"Recall@{k}"],"candidate_n":r["candidate_n"],"test_positive_n":r["test_positive_n"],"effective_scored_positive_n":r["effective_scored_positive_n"]})
    write_csv(OUT/f"{a.prefix}_per_round.csv",normalized,fields_out)
    summ=[]
    for trait in ["kernel","TBN"]:
        methods=sorted({r["method"] for r in per if r["trait"]==trait})
        for m in methods:
            rows=[r for r in per if r["trait"]==trait and r["method"]==m]
            for k in [50,100,500,1000]:
                vals=np.array([x[f"Recall@{k}"] for x in rows],dtype=float)
                summ.append({"trait":trait,"method":m,"K":k,"folds":len(vals),"mean_recall":np.nanmean(vals),"sd_recall":np.nanstd(vals,ddof=1) if len(vals)>1 else np.nan,"distinct_positive_topK_expected":np.nan,"interpretation":"conditional known-positive retrieval on current annotations; development evaluation"})
    write_csv(OUT/f"{a.prefix}.csv",summ,["trait","method","K","folds","mean_recall","sd_recall","distinct_positive_topK_expected","interpretation"])
    write_csv(OUT/f"{a.prefix}_positive_ranks.csv",posrows,["trait","repeat","method","gene_id_v5","rank_lo","rank_hi","rank_average","candidate_n","direct_target_answer_leakage_caveat"])
    audit={"corpus_rows":len(records),"unique_ids":len(set(ids)),"split_folds":len(splits),"query_count":10,"candidate_checks":"training IDs absent; every strict-mapped test v5 ID retained in each fold candidate list","BM25":"ASCII [a-z]+ tokenizer, frozen stoplist, k1=1.2,b=0.75, binary unique query tokens","RRF":"equal route weights, k=60; BM25 route contributes zero when its raw score is zero","outputs":[str(OUT/f"{a.prefix}.csv"),str(OUT/f"{a.prefix}_per_round.csv"),str(OUT/f"{a.prefix}_positive_ranks.csv")],"input_sha256":{"corpus":sha(CORPUS),"query_embeddings":sha(VEC/"retrieval_queries_minilm.npy"),"splits":sha(SPLITS)}}
    (ROOT/"audit"/f"{a.prefix}_audit.json").write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps({"folds":len(splits),"traits":sorted({s["trait"] for s in splits}),"corpus":len(records),"per_round_rows":len(normalized),"positive_rank_rows":len(posrows),"summary_rows":len(summ),"audit":audit},ensure_ascii=False))
if __name__=="__main__":
    try:main()
    except Exception:
        traceback.print_exc();raise

