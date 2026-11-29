from pathlib import Path
import csv
import hashlib
import json
import re
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

OUT=Path(__file__).resolve().parent
V02=OUT.parent
ROOT=V02.parents[1]
DATA=ROOT/"data/maizegdb"
GEO=ROOT/"data/raw/GSE199932"
PACKAGE=ROOT/"collaboration/MaizeGene_24Traits_Prediction_Base_v1/data"
FEATURES=OUT/"gene_multiomics_features"
GENES=DATA/"core/nodes_gene.csv"
XREF=DATA/"supplementary/xref/B73v4_to_B73v5_official.tsv"
ORG=PACKAGE/"data"
CUBIC=[V02/x for x in ["cubic_qtl_registry.csv","cubic_qtl_gene_mapping.csv",
                      "cubic_evaluation_groups.csv","cubic_functional_evidence_overlap.csv"]]
METHOD_SOURCE=ROOT/"experiments/multi_trait_prediction_v1/flowering_reproduction/full_prediction_20261123/publication/publisher_article_text.txt"

def read(path, **kwargs):
    return pd.read_csv(path,dtype=str,encoding="utf-8-sig",keep_default_na=False,**kwargs)

def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1<<20), b""):
            h.update(chunk)
    return h.hexdigest()

def rows_normalized(a):
    a=a.tocsr().astype(np.float32)
    norms=np.sqrt(np.asarray(a.multiply(a).sum(axis=1)).ravel())
    inv=np.divide(1,norms,out=np.zeros_like(norms),where=norms>0)
    return a.multiply(inv[:,None]).tocsr()

def strict_v4(known):
    a,b={},{}
    for orig, targets in read(XREF,sep="\t",header=None).itertuples(index=False,name=None):
        t=set(re.findall(r"Zm00001eb\d{6}",targets))
        a.setdefault(orig,set()).update(t)
        for x in t:
            b.setdefault(x,set()).add(orig)
    return {orig:next(iter(ts)) for orig,ts in a.items()
            if len(ts)==1 and b[next(iter(ts))]=={orig} and next(iter(ts)) in known}

def exp_block(path,strict,index,wanted):
    d=read(path,sep="\t")
    assert len(d.columns)==wanted+1 and d.columns[0]=="gene" and d.columns.is_unique
    raw=pd.DataFrame({name:pd.to_numeric(d[name],errors="coerce") for name in d.columns[1:]})
    assert not (raw<0).any().any()
    match=d.gene.map(strict)
    assert match.dropna().is_unique
    covered=match.notna() & raw.notna().any(axis=1)
    arr=np.full((len(index),wanted),np.nan,dtype=np.float32)
    arr[[index[x] for x in match[covered]]]=raw.loc[covered].to_numpy(np.float32)
    has=np.isfinite(arr).any(axis=1)
    complete=np.isfinite(arr).all(axis=1)
    tmp=np.where(complete[:,None],np.log1p(arr),0).astype(np.float32)
    norm=np.linalg.norm(tmp,axis=1)
    ok=complete & (norm>0)
    normalized=np.divide(tmp,norm[:,None],out=np.zeros_like(tmp),where=ok[:,None])
    assert has.sum()==27149
    print(path.name,"rows",len(d),"samples",wanted,"covered",has.sum(),"usable",ok.sum(),
          "mapped_missing_cells",np.isnan(arr[has]).sum(),"max_TPM",float(np.nanmax(arr)))
    return arr,normalized,has,ok,list(raw.columns)

def term_block(edge, nodes, index, pattern):
    d=read(edge,usecols=["start_id","end_id"])
    d=d[d.start_id.isin(index)&d.end_id.str.fullmatch(pattern)].drop_duplicates()
    terms=sorted(d.end_id.unique())
    ids={x:i for i,x in enumerate(terms)}
    a=sp.csr_matrix((np.ones(len(d),dtype=np.float32),
                    (d.start_id.map(index).to_numpy(),d.end_id.map(ids).to_numpy())),
                    shape=(len(index),len(ids)))
    cover=np.diff(a.indptr)>0
    df=np.asarray(a.sum(axis=0)).ravel()
    weight=(1+np.log((cover.sum()+1)/(df+1))).astype(np.float32)
    names=read(nodes,usecols=["id","name"]).drop_duplicates("id").set_index("id").name
    return a,rows_normalized(a.multiply(weight)),cover,terms,df,weight,names

def main():
    sys.stdout.reconfigure(encoding="utf-8")
    if FEATURES.exists():
        raise FileExistsError(FEATURES)
    gene_ids=sorted(read(GENES,usecols=["gene_id"]).gene_id)
    index={g:i for i,g in enumerate(gene_ids)}
    assert len(gene_ids)==len(index)==44303
    cross=strict_v4(index)
    tx=GEO/"GSE199932_slim-transcriptome.tpm.txt"
    ribo=GEO/"GSE199932_translatome.tpm.txt"
    go=DATA/"relationships/edges_gene_go.csv"
    domain=DATA/"relationships/edges_gene_domain.csv"
    ngo=DATA/"core/nodes_go.csv"
    ndom=DATA/"core/nodes_protein_domain.csv"
    graph=PACKAGE/"inm/full_binary_undirected_no_selfloops.npz"
    order=PACKAGE/"inm/node_order.txt"
    identity=PACKAGE/"id_mapping/strict_common_identity_25289.csv"
    meta=PACKAGE/"inm/network_processing_audit.json"
    sources=[GENES,XREF,tx,ribo,go,domain,ngo,ndom,graph,order,identity,meta,OUT/"ranking_config.json",
             METHOD_SOURCE,*CUBIC]
    before={p:digest(p) for p in sources}
    paper=METHOD_SOURCE.read_text(encoding="utf-8")
    assert "scaling to transcript per million" in paper
    t,tn,tc,tu,tcols=exp_block(tx,cross,index,26)
    r,rn,rc,ru,rcols=exp_block(ribo,cross,index,16)
    g,gw,gc,gterms,gdf,gi,gn=term_block(go,ngo,index,r"GO:\d{7}")
    d,dw,dc,dterms,ddf,di,dn=term_block(domain,ndom,index,r"IPR\d{6}")
    M=sp.load_npz(graph).tocsr().astype(np.float32)
    native=order.read_text(encoding="utf-8-sig").split()
    native_order={k:i for i,k in enumerate(native)}
    assert M.shape==(30966,30966) and len(native_order)==len(native)==30966
    assert M.nnz==6309678 and not M.diagonal().any() and (M!=M.T).nnz==0 and (M.data==1).all()
    native_degree=np.diff(M.indptr)
    lookup=read(identity,usecols=["gene_id_original","gene_id_v5"]).sort_values("gene_id_v5")
    assert len(lookup)==25289 and lookup.gene_id_original.is_unique and lookup.gene_id_v5.is_unique
    assert set(lookup.gene_id_v5)<=index.keys() and set(lookup.gene_id_original)<=native_order.keys()
    ni=np.array([native_order[x] for x in lookup.gene_id_original])
    vi=np.array([index[x] for x in lookup.gene_id_v5])
    sub=M[ni,:][:,ni].tocoo()
    net=sp.csr_matrix((sub.data,(vi[sub.row],vi[sub.col])),shape=(len(index),len(index)))
    degree=np.diff(net.indptr)
    full=np.full(len(index),-1,dtype=int); full[vi]=native_degree[ni]
    available=np.zeros(len(index),dtype=bool); available[vi]=True
    assert net.nnz<=M.nnz and (net!=net.T).nnz==0 and not net.diagonal().any()
    dims=pd.DataFrame(dict(gene_id_v5=gene_ids,gene_index=np.arange(len(gene_ids)),
        transcriptome_measured=tc,translatome_measured=rc,transcriptome_usable=tu,translatome_usable=ru,
        go_available=gc,domain_available=dc,inm_available=available,inm_degree_agpv3_or_agpv4_network=full,
        inm_degree_induced_v5=np.where(available,degree,-1)))
    # Only finalized and validated matrices are persisted.
    assert before=={p:digest(p) for p in sources}
    FEATURES.mkdir()
    dims.rename(columns={"inm_degree_agpv3_or_agpv4_network":"inm_degree_native_agpv4"}).to_csv(
        FEATURES/"gene_index_coverage.csv",index=False,encoding="utf-8-sig")
    np.savez_compressed(FEATURES/"expression_blocks.npz",transcriptome_tpm=t,translatome_tpm=r,
                        transcriptome_log1p_l2=tn,translatome_log1p_l2=rn)
    for name,mat in [("go_binary",g),("go_idf_l2",gw),("interpro_binary",d),("interpro_idf_l2",dw),("inm_binary",net)]:
        sp.save_npz(FEATURES/(name+".npz"),mat,compressed=True)
    definitions=[]
    for label,cols,path in [("transcriptome",tcols,tx),("translatome",rcols,ribo)]:
        for i,col in enumerate(cols):
            definitions.append((label,i,col,col,str(path),"TPM; source already library-scaled; preserve zero and NaN; log1p then gene-wise L2 for cosine","","",
                                "GSE199932; source label reports tissue and where available stage; DAP=days after pollination; DAS=days after sowing; no replicate inferred"))
    for label,terms,df,w,names,path in [("GO",gterms,gdf,gi,gn,go),("InterPro",dterms,ddf,di,dn,domain)]:
        for i,term in enumerate(terms):
            definitions.append((label,i,term,names.get(term,""),str(path),
                "deduplicated binary association; IDF and gene-wise L2 for scoring; no label-defined filters",int(df[i]),float(w[i]),
                "all-zero sparse row means no annotation record; not treated as negative evidence"))
    definitions.append(("INM",0,"lowconf","B73v5 induced undirected binary adjacency",str(graph),
        "CSR, v4→v5 frozen strict mapping; no loops; original and induced degree retained","","",
        "network absent distinguished from mapped degree zero; raw edge weights not interpreted as probabilities"))
    pd.DataFrame(definitions,columns=["block","column_index","feature_id","feature_name","source_file","transform",
        "document_frequency","idf_weight","sample_or_missingness_definition"]).to_csv(
        FEATURES/"feature_dictionary.csv",index=False,encoding="utf-8-sig")
    manifest={str(p):h for p,h in before.items()}
    (FEATURES/"input_hashes.json").write_text(json.dumps(manifest,indent=2,ensure_ascii=False),encoding="utf-8")
    print("FEATURES_SAVED",len(index),"GO",g.shape,g.nnz,"InterPro",d.shape,d.nnz,
          "INM",net.nnz,"nodes measured",available.sum(),"covered",gc.sum(),dc.sum())
    print("LIBRARIES",sys.version,np.__version__,pd.__version__,sp.__file__)

if __name__=="__main__":
    main()
