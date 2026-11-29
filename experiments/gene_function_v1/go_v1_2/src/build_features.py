"""Verify existing inputs and build sparse incidence matrices for v1.2."""
from collections import Counter, defaultdict
import csv
from hashlib import file_digest
from pathlib import Path
import json
import re
import sys

import joblib
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
PROJECT = Path("D:/cyq/maizeGene")
EXPERIMENTS = PROJECT / "experiments/gene_function_v1"
V1 = EXPERIMENTS / "run_20261109_snapshot_proxy"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def save_json(path, data):
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False)+"\n",encoding="utf-8")


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream,"sha256").hexdigest()


def load_config():
    return read_json(ROOT/"config/model_config.json"),read_json(ROOT/"config/split_config.json")


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def incidence(rows, cols, values, shape):
    x=sparse.csr_matrix((values,(rows,cols)),shape=shape,dtype=np.float64)
    x.sort_indices()
    return x


def family_components(matrices, n):
    parent=np.arange(n)
    size=np.ones(n,dtype=int)
    def find(a):
        while parent[a]!=a:
            parent[a]=parent[parent[a]]
            a=parent[a]
        return a
    for mat in matrices:
        by_feature=mat.tocsc()
        for start,end in zip(by_feature.indptr[:-1],by_feature.indptr[1:]):
            group=by_feature.indices[start:end]
            if len(group)<2:
                continue
            a=find(group[0])
            for member in group[1:]:
                b=find(member)
                if a!=b:
                    if size[a]<size[b]:
                        a,b=b,a
                    parent[b]=a
                    size[a]+=size[b]
    return np.array([find(i) for i in range(n)])


def fold_assignment(components, dev, n_splits, seed):
    members=defaultdict(list)
    for idx in dev:
        members[int(components[idx])].append(idx)
    order=list(members)
    np.random.default_rng(seed).shuffle(order)
    order.sort(key=lambda g:-len(members[g]))
    loads=np.zeros(n_splits,dtype=int)
    assignment={}
    for g in order:
        fold=int(np.argmin(loads))
        for i in members[g]:
            assignment[int(i)]=fold
        loads[fold]+=len(members[g])
    return assignment, list(map(int,loads)), Counter(map(len,members.values()))


def main():
    cfg, splitcfg=load_config()
    target=ROOT/"audit"
    target.mkdir(exist_ok=True)
    inputs={}
    snapshot=read_json(V1/"data/manifest.json")["inputs"]
    v11=EXPERIMENTS/"go_v1_1/run_development"
    legacy=read_json(V1/"models/model_config.json")
    v11_data=read_json(v11/"data_manifest.json")
    def record(name,path,expected=None):
        h=digest(path)
        require(expected is None or h==expected,f"SHA256 mismatch for {name}")
        inputs[name]={"path":str(path),"sha256":h,"bytes":path.stat().st_size}
        return path
    def raw(name):
        spec=snapshot[name]
        return record(name,Path(spec["path"]),spec["sha256"])
    def frozen(name,path,relative):
        return record(name,path,legacy["development_inputs"][relative])
    feature=frozen("feature_cache",V1/"data/features.parquet","data/features.parquet")
    domains=pd.read_parquet(feature,columns=["gene_id","domains","pan_groups"])
    genes=domains.gene_id.tolist()
    gene_index={g:i for i,g in enumerate(genes)}
    n=len(genes)
    reference=pd.read_csv(raw("genes"),usecols=["gene_id","assembly","annotation_release"],dtype=str)
    require(n==44303 and len(gene_index)==n and genes==sorted(genes) and set(reference.gene_id)==set(genes)
            and reference.assembly.eq("Zm-B73-REFERENCE-NAM-5.0").all()
            and reference.annotation_release.eq("Zm00001eb.1").all(),"Invalid B73 universe")
    rosters={}
    for role in ("train","validation","test"):
        rel=f"splits/{role}_gene_ids.csv"
        old=read_json(V1/"models/freeze.json")["run_sha256"]
        file=record(f"{role}_ordinary_ids",V1/rel,(old if role=="test" else legacy["development_inputs"])[rel])
        rosters[role]=set(pd.read_csv(file).gene_id)
    require([len(rosters[r]) for r in rosters]==[3569,893,1116] and
            len(set.union(*rosters.values()))==5578 and set.union(*rosters.values())<=set(genes),"Split overlap")
    original_labels=[]
    for role in ("train","validation"):
        rel=f"splits/{role}_labels.parquet"
        file=frozen(f"{role}_proxy_labels",V1/rel,rel)
        labels=pd.read_parquet(file,columns=["gene_id","namespace","GO_id","evidence_refs"])
        require(set(labels.gene_id)==rosters[role] and set(labels.evidence_refs)=={"EVIDENCE:eeeb144e047b247d"},
                "Unexpected proxy-label roster or provenance")
        original_labels.append(labels)
    labels=pd.concat(original_labels,ignore_index=True)
    require(not labels.duplicated(["gene_id","GO_id"]).any(),"Duplicate label pairs")
    labels["row"]=labels.gene_id.map(gene_index)
    dev=np.array(sorted(labels.row.unique()))
    require(len(dev)==4462,"Invalid development universe")
    term_catalog=pd.read_csv(record("ontology_display_catalog",V1/"data/term_catalog.csv"))
    require(term_catalog.GO_id.is_unique and labels.GO_id.map(term_catalog.set_index("GO_id").namespace).eq(
        labels.namespace).all(),"Namespace mismatch")
    term_names=term_catalog.set_index("GO_id").GO_name.to_dict()

    domain_catalog=pd.read_csv(raw("domain_nodes"),usecols=["id","signature_id","signature_db"])
    require(domain_catalog.id.is_unique and domain_catalog.signature_db.eq("Pfam").all(),"Domain vocabulary")
    signature=dict(zip(domain_catalog.id,domain_catalog.id+"|"+domain_catalog.signature_id))
    require(all(re.fullmatch(r"(?:IPR[0-9]+|Pfam:PF[0-9]+(?:\.[0-9]+)?)\|PF[0-9]+(?:\.[0-9]+)?",s)
                for s in signature.values()),"Domain signature namespace")
    de=pd.read_csv(raw("domain_edges"),usecols=["start_id","end_id","type","transcript_id","evidence_id"])
    transcripts=pd.read_csv(raw("transcripts"),usecols=["start_id","end_id"])
    evidence=pd.read_csv(raw("evidence"),usecols=["id","evidence_code","original_payload_uri"]).set_index("id")
    domain_refs=evidence.loc[sorted(set(de.evidence_id))]
    require(domain_refs.evidence_code.eq("MaizeGDB InterProScan").all()
            and domain_refs.original_payload_uri.str.endswith(".interproscan.tsv.gz").all()
            and transcripts.end_id.is_unique and de.transcript_id.map(transcripts.set_index("end_id").start_id).eq(de.start_id).all()
            and de.type.eq("HAS_DOMAIN").all() and de.end_id.isin(signature).all()
            and de.start_id.isin(gene_index).all(),"Domain source mismatch")
    de["signature"]=de.end_id.map(signature)
    hit_index=de.groupby("start_id").signature.agg(set).to_dict()
    require(all(set(hits)==hit_index.get(g,set()) for g,hits in zip(genes,domains.domains)),"Domain cache mismatch")
    signatures=sorted(set(de.signature))
    ds={t:i for i,t in enumerate(signatures)}
    pairs=de[["start_id","signature"]].drop_duplicates()
    mats={"domain":incidence(pairs.start_id.map(gene_index),pairs.signature.map(ds),np.ones(len(pairs)),(n,len(ds)))}
    feature_keys={"domain":signatures}

    on=pd.read_csv(raw("ortho_nodes"),usecols=["id","taxon_id","source_id"],dtype=str)
    oe=pd.read_csv(raw("ortho_edges"),usecols=["start_id","end_id","type","homology_type","target_perc_id",
                                             "evidence_id","source_id"],dtype={"target_perc_id":float})
    required_refs=set(oe.evidence_id)
    with raw("ortho_evidence").open(encoding="utf-8-sig",newline="") as stream:
        refs=pd.DataFrame([row for row in csv.DictReader(stream) if row["id"] in required_refs])
    require(set(refs.id)==required_refs and refs.id.is_unique,"Ortholog evidence references are incomplete")
    require(on.id.is_unique and on.source_id.eq("ensembl_compara").all() and
            oe.start_id.isin(gene_index).all() and oe.type.eq("ORTHOLOG_OF").all() and
            oe.end_id.isin(on.id).all() and oe.source_id.eq("ensembl_compara").all() and
            not oe.duplicated(["start_id","end_id"]).any() and oe.target_perc_id.between(0,100).all() and
            oe.homology_type.isin(cfg["orth_type_weight"]).all() and
            refs.source_id.eq("ensembl_compara").all() and
            refs.method.eq("parsed_from_ensembl_compara_homologies").all() and
            refs.original_payload_uri.str.contains("release-63",regex=False).all(),"Ortholog provenance or key mismatch")
    oe["taxon"]=oe.end_id.map(on.set_index("id").taxon_id)
    require(set(oe.taxon)=={"4530","4565"},"Unexpected taxon set")
    orth_raw={}
    for kind,taxon in (("rice","4530"),("wheat","4565")):
        all_taxon=oe[oe.taxon.eq(taxon)]
        rows=all_taxon[all_taxon.target_perc_id.ge(cfg["orth_identity_min"])]
        orth_raw[kind]={"edges_before_quality_gate":len(all_taxon),"edges_after_quality_gate":len(rows),
                        "source_gene_counts_before_gate":int(all_taxon.start_id.nunique()),
                        "homology_types_after_quality_gate":{str(k):int(v) for k,v in rows.homology_type.value_counts().items()}}
        ids=sorted(set(rows.end_id))
        lookup={v:i for i,v in enumerate(ids)}
        weights=rows.target_perc_id.to_numpy()/100 * rows.homology_type.map(cfg["orth_type_weight"]).to_numpy()
        mats[kind]=incidence(rows.start_id.map(gene_index),rows.end_id.map(lookup),weights,(n,len(ids)))
        feature_keys[kind]=[taxon+":"+item for item in ids]

    pn=pd.read_csv(raw("pan_nodes"),usecols=["id","analysis_version"])
    pe=pd.read_csv(raw("pan_edges"),usecols=["start_id","end_id","type","gene_model_id"])
    require(pn.id.is_unique and pn.analysis_version.eq("pan-zea.v4").all()
            and pe.type.eq("MEMBER_OF_PAN_GENE").all() and pe.start_id.isin(gene_index).all()
            and pe.end_id.isin(pn.id).all()
            and pe.gene_model_id.map(transcripts.set_index("end_id").start_id).eq(pe.start_id).all(),
            "Pan edge/reference mismatch")
    pairs=pe[["start_id","end_id"]].drop_duplicates()
    pan_names=sorted(pn.id)
    pi={v:i for i,v in enumerate(pan_names)}
    pan_members={}
    with raw("pan_members").open(encoding="utf-8") as stream:
        for line in stream:
            group=json.loads(line)
            if group["pan_gene_id"] in pi:
                key=group["pan_gene_id"]
                require(key not in pan_members,"Duplicate PanGene family in source")
                pan_members[key]=(set(group["b73_v5_gene_ids"]),len(set(group["member_gene_model_ids"])))
    groups=pairs.groupby("end_id").start_id.agg(set).to_dict()
    require(set(pan_members)==set(groups)==set(pan_names) and
            all(v[0]==groups[key] and v[1]>0 for key,v in pan_members.items()),"Pan raw and normalized membership differ")
    mats["pan"]=incidence(pairs.start_id.map(gene_index),pairs.end_id.map(pi),np.ones(len(pairs)),(n,len(pi)))
    feature_keys["pan"]=pan_names
    pan_size=np.array([pan_members[p][1] for p in pan_names],dtype=float)
    pd.DataFrame({"pan_gene_id":pan_names,"unique_B73_genes":[len(groups[p]) for p in pan_names],
                  "unique_member_models":pan_size.astype(int)}).to_csv(target/"pan_family_sizes.csv",index=False)

    unknown_file=record("v1_1_snapshot_status_index_no_scores",v11/"predictions/genome_status.parquet",
                        read_json(v11/"prediction_manifest.json")["files_sha256"]["genome_status.parquet"])
    flags=pd.read_parquet(unknown_file,columns=["gene_id","snapshot_unannotated"])
    require(flags.gene_id.tolist()==genes and int(flags.snapshot_unannotated.sum())==13966,"Unknown roster mismatch")
    unknown=flags.snapshot_unannotated.to_numpy(bool)

    cfgs={
        "gene":np.arange(n),
        "pan":family_components([mats["pan"]],n),
        "ortholog":family_components([mats["rice"],mats["wheat"]],n),
        "joint":family_components([mats["pan"],mats["rice"],mats["wheat"]],n),
    }
    assignments={}
    audit=[]
    split_rows=[]
    for scheme in splitcfg["schemes"]:
        component=cfgs[scheme]
        mapping, loads, histogram=fold_assignment(component,dev,splitcfg["folds"],cfg["seed"])
        max_size=max(histogram)
        eligible=max_size/len(dev)<=splitcfg["max_component_share"] and min(loads)>0
        if eligible:
            assignments[scheme]=mapping
            for fold in range(splitcfg["folds"]):
                train={int(component[i]) for i in dev if mapping[i]!=fold}
                validation={int(component[i]) for i in dev if mapping[i]==fold}
                require(not train & validation,"Family split leakage")
            split_rows.extend((scheme,genes[i],int(component[i]),mapping[i]) for i in dev)
        audit.append(dict(scheme=scheme,genome_components=len(set(component)),development_components=sum(histogram.values()),
                          development_singletons=histogram[1],largest_genome_component=int(np.bincount(component).max()),
                          largest_development_component=max_size,largest_development_share=max_size/len(dev),
                          fold_gene_counts="|".join(map(str,loads)) if eligible else "",
                          status="run" if eligible else "skipped_component_or_balance_gate"))
    pd.DataFrame(audit).to_csv(target/"family_group_audit.csv",index=False)
    pd.DataFrame(split_rows,columns=["scheme","gene_id","component","fold"]).to_csv(target/"development_folds.csv",index=False)
    pd.DataFrame([dict(modality=key,genome_covered=int((np.diff(mat.indptr)>0).sum()),
                       development_covered=int((np.diff(mat.indptr)[dev]>0).sum()),
                       feature_tokens=mat.shape[1],feature_hits=mat.nnz) for key,mat in mats.items()]).to_csv(
                       target/"feature_coverage.csv",index=False)

    # Preserve ontology-derived ancestry separately; the model never loads this output.
    sys.path.insert(0,str(EXPERIMENTS/"src"))
    from prepare_labels import read_ontology
    sys.path.pop(0)
    ont,alt,parent,ontology_version=read_ontology(raw("ontology"))
    from functools import lru_cache
    @lru_cache(None)
    def ancestors(term):
        found=set()
        todo=list(parent.get(term,()))
        while todo:
            p=todo.pop()
            if p not in found:
                found.add(p)
                todo.extend(parent.get(p,()))
        return found
    ancestor_rows={(g,b,a) for g,b,t in labels[["gene_id","namespace","GO_id"]].itertuples(index=False,name=None)
                   for a in ancestors(alt.get(t,t)) if a not in {"GO:0008150","GO:0003674","GO:0005575"}
                   and a in ont and ont[a].get("is_obsolete")!="true"}
    observed=set(labels[["gene_id","namespace","GO_id"]].itertuples(index=False,name=None))
    aux=ancestor_rows-observed
    pd.DataFrame(sorted(aux),columns=["gene_id","namespace","derived_GO_id"]).to_parquet(
        target/"auxiliary_ancestor_proxy_labels.parquet",index=False)
    inputs["domain_input_audit_receipt"]={"expected_verified_feature_sha256":v11_data["inputs"]["features"]["sha256"]}
    save_json(target/"model_inputs.json",dict(inputs=inputs,genome=n,development=len(dev),ontology_version=ontology_version,
              labels="filtered_snapshot_proxy_unresolved_directness",auxiliary_derived_pairs=len(aux),ortholog=orth_raw,
              pan_unique_B73_pairs=len(pairs),pan_duplicate_hit_rows=len(pe)-len(pairs),historical_test_label_access=False))
    bundle=dict(genes=genes,matrices=mats,feature_keys=feature_keys,pan_size=pan_size,
                labels=labels,dev=dev,unknown=unknown,term_names=term_names,groups=cfgs,assignments=assignments)
    joblib.dump(bundle,target/"feature_bundle.joblib",compress=3)
    print(pd.DataFrame(audit).to_string(index=False),flush=True)


if __name__=="__main__":
    main()

