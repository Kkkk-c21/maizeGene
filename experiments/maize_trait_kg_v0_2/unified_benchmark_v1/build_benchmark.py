from collections import defaultdict
from pathlib import Path
import hashlib
import json
import re
import sys

import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
V2=OUT.parent
EX=V2.parent
M=EX/"multi_trait_prediction_v1"
V1=EX/"maize_trait_kg_v0_1"
K=M/"known_knowledge_retrieval_benchmark_v1"
REG=M/"independent_benchmark_preparation_v1"
GO=M/"GO_functional_ranking_full_v1"
F=M/"GO_A2_INM_fusion_validation_v1"
DA=M/"flowering_DTA_LOO_and_label_expansion_v1/task_A"
FLOW=M/"flowering_A2_INM_fusion_v1/stage1_label_registry.csv"
KS=M/"kernel_development_INM_v1/candidate_ranking_20261125_v1/validation/splits_100.json"
TS=M/"tassel_branch_number_INM_v1/validation/splits_100.json"
META=EX/"gene_trait_v1/external_gwas_audit/gwas_evidence_levels.csv"
ATLAS_DEPS=EX/"gene_trait_v1/feature_enrichment_v0_6/data/gwas/study_dependencies.csv"
RA=V2/"associated_traits_admission/associated_traits_record_audit.csv"
PRIOR=V2/"literature_genetics_joint_v1/literature_seed_admission.csv"
LABELS_V1=V1/"gene_trait_evidence.csv"
VT=V1/"trait_registry.csv"
QTL=V2/"cubic_qtl_registry.csv"
GENES=V2/"multiomics_ranking_v1/gene_multiomics_features/gene_index_coverage.csv"
IDMAP=F/"audit/strict_common_identity.csv"
K_RAG=EX/"rag_gene_ranking_v1/rag_gene_ranking_v2/results/A0_A1_all44303.csv"
T_RAG=M/"tassel_branch_number_RAG_v1/results/TBN_RAG_A0_A1_all44303.csv"
ID5=r"Zm00001eb\d{6}"
META_STUDY={"10.1038/s41588-022-01262-1","10.1038/s41467-023-41022-1"}
OUTPUTS=["benchmark_eligibility.csv","benchmark_labels.csv","benchmark_splits.csv","model_comparability.csv"]
GO_SCORE_MANIFEST=GO/"audit/output_hashes.json"
GO_VALIDATION=GO/"audit/final_independent_validation.json"
GO_METHODS=GO/"audit/evaluation_completed.json"
GO_ROUND_METADATA=GO/"recall_per_round.csv"
NAMES={"kernel":"kernel_development","TBN":"tassel_branch_number"}
SCOPE={
    "kernel_development":"defective or arrested kernel/embryo/endosperm development, not grain mass",
    "tassel_branch_number":"direct perturbation of maize tassel branch number, separate from tassel length",
    "hundred_kernel_weight":"mass per 100 maize kernels, no other weight units or vigor proxies",
    "seedling_survival_after_drought":"seedling survival after water withholding and rewatering; keep dose/stage",
    "plant_height_mature":"mature maize plant height; height landmark may vary; separate vegetative height and ear height",
    "ear_length":"maize ear length; separate ear weight, diameter and row number",
    "ear_height":"maize ear insertion height, separate from total plant height",
    "leaf_angle":"mature-plant leaf angle; juvenile angle excluded; leaf number and geometry kept separately",
    "days_to_anthesis":"historical 5-gene calendar anthesis cohort; starting time/threshold are not fully harmonized",
    "days_to_tassel":"calendar tassel emergence endpoint; threshold varies",
}

def read(path,**opts):
    return pd.read_csv(path,encoding="utf-8-sig",dtype=str,keep_default_na=False,low_memory=False,**opts)

def yes(value):
    return str(value).strip().lower() in {"true","yes","1"}

def encoded(items):
    return "|".join(sorted({str(x) for x in items if str(x)}))

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for c in iter(lambda:f.read(1<<20),b""):
            h.update(c)
    return h.hexdigest()

def signature(ids):
    return hashlib.sha256("\n".join(sorted(ids)).encode()).hexdigest()

def load_json(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))

def genes(s):
    return set(re.findall(ID5,str(s)))

def sources(*args):
    return {d.rstrip(".,") for s in args for d in re.findall(r"10\.\d{4,9}/[-\w./();]+",str(s).lower())}

def valid5(x):
    return str(x) if re.fullmatch(ID5,str(x)) else ""

def pmids(s):
    return {x for x in re.split(r"[|;,\s]+",str(s)) if re.fullmatch(r"\d{5,9}",x)}

def case_scope(row,trait):
    if trait=="seedling_survival_after_drought":
        return bool(re.search(r"rewater|re-water|recover|复水|恢复供水",row.condition+" "+row.result_zh+" "+row.source_excerpt,
                              re.I))
    if trait=="leaf_angle":
        return bool(re.search(r"matur|成熟|成株",row.condition,re.I))
    return True

def build_labels(network,full):
    labels=[]
    intake=read(RA)
    assert len(intake)==413 and intake.evidence_id.is_unique
    previous=read(PRIOR)
    prev_by_id=previous.loc[previous.row_type.eq("intake_record")].set_index("record_id")
    raw_ids=set()
    for r in intake.itertuples(index=False):
        label_id="intake:"+r.evidence_id
        row=prev_by_id.loc[r.evidence_id]
        if yes(r.candidate_training_positive_exact_endpoint):
            assert not yes(r.reserve_group_quarantined)
        trait=r.canonical_endpoint_id
        g=valid5(r.strict_gene_id_v5) if yes(r.strict_v5_mapping) else ""
        role=("functional_positive_candidate" if yes(r.training_quality_positive_any_role) else
              "no_difference_observation" if r.effect_outcome_class.startswith("no_") else
              "association_allele_comparison" if r.assay_category=="genetic_association_or_allele_substitution" else
              "other_unadmitted_observation")
        panel=(trait in SCOPE and trait!="days_to_anthesis" and case_scope(r,trait))
        labels.append(dict(label_id=label_id,trait_id=trait,evidence_layer="functional",label_role=role,
            gene_id_v5=g,reported_v5=r.b73_gene_id,original_gene_id=r.old_ids_from_provider_basis,
            gene_symbol=r.gene_as_reported,mapping_status=r.b73_v5_mapping_audit_status,
            doi=r.doi,pmid=r.pmid,source_file=str(RA),source_locator=f"evidence_id={r.evidence_id}; source row {r.source_csv_row}",
            observation_id=r.evidence_id,measurement=r.trait_as_reported,condition=r.condition,
            source_group_seed_allowed=bool(panel and g and yes(row.literature_functional_admitted) and not yes(r.reserve_group_quarantined)),
            provenance_stage="current_adjudicated_intake",historical_exposure=yes(r.history_development_gene_seen) or yes(r.history_development_publication_seen),
            quarantine=yes(r.reserve_group_quarantined),reserve_candidate=yes(r.candidate_frozen_evaluation_reserve),
            leakage_risk=r.knowledge_exposure_review,independent_function_test_approved=bool(yes(r.independent_evaluation_approved))))
        raw_ids.add(r.evidence_id)
    hist=read(LABELS_V1,usecols=["trait_id","gene_id_v5","gene_id_original","gene_symbol","phenotype","doi",
          "source_identifier","unified_evidence_class","strict_v5_mapping","allow_reliable_training_positive",
          "source_file","source_record_locator","knowledge_leakage_risk"])
    hist=hist[hist.unified_evidence_class.eq("F")]
    for row,r in enumerate(hist.itertuples(index=False),1):
        doi=encoded(sources(r.doi,r.source_identifier)-META_STUDY)
        g=valid5(r.gene_id_v5) if yes(r.strict_v5_mapping) else ""
        role="functional_prior_record"
        use=bool(g and doi and yes(r.allow_reliable_training_positive) and r.trait_id in SCOPE
                 and r.trait_id!="days_to_anthesis")
        labels.append(dict(label_id=f"v01F:{row}",trait_id=r.trait_id,evidence_layer="functional",label_role=role,
            gene_id_v5=g,original_gene_id=r.gene_id_original,gene_symbol=r.gene_symbol,
            mapping_status="strict_v5" if g else "unresolved_or_not_strict",doi=doi,pmid="",
            source_file=str(LABELS_V1),source_locator=f"{r.source_file} / {r.source_record_locator}",
            measurement=r.phenotype,source_group_seed_allowed=use,
            provenance_stage="v01_functional_registry",historical_exposure=True,quarantine=False,
            reserve_candidate=False,leakage_risk=r.knowledge_leakage_risk,independent_function_test_approved=False))
    old=read(REG/"positive_evidence_registry.csv")
    assert old.groupby("trait").size().to_dict()=={"TBN":57,"kernel":62}
    for r in old.itertuples(index=False):
        labels.append(dict(label_id=f"author:{r.trait}:{r.original_gene_id}",trait_id=NAMES[r.trait],
            evidence_layer="historical_label",label_role="author_positive_prior_knowledge",gene_id_v5=valid5(r.gene_id_v5),
            original_gene_id=r.original_gene_id,gene_symbol=r.gene_symbol,mapping_status=r.strict_v5_mapping,
            doi=r.candidate_original_paper_DOI,pmid=r.candidate_original_paper_PMID,source_file=str(REG/"positive_evidence_registry.csv"),
            source_locator=f"record_id={r.record_id}",measurement="author-defined phenotype; single-gene validation varies",
            source_group_seed_allowed=False,provenance_stage="historical_development",
            historical_exposure=True,quarantine=False,reserve_candidate=False,
            leakage_risk=r.target_knowledge_risk_state,independent_function_test_approved=False))
    tcontrols=set()
    for r in load_json(TS):
        tcontrols.update(r["train_control_ids"]);tcontrols.update(r["test_control_ids"])
    assert len(tcontrols)==63
    v4v5=read(IDMAP).set_index("gene_id_original").gene_id_v5.to_dict()
    for x in sorted(tcontrols):
        labels.append(dict(label_id=f"control:TBN:{x}",trait_id="tassel_branch_number",
            evidence_layer="historical_label",label_role="historical_unlabelled_control_never_true_negative",
            gene_id_v5=v4v5.get(x,""),original_gene_id=x,source_file=str(TS),source_locator="train_control_ids / test_control_ids",
            source_group_seed_allowed=False,provenance_stage="historical_development",historical_exposure=True,
            quarantine=False,reserve_candidate=False,independent_function_test_approved=False))
    ft=read(FLOW)
    for r in ft.loc[ft.cohort.isin(["AUTHOR_CONTROL34","AUTHOR_POS34","AUTHOR_POSITIVE34"])].drop_duplicates(
            ["original_gene_id","original_author_label"]).itertuples(index=False):
        p=r.original_author_label=="1"
        labels.append(dict(label_id=f"flower-author:{r.original_gene_id}",trait_id="flowering_time",
            evidence_layer="historical_label",label_role="author_positive_prior_knowledge" if p else "historical_unlabelled_control_never_true_negative",
            gene_id_v5=valid5(r.current_strict_gene_id_v5),original_gene_id=r.original_gene_id,gene_symbol=r.symbol,doi=r.modern_primary_DOI,
            pmid=r.modern_primary_PMID,source_file=str(FLOW),source_locator=f"cohort={r.cohort}; id={r.original_gene_id}",
            source_group_seed_allowed=False,provenance_stage="historical_development",historical_exposure=True,
            quarantine=False,reserve_candidate=False,independent_function_test_approved=False))
    cohort=read(DA/"core_DTA5_frozen.csv")
    assert len(cohort)==5
    for r in cohort.itertuples(index=False):
        labels.append(dict(label_id=f"DTA-core:{r.original_gene_id}",trait_id="days_to_anthesis",
            evidence_layer="functional",label_role="curated_calendar_dta_endpoint_case",gene_id_v5=r.gene_id_v5,
            original_gene_id=r.original_gene_id,gene_symbol=r.curated_symbol,doi=r.primary_doi,pmid=r.primary_pmid,
            source_file=str(DA/"core_DTA5_frozen.csv"),source_locator=r.source_locator,
            measurement=r.phenotype_threshold_and_origin,source_group_seed_allowed=True,
            provenance_stage="historical_DTA5_development",historical_exposure=True,quarantine=False,
            reserve_candidate=False,leakage_risk=r.GO_leakage_flag,independent_function_test_approved=False))
    f=pd.DataFrame(labels)
    assert f.label_id.is_unique and not f.independent_function_test_approved.any()
    for c in ("source_group_seed_allowed","quarantine","reserve_candidate"):
        f[c]=f[c].fillna(False)
    f["present_44303"]=f.gene_id_v5.isin(full)
    f["present_INM_common"]=f.gene_id_v5.isin(network)
    for c in ["gene_id_v5","original_gene_id","doi","pmid"]:
        f[c]=f[c].fillna("")
    return f

def publication_groups(frame):
    p={}
    def root(x):
        p.setdefault(x,x)
        while p[x]!=x:
            p[x]=p[p[x]]
            x=p[x]
        return x
    def link(x,y):
        a,b=root(x),root(y)
        p[max(a,b)]=min(a,b)
    # Author label sheets document source history, not independently adjudicated
    # primary assays. Group using primary provenance in F and the intake.
    for row in frame[frame.evidence_layer.eq("functional")].itertuples(index=False):
        g=row.gene_id_v5
        pub=sorted(sources(row.doi)-META_STUDY)
        pm=sorted(pmids(row.pmid))
        identifiers=["DOI:"+x for x in pub]+["PMID:"+x for x in pm]
        if g:
            identifiers.insert(0,"GENE:"+g)
        if not identifiers:
            continue
        for x in identifiers[1:]:
            link(identifiers[0],x)
        root(identifiers[0])
    block=defaultdict(list)
    for key in list(p):
        block[root(key)].append(key)
    ids={x:"SOURCE-"+signature(nodes)[:12] for nodes in block.values() for x in nodes}
    return ids

def apply_groups(frame,groups):
    def look(row):
        if row.gene_id_v5 and "GENE:"+row.gene_id_v5 in groups:
            return groups["GENE:"+row.gene_id_v5]
        pub=sorted(sources(row.doi)-META_STUDY)
        return next((groups["DOI:"+x] for x in pub if "DOI:"+x in groups),"")
    frame["source_component_id"]=[look(r) for r in frame.itertuples(index=False)]
    held=set(frame.loc[frame.quarantine,"source_component_id"])-{""}
    # Transitive paper/gene links to a pre-reserved independent lead are
    # quarantined across all traits, even if the other observation was admitted.
    more=frame.source_component_id.isin(held)
    frame["source_group_quarantine"]=(frame.quarantine|more)
    frame["source_group_seed_allowed"]=frame.source_group_seed_allowed & ~frame.source_group_quarantine
    return frame

def model_row(bench,trait,model,comparison_status,label_basis,restriction,score_source="",candidate_set="",metric=""):
    return dict(benchmark_id=bench,trait_id=trait,model=model,comparison_status=comparison_status,
                label_basis=label_basis,restriction=restriction,score_source=score_source,
                candidate_set_id=candidate_set,metric_if_later_evaluated=metric)

def eligibility_row(bench,trait,tier,status,usable,training,candidates,models,reason,need,**more):
    return dict(benchmark_id=bench,trait_id=trait,tier=tier,status=status,usable_test_positive_genes=usable,
                training_seed_genes=training,candidate_space=candidates,legal_models=models,knowledge_or_source_risk=reason,
                missing_to_expand=need,**more)

def manifest(bench,trait,split,cand,source,policy,train,test,status="FROZEN",cache="",**extra):
    return dict(row_type="candidate_manifest",benchmark_id=bench,trait_id=trait,split_id=split,fold_status=status,
        candidate_count=len(cand),candidate_ids_sha256_sorted_lf=signature(cand),candidate_index_source=str(source),
        candidate_rule=policy,train_genes=len(train),test_genes=len(test),score_cache_path=str(cache),**extra)

def split_row(bench,trait,split,r,role,usable):
    return dict(row_type="label_assignment",benchmark_id=bench,trait_id=trait,split_id=split,label_id=r.label_id,
                gene_id_v5=r.gene_id_v5,original_gene_id=r.original_gene_id,source_component_id=r.source_component_id,
                assignment=role,scorable_in_frozen_space=usable)

def cached_protocols(labels,allgenes,net_order):
    e,m,s=[],[],[]
    sources_read=[]
    ll={r.label_id:r for r in labels.itertuples(index=False)}
    full=set(allgenes)
    network=set(net_order)
    retrieval=read(K/"retrieval_positive_ranks.csv")
    retrieval=retrieval[retrieval.method.eq("A0")]
    for code,model_file in [("kernel",K_RAG),("TBN",T_RAG)]:
        trait=NAMES[code]
        audited=retrieval[retrieval.trait.eq(code)]
        expected=(62,60) if code=="kernel" else (57,53)
        models=read(model_file,usecols=["gene_id_v5","A0_score" if code=="kernel" else "card_similarity","A1_score"])
        assert models.gene_id_v5.is_unique and set(models.gene_id_v5)==full
        assert np.isfinite(models.iloc[:,1:].astype(float)).all().all()
        test=audited[audited.included_in_fixed_denominator.map(yes)]
        assert (len(audited),len(test))==expected
        assert test.gene_id_v5.is_unique and set(test.gene_id_v5)<=full
        bench=f"K1:{code}:A0_A1_retrieval"
        s.append(manifest(bench,trait,"fixed",full,GENES,"all B73 v5 ids, no seed removal",[],test.gene_id_v5,
                          cache=model_file,original_test_count=len(audited),scorable_test_count=len(test),
                          cutoffs="20|50|100|500|1000",metric_rule="known-answer Hit and Recall; fixed mapped denominator; report original coverage"))
        for r in audited.itertuples(index=False):
            label=ll[f"author:{code}:{r.original_gene_id}"]
            s.append(split_row(bench,trait,"fixed",label,"query_positive" if yes(r.included_in_fixed_denominator) else "omitted_unmapped",yes(r.included_in_fixed_denominator)))
        e.append(eligibility_row(bench,trait,"K1_known_retrieval","READY_CACHED",len(test),0,len(full),"A0|A1",
             "current cards, GO and indexed papers may contain these known answers; author positives are historically exposed",
             "label-independent frozen feature snapshot and independent functional cohort for predictive validation",
             raw_positive_genes=len(audited),folds=1,unique_test_genes=len(test)))
        for model in ("A0","A1","A2_final","INM_full_seed","B0-B5","L0-L4"):
            ok=model in ("A0","A1")
            m.append(model_row(bench,trait,model,"FAIR_CACHED_KNOWN_RETRIEVAL_ONLY" if ok else "EXCLUDED_PROTOCOL_MISMATCH",
                  "historical_author_known_positives","no model training for A0/A1; full-seed or region/candidate differences exclude other outputs",
                  str(model_file) if ok else "",bench+"::fixed","Hit/Recall at fixed K; current knowledge retrieval" if ok else ""))
        sources_read.append(model_file)
    # Validate each historical split against its source labels and against
    # cached arrays indexed by the frozen sorted v5 network manifest.
    declared=load_json(GO/"config/fixed_splits_with_mapping.json")
    assert len(declared)==200
    split_sources={"kernel":{x["repeat"]:x for x in load_json(KS)},"TBN":{x["repeat"]:x for x in load_json(TS)}}
    go_audit=load_json(GO_VALIDATION)
    assert go_audit["status"]=="PASS" and go_audit["all200folds_denominators_and_score_hashes_verified"] is True
    go_hashes={name.replace("\\","/"): value for name,value in load_json(GO_SCORE_MANIFEST).items()}
    go_methods=load_json(GO_METHODS)["methods"]
    metadata=read(GO_ROUND_METADATA,usecols=["trait","repeat","method","candidate_count","mapped_train_positive",
                                           "original_test_denominator","mapped_test_denominator"])
    assert len(metadata)==200*len(go_methods) and not metadata.duplicated(["trait","repeat","method"]).any()
    go_metadata=dict(tuple(metadata.groupby(["trait","repeat"])))
    assert len(go_metadata)==200
    for code,trait in NAMES.items():
        grp=[x for x in declared if x["trait"]==code]
        assert len(grp)==100
        bench=f"K2:{code}:conditional_holdout"
        go_bench=f"K3:{code}:full_genome_conditional"
        scopes=[]
        alltest=set()
        seen_folds=set()
        for fold in grp:
            n=fold["repeat"]
            old=split_sources[code][n]
            train,test=set(fold["train_v5"]),set(fold["test_v5"])
            tr4,te4=set(fold["train_original_ids"]),set(fold["test_original_ids"])
            assert tr4==set(old["train_ids" if code=="kernel" else "train_positive_ids"])
            assert te4==set(old["test_ids" if code=="kernel" else "test_positive_ids"])
            assert tr4.isdisjoint(te4) and train.isdisjoint(test) and test<=network and train<=network
            p=F/f"per_round/{code}_{n:03d}_common_scores.npz"
            cp=load_json(F/f"evaluation/{code}_{n:03d}_checkpoint.json")
            assert sha(p)==cp["score_cache_SHA256"]
            with np.load(p,allow_pickle=False) as z:
                ix=z["candidate_common_indices"]
                assert ix.ndim==1 and len(np.unique(ix))==len(ix)
                cand={net_order[i] for i in ix}
                assert cand==network-train and test<=cand
                fields={"A1","A2","GO_E","INM","A1_INM","A2_INM"}
                assert fields<=set(z.files)
                assert all(z[k].shape==ix.shape and np.isfinite(z[k]).all() for k in fields)
            assert len(te4)==fold["original_test_denominator"] and len(test)==fold["mapped_test_denominator"]
            scopes.append((len(train),len(test),len(cand)))
            alltest.update(test)
            seen_folds.add(signature(te4))
            name=f"repeat_{n:03d}"
            s.append(manifest(bench,trait,name,cand,IDMAP,"sorted v5 network universe minus mapped training positives",
                              train,test,cache=p,cache_sha256=cp["score_cache_SHA256"],original_train_count=len(tr4),
                              original_test_count=len(te4),scorable_test_count=len(test),
                              cutoffs="20|50|100|500|1000",
                              metric_rule="expected inclusion for boundary ties; mapped denominator plus raw coverage lower bound",
                              source_label_split=str(KS if code=="kernel" else TS)))
            go_cand=full-train
            meta=go_metadata[(code,str(n))]
            assert set(meta.method)==set(go_methods)
            assert len(go_cand)==fold["candidate_count"] and test<=go_cand
            for column,value in [("candidate_count",len(go_cand)),("mapped_train_positive",len(train)),
                                 ("original_test_denominator",len(te4)),("mapped_test_denominator",len(test))]:
                assert set(meta[column])=={str(value)}
            go_cache=f"per_round/{code}_{n:03d}_all44303.csv.gz"
            go_score=GO/go_cache
            assert sha(go_score)==go_hashes[go_cache]
            if n==1:
                example=read(go_score,usecols=["gene_id_v5","training_positive_excluded"])
                assert example.gene_id_v5.is_unique and set(example.gene_id_v5)==full
                excluded=set(example.loc[example.training_positive_excluded.map(yes),"gene_id_v5"])
                assert excluded==train
            s.append(manifest(go_bench,trait,name,go_cand,GENES,"full v5 universe minus mapped training positives",
                              train,test,cache=go_score,cache_sha256=go_hashes[go_cache],original_train_count=len(tr4),
                              original_test_count=len(te4),scorable_test_count=len(test),cutoffs="20|50|100|500|1000",
                              metric_rule="expected inclusion for boundary ties; mapped denominator plus raw coverage lower bound",
                              source_label_split=str(KS if code=="kernel" else TS)))
            for bucket,values in [("train",tr4),("test",te4)]:
                for old in sorted(values):
                    label=ll[f"author:{code}:{old}"]
                    usable=label.gene_id_v5 in (train if bucket=="train" else test)
                    s.append(split_row(bench,trait,name,label,bucket if usable else bucket+"_omitted_mapping",usable))
                    s.append(split_row(go_bench,trait,name,label,bucket if usable else bucket+"_omitted_mapping",usable))
        scopes=np.asarray(scopes)
        show=lambda k:f"{scopes[:,k].min()}–{scopes[:,k].max()}"
        names="A1|A2|GO-E|INM|A1+INM|A2+INM"
        e.append(eligibility_row(bench,trait,"K2_current_knowledge_conditional_holdout","READY_CACHED",show(1),show(0),show(2),names,
            "models share target/seed space per fold; current GO/cards can expose test function; random repeats reuse the same positive genes",
            "source-isolation or independent study evaluation requires different folds/features",
            raw_positive_genes=len({r.original_gene_id for r in ll.values() if r.label_id.startswith("author:"+code+":")}),
            folds=100,unique_label_partitions=len(seen_folds),unique_test_genes=len(alltest)))
        for method in names.split("|"):
            m.append(model_row(bench,trait,method,"FAIR_CACHED_CONDITIONAL_RANKING_ONLY","same historical positive folds",
                "current-knowledge recovery only; no full-seed ranking or TBN control recoding as confirmed negative",
                str(F/"per_round"),bench,"boundary tie expected Recall/AP, original coverage separate"))
        for method in ("A0_other_protocol","A2_final","INM_final","B0-B5","L0-L4"):
            m.append(model_row(bench,trait,method,"EXCLUDED_NO_ALIGNED_SCORES","same historical positive folds",
                "no aligned score cache in this benchmark, or existing scores used all seeds"))
        e.append(eligibility_row(go_bench,trait,"K3_current_knowledge_full_genome_holdout","READY_CACHED",
            show(1),show(0),f"{len(full)-scopes[:,0].max()}–{len(full)-scopes[:,0].min()}","|".join(go_methods),
            "full genome scope distinct from the network common set; current GO and cards can expose functional answers",
            "feature provenance and an independent cohort needed for prediction claims",
            raw_positive_genes=len({r.original_gene_id for r in ll.values() if r.label_id.startswith("author:"+code+":")}),
            folds=100,unique_label_partitions=len(seen_folds),unique_test_genes=len(alltest)))
        rag_file=K_RAG if code=="kernel" else T_RAG
        for method in go_methods:
            m.append(model_row(go_bench,trait,method,"FAIR_CACHED_CONDITIONAL_RANKING_ONLY","same historical positive folds",
                "fixed full-genome universe per fold, current-knowledge recovery only",
                str(rag_file if method in ("A0","A1") else GO/"per_round"),go_bench,
                "tie-aware Recall/AP, original coverage separate"))
        for method in ("INM","A2+INM","A2_final","B0-B5","L0-L4"):
            m.append(model_row(go_bench,trait,method,"EXCLUDED_NO_ALIGNED_SCORES","same historical positive folds",
                "available network, regional or full-seed scores do not share this candidate universe and protocol"))
    # The frozen flowering DTA5 case experiment predates this benchmark.
    fcase=read(DA/"heldout_gene_ranks_5folds.csv")
    dmap=read(DA/"common_identity_all25290.csv")
    universe=set(dmap.gene_id_v5)
    assert len(universe)==25290 and set(fcase.fold)==set("12345")
    dta_set=set(labels.loc[labels.label_id.str.startswith("DTA-core:"),"gene_id_v5"])
    dtamethods=sorted(set(fcase.method))
    bench="K2:DTA5:calendar_case_LOO"
    for n,frame in fcase.groupby("fold",sort=True):
        assert sorted(frame.method)==dtamethods and frame.heldout_v5.nunique()==1 and frame.train_v5.nunique()==1
        d=frame.iloc[0]
        train=set(d.train_v5.split("|")); test={d.heldout_v5}
        assert len(train)==4 and train|test==dta_set and train.isdisjoint(test)
        score=DA/f"per_fold/fold{n}_all25286_scores.csv.gz"
        df=read(score)
        cand=universe-train
        assert test<=cand and df.gene_id_v5.is_unique and set(df.gene_id_v5)==cand and set(dtamethods)<=set(df)
        s.append(manifest(bench,"days_to_anthesis","loo_"+n,cand,DA/"common_identity_all25290.csv",
              "case-specific common identity minus four training genes",train,test,cache=score,cache_sha256=sha(score),
              original_train_count=4,original_test_count=1,scorable_test_count=1,
              cutoffs="20|50|100|500",metric_rule="case-level rank and tie expectation only; no stable predictive estimate"))
        for r in labels[labels.label_id.str.startswith("DTA-core:")].itertuples(index=False):
            s.append(split_row(bench,"days_to_anthesis","loo_"+n,r,"test" if r.gene_id_v5 in test else "train",True))
        sources_read.append(score)
    e.append(eligibility_row(bench,"days_to_anthesis","K2_current_knowledge_conditional_holdout","READY_CACHED_CASE_ONLY",
        1,4,25286,encoded(dtamethods),
        "five historical calendar anthesis cases; possible direct GO/card answers; only descriptive",
        "more uniform DTA50 with origin, threshold and photoperiod plus independently verifiable labels",raw_positive_genes=5,folds=5,unique_test_genes=5))
    for name in dtamethods:
        m.append(model_row(bench,"days_to_anthesis",name,"FAIR_CACHED_CASE_RANKS_ONLY","one historical gene per fold",
            "measurement protocol and knowledge exposure limit inference",str(DA/"per_fold"),bench,"case rank / tie-aware TopK"))
    return e,m,s,sources_read

def source_grouped(labels,network):
    e,m,s=[],[],[]
    core=labels[labels.source_group_seed_allowed & labels.present_44303 &
                labels.source_component_id.ne("") & labels.doi.ne("")]
    ids={r.gene_id_v5:r for r in labels.itertuples(index=False) if r.gene_id_v5}
    for trait,scope in SCOPE.items():
        frame=core[core.trait_id.eq(trait)].sort_values("label_id")
        # Preserve multiple evidence records, but count each gene once per endpoint.
        geneset=frame.drop_duplicates("gene_id_v5")
        assert frame.groupby("gene_id_v5").source_component_id.nunique().le(1).all()
        scopes=[]
        unique=set()
        bench="S:"+trait+":gene_paper_components"
        for j,(source,group) in enumerate(geneset.groupby("source_component_id",sort=True),1):
            train=geneset[geneset.source_component_id.ne(source)]
            test=set(group.gene_id_v5)
            tr=set(train.gene_id_v5)
            tr_net=tr&network
            test_net=test&network
            if not (len(tr_net)>=2 and test_net and tr.isdisjoint(test)):
                continue
            assert source not in set(train.source_component_id)
            assert set().union(*(sources(x) for x in group.doi)).isdisjoint(
                       set().union(*(sources(x) for x in train.doi)))
            fold=f"paper_component_{j:02d}"
            cand=network-tr_net
            assert test_net<=cand
            s.append(manifest(bench,trait,fold,cand,IDMAP,
                "25,289 universe minus covered training positives; quarantine never seeded",tr_net,test_net,
                status="LABEL_SPLIT_FROZEN_UNSCORED",heldout_source_component=source,
                original_train_count=len(tr),original_test_count=len(test),scorable_test_count=len(test_net),
                global_exclusion_rule="when building any inputs for this split, exclude all labels with heldout source_component_id across endpoints",
                cutoffs="50|100|500|1000",metric_rule="future conditional case diagnostic; mapped and full label denominators separately"))
            for bucket,z in [("train",train),("test",group)]:
                for r in z.itertuples(index=False):
                    inside=r.gene_id_v5 in network
                    s.append(split_row(bench,trait,fold,r,bucket if inside else bucket+"_outside_common",inside))
            scopes.append((len(tr_net),len(test_net),len(cand)))
            unique|=test_net
        def fmt(j):
            if not scopes:
                return 0
            xx=sorted({r[j] for r in scopes})
            return str(xx[0]) if len(xx)==1 else f"{xx[0]}–{xx[-1]}"
        ready=bool(scopes)
        e.append(eligibility_row(bench,trait,"S_paper_gene_source_split",
            "LABEL_SPLIT_FROZEN_SCORES_PENDING" if ready else "BLOCKED_NO_ELIGIBLE_LABEL_SPLIT",fmt(1),fmt(0),fmt(2),
            "random comparator available by design; INM-N conditional after fold scoring and provenance audit" if ready else "",
            "source grouping isolates seeds; GO, A2 cards, extant INM research provenance remain unverified for heldout answers",
            "fold-aligned frozen INM-N scores plus channel provenance audit; source- and time-isolated GO/cards for A2/L as applicable",
            phenotype_scope=scope,strict_functional_genes_in_cohort=len(geneset),
            source_components=geneset.source_component_id.nunique(),raw_positive_genes=len(geneset),
            folds=len(scopes),unique_test_genes=len(unique)))
        m.append(model_row(bench,trait,"random_baseline","PROTOCOL_READY_UNSCORED" if ready else "BLOCKED_LABELS",
            "strict functional genes, leave one connected component out","candidate list is fixed; benchmark only prepared this turn","",bench,"future conditional Recall"))
        m.append(model_row(bench,trait,"INM-N","CONDITIONAL_NEEDS_PER_FOLD_SCORES_AND_NETWORK_PROVENANCE" if ready else "BLOCKED_LABELS",
            "strict functional grouped split","requires seed-specific scoring on these exact folds and documentation of network/target data reuse","",bench,"future conditional Recall"))
        for name,reason in [
             ("A0/A1/A2","static text/GO may reveal functional answers; A2 requires fold-matched scores"),
             ("INM-SD","author TBN distance features require reconstruction from fold-specific seeds; cached folds differ"),
             ("B0-B5","frozen interval-ranking experiment uses a different candidate universe and support-group estimand"),
             ("L0-L4","final all-seed outputs use full evidence and, for genetic branches, potentially overlapping association evidence")]:
            m.append(model_row(bench,trait,name,"EXCLUDED_EXISTING_SCORES", "strict functional grouped split",reason))
    return e,m,s

WEAK=M/"kernel_TBN_evidence_weighted_optimization_v1/weak_seed_execution_20261127_v2/results/weak_seed_admission_all560.csv"
FLOW_GWAS=EX/"gene_trait_v1/flowering_readiness_v0_1/flowering_gwas_evidence.csv"
FLOW_DEPS=EX/"gene_trait_v1/flowering_readiness_v0_1/flowering_ld_independence.csv"
EXTERNAL_PREV=REG/"validation_cohort_candidates.csv"
ASSOCIATED_LABEL_DIR=V2/"associated_traits_admission"

def genetic_rows():
    lex=read(VT)
    lex=lex[lex.record_scope.eq("GWAS_EXTENSION")].copy()
    lex["key"]=lex.trait_id.str.removeprefix("gwas:")
    lookup=lex.set_index("key")[["canonical_trait_id","crosswalk_status"]].to_dict("index")
    d=read(META,usecols=["source_tsv_line","study_id","pmid","population_original","sample_size_original",
        "environment_original","sampling_year_original","trait_accession","atlas_trait",
        "b73_v4_chr_original","b73_v4_pos_1based","b73_v5_coordinate_chr","b73_v5_coordinate_pos_1based",
        "study_significance_status","p_value_original","mapped_candidate_gene_ids","priority_single_intragenic_gene_ids"])
    assert len(d)==43015 and d.source_tsv_line.is_unique and len(set(d.trait_accession))==321
    labels=[]
    for row in d.itertuples(index=False):
        meta=lookup.get(row.trait_accession,{})
        canonical=meta.get("canonical_trait_id","")
        if row.trait_accession=="PPTO:0000577":
            canonical="salt_tolerance"
        labels.append(dict(label_id="atlas:"+row.source_tsv_line,trait_id="atlas:"+row.trait_accession,
             related_trait_id=canonical,endpoint_crosswalk_status=meta.get("crosswalk_status","UNRESOLVED"),
             evidence_layer="genetic",label_role="reported_association_marker_not_causal",
             measurement=row.atlas_trait,source_file=str(META),source_locator=f"source_tsv_line={row.source_tsv_line}",
             pmid=row.pmid,association_study_id=row.study_id,declared_population=row.population_original,
             declared_n=row.sample_size_original,condition=row.environment_original+" "+row.sampling_year_original,
             coordinate_agpv4=f"{row.b73_v4_chr_original}:{row.b73_v4_pos_1based}",
             coordinate_v5=(f"{row.b73_v5_coordinate_chr}:{row.b73_v5_coordinate_pos_1based}" if row.b73_v5_coordinate_chr else ""),
             reported_significance=row.p_value_original,statistic_scope=row.study_significance_status,
             association_candidate_v5_ids=row.mapped_candidate_gene_ids,
             priority_candidate_v5_ids=row.priority_single_intragenic_gene_ids,
             independent_genetic_test_approved=False,
             leakage_risk="study accession and position are not independent groups; sample and LD boundaries unverified"))
    q=read(QTL)
    assert q.qtl_type.value_counts().to_dict()=={"hQTL":421,"sQTL":355}
    for r in q.itertuples(index=False):
        labels.append(dict(label_id=r.qtl_id,trait_id=r.trait_id,related_trait_id=r.trait_id,evidence_layer="genetic",
            label_role="author_association_interval_not_causal",source_file=str(QTL),source_locator=r.qtl_id,
            doi=r.publication_doi,measurement=r.trait_definition,reported_significance=r.original_p or r.original_lrt,
            statistic_scope=r.threshold_consistency,coordinate_agpv3=f"{r.chromosome}:{r.start_agpv3}-{r.end_agpv3}",
            declared_population=r.study_population_group,association_study_id=r.publication_doi,
            region_group_id=r.evaluation_group_id,condition=r.interval_definition,
            independent_genetic_test_approved=False,
            leakage_risk="shared CUBIC population; conservative overlap group is not a verified LD block"))
    w=read(WEAK)
    admitted=w[w.admitted.map(yes)]
    for row in admitted.itertuples(index=False):
        labels.append(dict(label_id="weak_prior:"+row.trait+":"+row.gene_id_v5,trait_id=NAMES[row.trait],
             related_trait_id=NAMES[row.trait],evidence_layer="genetic",gene_id_v5=row.gene_id_v5,
             label_role="historically_admitted_weak_training_candidate_not_causal",
             source_file=str(WEAK),source_locator=row.author_locator,doi=row.DOI,pmid=row.PMID,
             observation_id=row.author_SNP,measurement=row.reported_endpoints,reported_significance=row.original_threshold,
             leakage_risk="historically admitted development evidence; cannot serve as external test",
             historical_exposure=True,independent_genetic_test_approved=False))
    return pd.DataFrame(labels)

GEN_MODELS=("B1","B2-B5","L3/L4","A2/INM")
def scope_and_comparability(functional,genetic,cached,source):
    e,m=[],[]
    endpoints=(set(functional.trait_id)|set(genetic.related_trait_id.dropna()))-{""}
    h=read(FLOW_GWAS)
    prev=read(EXTERNAL_PREV)
    assert not prev.independent_test_eligible_current_inputs.map(yes).any()
    named_ph=read(ATLAS_DEPS)
    for t in sorted(endpoints):
        f=functional[functional.trait_id.eq(t)]
        g=genetic[genetic.related_trait_id.eq(t)]
        n=f.loc[f.label_role.isin(["functional_positive_candidate","functional_prior_record","curated_calendar_dta_endpoint_case"])
                & f.gene_id_v5.str.fullmatch(ID5),"gene_id_v5"].nunique()
        reserves=f[f.reserve_candidate].gene_id_v5.nunique()
        if t not in {"kernel_development","tassel_branch_number","days_to_anthesis"}:
            b="K:"+t+":no_aligned_cache"
            e.append(eligibility_row(b,t,"K_current_knowledge","NO_VERIFIED_SAME_PROTOCOL_SCORE_CACHE",0,0,0,"",
                 "static exploratory full-seed L ranks or QTL interval scores differ in candidate coverage and labels",
                 "frozen same-endpoint score vectors on one ID space and an explicit known-positive denominator",
                 strict_v5_function_evidence_genes=n,folds=0))
            m.append(model_row(b,t,"A0/A1/A2/INM/B0-B5/L0-L4","NOT_ADMITTED", "known knowledge",
               "no matching agreed tests and safe score cache for this benchmark"))
        if t not in SCOPE:
            b="S:"+t+":eligibility_only"
            e.append(eligibility_row(b,t,"S_paper_gene_source_split","PENDING_ENDPOINT_OR_SOURCE_REVIEW",0,0,0,"",
                "exact outcome and assay homogeneity not audited for this grouped panel",
                "enough strictly mapped direct assays from independent gene/publication components for the same endpoint",
                strict_v5_function_evidence_genes=n,folds=0))
            m.append(model_row(b,t,"A2/INM/B0-B5/L0-L4","NO_ADMITTED_GROUPED_SPLIT",
                "known-function observations","needs endpoint and source verification"))
        b="G:"+t+":cross_source_association"
        atlas=g[g.label_role.eq("reported_association_marker_not_causal")]
        cubic=g[g.label_role.eq("author_association_interval_not_causal")]
        missing=("study-to-study accession overlap matrix or disjoint cohorts, original phenotype protocols and "
                "threshold-validated locus lists with paired LD/physical intervals in a matched assembly; "
                "same gene/LD/region cannot span train and test")
        note="candidate assignments and catalogue association markers are weak genetic evidence; independence unverified"
        if len(cubic):
            note+="; all CUBIC s/h results use one population"
        if t=="days_to_anthesis":
            note+="; prior flowering audit has source-verified markers but no independent LD/panel cohort"
        if t=="plant_height_mature":
            note+="; historical Atlas populations/PMIDs include linked records and reused height sources"
        if t=="salt_tolerance":
            note+="; 62 threshold-confirmed Atlas rows come from one paper/panel in previous review"
        pvalid=atlas.statistic_scope.fillna("").str.startswith("passes_").sum()
        e.append(eligibility_row(b,t,"G_cross_study_or_population_genetics",
             "BLOCKED_INDEPENDENCE_UNCONFIRMED" if len(g) else "NO_ENDPOINT_MATCHED_GENETIC_SOURCE",
             0,0,0,"",note,missing,folds=0,putative_atlas_rows=len(atlas),
             atlas_study_ids=atlas.association_study_id.replace("",np.nan).nunique(),
             distinct_pmid_not_independent_groups=atlas.pmid.replace("",np.nan).nunique(),
             source_threshold_reviewed_rows=int(pvalid),
             cubic_author_qtl_rows=len(cubic),cubic_regions=cubic.region_group_id.nunique(),
             historical_gwas_weak_seed_genes=g[g.label_role.eq("historically_admitted_weak_training_candidate_not_causal")].gene_id_v5.nunique(),
             atlas_candidate_genes=len(set().union(*(genes(v) for v in atlas.association_candidate_v5_ids))),
             existing_flowering_verified_source_locus_rows=int(h.source_phenology_locus_verified.map(yes).sum()) if t=="days_to_anthesis" else np.nan,
             existing_height_dependency_rows=int(named_ph.trait_id.eq("PPTO:0000126").sum()) if t=="plant_height_mature" else np.nan,
             independently_confirmed_loci=0))
        for name in GEN_MODELS:
            m.append(model_row(b,t,name,"BLOCKED_NO_INDEPENDENT_GENETIC_HOLDOUT",
                 "genetic association loci only","reuse of one association source for predictor and label is disallowed; no causal gene inference"))
        b="F:"+t+":unused_functional_labels"
        e.append(eligibility_row(b,t,"F_outside_historical_development","NO_APPROVED_INDEPENDENT_FUNCTIONAL_TEST",
            0,0,0,"","absence in an old seed file does not exclude answers in static GO/cards, reused networks or papers",
            "pre-frozen method versions and snapshots, independently ascertained endpoint-matched functional assays, "
            "no matching gene/paper/panel/experiment or label information in model development",
            strict_v5_function_evidence_genes=n,unapproved_reserved_leads=reserves,folds=0))
        m.append(model_row(b,t,"A2/INM/B0-B5/L0-L4","BLOCKED_FEATURE_OR_LABEL_INDEPENDENCE",
             "strict functional assay","three intake leads are quarantined projects-wide; none approved for independent testing"))
    return e,m

def frozen_hashes():
    return [GENES,IDMAP,KS,TS,FLOW,RA,PRIOR,LABELS_V1,VT,META,ATLAS_DEPS,QTL,WEAK,FLOW_GWAS,FLOW_DEPS,
            EXTERNAL_PREV,K_RAG,T_RAG,GO/"config/fixed_splits_with_mapping.json",
            REG/"positive_evidence_registry.csv",K/"retrieval_positive_ranks.csv",
            DA/"core_DTA5_frozen.csv",DA/"common_identity_all25290.csv",DA/"heldout_gene_ranks_5folds.csv",
            GO_SCORE_MANIFEST,GO_VALIDATION,GO_METHODS,GO_ROUND_METADATA]

def main():
    sys.stdout.reconfigure(encoding="utf-8")
    replace_derived=sys.argv[1:]==["--replace-derived"]
    assert not sys.argv[1:] or replace_derived
    if not replace_derived and any((OUT/f).exists() for f in OUTPUTS):
        raise FileExistsError("Refusing to overwrite frozen benchmark outputs")
    start={p:sha(p) for p in frozen_hashes()}
    for p,x in start.items(): print("INPUT_SHA256",x,p,flush=True)
    full=read(GENES,usecols=["gene_id_v5"]).gene_id_v5.tolist()
    network=read(IDMAP,usecols=["gene_id_v5"]).gene_id_v5.tolist()
    assert len(set(full))==len(full)==44303
    assert sorted(set(network))==network and len(network)==25289 and set(network)<=set(full)
    f=build_labels(set(network),set(full))
    f=apply_groups(f,publication_groups(f))
    print("LABELS",f.label_role.value_counts().to_dict(),"RESERVES",int(f.reserve_candidate.sum()),flush=True)
    e1,m1,s1,_=cached_protocols(f,full,network)
    print("CACHED_PROTOCOLS",len(e1),"candidate manifests",sum(r["row_type"]=="candidate_manifest" for r in s1),flush=True)
    e2,m2,s2=source_grouped(f,set(network))
    print("SOURCE_GROUPED",[(x["trait_id"],x["folds"],x["unique_test_genes"]) for x in e2],flush=True)
    g=genetic_rows()
    e3,m3=scope_and_comparability(f,g,e1,e2)
    labels=pd.concat([f,g],ignore_index=True)
    splits=pd.DataFrame(s1+s2)
    elig=pd.DataFrame(e1+e2+e3)
    mod=pd.DataFrame(m1+m2+m3)
    assert labels.label_id.is_unique and elig.benchmark_id.is_unique
    acts=splits[splits.row_type.eq("label_assignment")]
    assert set(acts.label_id)<=set(labels.label_id)
    assert not acts.duplicated(["benchmark_id","split_id","label_id"]).any()
    assert not splits[splits.row_type.eq("candidate_manifest")].duplicated(["benchmark_id","split_id"]).any()
    assert not f.independent_function_test_approved.any() and not g.independent_genetic_test_approved.any()
    assert all(sha(p)==x for p,x in start.items())
    print("HISTORY_HASH_PASS",len(start),flush=True)
    for name,d in zip(OUTPUTS,[elig,labels,splits,mod]):
        p=OUT/name
        destination=p.with_suffix(".csv.new") if replace_derived else p
        d.to_csv(destination,index=False,encoding="utf-8-sig",na_rep="NA",mode="x")
    for name,d in zip(OUTPUTS,[elig,labels,splits,mod]):
        p=OUT/name
        if replace_derived:
            p.with_suffix(".csv.new").replace(p)
        print("SAVED",name,len(d),sha(p),flush=True)
    print(elig[elig.status.isin(["READY_CACHED","READY_CACHED_CASE_ONLY","LABEL_SPLIT_FROZEN_SCORES_PENDING"])][
        ["trait_id","tier","folds","training_seed_genes","usable_test_positive_genes","candidate_space","unique_test_genes"]].to_string(index=False),flush=True)
    
if __name__=="__main__":
    main()



