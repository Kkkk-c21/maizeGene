
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path
import csv
import gzip
import re

import pyarrow.parquet as pq

from common import (HERE, CODE, CONFIG, REVIEW, LOCK, PLAN, TEST, rows, write_rows,
                    sha, check, read_json, write_json, metadata, unique, bar, truth, values)

GENE_PATTERN = re.compile(r"Zm00001eb\d{6}")

def gene_tokens(text, genes):
    return set(GENE_PATTERN.findall(text or "")) & genes

def input_paths(project, raw):
    base = project/"experiments/gene_trait_v1"
    audit = base/"external_gwas_audit"
    go = project/"experiments/gene_function_v1"
    snapshot = go/"run_20261109_snapshot_proxy"
    lit = project/"maize_literature/01_数据/02_清洗数据/delivery_v1_0"
    p = {
        "trait_tiers":base/"trait_evidence_tiers.csv", "gwas_raw":raw,
        "feature_matrix":snapshot/"data/features.parquet", "feature_aliases":snapshot/"data/query_aliases.parquet",
        "feature_manifest":snapshot/"data/manifest.json", "feature_provenance":snapshot/"data/feature_provenance.json",
        "feature_builder":go/"src/build_features.py", "prior_model_config_context_only":snapshot/"models/model_config.json",
        "genes":project/"data/maizegdb/core/nodes_gene.csv",
        "gene_xrefs":project/"data/maizegdb/relationships/edges_gene_xref.csv",
    }
    for name in ("gwas_source_manifest.json", "gwas_gene_mapping_audit.csv", "gwas_trait_coverage.csv",
                 "gwas_evidence_levels.csv", "gwas_existing_overlap.csv", "trait_model_readiness_after_gwas.csv",
                 "decision_report.md"):
        p[name]=audit/name
    for name in ("gene_trait_evidence.csv", "gene_trait_labels.csv", "gene_id_mapping.csv",
                 "trait_sample_statistics.csv", "papers_master.csv", "paper_classification.csv"):
        p[name]=lit/name
    return p

def gwas_input(paths, trait):
    m = read_json(paths["gwas_source_manifest.json"])
    if paths["gwas_raw"].name != m["file_name"]:
        raise ValueError("Atlas archive name differs from manifest")
    check(paths["gwas_raw"], m["compressed_sha256_verified"])
    if paths["gwas_raw"].stat().st_size != m["download"]["bytes"]:
        raise ValueError("Atlas compressed size differs from manifest")
    for name, item in m["csv_outputs"].items():
        check(paths[name], item["sha256"])
    original = {}
    with gzip.open(paths["gwas_raw"], "rt", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for r in reader:
            if r["Trait accession"] == trait:
                original[reader.line_num] = r
    cohort = [r for r in rows(paths["gwas_gene_mapping_audit.csv"]) if r["trait_accession"] == trait]
    evidence = {int(r["source_tsv_line"]):r for r in rows(paths["gwas_evidence_levels.csv"]) if r["trait_accession"] == trait}
    assert set(evidence) == {int(r["source_tsv_line"]) for r in cohort} == set(original)
    fields = {"#GaP_id":"atlas_gap_id", "StudyId":"study_id","PMID":"pmid","Chr":"b73_v4_chr_original",
              "Pos":"b73_v4_pos_1based", "P-value":"p_value_original", "Reported gene(S)":"reported_gene_cell",
              "Species/Population":"population_original"}
    for r in cohort:
        source = original[int(r["source_tsv_line"])]
        assert all(source[old].strip() == r[new].strip() for old,new in fields.items())
        assert "ld_block" not in evidence[int(r["source_tsv_line"])]
    return cohort, original

def literature(paths, config, reviewed, genes, gene_nodes):
    aliases = {v.casefold() for v in config["trait_aliases"]}
    tiers = [r for r in rows(paths["trait_tiers"]) if r["audit_trait_name"].casefold() in aliases]
    identifiers = {r["evidence_record_id"] for r in tiers}
    orig = {r["evidence_record_id"]:r for r in rows(paths["gene_trait_evidence.csv"]) if r["evidence_record_id"] in identifiers}
    labels = {r["evidence_record_id"]:r for r in rows(paths["gene_trait_labels.csv"]) if r["evidence_record_id"] in identifiers}
    mapped_candidates = defaultdict(set)
    for r in rows(paths["gene_id_mapping.csv"]):
        eids = set(re.split(r"[|,;]",r["evidence_ids"])) & identifiers
        if eids:
            candidates = gene_tokens(r["mapping_candidates"]+"|"+r["resolved_gene_id"], genes)
            for eid in eids:
                mapped_candidates[eid].update(candidates)
    target_xrefs = {f"{r['source_ns']}:{r['source_id']}" for r in reviewed.values()}
    xrefs = defaultdict(set)
    for r in rows(paths["gene_xrefs"]):
        if r["end_id"] in target_xrefs:
            xrefs[r["end_id"]].add(r["start_id"])
    assert set(orig) == identifiers
    assert set(labels) == identifiers
    evidence, direct = [], {}
    for r in tiers:
        eid = r["evidence_record_id"]
        source, label = orig[eid], labels[eid]
        gene = r["audit_b73_gene_id"] if truth(r["uniquely_mapped"]) else ""
        assert not gene or gene in genes
        hit = reviewed.get(r["pmid"])
        is_direct = bool(hit and hit["evidence_id"] == eid)
        identity_basis = r["audit_mapping_basis"] or "unresolved"
        source_model_candidates = set()
        if is_direct:
            assert r["evidence_tier"] == "A" and truth(r["maize_host"]) and truth(r["single_gene_record"])
            assert r["scoped_result_type"] == "direct"
            source_model_candidates = xrefs[f"{hit['source_ns']}:{hit['source_id']}"]
            if "mapping_review_url" in hit:
                assert gene in source_model_candidates
                assert {g for g in source_model_candidates if gene_nodes[g]["symbol"].casefold()==hit["symbol"].casefold()}=={gene}
                identity_basis = "curated_v5_locus_disambiguates_merged_legacy_model"
            else:
                assert source_model_candidates == {gene}
            assert gene not in direct
            direct[gene] = {"gene_id":gene,"trait_id":config["trait_id"],"label_type":"maize_experimental_case",
                            "group_id":r["canonical_paper_id"],"paper_ids":r["canonical_paper_id"],"evidence_ids":eid,
                            "case_symbol":hit["symbol"],"case_source":hit["url"]}
        locus = gene_nodes.get(gene,{})
        candidates = mapped_candidates[eid] | gene_tokens(r["audit_mapping_candidates"],genes) | source_model_candidates
        candidates |= gene_tokens(source.get("resolved_gene_id",""),genes)
        evidence.append(record(config, source="literature", evidence_id=eid, original_row=r["source_row"],
                        gene_id=gene, possible_gene_ids=bar(candidates), raw_gene=r["gene_mention"],
                        paper_id=r["canonical_paper_id"], pmid=r["pmid"], population=source.get("study_context",""),
                        gene_chromosome_v5=locus.get("chromosome",""),
                        evidence_type=r["scoped_result_type"], original_evidence_tier=r["evidence_tier"],
                        evidence_tier="A" if is_direct else "C" if gene and r["scoped_result_type"] in {"direct","genetic_association","auxiliary"} else "U",
                        mapping_status=identity_basis, effect_direction=hit["direction"] if is_direct else r["audit_effect_direction"],
                        functional_validation=hit["case_type"] if is_direct else "not_admitted",
                        evidence_url=hit["url"] if is_direct else (f"https://pubmed.ncbi.nlm.nih.gov/{r['pmid']}/" if r["pmid"] else ""),
                        host=r["audit_experimental_host"], relation_scope=r["audit_relation_scope"],
                        original_label=label["label"], original_review_status=r["original_review_status"],
                        notes=(hit["basis"]+" "+hit.get("mapping_review_url","")).strip() if is_direct else r["audit_reason_codes"],
                        evidence_excerpt=r["supporting_text"] if is_direct else ""))
    assert len(direct) == len(reviewed)
    return evidence, direct

def record(config, **fields):
    columns = ("source evidence_id original_row gene_id possible_gene_ids raw_gene paper_id pmid study_id "
               "population sample_size condition gene_chromosome_v5 locus_chr_v4 locus_pos_v4 "
               "locus_chr_v5 locus_pos_v5 ld_block original_reported_qtl p_value p_value_original "
               "evidence_type original_evidence_tier evidence_tier mapping_status functional_validation "
               "effect_direction evidence_url host relation_scope original_label original_review_status "
               "split_source_group notes evidence_excerpt").split()
    assert not set(fields) - set(columns)
    return {"trait_id":config["trait_id"], **{c:fields.get(c,"") for c in columns}}

def components(studies, broad, review):
    parent = {p:p for p in studies}
    reasons = defaultdict(set)
    def join(p, q, why):
        reasons[(p,q)].add(why)
        while parent[p] != p:
            p = parent[p]
        while parent[q] != q:
            q = parent[q]
        parent[max(p,q)] = min(p,q)
    by_gene, by_locus, by_review = defaultdict(set), defaultdict(set), defaultdict(set)
    for row in broad:
        p = row["pmid"]
        by_gene[row["b73_v5_gene_id"]].add(p)
        by_locus[(row["b73_v4_chr_original"],row["b73_v4_pos_1based"])].add(p)
    for p in studies:
        by_review[review[p]["component"]].add(p)
    for table, reason in ((by_gene,"same_B73_v5_gene"),(by_locus,"same_B73_v4_coordinate"),(by_review,"shared_or_potentially_shared_cohort_family")):
        for key, pmids in table.items():
            for p,q in combinations(sorted(pmids),2):
                join(p,q,f"{reason}:{key}")
    components = defaultdict(list)
    for p in sorted(studies):
        root = p
        while parent[root] != root:
            root = parent[root]
        components[root].append(p)
    groups = {p:"GROUP_"+"_".join(ps) for ps in components.values() for p in ps}
    return groups, reasons, by_gene

def choose_splits(eligible, groups, config):
    by_group, by_gene = defaultdict(set), defaultdict(set)
    for r in eligible:
        gene, group = r["gene_id"], r["split_source_group"]
        by_group[group].add(gene)
        by_gene[gene].add(group)
    if any(len(gs) != 1 for gs in by_gene.values()):
        raise ValueError("Gene assigned to multiple study components")
    test_group = groups[config["primary_test_anchor_pmid"]]
    if test_group not in by_group or len(by_group)<3:
        raise ValueError("No valid three-way component holdout")
    others = sorted(set(by_group)-{test_group})
    target = config["target_validation_fraction"] * len(by_gene)
    possible = (c for n in range(1,len(others)) for c in combinations(others,n))
    val = min(possible, key=lambda c:(abs(sum(len(by_group[g]) for g in c)-target),c))
    return {g:("test" if g==test_group else "validation" if g in val else "train") for g in by_group}

def main(args):
    config, review = read_json(HERE/CONFIG), read_json(HERE/REVIEW)
    run = args.run.resolve()
    paths = input_paths(args.project.resolve(),args.gwas_raw.resolve())
    info = {k:metadata(v) for k,v in paths.items()}
    old_manifest = read_json(paths["feature_manifest"])
    assert old_manifest["annotation_release"] == config["annotation_release"]
    gene_nodes = {r["gene_id"]:r for r in rows(paths["genes"]) if r["annotation_release"]==config["annotation_release"]}
    feature_ids = pq.read_table(paths["feature_matrix"],columns=["gene_id"]).column(0).to_pylist()
    genes = set(feature_ids)
    assert len(feature_ids)==len(genes)==config["genome_gene_count"] and genes==gene_nodes.keys()
    old, direct = literature(paths,config,review["functional_cases"],genes,gene_nodes)
    source, original = gwas_input(paths, config["trait_id"])
    broad = [r for r in source if truth(r["mapped_candidate"])]
    prior = {r["gene_id"] for r in old if r["gene_id"]}
    gwas_genes = {r["b73_v5_gene_id"] for r in broad}
    original_priority = {r["b73_v5_gene_id"] for r in broad if truth(r["single_gene_intragenic_priority_candidate"])}
    source_papers = {r["pmid"] for r in broad}
    study_review = review["studies"]
    assert source_papers == study_review.keys()
    coverage = next(r for r in rows(paths["gwas_trait_coverage.csv"]) if r["trait_accession"]==config["trait_id"])
    assert len(gwas_genes-prior)==int(coverage["candidate_genes_without_exact_old_theme_pair"])
    assert len(gwas_genes)==int(coverage["mapped_candidate_genes"])
    assert len(source_papers)==int(coverage["candidate_pmids"])
    assert len(original_priority)==int(coverage["priority_genes"])
    groups, joins, broad_gene_papers = components(source_papers,broad,study_review)
    evidence, eligible = [], []
    for r in source:
        p = r["pmid"]
        gene = r["b73_v5_gene_id"] if truth(r["mapped_candidate"]) else ""
        assert not gene or gene in genes
        audit_strict = truth(r["single_gene_intragenic_priority_candidate"])
        admission = study_review.get(p,{}).get("admission","no_mapped_candidates")
        if not gene:
            tier, why = "U","unmapped_or_locus_only"
        elif not audit_strict:
            tier, why = "C","reported_candidate_outside_single_gene_intragenic_numeric_P_subset"
        elif admission!="eligible":
            tier, why = "C",admission
        elif gene in direct:
            tier, why = "B","reserved_maize_experimental_case"
        else:
            tier, why = "B","weak_GWAS_seed_candidate"
        original_row = original[int(r["source_tsv_line"])]
        v5_confirmed = r["b73_v5_coordinate_status"]=="unique_reciprocal_coordinate"
        e = record(config, source="GWAS_Atlas", evidence_id=f"atlas:{r['source_tsv_line']}:{r['reported_gene_token']}",
                   original_row=r["source_tsv_line"],gene_id=gene,possible_gene_ids=bar(gene_tokens(r["candidate_b73_v5_gene_ids"],genes)),
                   raw_gene=r["reported_gene_token"] or r["reported_gene_symbol_original"], paper_id=f"PMID:{p}",pmid=p,
                   study_id=r["study_id"],population=r["population_original"],sample_size=r["sample_size_original"],
                   condition=r["sampling_condition_original"],gene_chromosome_v5=r["b73_v5_gene_chr"],
                   locus_chr_v4=r["b73_v4_chr_original"],locus_pos_v4=r["b73_v4_pos_1based"],
                   locus_chr_v5=r["b73_v5_coordinate_chr"] if v5_confirmed else "",
                   locus_pos_v5=r["b73_v5_coordinate_pos_1based"] if v5_confirmed else "",
                   original_reported_qtl=original_row["QTL"],p_value=r["p_value_numeric"],p_value_original=r["p_value_original"],
                   evidence_type="reported_GWAS_location" if not gene else "GWAS_reported_candidate",
                   evidence_tier=tier,mapping_status=r["gene_mapping_status"],functional_validation="not_in_Atlas_record",
                   effect_direction="unknown", evidence_url=f"https://pubmed.ncbi.nlm.nih.gov/{p}/",
                   host="Zea mays",relation_scope=r["gene_origin"],split_source_group=groups.get(p,""),notes=why)
        evidence.append(e)
        if why=="weak_GWAS_seed_candidate":
            eligible.append(e)
    group_splits = choose_splits(eligible,groups,config)
    by_gene, elig_by_gene = defaultdict(list), defaultdict(list)
    for e in eligible:
        elig_by_gene[e["gene_id"]].append(e)
    for e in old + evidence:
        if e["gene_id"]:
            by_gene[e["gene_id"]].append(e)
    for gene, es in elig_by_gene.items():
        if any(group_splits.get(groups[p],group_splits[es[0]["split_source_group"]]) != group_splits[es[0]["split_source_group"]]
               for p in broad_gene_papers[gene]):
            raise ValueError(f"Repeated gene crossed splits: {gene}")
    split, train, val, test, seeds = [], [], [], [], []
    for g, es in sorted(by_gene.items()):
        accepted = elig_by_gene.get(g,[])
        tier = "A" if g in direct else "B" if accepted else "C" if any(r["evidence_tier"]=="C" for r in es) else "U"
        assigned, group = "evidence_only",""
        if g in direct:
            assigned = "sealed_experimental_case"
            test.append(direct[g])
        if accepted:
            group = accepted[0]["split_source_group"]
            assigned = group_splits[group]
            label = {"gene_id":g,"trait_id":config["trait_id"],"label_type":"GWAS_weak_candidate",
                     "group_id":group,"paper_ids":bar(e["paper_id"] for e in accepted),"evidence_ids":bar(e["evidence_id"] for e in accepted),
                     "case_symbol":"","case_source":""}
            {"train":train,"validation":val,"test":test}[assigned].append(label)
            if assigned!="test":
                split.append({"trait_id":config["trait_id"],"partition":assigned,"group_id":group,"gene_id":g,"n_genes":1})
        seeds.append({"gene_id":g,"trait_id":config["trait_id"],"seed_tier":tier,
                      "partition":assigned if assigned not in {"test","sealed_experimental_case"} else "sealed",
                      "split_source_group":group if assigned!="test" else "",
                      "weak_seed_eligible":bool(accepted),"used_as_train_seed":assigned=="train",
                      "gwas_source_papers":bar(e["paper_id"] for e in es if e["source"]=="GWAS_Atlas"),
                      "all_distinct_papers":len(unique(e["paper_id"] for e in es)),
                      "evidence_ids":bar(e["evidence_id"] for e in es)})
    ntest = sum(r["label_type"]=="GWAS_weak_candidate" for r in test)
    split.extend([{"trait_id":config["trait_id"],"partition":"sealed_GWAS_test","group_id":"","gene_id":"","n_genes":ntest},
                  {"trait_id":config["trait_id"],"partition":"sealed_experimental_cases","group_id":"","gene_id":"","n_genes":len(direct)}])
    assert all(a and b and not ({r["gene_id"] for r in a}&{r["gene_id"] for r in b}) for a,b in combinations((train,val,test),2))
    study_rows = []
    for p in sorted(source_papers):
        g = groups[p]
        b = [r for r in broad if r["pmid"]==p]
        accepted = [r for r in eligible if r["pmid"]==p]
        study_rows.append({
            "pmid":p, "trait_id":config["trait_id"], "atlas_study_ids":bar(r["study_id"] for r in source if r["pmid"]==p),
            "reported_panel_collections":bar(study_review[p]["reported_panels"]),
            "raw_mapped_genes":len({r["b73_v5_gene_id"] for r in b}),
            "original_priority_genes":len({r["b73_v5_gene_id"] for r in b if truth(r["single_gene_intragenic_priority_candidate"])}),
            "eligible_weak_genes":len({r["gene_id"] for r in accepted}),
            "partition_source_group":g, "cohort_description":study_review[p]["panel"],
            "group_link_reasons":bar(why for ps,reasons in joins.items() if p in ps for why in reasons),
            "repeated_genes_other_pmid":bar(r["b73_v5_gene_id"] for r in b if len(broad_gene_papers[r["b73_v5_gene_id"]])>1),
            "cross_study_LD_block_count":"", "LD_status":"no_harmonized_block_ID_or_genotype_available",
            "source_admission":study_review[p]["admission"],"review_note":study_review[p]["note"],"primary_source":study_review[p]["url"],
        })
    run.mkdir(parents=True,exist_ok=True)
    if (run/LOCK).exists() or (run/TEST).exists():
        raise FileExistsError("Use a new run directory. Existing tests are preserved.")
    (run/TEST).parent.mkdir(exist_ok=True)
    write_rows(run/"height_trait_evidence.csv", old+evidence)
    write_rows(run/"height_seed_genes.csv", seeds)
    write_rows(run/"height_study_group_audit.csv",study_rows)
    write_rows(run/"split_manifest.csv",split)
    write_rows(run/"validation_labels.csv",val)
    write_rows(run/TEST,test)
    populations = {k for p in source_papers for k in study_review[p]["reported_panels"]}
    summary = {
        "genome_count":len(genes),"literature_records":len(old),"atlas_raw_height_rows":len(original),
        "atlas_gene_mapping_audit_rows":len(source),"atlas_height_pmids_all_locus_records":len({r["PMID"] for r in original.values()}),
        "atlas_mapped_candidate_genes":len(gwas_genes),"atlas_candidates_without_old_pair":len(gwas_genes-prior),
        "atlas_original_single_intragenic_priority_genes":len(original_priority),"mapped_candidate_papers":len(source_papers),
        "atlas_candidate_study_ids":len({r["study_id"] for r in broad}),"reported_panel_collections":len(populations),
        "provisional_components_all_mapped_papers":len(set(groups.values())),
        "eligible_weak_genes":len(elig_by_gene),"eligible_weak_papers":len({r["pmid"] for r in eligible}),
        "eligible_source_components":len(group_splits),"confirmed_independent_cohorts":None,"harmonized_LD_block_count":None,
        "repeat_genes_multi_paper":sum(len(ps)>1 for ps in broad_gene_papers.values()),
        "partition_genes":{"train":len(train),"validation":len(val),"test":ntest,"functional_case":len(direct)},
        "partition_groups":dict(Counter(group_splits.values())),
        "priority_genes_by_row_decision":{k:len(v) for k,v in {
            d:{r["gene_id"] for r in evidence if r["notes"]==d and r["gene_id"]} for d in unique(r["notes"] for r in evidence)
        }.items()},
    }
    write_json(run/"height_input_manifest.json",{"inputs":info,"counts":summary,"model_config":config,
                "prior_inputs_hash_only":["papers_master.csv","paper_classification.csv","trait_sample_statistics.csv","decision_report.md","prior_model_config_context_only"],
                "execution_utc":datetime.now(timezone.utc).isoformat(),"model_feature_source":read_json(paths["feature_provenance"])})
    write_json(run/PLAN,{"config":config,"feature_matrix":info["feature_matrix"],
                          "train_gene_ids":sorted(r["gene_id"] for r in train)})
    # Keep labels separate. The scorer can verify the lock without opening sealed labels.
    locked_files = (PLAN,"split_manifest.csv","height_input_manifest.json")
    write_json(run/LOCK,{"trait_id":config["trait_id"],"created_utc":datetime.now(timezone.utc).isoformat(),
             "sealed_label_file":TEST,"sealed_labels_sha256":sha(run/TEST),
             "validation_labels_sha256":sha(run/"validation_labels.csv"),
             "run_files":{f:sha(run/f) for f in locked_files},
             "evidence_release_files":{f:sha(run/f) for f in ("height_trait_evidence.csv","height_seed_genes.csv","height_study_group_audit.csv")},
             "code":{f:sha(HERE/f) for f in (*CODE,CONFIG,REVIEW)},
             "protocol":"Prepare public-source labels and lock first. Scorer sees training IDs and features only. Evaluator verifies prediction receipt before opening held-out labels. One evaluation per run."})
    print(summary)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--project",type=Path,required=True)
    p.add_argument("--gwas-raw",type=Path,default=HERE/"inputs/gwas_association_result_for_maize.txt.gz")
    p.add_argument("--run",type=Path,required=True)
    main(p.parse_args())
