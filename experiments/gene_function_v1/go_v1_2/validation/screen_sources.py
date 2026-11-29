"""Read-only source screen. The evaluation locks and score artifacts are outside its input list."""
import argparse
from collections import Counter, defaultdict
import csv
from functools import lru_cache
import gzip
from hashlib import file_digest
import json
import joblib
from pathlib import Path
import re
import sys

PROJECT = Path("D:/cyq/maizeGene")
EXPERIMENTS = PROJECT / "experiments/gene_function_v1"
SNAPSHOT = EXPERIMENTS / "run_20261109_snapshot_proxy"
DATA = PROJECT / "data/maizegdb"
HERE = Path(__file__).resolve().parent
WORKSPACE = HERE.parent.parent
TRACE = WORKSPACE / "work/go_source_trace"
BASE = Path("D:/cyq/1/plant-kg-audit-baseline-20260812/PlantKG-data")
EXP = {
    "EXP": "experimental_unspecified", "IDA": "direct_assay", "IMP": "mutant_phenotype",
    "IGI": "genetic_interaction", "IPI": "physical_interaction", "IEP": "expression_pattern",
    "HTP": "high_throughput_experimental_unspecified", "HDA": "high_throughput_direct_assay",
    "HMP": "high_throughput_mutant_phenotype", "HGI": "high_throughput_genetic_interaction",
    "HEP": "high_throughput_expression_pattern",
}
HOMOLOGY = {"IBA", "IBD", "IKR", "IRD", "ISS", "ISO", "ISA", "ISM", "IGC"}
HOMOLOGY_REFS = {"GO_REF:0000107", "GO_REF:0000101", "GO_REF:0000119", "GO_REF:0000024"}
ASPECTS = {"P": "BP", "F": "MF", "C": "CC"}
NAMESPACES = {"biological_process": "BP", "molecular_function": "MF", "cellular_component": "CC"}
ROOTS = {"GO:0008150", "GO:0003674", "GO:0005575"}
GENE = re.compile(r"Zm00001eb[0-9]{6}(?:_[TP][0-9]+)?")
REFSEQ = re.compile(r"(?:NP|XP|YP|WP)_[0-9]+\.[0-9]+")
PMID = re.compile(r"PMID:[1-9][0-9]*")
DIRECT_MAIZE = {"taxon:4577", "NCBITaxon:4577"}
PRIMARY = ("historical_test_gene", "v1_train_gene", "v1_validation_gene", "used_goa_pilot_gene",
           "v1_1_development_gene", "used_goa_pilot_relation", "not_zea_mays_gene_product",
           "non_unique_B73_v5_mapping", "unmapped_B73_v5", "NOT_or_missing_relation",
           "missing_PMID_or_assigner", "invalid_frozen_ontology_term_or_aspect",
           "computational_transfer_source", "experimental_NOT_conflict",
           "known_pilot_PMID_overlap", "old_graph_exact_pair", "domain_exact_pair",
           "pannzer_exact_pair", "explicit_homology_exact_pair", "outside_v1_2_frozen_vocabulary",
           "possible_computational_ancestor", "shared_historical_PanGene_group",
           "shared_historical_cross_species_target")
INPUTS = {}


def open_text(path):
    return (gzip.open(path, "rt", encoding="utf-8-sig", newline="") if path.suffix == ".gz"
            else path.open(encoding="utf-8-sig", newline=""))


def csv_rows(path, sep=","):
    with open_text(path) as stream:
        yield from csv.DictReader(stream, delimiter=sep)


def source(name, path):
    with path.open("rb") as stream:
        INPUTS[name] = {"path": str(path), "sha256": file_digest(stream, "sha256").hexdigest(),
                        "bytes": path.stat().st_size}
    return path


def write_csv(path, records, fields=None):
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields or list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def cell(values):
    return "|".join(sorted(set(values)))


def ontology(path):
    nodes, alt, parents = {}, {}, defaultdict(set)
    current, is_term = None, False
    with open_text(path) as stream:
        for line in stream:
            line = line.strip()
            if line.startswith("["):
                current = None
                is_term = line == "[Term]"
            elif line.startswith("id: GO:") and is_term:
                current = line.split()[1]
                nodes[current] = {}
            elif current:
                key, _, value = line.partition(": ")
                if key in ("name", "namespace", "is_obsolete"):
                    nodes[current][key] = value
                elif key == "alt_id":
                    alt[value] = current
                elif key == "is_a":
                    parents[current].add(value.split()[0])
                elif key == "relationship" and value.startswith("part_of GO:"):
                    parents[current].add(value.split()[1])
    return nodes, alt, parents


def gaf(path):
    with open_text(path) as stream:
        for line_number, line in enumerate(stream, 1):
            if line.startswith("!"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 17:
                raise ValueError(f"Bad GAF columns at {path.name}:{line_number}")
            yield line_number, fields


def flags(row):
    refs = set(row[5].split("|"))
    assigned = row[14].casefold()
    domain = ("GO_REF:0000002" in refs or assigned in {"interpro", "pfam"}
              or bool(re.search(r"(?:^|[|,])(?:InterPro|Pfam):", row[7], re.I)))
    homology = row[6] in HOMOLOGY or bool(refs & HOMOLOGY_REFS)
    return domain, homology, assigned == "pannzer"


class Mapping:
    def __init__(self, path, current, transcripts, proteins, entrez, refseq):
        self.current, self.transcripts, self.proteins = current, transcripts, proteins
        self.entrez, self.refseq = entrez, refseq
        self.xrefs = defaultdict(set)
        with open_text(path) as stream:
            for line in stream:
                if not line.startswith("!"):
                    row = line.rstrip("\r\n").split("\t")
                    if len(row) != 11:
                        raise ValueError("Expected GPI 2.0")
                    if row[5] in DIRECT_MAIZE:
                        self.xrefs[row[0]].update((row[6] + "|" + row[9]).split("|"))

    @lru_cache(maxsize=None)
    def map(self, product, form):
        found, routes = set(), set()
        multi_refseq = False
        for xref in self.xrefs.get(product, set()) | self.xrefs.get(form, set()) | {product, form}:
            prefix, _, value = xref.partition(":")
            if GENE.fullmatch(value):
                gene = (value if value in self.current else
                        self.transcripts.get(value) or self.proteins.get(value))
                if gene:
                    found.add(gene)
                    routes.add("explicit_current_B73:" + xref)
            elif prefix in ("GeneID", "NCBIGene") and value.isdigit():
                mapped = self.entrez.get(value, set())
                found.update(mapped)
                if mapped:
                    routes.add("Ensembl63_Entrez:" + value)
            elif prefix == "RefSeq" and REFSEQ.fullmatch(value):
                ids = self.refseq.get(value, set())
                mapped = {gene for ncbi in ids for gene in self.entrez.get(ncbi, set())}
                found.update(mapped)
                if mapped:
                    routes.add(f"versioned_RefSeq_CDS_to_Entrez:{value}>{cell(ids)}")
                    multi_refseq |= len(ids) != 1
        return (frozenset(found), cell(routes), multi_refseq)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prior-source-dir", type=Path, default=TRACE)
    parser.add_argument("--current-source-dir", type=Path, default=HERE)
    parser.add_argument("--out", type=Path, default=HERE/"deliverables")
    parser.add_argument("--frozen-model-dir", type=Path, default=HERE.parent/"models/multimodal")
    args = parser.parse_args()
    current = {r["gene_id"] for r in csv_rows(source("B73_genes", DATA/"core/nodes_gene.csv"))}
    splits = {name: {r["gene_id"] for r in csv_rows(source(f"v1_{name}_IDs", SNAPSHOT/f"splits/{name}_gene_ids.csv"))}
              for name in ("train", "validation", "test")}
    assert len(current) == 44303 and [len(s) for s in splits.values()] == [3569, 893, 1116]
    assert len(set.union(*splits.values())) == 5578
    roles = defaultdict(set)
    for split, ids in splits.items():
        for gene in ids:
            roles[gene].add("historical_test_gene" if split == "test" else f"v1_{split}_gene")
    development = set()
    for row in csv_rows(source("v1_1_split_IDs", EXPERIMENTS/"go_v1_1/run_development/split_ids.csv")):
        if row["role"] in {"train", "validation"}:
            development.add(row["gene_id"])
            roles[row["gene_id"]].add("v1_1_development_gene")
    assert development == splits["train"] | splits["validation"]
    pilot_genes, pilot_pmids, pilot_pairs, prior_reviewed, prior_screened_pmids = (set() for _ in range(5))
    for row in csv_rows(source("GOA_pilot_eligibility_only", EXPERIMENTS/"external_goa_pilot/independent_test_eligibility.csv")):
        pair = (row["gene_id"], row["GO_id"])
        prior_reviewed.add(pair)
        record_pmids = {p for p in row["PMID"].split("|") if PMID.fullmatch(p)}
        prior_screened_pmids.update(record_pmids)
        if row["eligible"].casefold() == "true":
            pilot_pairs.add(pair)
            pilot_genes.add(row["gene_id"])
            pilot_pmids.update(record_pmids)
            roles[row["gene_id"]].add("used_goa_pilot_gene")
    assert (len(pilot_genes), len(pilot_pairs)) == (34, 44)
    historical = set(roles)
    vocab = {(branch, term) for branch in ASPECTS.values()
             for term in joblib.load(source(f"v1_2_{branch}_frozen_model_terms_only",
                                           args.frozen_model_dir/f"{branch}.joblib"))["terms"]}
    assert {b: sum(ns == b for ns,t in vocab) for b in ASPECTS.values()} == {"BP":649, "MF":589, "CC":256}
    nodes, alt, parents = ontology(source("frozen_GO_ontology", BASE/"ontology/go-basic.obo"))

    def norm(term):
        return alt.get(term, term)

    @lru_cache(None)
    def ancestors(term):
        found = set()
        queue = list(parents.get(term, ()))
        while queue:
            t = queue.pop()
            if t not in found:
                found.add(t)
                queue.extend(parents.get(t, ()))
        return found

    tx = {r["end_id"]:r["start_id"] for r in csv_rows(source("B73_transcripts",
                                                            DATA/"relationships/edges_gene_transcript.csv"))}
    proteins = {t.replace("_T","_P"):g for t,g in tx.items()}
    entrez, refseq = defaultdict(set), defaultdict(set)
    entrez_file = next((DATA/"supplementary/xref").glob("*.entrez.tsv.gz"))
    for row in csv_rows(source("Ensembl63_Entrez_xrefs", entrez_file), "\t"):
        if row["db_name"] == "EntrezGene" and row["gene_stable_id"] in current and row["xref"].isdigit():
            entrez[row["xref"]].add(row["gene_stable_id"])
    ncbi_feature = next((BASE/"plantkg/benchmarks/knowledge-evolution-gwas-v0.1/real-b73-v4-v5/source/v5")
                        .glob("*feature_table.txt.gz"))
    for row in csv_rows(source("NCBI_B73_v5_feature_table", ncbi_feature), "\t"):
        if row["# feature"] == "CDS" and row["assembly"] == "GCF_902167145.1" and REFSEQ.fullmatch(row["product_accession"]):
            refseq[row["product_accession"]].add(row["GeneID"])
    old_gaf = source("GOA_prior_gaf", args.prior_source_dir/"MAIZE-uniprot.gaf.gz")
    old_gpi = source("GOA_prior_gpi", args.prior_source_dir/"MAIZE-uniprot.gpi.gz")
    current_gaf = args.current_source_dir/"current_gaf.gz"
    current_gpi = args.current_source_dir/"current_gpi.gz"
    has_current = current_gaf.is_file() and current_gpi.is_file()
    datasets = {"GOA_prior_2026-07-28": (old_gaf, old_gpi)}
    if has_current:
        datasets["GOA_official_current"] = (source("GOA_current_gaf",current_gaf),
                                            source("GOA_current_gpi",current_gpi))
    # Deduplicate GOA exports by source accession, exact relation, experiment reference and context.
    # This does not infer that differences in curation date represent new experiments.
    historic_keys = set()
    records = []
    domain, homology, negative = defaultdict(set), defaultdict(set), defaultdict(set)
    all_codes = defaultdict(Counter)
    for label,(gaf_path,gpi_path) in datasets.items():
        mapping = Mapping(gpi_path,current,tx,proteins,entrez,refseq)
        for line,row in gaf(gaf_path):
            code, branch = row[6], ASPECTS.get(row[8],"unresolved")
            all_codes[label][code] += 1
            d,h,p = flags(row)
            if not (code in EXP or d or h or p):
                continue
            product = f"{row[0]}:{row[1]}"
            genes, route, conflict = mapping.map(product,row[16])
            gene = next(iter(genes)) if len(genes)==1 and not conflict else ""
            term = norm(row[4])
            relation = cell(v for v in row[3].split("|") if v and v!="NOT")
            neg = "NOT" in row[3].split("|")
            taxon = row[12].split("|")[0]
            if gene and gene not in historical and taxon in DIRECT_MAIZE:
                if d and not neg:
                    domain[gene].add(term)
                if h and not neg:
                    homology[gene].add(term)
                if code in EXP and neg:
                    negative[gene].add(term)
            if code not in EXP:
                continue
            key = (product,row[16],row[3],term,code,row[5],row[7],row[12],row[15],row[14])
            seen_prior = key in historic_keys or label=="GOA_prior_2026-07-28"
            if label=="GOA_prior_2026-07-28":
                historic_keys.add(key)
            pmids = {p for p in row[5].split("|") if PMID.fullmatch(p)}
            checks = set().union(*(roles.get(g,set()) for g in genes))
            if len(genes)>1 or conflict:
                checks.add("non_unique_B73_v5_mapping")
            if not genes:
                checks.add("unmapped_B73_v5")
            if taxon not in DIRECT_MAIZE:
                checks.add("not_zea_mays_gene_product")
            if neg or not relation:
                checks.add("NOT_or_missing_relation")
            if not pmids or not row[14]:
                checks.add("missing_PMID_or_assigner")
            item = nodes.get(term,{})
            if term in ROOTS or item.get("is_obsolete")=="true" or NAMESPACES.get(item.get("namespace"))!=branch:
                checks.add("invalid_frozen_ontology_term_or_aspect")
            if d or h or p:
                checks.add("computational_transfer_source")
            if (gene,term) in pilot_pairs:
                checks.add("used_goa_pilot_relation")
            if pmids & pilot_pmids:
                checks.add("known_pilot_PMID_overlap")
            if (branch,term) not in vocab:
                checks.add("outside_v1_2_frozen_vocabulary")
            records.append(dict(dataset=label, line=line, product=product, form=row[16], gene=gene, genes=genes,
                                route=route, term=term, source_go=row[4], ontology_status=("obsolete" if item.get("is_obsolete")=="true" else "unresolved" if not item else "alternate_id_normalized" if row[4]!=term else "valid_primary_id"), branch=branch, relation=relation,
                                code=code, taxon=row[12], pmids=pmids, qualifier=row[3], source_ref=row[5],
                                assigned_by=row[14], with_from=row[7], annotation_date=row[13],
                                annotation_extension=row[15], source_symbol=row[2], seen_prior=seen_prior,
                                checks=checks, reviewed=(gene,term) in prior_reviewed, raw_key=key))
    new_records = [r for r in records if r["gene"] and r["gene"] not in historical]
    audit_genes = {r["gene"] for r in new_records}
    graph = defaultdict(set)
    for row in csv_rows(source("old_graph_edges_nonhistorical_candidates_only", DATA/"relationships/edges_gene_go.csv")):
        g = row["start_id"]
        if g in audit_genes:
            graph[g].add(norm(row["end_id"]))
    pannzer = defaultdict(set)
    for row in csv_rows(source("PANNZER_nonhistorical_candidates_only", DATA/"supplementary/go/B73_v5_GO.out"),"\t"):
        g = proteins.get(row["qpid"])
        if g in audit_genes:
            pannzer[g].add(norm("GO:"+row["goid"].zfill(7)))

    def family_overlap(name, path):
        historical_targets = set()
        candidates = defaultdict(set)
        for row in csv_rows(source(name,path)):
            g = row["start_id"]
            if g in historical:
                historical_targets.add(row["end_id"])
            elif g in audit_genes:
                candidates[g].add(row["end_id"])
        return {g: values & historical_targets for g,values in candidates.items()}

    pan = family_overlap("PanGene_edges", DATA/"relationships/edges_gene_pan_gene.csv")
    orth = family_overlap("rice_wheat_ortholog_edges", DATA/"supplementary/ortholog/edges_gene_ortholog.csv")
    for r in new_records:
        gene, term = r["gene"], r["term"]
        for code, index in (("old_graph_exact_pair",graph),("pannzer_exact_pair",pannzer),
                            ("domain_exact_pair",domain),("explicit_homology_exact_pair",homology),
                            ("experimental_NOT_conflict",negative)):
            if term in index[gene]:
                r["checks"].add(code)
        if any(term in ancestors(child) for child in pannzer[gene]|domain[gene]|homology[gene]):
            r["checks"].add("possible_computational_ancestor")
        if pan.get(gene):
            r["checks"].add("shared_historical_PanGene_group")
        if orth.get(gene):
            r["checks"].add("shared_historical_cross_species_target")
    for r in records:
        r["primary"] = next((p for p in PRIMARY if p in r["checks"]), "none")
        r["decision"] = "manual_review_only" if r["primary"]=="none" else "excluded"
    out = args.out
    out.mkdir(exist_ok=False)
    review_records = defaultdict(list)
    good_exp = defaultdict(list)
    base_reject = set(PRIMARY[:14])
    for r in new_records:
        key = r["gene"],r["term"],r["relation"]
        if not r["checks"] & base_reject:
            good_exp[key].append(r)
        if r["decision"]=="manual_review_only":
            review_records[key].append(r)
    rows = []
    for key, source_rows in sorted(good_exp.items()):
        gene, term, relation = key
        reviewed = review_records.get(key,[])
        pmid = {p for r in (reviewed or source_rows) for p in r["pmids"]}
        reasons = set().union(*(r["checks"] for r in source_rows))
        rows.append(dict(gene_id=gene,GO_id=term,namespace=source_rows[0]["branch"],relation_type=relation,
                         GO_name=nodes[term]["name"],evidence_code=cell(r["code"] for r in source_rows),
                         PMID=cell(pmid),original_gene_id=cell(r["product"] for r in source_rows),
                         B73_v5_mapping_basis=cell(r["route"] for r in source_rows),
                         experiment_type=cell(EXP[r["code"]] for r in source_rows),
                         experimental_material="not_verified_in_primary_paper",
                         source=cell(r["dataset"] for r in source_rows),
                         evidence_record_ids=cell(f"{r['dataset']}:{r['line']}" for r in source_rows),
                         previously_screened_pair=any(r["reviewed"] for r in source_rows),
                         first_seen_in_retrieved_current_export=any(not r["seen_prior"] for r in source_rows),
                         old_graph_exact_pair=term in graph[gene],domain_exact_pair=term in domain[gene],
                         pannzer_exact_pair=term in pannzer[gene],homology_exact_pair=term in homology[gene],
                         frozen_vocabulary_member=(source_rows[0]["branch"],term) in vocab,
                         known_pilot_PMID_overlap=bool(pmid & pilot_pmids),
                         previously_screened_PMIDs=cell(pmid & prior_screened_pmids),
                         shared_PanGene_groups=cell(pan.get(gene,())),
                         shared_cross_species_targets=cell(orth.get(gene,())),
                         independence_decision="source_independence_unverified_manual_review" if reviewed else "excluded",
                         exclusion_reasons=cell(reasons),
                         strict_independent=False))
    paper_counts = Counter(p for r in rows for p in r["PMID"].split("|") if p)
    for row in rows:
        row["PMIDs_shared_by_multiple_candidate_relations"] = cell(
            p for p in row["PMID"].split("|") if paper_counts[p] > 1)
    raw = []
    for r in records:
        redacted = "historical_test_gene" in r["checks"]
        raw.append(dict(record_id=f"{r['dataset']}:{r['line']}",source=r["dataset"],source_line=r["line"],
                        namespace=r["branch"],evidence_code=r["code"],source_taxon=r["taxon"],
                        gene_id=r["gene"],original_gene_id="" if redacted else r["product"],
                        original_symbol="" if redacted else r["source_symbol"],GO_id="" if redacted else r["term"],
                        original_GO_id="" if redacted else r["source_go"],ontology_status="" if redacted else r["ontology_status"],relation_type="" if redacted else r["relation"],
                        qualifier="" if redacted else r["qualifier"],PMID="" if redacted else cell(r["pmids"]),
                        original_reference="" if redacted else r["source_ref"],
                        B73_mapping_candidates="" if redacted else cell(r["genes"]),
                        B73_v5_mapping_basis="" if redacted else r["route"],
                        gene_product_form="" if redacted else r["form"],assigned_by="" if redacted else r["assigned_by"],
                        with_from="" if redacted else r["with_from"],annotation_date="" if redacted else r["annotation_date"],
                        annotation_extension="" if redacted else r["annotation_extension"],
                        experiment_type=EXP[r["code"]],experimental_material="not_verified_in_primary_paper",
                        previous_source_record=r["seen_prior"],previously_screened_pair=r["reviewed"],
                        primary_exclusion=r["primary"],exclusion_reasons=cell(r["checks"]),
                        independence_decision=r["decision"],strict_independent=False))
    papers = []
    reviews = [r for r in rows if r["independence_decision"] != "excluded"]
    out_of_vocab_only = [r for r in rows if r["exclusion_reasons"] == "outside_v1_2_frozen_vocabulary"]
    for purpose, queue in (("current_frozen_model_manual_review", reviews),
                           ("future_source_followup_only_outside_frozen_vocabulary", out_of_vocab_only)):
        for pmid in sorted({p for r in queue for p in r["PMID"].split("|")},key=lambda x:int(x.split(":")[1])):
            linked = [r for r in queue if pmid in r["PMID"].split("|")]
            papers.append(dict(PMID=pmid,purpose=purpose,PubMed_url=f"https://pubmed.ncbi.nlm.nih.gov/{pmid.split(':')[1]}/",
                               relation_count=len(linked),gene_ids=cell(r["gene_id"] for r in linked),
                               GO_ids=cell(r["GO_id"] for r in linked),namespaces=cell(r["namespace"] for r in linked),
                               evidence_codes=cell(r["evidence_code"] for r in linked),
                               review_tasks="confirm_maize_material_and_genotype; assay_supports_exact_GO_and_relation; check_first_public_date_and_preprint; resolve_old_annotation_and_paralog_dependencies"))
    summaries = []
    exclusions = []
    for b in ("BP","MF","CC","unresolved","ALL"):
        for s in list(datasets)+["combined"]:
            raw_b = [r for r in raw if (b=="ALL" or r["namespace"]==b) and (s=="combined" or r["source"]==s)]
            if not raw_b:
                continue
            group = [r for r in rows if (b=="ALL" or r["namespace"]==b)
                     and (s=="combined" or s in r["source"].split("|"))]
            pending = [r for r in group if r["independence_decision"]!="excluded"]
            summaries.append(dict(namespace=b,source=s,raw_experimental_annotations=len(raw_b),
                                  raw_excluded_rows=sum(r["independence_decision"]=="excluded" for r in raw_b),
                                  new_to_model_gene_rosters_relations=len(group),
                                  unique_B73_v5_genes=len({r["gene_id"] for r in group}),
                                  unique_GO_terms=len({r["GO_id"] for r in group}),
                                  unique_papers=len({p for r in group for p in r["PMID"].split("|")}),
                                  relations_first_seen_in_retrieved_current_export=(sum(
                                      r["first_seen_in_retrieved_current_export"] for r in group) if has_current else ""),
                                  needs_manual_review_relations=len(pending),
                                  needs_manual_review_genes=len({r["gene_id"] for r in pending}),
                                  excluded_mapped_relations=len(group)-len(pending),strict_independent_relations=0))
            for reason,count in Counter(r["primary_exclusion"] for r in raw_b if r["primary_exclusion"]!="none").items():
                exclusions.append(dict(namespace=b,source=s,primary_exclusion=reason,experimental_source_records=count))
    write_csv(out/"candidate_relations.csv",rows)
    write_csv(out/"experimental_source_records.csv",raw)
    write_csv(out/"branch_summary.csv",summaries)
    write_csv(out/"exclusion_summary.csv",exclusions)
    write_csv(out/"paper_review_queue.csv",papers,["PMID","purpose","PubMed_url","relation_count","gene_ids","GO_ids",
                                                  "namespaces","evidence_codes","review_tasks"])
    manifest = dict(inputs=INPUTS,retrieved_current_GAF_and_GPI=has_current,
                    old_test_access="nonsealed ID roster only; historic-gene evidence rows redacted",
                    historical_counts={**{k:len(v) for k,v in splits.items()},"v1_1_development":len(development),
                                       "used_pilot_genes":len(pilot_genes),"used_pilot_relations":len(pilot_pairs),
                                       "used_pilot_PMIDs":len(pilot_pmids),
                                       "previously_screened_PMIDs":len(prior_screened_pmids),
                                       "all_excluded_gene_ids":len(historical)},
                    scanned_evidence_code_counts=all_codes,hard_gate_priority=PRIMARY,
                    conclusions="no record is certified strict without source, material and family adjudication",
                    candidate_rows=len(rows), review_rows=len(reviews),
                    review_papers=sum(p["purpose"] == "current_frozen_model_manual_review" for p in papers),
                    followup_only_papers=sum(p["purpose"] != "current_frozen_model_manual_review" for p in papers),
                    raw_evidence_rows=len(raw), source_experimental_codes=EXP)
    (out/"source_manifest.json").write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print(json.dumps({"combined": [r for r in summaries if r["source"]=="combined"],
                      "paper_review_count":len(papers),"paper_ids":[r["PMID"] for r in papers]},indent=2))


if __name__=="__main__":
    main()


