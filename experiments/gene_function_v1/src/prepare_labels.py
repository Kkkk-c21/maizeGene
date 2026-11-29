
from collections import Counter, defaultdict
from functools import lru_cache
import re

import pandas as pd

from common import BRANCHES, require, table, write_json

NAMESPACE = {"biological_process": "BP", "molecular_function": "MF",
             "cellular_component": "CC"}
ROOTS = {"GO:0008150", "GO:0003674", "GO:0005575"}
EXPERIMENTAL = {"EXP", "IDA", "IPI", "IMP", "IGI", "IEP", "HTP", "HDA", "HMP", "HGI", "HEP"}


def read_ontology(path):
    terms = {}
    alternatives = {}
    parents = {}
    version = None
    with path.open(encoding="utf-8-sig") as stream:
        term = None
        for line in stream:
            line = line.strip()
            if line.startswith("data-version: "):
                version = line.split(": ", 1)[1]
            if line.startswith("["):
                term = {} if line == "[Term]" else None
            if term is None or ": " not in line:
                continue
            key, val = line.split(": ", 1)
            if key == "id":
                term["id"] = val
                terms[val] = term
            if key in {"name", "namespace", "is_obsolete"}:
                term[key] = val
            if key == "alt_id":
                alternatives[val] = term["id"]
            if key == "is_a":
                parents.setdefault(term["id"], set()).add(val.split()[0])
            if key == "relationship" and val.startswith("part_of GO:"):
                parents.setdefault(term["id"], set()).add(val.split()[1])
    require(version and terms, "Missing ontology version or terms")
    return terms, alternatives, parents, version


def alias_index(paths, genes, run):
    gene_set = set(genes)
    sources = table(paths["genes"], ["gene_id", "symbol", "aliases"])
    refs = table(paths["xref_nodes"], ["id", "gene_id"])
    require(refs.id.is_unique, "Duplicate historical ID node")
    edges = table(paths["xref_edges"], ["start_id", "end_id"])
    transcripts = table(paths["transcripts"], ["start_id", "end_id"])
    keys = defaultdict(set)
    for gene, symbol, aliases in sources.itertuples(index=False, name=None):
        for alias in [gene, symbol, *aliases.split(";")]:
            if alias.strip() and alias.strip() != "-":
                keys[alias.strip().casefold()].add(gene)
    for gene, transcript in transcripts.itertuples(index=False, name=None):
        require(gene in gene_set, "Noncanonical transcript parent")
        keys[transcript.casefold()].add(gene)
        keys[transcript.casefold().replace("_t", "_p")].add(gene)
    refs = refs.set_index("id").gene_id.to_dict()
    for gene, ref in edges.itertuples(index=False, name=None):
        require(gene in gene_set and ref in refs, "Dangling cross-version mapping")
        keys[refs[ref].casefold()].add(gene)
        keys[ref.casefold()].add(gene)
    out = [(key, gene) for key in sorted(keys) for gene in sorted(keys[key])]
    pd.DataFrame(out, columns=["alias", "gene_id"]).to_parquet(
        run / "data/query_aliases.parquet", index=False
    )
    return sum(len(matches) > 1 for matches in keys.values())


def prepare(paths, genes, features, run):
    ontology, alternate, parents, version = read_ontology(paths["ontology"])
    gene_set = set(genes)
    graph_go = table(paths["go_nodes"], ["id", "name"])
    require(graph_go.id.is_unique, "Duplicate GO nodes")
    graph_names = graph_go.set_index("id").name.to_dict()
    graph = table(paths["go_edges"], ["start_id", "end_id", "evidence_id", "type"])
    require(graph.start_id.isin(gene_set).all() and graph.end_id.isin(graph_names).all(),
            "Dangling annotation")
    require(set(graph.type) == {"HAS_FUNCTION"}, "GO relation mismatch")
    go_evidence = table(paths["evidence"]).set_index("id")
    require(set(graph.evidence_id.map(go_evidence.evidence_code)) == {"MaizeGDB GO terms"},
            "Graph source provenance changed")
    graph_pairs = set(zip(graph.start_id, graph.end_id))
    aggregate = table(paths["go_aggregate"], ["gene_model", "obo_terms"])
    aggregate_pairs = {
        (gene, term) for gene, value in aggregate.itertuples(index=False, name=None)
        for term in re.findall(r"GO:\d{7}", value) if gene in gene_set
    }
    require(graph_pairs == aggregate_pairs, "Graph GO pairs differ from aggregate")
    predicted = table(paths["pannzer"], ["qpid", "ontology", "goid"], sep="\t")
    transcript_map = table(paths["transcripts"], ["start_id", "end_id"])
    protein_parent = {transcript.replace("_T", "_P"): gene for gene, transcript in
                      transcript_map.itertuples(index=False, name=None)}
    prediction_gene = predicted.qpid.map(protein_parent)
    require(prediction_gene.notna().all(), "PANNZER protein mapping incomplete")
    predicted_terms = "GO:" + predicted.goid.str.zfill(7)
    predicted_pairs = set(zip(prediction_gene, predicted_terms))

    @lru_cache(None)
    def ancestors(term):
        direct = parents.get(term, set())
        return direct.union(*(ancestors(parent) for parent in direct))

    normalized_predictions = {(g, alternate.get(t, t)) for g, t in predicted_pairs}
    possible_pannzer_ancestors = {
        (gene, ancestor) for gene, term in normalized_predictions
        for ancestor in ancestors(term)
    }
    proxy = "verified_go" not in paths
    reasons = Counter()
    selected = defaultdict(set)
    index = {}
    namespace_short = defaultdict(set)
    for term, branch in zip(predicted_terms, predicted.ontology):
        namespace_short[alternate.get(term, term)].add(branch)
    normalized_graph = {(g, alternate.get(t, t)) for g, t in graph_pairs}
    for original in sorted(graph_names):
        term = alternate.get(original, original)
        info = ontology.get(term, {})
        branch = NAMESPACE.get(info.get("namespace", ""), "")
        hints = namespace_short.get(term, set())
        if branch and hints and hints != {branch}:
            reasons["pannzer_namespace_disagreement_terms"] += 1
        index[term] = (info.get("name", graph_names[original]), branch,
                       info.get("is_obsolete") != "true" and bool(branch))
    if proxy:
        source_refs = set(graph.evidence_id)
        for gene, term in sorted(normalized_graph):
            if (gene, term) in normalized_predictions:
                reasons["exact_pannzer_pairs"] += 1
            elif (gene, term) in possible_pannzer_ancestors:
                reasons["possible_pannzer_ancestor_pairs"] += 1
            elif term in ROOTS or not index[term][2]:
                reasons["root_obsolete_or_unresolved_pairs"] += 1
            else:
                selected[(gene, term)].update(source_refs)
    else:
        cols = ["gene_id", "GO_id", "evidence_code", "reference_id", "qualifier"]
        supplied = table(paths["verified_go"], cols, sep="\t")
        for gene, original, evidence_code, reference, qualifier in supplied[cols].itertuples(
            index=False, name=None
        ):
            term = alternate.get(original, original)
            info = ontology.get(term, {})
            branch = NAMESPACE.get(info.get("namespace", ""), "")
            if (gene not in gene_set or not branch or info.get("is_obsolete") == "true"
                    or term in ROOTS or "NOT" in qualifier.split("|")
                    or evidence_code not in EXPERIMENTAL
                    or re.fullmatch(r"PMID:\d+", reference) is None):
                reasons["ineligible_supplied_rows"] += 1
                continue
            index[term] = (info["name"], branch, True)
            selected[(gene, term)].add(reference)
    labels = pd.DataFrame([
        (gene, term, index[term][1], "|".join(sorted(refs)))
        for (gene, term), refs in sorted(selected.items())
    ], columns=["gene_id", "GO_id", "namespace", "evidence_refs"])
    require(set(labels.namespace) == set(BRANCHES), "Insufficient target coverage across branches")
    terms = pd.DataFrame([
        (term, name, branch) for term, (name, branch, active) in sorted(index.items())
        if active and term not in ROOTS
    ], columns=["GO_id", "GO_name", "namespace"])
    terms.to_csv(run / "data/term_catalog.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(sorted(alternate.items()), columns=["alias", "GO_id"]).to_csv(
        run / "data/term_aliases.csv", index=False
    )
    annotated = {g for g, _ in graph_pairs}
    domain_genes = set(features.loc[features.has_domain, "gene_id"])
    audit = {
        "target_tier": "snapshot_proxy" if proxy else "experimental_pmid",
        "ontology_version": version, "all_graph_GO_nodes": len(graph_go),
        "all_graph_GO_pairs": len(graph_pairs), "all_graph_GO_genes": len(annotated),
        "genes_with_GO_and_domain": len(annotated & domain_genes),
        "genes_with_neither_GO_nor_domain": len(gene_set - (annotated | domain_genes)),
        "pannzer_rows": len(predicted), "pannzer_gene_GO_pairs": len(predicted_pairs),
        "pannzer_pairs_in_graph": len(predicted_pairs & graph_pairs),
        "label_filters": dict(reasons), "eligible_pairs": len(labels),
        "eligible_genes": labels.gene_id.nunique(),
        "eligible_by_branch": {
            n: {"genes": subset.gene_id.nunique(), "pairs": len(subset),
                "terms": subset.GO_id.nunique()}
            for n, subset in labels.groupby("namespace")
        },
        "ambiguous_alias_keys": alias_index(paths, genes, run),
        "graph_evidence_ids": sorted(set(graph.evidence_id)),
        "paper_level_references_available": not proxy,
    }
    write_json(run / "data/label_audit.json", audit)
    return labels, audit, normalized_graph


