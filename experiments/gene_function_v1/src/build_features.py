
import json
import csv

import numpy as np
import pandas as pd

from common import RELEASE, require, table, write_json


def check(frame, endpoint, valid, kind):
    require(frame[endpoint].isin(valid).all(), f"Unexpected endpoint in {kind}")
    require(set(frame.dataset_release_id) == {RELEASE}, f"Release mismatch in {kind}")


def build(paths, genes, run):
    gene_set = set(genes)
    transcripts = table(paths["transcripts"], ["start_id", "end_id"])
    require(transcripts.end_id.is_unique, "Ambiguous transcript")
    transcript_gene = transcripts.set_index("end_id").start_id
    dn = table(paths["domain_nodes"], ["id", "signature_db", "signature_id"])
    require(dn.id.is_unique and dn.id.str.fullmatch(r"(?:IPR\d+|Pfam:PF\d+(?:\.\d+)?)").all(), "Domain IDs")
    require((dn.signature_db == "Pfam").all()
            and dn.signature_id.str.fullmatch(r"PF\d+(?:\.\d+)?").all(), "Non-Pfam domains")
    de = table(paths["domain_edges"], ["start_id", "end_id", "transcript_id", "type",
                                      "evidence_id", "dataset_release_id"])
    check(de, "start_id", gene_set, "domains")
    require(set(de.type) == {"HAS_DOMAIN"}, "Domain relation mismatch")
    require((de.transcript_id.map(transcript_gene) == de.start_id).all(), "Domain transcript mismatch")
    evidence = table(paths["evidence"]).set_index("id")
    require(set(de.evidence_id.map(evidence.evidence_code)) == {"MaizeGDB InterProScan"},
            "Unverified domain source")
    pfams = de.end_id.map(dn.set_index("id").signature_id)
    require(pfams.notna().all(), "Dangling domain")
    # InterPro and Pfam IDs jointly identify hits; repeated transcript hits collapse.
    de["signature"] = de.end_id + "|" + pfams
    domains = de.groupby("start_id").signature.agg(lambda x: sorted(set(x))).to_dict()

    on = table(paths["ortho_nodes"], ["id", "species", "taxon_id", "source_id"])
    require(on.id.is_unique and set(on.source_id) == {"ensembl_compara"}, "Ortholog node keys")
    oe = table(paths["ortho_edges"], ["start_id", "end_id", "type", "homology_type",
                                     "target_perc_id", "source_id", "evidence_id",
                                     "dataset_release_id"])
    check(oe, "start_id", gene_set, "orthologs")
    require(set(oe.type) == {"ORTHOLOG_OF"} and set(oe.source_id) == {"ensembl_compara"},
            "Orthology source mismatch")
    require(not oe.duplicated(["start_id", "end_id"]).any(), "Duplicate ortholog pair")
    oe["taxon"] = oe.end_id.map(on.set_index("id").taxon_id)
    require(oe.taxon.notna().all() and (oe.taxon != "").all(), "Dangling ortholog or missing taxon")
    ortho_refs = set(oe.evidence_id)
    # Only retrieve provenance lines for references actually carried by the ortholog edges.
    import csv
    with paths["ortho_evidence"].open(encoding="utf-8-sig", newline="") as stream:
        orthology_sources = {row["id"]: row for row in csv.DictReader(stream)
                             if row["id"] in ortho_refs}
    require(set(orthology_sources) == ortho_refs and all(
        row["source_id"] == "ensembl_compara"
        and row["method"] == "parsed_from_ensembl_compara_homologies"
        and "release-63" in row["original_payload_uri"]
        for row in orthology_sources.values()
    ), "Orthology provenance unavailable")
    oe["identity"] = pd.to_numeric(oe.target_perc_id.replace("", np.nan))
    observed = oe.identity.dropna()
    require(observed.between(0, 100).all(), "Percent identity outside [0, 100]")
    orthology = pd.DataFrame(index=genes)
    orthology.columns.name = None
    ortho_counts = {}
    for taxon, subset in oe.groupby("taxon"):
        ortho_counts[taxon] = {"edges": len(subset), "genes": subset.start_id.nunique(),
                              "identity_missing": int(subset.identity.isna().sum()),
                              "species": sorted(set(on[on.taxon_id == taxon].species))}
        by_gene = subset.groupby("start_id")
        prefix = f"ortholog_{taxon}_"
        orthology[prefix + "count"] = by_gene.size().reindex(genes, fill_value=0)
        for category in ("one2one", "one2many", "many2many"):
            counter = subset[subset.homology_type == "ortholog_" + category].groupby("start_id").size()
            orthology[prefix + category] = counter.reindex(genes, fill_value=0)
        for name, method in (("identity_mean", "mean"), ("identity_max", "max"),
                             ("identity_sd", "std")):
            values = by_gene.identity.agg(method)
            if method == "std":
                values = values.mask(by_gene.identity.count() == 1, 0)
            orthology[prefix + name] = values.reindex(genes)
    require(set(oe.homology_type) <= {"ortholog_one2one", "ortholog_one2many",
                                     "ortholog_many2many"}, "Unexpected homology type")

    pn = table(paths["pan_nodes"], ["id", "analysis_version"])
    pe = table(paths["pan_edges"], ["start_id", "end_id", "type", "dataset_release_id"])
    check(pe, "start_id", gene_set, "pan")
    require(set(pe.type) == {"MEMBER_OF_PAN_GENE"} and set(pn.analysis_version) == {"pan-zea.v4"},
            "PanGene version mismatch")
    require(pn.id.is_unique and pe.end_id.isin(pn.id).all(), "Invalid pan-group ID")
    groups = {}
    member_entries = 0
    all_groups = 0
    with paths["pan_members"].open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            all_groups += 1
            members = row["member_gene_model_ids"]
            require(len(members) == row["member_count"], "Member count mismatch")
            member_entries += len(members)
            if not row["b73_v5_gene_ids"]:
                continue
            group_id = row["pan_gene_id"]
            require(row["analysis_version"] == "pan-zea.v4" and group_id not in groups,
                    "Unexpected/duplicate raw PanGene group")
            groups[group_id] = (set(row["b73_v5_gene_ids"]), set(members))
    pe = pe.drop_duplicates(["start_id", "end_id"])
    require(set(pe.end_id) == set(groups) == set(pn.id), "Pan group sets mismatch")
    gene_groups = pe.groupby("start_id").end_id.agg(lambda x: sorted(x)).to_dict()
    require(all(gene in groups[group][0] for gene, group in pe[["start_id", "end_id"]]
                .itertuples(index=False, name=None))
            and sum(len(g[0]) for g in groups.values()) == len(pe),
            "PanGene edges disagree with member source")
    member_counts = [
        len(set().union(*(groups[group][1] for group in gene_groups.get(gene, []))))
        for gene in genes
    ]

    data = pd.DataFrame({
        "gene_id": genes,
        "domains": [domains.get(g, []) for g in genes],
        "pan_groups": [gene_groups.get(g, []) for g in genes],
        "pan_group_count": [len(gene_groups.get(g, [])) for g in genes],
        "pan_member_models": member_counts,
        "has_domain": [g in domains for g in genes],
        "has_ortholog": pd.Index(genes).isin(oe.start_id),
        "has_pan": [g in gene_groups for g in genes],
    })
    data = pd.concat([data, orthology.reset_index(drop=True)], axis=1)
    data.to_parquet(run / "data/features.parquet", index=False)
    coverage = data[["gene_id", "has_domain", "has_ortholog", "has_pan"]]
    coverage.to_csv(run / "data/feature_coverage.csv", index=False)
    stats = {
        "domain_nodes": len(dn), "domain_raw_hits": len(de),
        "domain_gene_pairs": len(de.drop_duplicates(["start_id", "end_id"])),
        "domain_signature_combinations": len({tuple(v) for v in domains.values()}),
        "domain_provenance": "MaizeGDB B73 v5 InterProScan-derived hit edges",
        "domain_evidence_ids": sorted(set(de.evidence_id)),
        "ortholog_nodes": len(on), "ortholog_edges": len(oe), "ortholog_by_taxon": ortho_counts,
        "ortholog_provenance": "Ensembl Plants release-63, Compara.116",
        "ortholog_evidence_ids": sorted(ortho_refs),
        "pan_provenance": "MaizeGDB pan-zea.v4 Pandagma 20260719",
        "pan_b73_groups": len(pn), "pan_b73_pairs": len(pe),
        "pan_all_groups": all_groups, "pan_all_member_entries": member_entries,
        "material_coverage": "Excluded: no verified model-to-material mapping",
        "model_numeric_columns": {"ortholog": list(orthology), "pan": [
            "pan_group_count", "pan_member_models"]},
        "coverage": {c: int(coverage[c].sum()) for c in coverage if c != "gene_id"},
        "no_features": int((~coverage.iloc[:, 1:].any(axis=1)).sum()),
        "sequence_expression": "Not activated in this first-pass protocol",
    }
    write_json(run / "data/feature_provenance.json", stats)
    return data, stats

