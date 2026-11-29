"""Read-only B73 v5 evidence and exploratory ranking queries."""
import argparse
from collections import Counter, defaultdict
import csv
from functools import cached_property
from hashlib import file_digest, sha256
import json
import math
from pathlib import Path
import sys

APP_VERSION = "MaizeGene Multi-Trait v0.3"
DEFAULT_PROJECT = Path("D:/cyq/maizeGene")
THEMES = {"named_phenotype_or_trait", "broad_plant_process_or_response"}
MODES = ("domain", "ortholog", "pan")
COVERAGE_GROUPS = (
    "domain", "ortholog", "pan", "domain|ortholog", "domain|pan",
    "ortholog|pan", "domain|ortholog|pan",
)
DEMO_TRAITS = ("株高", "开花时间", "籽粒产量", "耐旱性")
DEMO_GENES = ("br2", "Zm00001eb000060")
REGISTRY = Path(__file__).with_name("ranking_registry.json")


def csv_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def file_sha256(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def split_values(text):
    return [value for value in text.split("|") if value]


def take(items, limit):
    return items[:limit] if limit else items


def text_fields(row, fields):
    return {key: row[key] or None for key in fields.split()}


def frozen_prediction(row):
    result = text_fields(row, "gene_id trait_id coverage_group rank_scope evidence_status "
                              "prediction_status prediction_category model_version")
    result["evidence_type"] = "frozen_weak_seed_similarity"
    result.update({key: int(row[key]) if row[key] else None for key in
                   ("rank", "n_scored_modalities", "tie_first_rank", "tie_last_rank")})
    result["supporting_seed_genes"] = split_values(row["supporting_seed_genes"])
    result["support_sources"] = {
        "evidence_record_ids": split_values(row["evidence_record_ids"]),
        "paper_ids": split_values(row["evidence_paper_ids"]),
        **text_fields(row, "evidence_source feature_source"),
    }
    result["score"] = float(row["score"]) if row["score"] else None
    for mode in MODES:
        for metric in ("score", "percentile", "rank", "comparable_seed_count"):
            key = f"{mode}_{metric}"
            number_type = float if metric in ("score", "percentile") else int
            result[key] = number_type(row[key]) if row[key] else None
        key = f"{mode}_top_neighbors"
        result[key] = split_values(row[key])
    return result


class FrozenRanking:
    def __init__(self, root, entry):
        path = root / entry["predictions"]
        manifest = read_json(root / entry["manifest"])
        self.seed_count = len(set(manifest["train_gene_ids"]))
        self.model_version = manifest["config"]["model_version"]
        if (manifest["trait_id"] != entry["trait_id"]
                or self.seed_count != entry["seed_count"]
                or file_sha256(path) != manifest["output_sha256"][path.name]):
            raise ValueError(f"Frozen ranking or seed manifest mismatch: {path}")
        self.source = str(path)
        self.rows = {}
        self.groups = {group: [] for group in COVERAGE_GROUPS}
        observed_seeds = set()
        for row in csv_rows(path):
            gene = row["gene_id"]
            if (gene in self.rows or row["trait_id"] != entry["trait_id"]
                    or row["model_version"] != self.model_version):
                raise ValueError(f"Unexpected ranking row: {gene}")
            self.rows[gene] = row
            if row["training_seed"] == "True":
                observed_seeds.add(gene)
            if row["rank"]:
                if row["rank_scope"] != "within_exact_coverage_group" or not row["score"]:
                    raise ValueError(f"Unexpected rank scope or missing score: {gene}")
                self.groups[row["coverage_group"]].append(row)
            elif row["score"]:
                raise ValueError(f"Score without within-group rank: {gene}")
        if observed_seeds != set(manifest["train_gene_ids"]):
            raise ValueError(f"Seed identities mismatch: {path}")
        for rows in self.groups.values():
            rows.sort(key=lambda row: int(row["rank"]))

    def trait_results(self, limit, known_genes):
        groups = []
        for group, rows in self.groups.items():
            novel = [row for row in rows if row["gene_id"] not in known_genes
                     and row["prediction_category"] == "unrecorded_exploratory_candidate"]
            groups.append({
                "coverage_group": group,
                "scored_genes": len(rows),
                "unrecorded_exploratory_candidates": len(novel),
                "candidates": [frozen_prediction(row) for row in take(novel, limit)],
            })
        return {
            "model_version": self.model_version,
            "source": self.source,
            "seed_count": self.seed_count,
            "rank_scope": "within_exact_coverage_group",
            "rank_reference": "all_scored_genes_in_group_including_recorded_genes",
            "universe_genes": len(self.rows),
            "unscored_genes_by_status": dict(Counter(
                row["prediction_status"] for row in self.rows.values() if not row["rank"])),
            "groups": groups,
        }


class EvidenceIndex:
    def __init__(self):
        self.by_trait = defaultdict(list)
        self.by_gene = defaultdict(list)

    def add(self, record):
        self.by_trait[record["trait_id"]].append(record)
        if record["gene_id"]:
            self.by_gene[record["gene_id"]].append(record)


class Queries:
    def __init__(self, project):
        experiments = project / "experiments"
        self.trait_root = experiments / "gene_trait_v1"
        self.atlas_root = self.trait_root / "external_gwas_audit"
        self.go_root = experiments / "gene_function_v1"
        entries = read_json(REGISTRY)
        self.registry = {entry["trait_id"]: entry for entry in entries}
        self.catalog, self.trait_names, self.aliases = self.load_catalog()

    def load_catalog(self):
        traits = {}
        for row in csv_rows(self.trait_root / "trait_model_readiness.csv"):
            name = row["audit_trait_name"]
            if not name or row["trait_target_status"] not in THEMES:
                continue
            item = traits.setdefault(name, {"aliases": {name}, "accessions": set(),
                                           "trait_target_status": row["trait_target_status"]})
            item["aliases"].add(row["trait_normalized"])
        for row in csv_rows(self.atlas_root / "gwas_trait_coverage.csv"):
            name = row["related_or_equivalent_existing_theme"]
            if row["trait_match_status"] == "synonym_or_same_theme" and name in traits:
                traits[name]["accessions"].add(row["trait_accession"])
                traits[name]["aliases"].add(row["atlas_trait"])
        readiness = {
            row["theme_name"]: row
            for row in csv_rows(self.atlas_root / "trait_model_readiness_after_gwas.csv")
            if row["theme_name"] in traits and not row["new_native_trait_accession"]
        }
        aliases = defaultdict(set)
        catalog, names = {}, {}
        for name, item in sorted(traits.items()):
            accessions = sorted(item["accessions"])
            trait_id = (accessions[0] if len(accessions) == 1 else
                        f"MAIZEGENE:TRAIT:{sha256(name.encode()).hexdigest()[:16]}")
            names[name] = trait_id
            keys = sorted((item["aliases"] | set(accessions) | {trait_id}) - {""})
            enabled = self.registry.get(trait_id)
            prior = readiness.get(name, {})
            catalog[trait_id] = {
                "trait_id": trait_id,
                "trait_name": name,
                "trait_target_status": item["trait_target_status"],
                "aliases": keys,
                "atlas_exact_accessions": accessions,
                "prediction_status": "exploratory_ranking_enabled" if enabled else "evidence_only",
                "ranking_note": "复用冻结的弱监督种子排序" if enabled else "仅支持证据检索，暂无合格冻结种子集",
                "frozen_seed_count": enabled["seed_count"] if enabled else 0,
                "prior_readiness_action": prior.get("current_action"),
                "atlas_priority_candidate_genes": int(prior.get("priority_genes") or 0),
            }
            for alias in keys:
                aliases[alias.casefold()].add(trait_id)
        if not self.registry.keys() <= catalog.keys():
            raise ValueError("Ranking registry refers to an unknown canonical trait")
        return catalog, names, aliases

    def resolve_trait(self, key):
        key = key.strip()
        if key in self.trait_names:
            return self.trait_names[key]
        if key in self.catalog:
            return key
        matches = self.aliases.get(key.casefold(), set())
        if len(matches) != 1:
            raise ValueError(f"Unknown or ambiguous trait {key!r}: {sorted(matches)}")
        return next(iter(matches))

    def catalog_rows(self):
        for trait_id, item in self.catalog.items():
            records = self.evidence.by_trait[trait_id]
            known = {record["gene_id"] for record in records if record["section"] == "known"}
            yield {**item, "known_association_or_candidate_genes": len(known),
                   "indexed_evidence_records": len(records)}

    @cached_property
    def evidence(self):
        evidence = EvidenceIndex()
        path = self.trait_root / "trait_evidence_tiers.csv"
        for row in csv_rows(path):
            trait = self.trait_names.get(row["audit_trait_name"])
            if not trait:
                continue
            unique = row["uniquely_mapped"] == "True"
            tier = row["evidence_tier"]
            status = {"A": "direct_maize_phenotype_evidence", "B": "genetic_association_candidate",
                      "C": "auxiliary_signal"}.get(tier, "unresolved_or_excluded_literature")
            accepted = unique and tier in {"A", "B"}
            evidence.add({
                **text_fields(row, "evidence_record_id gene_mention audit_b73_gene_id "
                                   "audit_mapping_basis audit_mapping_candidates canonical_paper_id "
                                   "pmid doi source_row association_evidence_status scoped_result_type "
                                   "audit_effect_direction supporting_text audit_reason_codes"),
                "trait_id": trait,
                "gene_id": row["audit_b73_gene_id"] if unique else None,
                "evidence_type": status,
                "evidence_tier": tier,
                "reviewed_direct_anchor": row["audit_reviewed_direct_anchor"] == "True",
                "section": "known" if accepted else "literature_context",
                "source_file": str(path),
            })
        path = self.atlas_root / "gwas_gene_mapping_audit.csv"
        for row in csv_rows(path):
            trait = self.trait_names.get(row["existing_theme"])
            if not trait:
                continue
            exact = row["trait_match_status"] == "synonym_or_same_theme"
            related = row["trait_match_status"] == "related_not_equivalent"
            if not exact and not related:
                continue
            mapped = (row["mapped_candidate"] == "True"
                      and row["gene_mapping_status"] == "unique_reciprocal_gene_id"
                      and bool(row["b73_v5_gene_id"]))
            evidence.add({
                **text_fields(row, "source_tsv_line atlas_gap_id study_id pmid population_original "
                                   "trait_accession atlas_trait trait_match_status "
                                   "b73_v4_chr_original b73_v4_pos_1based b73_v5_coordinate_status "
                                   "b73_v5_coordinate_chr b73_v5_coordinate_pos_1based "
                                   "reported_gene_token candidate_b73_v5_gene_ids "
                                   "gene_mapping_status mapping_basis p_value_original study_significance_status "
                                   "targeted_publication_review_status reviewed_assay_pmid reviewed_assay_source"),
                "trait_id": trait,
                "gene_id": row["b73_v5_gene_id"] if mapped else None,
                "evidence_type": "GWAS_reported_gene_candidate" if mapped else "GWAS_locus_or_unresolved_gene",
                "priority_intragenic": row["single_gene_intragenic_priority_candidate"] == "True",
                "section": "related_endpoint" if related else ("known" if mapped else "gwas_locus"),
                "source_file": str(path),
            })
        return evidence

    @cached_property
    def rankings(self):
        return {trait_id: FrozenRanking(self.trait_root, entry)
                for trait_id, entry in self.registry.items()}

    @cached_property
    def go(self):
        sys.dont_write_bytecode = True
        sys.path.insert(0, str(self.go_root / "src"))
        try:
            import predict_unknown_genes as legacy
        finally:
            sys.path.pop(0)
        self.legacy_go = legacy
        return legacy.Prediction(self.go_root / "run_20261109_snapshot_proxy")

    @cached_property
    def go_matrices(self):
        go = self.go
        return {branch: go.matrices(branch, build=False) for branch in self.legacy_go.BRANCHES}

    def grouped_associations(self, records, key):
        groups = defaultdict(list)
        for record in records:
            if record["section"] == "known":
                groups[record[key]].append(record)
        result = []
        for _, group in sorted(groups.items()):
            first = group[0]
            result.append({
                "gene_id": first["gene_id"],
                "trait_id": first["trait_id"],
                "trait_name": self.catalog[first["trait_id"]]["trait_name"],
                "score": None,
                "rank": None,
                "coverage_group": None,
                "model_version": None,
                "evidence_types": sorted({record["evidence_type"] for record in group}),
                "evidence": group,
            })
        return result

    def trait(self, key, limit):
        trait_id = self.resolve_trait(key)
        records = self.evidence.by_trait[trait_id]
        known = self.grouped_associations(records, "gene_id")
        ranking = self.rankings[trait_id] if trait_id in self.registry else None
        result = {
            "trait": self.catalog[trait_id],
            "known_gene_count": len(known),
            "known_associations": take(known, limit),
            "evidence_record_counts": dict(Counter(record["section"] for record in records)),
            "exploratory_ranking": (
                ranking.trait_results(limit, {item["gene_id"] for item in known})
                if ranking else None
            ),
        }
        for section in ("literature_context", "gwas_locus", "related_endpoint"):
            result[section] = take([record for record in records if record["section"] == section], limit)
        return result

    def go_for_gene(self, gene, limit):
        go = self.go
        index = go.model["gene_to_row"][gene]
        known = go.known.get(gene, {})
        coverage = go.coverage[index]
        observed = [{
            "gene_id": gene, "GO_id": term, "GO_name": go.terms.get(term, {}).get("GO_name"),
            "namespace": go.term_namespace.get(term),
            "evidence_type": "existing_GO_annotation", "evidence_refs": [ref] if ref else [],
            "score": None, "rank": None, "feature_coverage": coverage, "model_version": None,
        } for term, ref in sorted(known.items())]
        candidates = []
        statuses = {}
        for branch, (matrix, neighbors, similarities) in self.go_matrices.items():
            vocab = go.model["branches"][branch]["terms"]
            branch_rows = []
            supported = 0
            for rank, (column, value) in enumerate(self.legacy_go.ranked_row(matrix, index), 1):
                if not math.isfinite(value) or value <= 0:
                    continue
                supported += 1
                term = vocab[column]
                if term in known or (limit and len(branch_rows) >= limit):
                    continue
                record, _ = go.record(branch, index, term, column, rank, float(value),
                                      neighbors, similarities, self.legacy_go.PREDICTED)
                record.update({
                    "evidence_type": "frozen_GO_model_candidate",
                    "evidence_refs": split_values(record["evidence_refs"]),
                    "supporting_neighbors": json.loads(record["supporting_neighbors"]),
                    "model_version": "MaizeGene GO v1.0 snapshot_proxy",
                    "rank_scope": "within_GO_namespace_including_observed_terms",
                })
                branch_rows.append(record)
            if branch_rows:
                status = "exploratory_prediction"
            elif coverage == "none":
                status = "abstained_no_features"
            elif supported:
                status = "no_novel_supported_terms"
            else:
                status = "insufficient_positive_neighbor_support"
            statuses[branch] = {"status": status, "returned_candidates": len(branch_rows),
                                "scored_terms_with_positive_support": supported}
            candidates.extend(branch_rows)
        return {
            "GO_annotation_status": "observed_annotations" if observed else "no_observed_annotation",
            "GO_feature_coverage": coverage,
            "observed_go": observed,
            "go_candidates": candidates,
            "go_branch_status": statuses,
            "go_source": str(go.run),
        }

    def gene(self, key, limit):
        gene = self.go.resolve_gene(key.strip())
        records = self.evidence.by_gene[gene]
        known = self.grouped_associations(records, "trait_id")
        enabled = []
        for trait_id, ranking in self.rankings.items():
            row = ranking.rows.get(gene)
            if row is None:
                raise ValueError(f"Gene missing from the registered trait prediction universe: {gene}")
            score = frozen_prediction(row)
            score["trait_name"] = self.catalog[trait_id]["trait_name"]
            enabled.append(score)
        return {
            "query": key,
            "gene_id": gene,
            **self.go_for_gene(gene, limit),
            "known_trait_associations": known,
            "enabled_trait_scores": enabled,
            "exploratory_trait_associations": [
                score for score in enabled if score["score"] is not None
                and score["prediction_category"] == "unrecorded_exploratory_candidate"
                and not any(item["trait_id"] == score["trait_id"] for item in known)
            ],
            "literature_context": take(
                [record for record in records if record["section"] == "literature_context"], limit),
            "related_endpoint": take(
                [record for record in records if record["section"] == "related_endpoint"], limit),
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=DEFAULT_PROJECT)
    parser.add_argument("--output", type=Path, help="Create a new UTF-8 output file")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("catalog")
    commands.add_parser("catalog-csv")
    for command in ("trait", "gene", "demo"):
        subparser = commands.add_parser(command)
        if command != "demo":
            subparser.add_argument("query")
        subparser.add_argument("--top", type=int, default=5,
                               help="Per list/group limit. 0 returns all.")
    args = parser.parse_args()
    if getattr(args, "top", 0) < 0:
        parser.error("--top must be non-negative")
    if args.output:
        # Guard every write before opening the file, including user-provided paths.
        output = args.output.resolve()
        root = args.project.resolve()
        release = root / "experiments/gene_trait_v1/multi_trait_v0_3"
        if output.is_relative_to(root) and not output.is_relative_to(release):
            parser.error("Within the project, write outputs only under multi_trait_v0_3")
    try:
        query = Queries(args.project.resolve())
        if args.command == "catalog-csv":
            if not args.output:
                parser.error("catalog-csv requires --output")
            rows = list(query.catalog_rows())
            with output.open("x", encoding="utf-8-sig", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
                writer.writeheader()
                for row in rows:
                    writer.writerow({key: " | ".join(val) if isinstance(val, list) else val
                                     for key, val in row.items()})
            return
        if args.command == "catalog":
            result = {"retrievable_traits": len(query.catalog), "enabled_rankings": len(query.registry),
                      "traits": list(query.catalog_rows())}
        elif args.command == "trait":
            result = query.trait(args.query, args.top)
        elif args.command == "gene":
            result = query.gene(args.query, args.top)
        else:
            result = {
                "trait_queries": [query.trait(name, args.top) for name in DEMO_TRAITS],
                "gene_queries": [query.gene(gene, args.top) for gene in DEMO_GENES],
            }
        payload = json.dumps({"query_version": APP_VERSION, **result}, ensure_ascii=False,
                             indent=2, allow_nan=False) + "\n"
        if args.output:
            with output.open("x", encoding="utf-8") as stream:
                stream.write(payload)
        else:
            sys.stdout.reconfigure(encoding="utf-8")
            sys.stdout.write(payload)
    except (OSError, ValueError, RuntimeError) as exc:
        parser.exit(2, f"Query error: {exc}\n")


if __name__ == "__main__":
    main()
