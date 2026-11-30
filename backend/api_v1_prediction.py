"""Read-only adapters for published GO v1.0 and trait v0.3 artifacts."""
from collections import Counter
from contextlib import contextmanager
import csv
from functools import cached_property, lru_cache
from itertools import islice, takewhile
import json
import logging
import os
from pathlib import Path
import runpy
from threading import RLock
from typing import Annotated, Literal

from fastapi import APIRouter, Depends, HTTPException, Path as ApiPath, Query
from pydantic import BaseModel, Field

from .api_v1_graph import Limit, Offset, Page

router = APIRouter(prefix="/api/v1", tags=["Frozen predictions"])
from .runtime_config import DATA_ROOT as ROOT
GO_VERSION = "MaizeGene GO v1.0 snapshot_proxy"
GO_CACHE = "go_v1_frozen_deployment_cache"
GO_ANNOTATIONS = "go_v1_snapshot_annotations"
GO_UNKNOWN = "go_v1_published_unknown_gene_predictions"
TRAIT_SOURCE = "trait_v0_3_registered_frozen_ranking"
Namespace = Literal["BP", "MF", "CC"]
GeneKey = Annotated[str, ApiPath(min_length=1, max_length=100)]
EvidenceLimit = Annotated[int, Query(ge=1, le=50)]
logger = logging.getLogger(__name__)


class Neighbor(BaseModel):
    gene_id: str
    similarity: float


class GOResult(BaseModel):
    gene_id: str
    GO_id: str
    GO_name: str | None
    namespace: Namespace | None
    score: float | None = None
    rank: int | None = None
    rank_scope: str | None = None
    feature_modalities: list[str]
    evidence_refs: list[str]
    supporting_neighbors: list[Neighbor] = Field(default_factory=list)
    model_version: str | None = None
    source: str


class GOBranch(BaseModel):
    namespace: Namespace
    status: str
    abstention_reason: str | None
    candidates: list[GOResult]
    page: Page


class GenePredictions(BaseModel):
    gene_id: str
    annotation_status: str
    observed_go: list[GOResult]
    observed_page: Page
    go_branches: list[GOBranch]
    model_version: str


class GOTermGenes(BaseModel):
    GO_id: str
    GO_name: str | None
    namespace: Namespace | None
    status: str
    model_version: str
    candidates: list[GOResult]
    page: Page


class UnknownGenes(BaseModel):
    annotation_scope: Literal["no_GO_in_frozen_snapshot"]
    model_version: str
    candidates: list[GOResult]
    page: Page


class TraitState(BaseModel):
    trait_id: str
    trait_name: str
    prediction_status: str
    ranking_note: str
    frozen_seed_count: int


class TraitEvidence(BaseModel):
    trait_id: str
    gene_id: str | None
    evidence_type: str
    evidence_tier: str | None = None
    section: str
    source: str
    evidence_record_id: str | None = None
    source_row: str | None = None
    source_tsv_line: str | None = None
    canonical_paper_id: str | None = None
    pmid: str | None = None
    doi: str | None = None
    study_id: str | None = None
    atlas_gap_id: str | None = None
    trait_accession: str | None = None
    atlas_trait: str | None = None
    trait_match_status: str | None = None
    gene_mention: str | None = None
    reported_gene_token: str | None = None
    gene_mapping_status: str | None = None
    audit_mapping_basis: str | None = None
    association_evidence_status: str | None = None
    audit_effect_direction: str | None = None
    reviewed_direct_anchor: bool | None = None
    priority_intragenic: bool | None = None
    p_value_original: str | None = None
    study_significance_status: str | None = None
    b73_v4_chr_original: str | None = None
    b73_v4_pos_1based: str | None = None


class TraitAssociation(BaseModel):
    gene_id: str
    trait_id: str
    trait_name: str
    evidence_types: list[str]
    evidence: list[TraitEvidence]
    evidence_page: Page


class TraitScore(BaseModel):
    trait_id: str
    trait_name: str
    gene_id: str
    score: float | None
    rank: int | None
    coverage_group: str
    rank_scope: str | None
    evidence_status: str
    prediction_status: str
    abstention_reason: str | None
    prediction_category: str
    model_version: str
    domain_score: float | None
    ortholog_score: float | None
    pan_score: float | None
    supporting_seed_genes: list[str]
    evidence_record_ids: list[str]
    paper_ids: list[str]
    source: str


class TraitGroup(BaseModel):
    coverage_group: str
    scored_genes: int
    novel_candidates: int
    candidates: list[TraitScore]
    page: Page


class GeneTraits(BaseModel):
    gene_id: str
    known_associations: list[TraitAssociation]
    known_page: Page
    exploratory_predictions: list[TraitScore]
    enabled_trait_scores: list[TraitScore]
    evidence_context: list[TraitEvidence]
    context_page: Page


class TraitGenes(BaseModel):
    trait: TraitState
    known_associations: list[TraitAssociation]
    known_page: Page
    evidence_context: list[TraitEvidence]
    context_page: Page
    exploratory_groups: list[TraitGroup]
    model_version: str | None
    rank_scope: str | None
    unscored_genes_by_status: dict[str, int]


def page(rows, limit, offset):
    return Page(limit=limit, offset=offset, has_more=len(rows) > offset + limit)


def page_items(rows, limit, offset):
    return rows[offset:offset + limit]


@contextmanager
def frozen_operation():
    try:
        yield
    except (OSError, ImportError, KeyError, ValueError, RuntimeError) as exc:
        logger.error("Frozen prediction input unavailable: %s", type(exc).__name__)
        raise HTTPException(503, "冻结模型或证据数据暂不可用") from exc


def split_refs(value):
    return value.split("|") if value else []


def go_result(row, source, rank_scope=None):
    coverage = row["feature_coverage"]
    neighbors = row.get("supporting_neighbors", [])
    if isinstance(neighbors, str):
        neighbors = json.loads(neighbors)
    refs = row.get("evidence_refs", [])
    return GOResult(
        gene_id=row["gene_id"], GO_id=row["GO_id"], GO_name=row["GO_name"],
        namespace=row["namespace"], rank=row.get("rank"), score=row.get("score"),
        rank_scope=rank_scope, feature_modalities=coverage.split("+") if coverage != "none" else [],
        evidence_refs=split_refs(refs) if isinstance(refs, str) else refs,
        supporting_neighbors=neighbors, model_version=None if source == GO_ANNOTATIONS else GO_VERSION,
        source=source,
    )


def trait_evidence(row):
    source = "gwas_atlas_mapping_audit" if row["evidence_type"].startswith("GWAS_") else "literature_evidence_audit"
    return TraitEvidence.model_validate({**row, "source": source})


def associations(groups, limit, offset, evidence_limit, evidence_offset):
    return [
        TraitAssociation.model_validate({
            **group,
            "evidence": [trait_evidence(row) for row in page_items(
                group["evidence"], evidence_limit, evidence_offset)],
            "evidence_page": page(group["evidence"], evidence_limit, evidence_offset),
        })
        for group in page_items(groups, limit, offset)
    ]


class FrozenService:
    def __init__(self, root):
        path = root / "experiments/gene_trait_v1/multi_trait_v0_3/query.py"
        api = runpy.run_path(str(path))
        self.query = api["Queries"](root)
        self.parse_trait_score = api["frozen_prediction"]
        self.lock = RLock()

    @cached_property
    def gene_aliases(self):
        go = self.query.go
        from pandas import read_parquet

        aliases = {}
        rows = read_parquet(go.run / "data/query_aliases.parquet", columns=["alias", "gene_id"])
        for alias, gene in rows.itertuples(index=False, name=None):
            aliases.setdefault(alias, set()).add(gene)
        return aliases

    def resolve_gene(self, key):
        key = key.strip()
        with self.lock:
            go = self.query.go
            if key in go.model["gene_to_row"]:
                return key
            matches = self.gene_aliases.get(key.casefold(), set())
        if len(matches) > 1:
            raise HTTPException(409, "基因别名对应多个 B73 v5 基因，请使用基因 ID")
        if not matches:
            raise HTTPException(404, "未找到该 B73 v5 基因")
        return next(iter(matches))

    def gene_predictions(self, key, limit, offset):
        gene = self.resolve_gene(key)
        with self.lock:
            result = self.query.go_for_gene(gene, offset + limit + 1)
        observed = result["observed_go"]
        branches = []
        for branch, status in result["go_branch_status"].items():
            rows = [row for row in result["go_candidates"] if row["namespace"] == branch]
            name = status["status"]
            branches.append(GOBranch(
                namespace=branch, status=name, abstention_reason=None if name == "exploratory_prediction" else name,
                candidates=[go_result(row, GO_CACHE, row["rank_scope"])
                            for row in page_items(rows, limit, offset)],
                page=page(rows, limit, offset),
            ))
        return GenePredictions(
            gene_id=gene, annotation_status=result["GO_annotation_status"],
            observed_go=[go_result(row, GO_ANNOTATIONS) for row in page_items(observed, limit, offset)],
            observed_page=page(observed, limit, offset), go_branches=branches, model_version=GO_VERSION,
        )

    def term_genes(self, go_id, limit, offset):
        with self.lock:
            go = self.query.go
        term = go.alt.get(go_id.upper(), go_id.upper())
        if term not in go.term_namespace and term not in go.terms:
            raise HTTPException(404, "未找到该 GO 术语")
        branch = go.term_namespace.get(term)
        name = go.terms.get(term, {}).get("GO_name")
        trained = branch in go.model["branches"] and term in go.model["branches"][branch]["terms"]
        rows = []
        if trained:
            results = go.concept_rows(term)
            # The legacy term query also emits zero scores and abstentions. Serve only
            # supported candidates and keep their original frozen term-to-gene ranks.
            positive = takewhile(lambda row: row["score"] is not None and row["score"] > 0, results)
            rows = list(islice((row for row in positive if term not in go.known.get(row["gene_id"], {})),
                               offset, offset + limit + 1))
        return GOTermGenes(
            GO_id=term, GO_name=name, namespace=branch, model_version=GO_VERSION,
            status=("exploratory_ranking_enabled" if trained else "outside_frozen_prediction_vocabulary"),
            candidates=[go_result(row, GO_CACHE, "within_GO_term_across_genes") for row in rows[:limit]],
            page=Page(limit=limit, offset=offset, has_more=len(rows) > limit),
        )

    @cached_property
    def unknown_candidate_rows(self):
        go = self.query.go
        with (go.run / "results/unknown_gene_predictions.csv").open(encoding="utf-8-sig", newline="") as stream:
            rows = [row for row in csv.DictReader(stream) if row["no_snapshot_GO_any_branch"] == "True"
                    and row["predicted_GO_id"] and row["association_score"]
                    and float(row["association_score"]) > 0 and not go.known.get(row["gene_id"])]
        return sorted(rows, key=lambda row: (row["gene_id"], row["namespace"], int(row["rank"])))

    def unknown_genes(self, namespace, limit, offset):
        with self.lock:
            rows = self.unknown_candidate_rows
        if namespace:
            rows = [row for row in rows if row["namespace"] == namespace]
        candidates = []
        for row in page_items(rows, limit, offset):
            candidates.append(go_result({
                **row, "GO_id": row["predicted_GO_id"], "GO_name": row["predicted_GO_name"],
                "score": float(row["association_score"]), "rank": int(row["rank"]),
            }, GO_UNKNOWN, "within_GO_namespace"))
        return UnknownGenes(annotation_scope="no_GO_in_frozen_snapshot", model_version=GO_VERSION,
                            candidates=candidates, page=page(rows, limit, offset))

    def score(self, row, name):
        parsed = self.parse_trait_score(row)
        return TraitScore.model_validate({
            **parsed,
            "trait_name": name,
            "abstention_reason": parsed["prediction_status"] if parsed["score"] is None else None,
            "evidence_record_ids": parsed["support_sources"]["evidence_record_ids"],
            "paper_ids": parsed["support_sources"]["paper_ids"],
            "source": TRAIT_SOURCE,
        })

    def gene_traits(self, key, limit, offset, evidence_limit, evidence_offset):
        gene = self.resolve_gene(key)
        with self.lock:
            records = self.query.evidence.by_gene.get(gene, [])
            rankings = self.query.rankings
        known = self.query.grouped_associations(records, "trait_id")
        known_ids = {item["trait_id"] for item in known}
        context = [record for record in records if record["section"] != "known"]
        scores = [self.score(ranking.rows[gene], self.query.catalog[trait_id]["trait_name"])
                  for trait_id, ranking in rankings.items()]
        return GeneTraits(
            gene_id=gene, known_associations=associations(known, limit, offset, evidence_limit, evidence_offset),
            known_page=page(known, limit, offset),
            exploratory_predictions=[score for score in scores if score.score is not None
                                     and score.prediction_category == "unrecorded_exploratory_candidate"
                                     and score.trait_id not in known_ids],
            enabled_trait_scores=scores,
            evidence_context=[trait_evidence(row) for row in page_items(context, limit, offset)],
            context_page=page(context, limit, offset),
        )

    def trait_genes(self, key, limit, offset, evidence_limit, evidence_offset):
        try:
            trait_id = self.query.resolve_trait(key)
        except ValueError as exc:
            raise HTTPException(404, "未找到性状 ID 或无法唯一匹配名称") from exc
        state = TraitState.model_validate(self.query.catalog[trait_id])
        with self.lock:
            records = self.query.evidence.by_trait.get(trait_id, [])
            ranking = self.query.rankings[trait_id] if trait_id in self.query.registry else None
        known = self.query.grouped_associations(records, "gene_id")
        context = [row for row in records if row["section"] != "known"]
        groups = []
        unscored = {}
        if ranking:
            known_ids = {item["gene_id"] for item in known}
            for group, rows in ranking.groups.items():
                novel = [row for row in rows if row["gene_id"] not in known_ids
                         and row["prediction_category"] == "unrecorded_exploratory_candidate"]
                groups.append(TraitGroup(
                    coverage_group=group, scored_genes=len(rows), novel_candidates=len(novel),
                    candidates=[self.score(row, state.trait_name) for row in page_items(novel, limit, offset)],
                    page=page(novel, limit, offset),
                ))
            unscored = dict(Counter(row["prediction_status"] for row in ranking.rows.values() if not row["rank"]))
        return TraitGenes(
            trait=state,
            known_associations=associations(known, limit, offset, evidence_limit, evidence_offset),
            known_page=page(known, limit, offset),
            evidence_context=[trait_evidence(row) for row in page_items(context, limit, offset)],
            context_page=page(context, limit, offset),
            exploratory_groups=groups, model_version=ranking.model_version if ranking else None,
            rank_scope="within_exact_coverage_group" if ranking else None,
            unscored_genes_by_status=unscored,
        )


@lru_cache(maxsize=1)
def load_frozen_service(root):
    return FrozenService(root)


service_lock = RLock()


def frozen_service():
    root = Path(os.environ.get("MAIZEGENE_FROZEN_PROJECT", ROOT))
    with service_lock, frozen_operation():
        return load_frozen_service(root)


Service = Annotated[FrozenService, Depends(frozen_service)]


@router.get("/genes/{gene_id}/predictions", response_model=GenePredictions)
def gene_predictions(gene_id: GeneKey, service: Service, limit: Limit = 10, offset: Offset = 0):
    with frozen_operation():
        return service.gene_predictions(gene_id, limit, offset)


@router.get("/go/{go_id}/genes", response_model=GOTermGenes)
def go_genes(
    go_id: Annotated[str, ApiPath(pattern=r"(?i)^GO:[0-9]{7}$")],
    service: Service, limit: Limit = 20, offset: Offset = 0,
):
    with frozen_operation():
        return service.term_genes(go_id, limit, offset)


@router.get("/predictions/unknown-genes", response_model=UnknownGenes)
def unknown_genes(service: Service, namespace: Namespace | None = None, limit: Limit = 20, offset: Offset = 0):
    with frozen_operation():
        return service.unknown_genes(namespace, limit, offset)


@router.get("/genes/{gene_id}/traits", response_model=GeneTraits)
def gene_traits(
    gene_id: GeneKey, service: Service, limit: Limit = 20, offset: Offset = 0,
    evidence_limit: EvidenceLimit = 10, evidence_offset: Offset = 0,
):
    with frozen_operation():
        return service.gene_traits(gene_id, limit, offset, evidence_limit, evidence_offset)


@router.get("/traits/{trait_id}/genes", response_model=TraitGenes)
def trait_genes(
    trait_id: Annotated[str, ApiPath(min_length=1, max_length=150)],
    service: Service, limit: Limit = 20, offset: Offset = 0,
    evidence_limit: EvidenceLimit = 10, evidence_offset: Offset = 0,
):
    with frozen_operation():
        return service.trait_genes(trait_id, limit, offset, evidence_limit, evidence_offset)
