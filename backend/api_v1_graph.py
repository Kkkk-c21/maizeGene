"""Read-only graph queries using the existing application driver."""
from typing import Annotated

from fastapi import APIRouter, HTTPException, Path, Query, Request
from neo4j import unit_of_work
from pydantic import BaseModel

from .gene_literature import GENE_ID_PATTERN

router = APIRouter(prefix="/api/v1", tags=["Graph associations"])
GeneID = Annotated[str, Path(min_length=1, max_length=100, pattern=GENE_ID_PATTERN)]
Limit = Annotated[int, Query(ge=1, le=100)]
Offset = Annotated[int, Query(ge=0, le=100000)]
Filter = Annotated[str | None, Query(min_length=1, max_length=100)]


class Page(BaseModel):
    limit: int
    offset: int
    has_more: bool


class PanMember(BaseModel):
    member_gene_id: str | None
    model_id: str | None = None
    species: str | None = None
    member_key: str | None = None
    material_id: str | None
    assembly: str | None
    annotation_release: str | None
    source_id: str | None
    dataset_release_id: str | None


class PanFamily(BaseModel):
    pan_gene_id: str
    analysis_version: str | None
    source_url: str | None = None
    source_id: str | None
    dataset_release_id: str | None
    member_count: int | None
    member_data_status: str
    members: list[PanMember]
    member_page: Page


class PanResponse(BaseModel):
    gene_id: str
    families: list[PanFamily]
    family_page: Page


class Ortholog(BaseModel):
    target_gene_id: str
    species: str | None
    taxon_id: str | None
    homology_type: str | None
    target_perc_id: float | None
    evidence_id: str | None
    source_id: str | None
    dataset_release_id: str | None


class OrthologResponse(BaseModel):
    gene_id: str
    orthologs: list[Ortholog]
    page: Page


# Projections follow the existing read-only export contract. A missing PanMember
# subgraph is reported separately from the B73-to-family relationship.
PAN_QUERY = """
MATCH (g:Gene {gene_id: $gene_id})
CALL (g) {
    MATCH (g)-[link:MEMBER_OF_PANGENE|MEMBER_OF_PAN_GENE]->(family:PanGene)
    WHERE coalesce(family.pan_gene_id, family.id) IS NOT NULL
    WITH family, link ORDER BY link.source_id, link.dataset_release_id, elementId(link)
    WITH family, head(collect(link)) AS link
    ORDER BY coalesce(family.pan_gene_id, family.id), elementId(family)
    SKIP $family_offset LIMIT $family_fetch
    CALL (family) {
        MATCH (family)-[:HAS_MEMBER]->(member:PanMember)
        RETURN count(DISTINCT member) AS member_count
    }
    CALL (family) {
        MATCH (family)-[rel:HAS_MEMBER]->(member:PanMember)
        WITH member, rel ORDER BY rel.source_id, rel.dataset_release_id, elementId(rel)
        WITH member, head(collect(rel)) AS rel
        ORDER BY coalesce(member.gene_model_id, member.id), elementId(member)
        SKIP $member_offset LIMIT $member_fetch
        RETURN collect({
            member_gene_id: coalesce(member.gene_id, member.gene_model_id, member.id),
            model_id: member.model_id,
            species: member.species,
            member_key: member.member_key,
            material_id: coalesce(member.accession, member.material_id, member.line),
            assembly: member.assembly,
            annotation_release: member.annotation_release,
            source_id: coalesce(rel.source_id, member.source_id),
            dataset_release_id: coalesce(rel.dataset_release_id, member.dataset_release_id)
        }) AS members
    }
    RETURN collect({
        pan_gene_id: coalesce(family.pan_gene_id, family.id),
        analysis_version: coalesce(family.source_release, family.analysis_version),
        source_url: coalesce(family.source_url, link.source_url),
        source_id: coalesce(family.source_id, link.source_id),
        dataset_release_id: coalesce(family.dataset_release_id, link.dataset_release_id),
        member_count: member_count, members: members
    }) AS families
}
RETURN g.gene_id AS gene_id, families
"""

ORTHOLOG_QUERY = """
MATCH (g:Gene {gene_id: $gene_id})
CALL (g) {
    MATCH (g)-[r:ORTHOLOG_OF]->(target:CrossSpeciesGene)
    WHERE coalesce(target.gene_id, target.id) IS NOT NULL
      AND ($species IS NULL OR toLower(target.species) = toLower($species))
      AND ($homology_type IS NULL OR r.homology_type = $homology_type)
    WITH DISTINCT {
        target_gene_id: coalesce(target.gene_id, target.id),
        species: target.species, taxon_id: toString(target.taxon_id),
        homology_type: r.homology_type, target_perc_id: toFloatOrNull(r.target_perc_id),
        evidence_id: r.evidence_id, source_id: r.source_id,
        dataset_release_id: r.dataset_release_id
    } AS hit
    ORDER BY hit.target_perc_id IS NULL, hit.target_perc_id DESC, hit.target_gene_id,
             hit.species, hit.taxon_id, hit.homology_type, hit.evidence_id,
             hit.source_id, hit.dataset_release_id
    SKIP $offset LIMIT $fetch
    RETURN collect(hit) AS orthologs
}
RETURN g.gene_id AS gene_id, orthologs
"""


@unit_of_work(timeout=10)
def fetch_page(tx, cypher, parameters):
    record = tx.run(cypher, **parameters).single()
    return record.data() if record is not None else None


def graph_page(request, cypher, **parameters):
    from .main import read_neo4j

    try:
        result = read_neo4j(request, fetch_page, cypher, parameters)
    except HTTPException as exc:
        if exc.status_code != 503:
            raise
        raise HTTPException(503, "图数据库暂不可用") from exc
    if result is None:
        raise HTTPException(404, "未找到该基因 ID")
    return result


@router.get("/genes/{gene_id}/pan", response_model=PanResponse)
def gene_pan(
    request: Request,
    gene_id: GeneID,
    limit: Limit = 20,
    offset: Offset = 0,
    family_limit: Annotated[int, Query(ge=1, le=10)] = 3,
    family_offset: Offset = 0,
):
    result = graph_page(
        request, PAN_QUERY, gene_id=gene_id, family_offset=family_offset,
        family_fetch=family_limit + 1, member_offset=offset, member_fetch=limit + 1,
    )
    families = result["families"]
    return {
        "gene_id": result["gene_id"],
        "family_page": Page(limit=family_limit, offset=family_offset, has_more=len(families) > family_limit),
        "families": [
            {
                **family,
                "member_count": family["member_count"] or None,
                "member_data_status": "available" if family["member_count"] else "pan_member_data_unavailable",
                "members": family["members"][:limit],
                "member_page": Page(limit=limit, offset=offset, has_more=len(family["members"]) > limit),
            }
            for family in families[:family_limit]
        ],
    }


@router.get("/genes/{gene_id}/orthologs", response_model=OrthologResponse)
def gene_orthologs(
    request: Request,
    gene_id: GeneID,
    species: Filter = None,
    homology_type: Filter = None,
    limit: Limit = 20,
    offset: Offset = 0,
):
    result = graph_page(
        request, ORTHOLOG_QUERY, gene_id=gene_id, species=species,
        homology_type=homology_type, offset=offset, fetch=limit + 1,
    )
    rows = result["orthologs"]
    return {
        "gene_id": result["gene_id"],
        "orthologs": rows[:limit],
        "page": Page(limit=limit, offset=offset, has_more=len(rows) > limit),
    }
