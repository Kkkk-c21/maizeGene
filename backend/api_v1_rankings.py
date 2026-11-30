"""Database-only precomputed queries. Custom live scoring stays in its existing API."""
import csv
from io import StringIO
from typing import Literal
from fastapi import APIRouter, Depends, Query
from fastapi.responses import StreamingResponse
from .api_v1_function_prediction import operation, Limit, Offset, GeneID
from .prediction_rank_store import get_ranking_store, RankingStore
from .function_prediction_service import PredictionError

router = APIRouter(prefix='/api/v1/rankings', tags=['Precomputed SQLite rankings'])
Status = Literal['SCORED','ZERO_SCORE','REFERENCE','NO_NETWORK_SUPPORT','UNMAPPED','NO_REFERENCE_SUPPORT']


@router.get('/versions')
def versions(store=Depends(get_ranking_store)):
    with operation(): return store.versions()


@router.get('/functions')
def functions(q: str=Query('',max_length=1000), kind: Literal['GO','TRAIT']|None=None,
              release_id: str|None=None, limit: Limit=20, offset: Offset=0, store=Depends(get_ranking_store)):
    with operation(): return store.functions(q,kind,release_id,limit,offset)


@router.get('/functions/{function_id}/candidates')
def candidates(function_id: str, release_id: str|None=None, limit: Limit=20, offset: Offset=0,
               sort: Literal['score_desc','score_asc','gene','rank']='score_desc', status: Status|None=None,
               chromosome: str|None=Query(None,pattern=r'^(?:chr)?(?:[1-9]|10|Mt|Pt|MT|PT)$'),
               start: int|None=Query(None,ge=1,le=2_147_483_647), end: int|None=Query(None,ge=1,le=2_147_483_647),
               store=Depends(get_ranking_store)):
    with operation():
        if (start is not None or end is not None) and not chromosome:
            raise PredictionError(422,'CHROMOSOME_REQUIRED','区间筛选需要 chromosome；坐标为 B73v5 一基闭区间')
        if start is not None and end is not None and start>end:
            raise PredictionError(422,'INVALID_INTERVAL','start 必须小于或等于 end')
        return store.candidates(function_id,release_id,limit,offset,sort,
                                status=status,chromosome=chromosome,start=start,end=end)


@router.get('/genes/{gene_id}/functions')
def gene_functions(gene_id: GeneID, release_id: str|None=None, limit: Limit=20, offset: Offset=0,
                   store=Depends(get_ranking_store)):
    with operation(): return store.gene_functions(gene_id,release_id,limit,offset)


@router.get('/functions/{function_id}/evidence')
def evidence(function_id: str, gene_id: GeneID|None=None, release_id: str|None=None,
             limit: Limit=20, offset: Offset=0, store=Depends(get_ranking_store)):
    with operation(): return store.evidence(function_id,gene_id,release_id,limit,offset)


@router.get('/functions/{function_id}/export')
def export(function_id: str, release_id: str|None=None, store=Depends(get_ranking_store)):
    with operation():
        with store.connection() as db:
            release=store.release(db,release_id); store.run(db,release,function_id)
        def generate():
            buffer=StringIO(newline='')
            fields=['function_id','gene_id','native_gene_id','score','score_units','rank_min','rank_max',
                    'N1','N2','status','chromosome','start','end','run_id','release_id','model_id','data_version']
            writer=csv.DictWriter(buffer,fields);writer.writeheader()
            yield '\ufeff'+buffer.getvalue();buffer.seek(0);buffer.truncate(0)
            for index,row in enumerate(store.export_rows(function_id,release['release_id']),1):
                writer.writerow(row)
                if index%1000==0:
                    yield buffer.getvalue();buffer.seek(0);buffer.truncate(0)
            if buffer.tell():yield buffer.getvalue()
        return StreamingResponse(generate(),media_type='text/csv; charset=utf-8',
                                 headers={'Content-Disposition':'attachment; filename="precomputed_rankings.csv"'})
