"""Offline-testable API for the unchanged published QTG-Miner SD method."""
from contextlib import contextmanager
import csv
from io import StringIO
import logging
import sqlite3
from typing import Annotated, Literal

from fastapi import APIRouter, Depends, HTTPException, Query
from fastapi.responses import StreamingResponse
from pydantic import BaseModel, ConfigDict, Field, StringConstraints, model_validator

from .function_prediction_service import MODEL, PredictionError, get_service

router = APIRouter(prefix='/api/v1/function-prediction', tags=['QTG-Miner function prediction'])
logger = logging.getLogger(__name__)
Limit = Annotated[int, Query(ge=1,le=200)]
Offset = Annotated[int, Query(ge=0,le=1_000_000)]
GeneID = Annotated[str, StringConstraints(pattern=r'^(?:Zm00001eb\d{6}|Zm00001d\d{6})$')]


class Region(BaseModel):
    model_config = ConfigDict(extra='forbid')
    assembly: Literal['B73v5','AGPv4']
    chromosome: str = Field(pattern=r'^(?:chr)?(?:[1-9]|10|Mt|Pt|MT|PT)$')
    start: int = Field(ge=1,le=2_147_483_647)
    end: int = Field(ge=1,le=2_147_483_647)

    @model_validator(mode='after')
    def interval(self):
        if self.start>self.end:
            raise ValueError('start must be <= end; one-based inclusive coordinates')
        return self


class PredictionRequest(BaseModel):
    model_config = ConfigDict(extra='forbid')
    function_id: str | None = Field(default=None,min_length=1,max_length=250)
    query: str | None = Field(default=None,min_length=1,max_length=1000)
    seed_genes: list[GeneID] | None = Field(default=None,min_length=1,max_length=500)
    exclude_seed_genes: list[GeneID] = Field(default_factory=list,max_length=500)
    exclude_publications: list[Annotated[str,StringConstraints(min_length=1,max_length=250)]] = Field(default_factory=list,max_length=500)
    region: Region | None = None

    @model_validator(mode='after')
    def one_source(self):
        if sum(x is not None for x in [self.function_id,self.query,self.seed_genes])!=1:
            raise ValueError('Specify exactly one of function_id, query, seed_genes')
        if self.query is not None:
            self.query=self.query.strip()
            if not self.query:
                raise ValueError('query cannot contain only whitespace')
        return self


@contextmanager
def operation():
    try:
        yield
    except PredictionError as exc:
        raise HTTPException(exc.status,{'code':exc.code,'message':exc.message,**exc.context}) from exc
    except (OSError,ImportError,ValueError,KeyError,sqlite3.Error) as exc:
        logger.exception('QTG-Miner input/cache access failed')
        raise HTTPException(503,{'code':'PREDICTION_DATA_UNAVAILABLE',
                                'message':'冻结数据或本轮缓存暂不可用；请检查后端数据依赖'}) from exc


@router.get('/functions')
def functions(q: str=Query(default='',max_length=1000),
              kind: Literal['TRAIT','GO','MCL']|None=None,
              rankable: bool|None=None,retrievable: bool|None=None,evaluated: bool|None=None,
              limit: Limit=20,offset: Offset=0,service=Depends(get_service)):
    with operation():
        return service.search(q,kind,rankable,retrievable,evaluated,limit,offset)


@router.get('/coverage')
def coverage(service=Depends(get_service)):
    with operation():
        with (service.data/'function_coverage_summary.csv').open(encoding='utf-8-sig',newline='') as f:
            rows=list(csv.DictReader(f))
        import json
        for row in rows:
            for key in row:
                if key not in ('category','mutually_exclusive_status_counts'):
                    row[key]=int(row[key])
            row['mutually_exclusive_status_counts']=json.loads(row['mutually_exclusive_status_counts'])
        return {'model_version':MODEL,'data_version':service.manifest['data_version'],
                'gene_universe':service.manifest['gene_universe'],
                'native_nodes':service.manifest['native_nodes'],
                'strict_mapped_network_nodes':service.manifest['strict_mapped_network_nodes'],
                'groups':rows,'warning':'可排序不等于功能预测准确性已验证；三类目录和重叠布尔状态不可直接相加。'}


@router.get('/functions/{function_id}')
def function(function_id: str,service=Depends(get_service)):
    with operation():
        return service.public_function(service.function(function_id))


@router.get('/functions/{function_id}/seeds')
def seeds(function_id: str,limit: Limit=20,offset: Offset=0,service=Depends(get_service)):
    with operation():
        return dict(service.page(service.seeds(function_id),limit,offset),
                    seed_scope='production known-knowledge pool; evaluation exclusions are not automatic')


@router.get('/evidence')
def evidence(function_id: str|None=None,gene_id: GeneID|None=None,
             limit: Limit=20,offset: Offset=0,service=Depends(get_service)):
    with operation():
        if gene_id and gene_id.startswith('Zm00001d'):
            gene_id=service.engine.forward.get(gene_id)
            if gene_id is None:
                raise PredictionError(422,'NO_STRICT_V5_MAPPING','原始基因不能唯一映射到V5证据空间')
        return service.evidence(function_id,gene_id,limit,offset)


@router.get('/modules')
def modules(network: str|None=None,gene_id: GeneID|None=None,
            limit: Limit=20,offset: Offset=0,service=Depends(get_service)):
    with operation():
        return service.modules(network,gene_id,limit,offset)


@router.get('/modules/{module_id}')
def module(module_id: str,limit: Limit=100,offset: Offset=0,service=Depends(get_service)):
    with operation():
        return service.module(module_id,limit,offset)


@router.post('/predict')
def predict(body: PredictionRequest,limit: Limit=20,offset: Offset=0,service=Depends(get_service)):
    with operation():
        result=service.predict(body.model_dump(exclude_none=True))
        if result.get('prediction_id') and (limit!=20 or offset):
            return service.result(result['prediction_id'],limit,offset)
        return result


@router.get('/predictions/{prediction_id}')
def prediction(prediction_id: str,limit: Limit=20,offset: Offset=0,service=Depends(get_service)):
    with operation():
        return service.result(prediction_id,limit,offset)


@router.get('/predictions/{prediction_id}/candidates/{gene_id}/evidence')
def explanation(prediction_id: str,gene_id: GeneID,limit: Limit=20,offset: Offset=0,service=Depends(get_service)):
    with operation():
        return service.explanation(prediction_id,gene_id,limit,offset)


@router.get('/predictions/{prediction_id}/export')
def export(prediction_id: str,service=Depends(get_service)):
    with operation():
        service.stored(prediction_id)  # Validate before response headers are sent.
        def generate():
            buffer=StringIO(newline='')
            fields=['gene_id_v5','original_gene_id','function_id','original_score','rank_min','rank_max',
                    'N1','N2','reference_genes','one_hop_seeds','two_hop_seeds','mapping_status',
                    'model_version','data_version','prediction_status']
            writer=csv.DictWriter(buffer,fields);writer.writeheader()
            yield '\ufeff'+buffer.getvalue();buffer.seek(0);buffer.truncate(0)
            for row in service.export_rows(prediction_id):
                writer.writerow(row);yield buffer.getvalue();buffer.seek(0);buffer.truncate(0)
        return StreamingResponse(generate(),media_type='text/csv; charset=utf-8',
                                 headers={'Content-Disposition':f'attachment; filename="function_prediction_{prediction_id[:12]}.csv"'})
