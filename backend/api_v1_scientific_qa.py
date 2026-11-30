"""Stateless, source-grounded research Q&A endpoints."""
from contextlib import contextmanager
import logging
import sqlite3
from typing import Annotated,Literal
from fastapi import APIRouter,Depends,HTTPException
from pydantic import BaseModel,ConfigDict,Field,StringConstraints
from .scientific_qa_service import get_qa_service,QAError
from .function_prediction_service import PredictionError

router=APIRouter(prefix='/api/v1/qa',tags=['Scientific evidence Q&A'])
logger=logging.getLogger(__name__)
GeneID=Annotated[str,StringConstraints(pattern=r'^(?:Zm00001eb\d{6}|Zm00001d\d{6})$')]

class RetrievalRequest(BaseModel):
    model_config=ConfigDict(extra='forbid',str_strip_whitespace=True)
    question: str=Field(min_length=1,max_length=2000)
    gene_ids: list[GeneID]=Field(default_factory=list,max_length=5)
    function_ids: list[Annotated[str,StringConstraints(min_length=1,max_length=250)]]=Field(default_factory=list,max_length=3)
    prediction_id: str|None=Field(default=None,pattern=r'^[0-9a-f]{64}$')
    retrieval_mode: Literal['structured','hybrid']='structured'
    max_evidence: int=Field(default=12,ge=1,le=20)

class AnswerRequest(RetrievalRequest):
    mode: Literal['auto','evidence','generate']='auto'

@contextmanager
def operation():
    try:yield
    except (QAError,PredictionError) as exc:
        extra=exc.context if isinstance(exc,PredictionError) else {}
        raise HTTPException(exc.status,{'code':exc.code,'message':exc.message,**extra}) from exc
    except (OSError,ValueError,KeyError,sqlite3.Error) as exc:
        logger.exception('Scientific Q&A data access failed')
        raise HTTPException(503,{'code':'QA_DATA_UNAVAILABLE','message':'本地问答证据或冻结数据暂不可用'}) from exc

@router.get('/capabilities')
def capabilities(service=Depends(get_qa_service)):
    with operation():return service.capabilities()

@router.post('/retrieve')
def retrieve(body: RetrievalRequest,service=Depends(get_qa_service)):
    with operation():return service.retrieve(body.model_dump(exclude_none=True))

@router.post('/answer')
def answer(body: AnswerRequest,service=Depends(get_qa_service)):
    with operation():return service.answer(body.model_dump(exclude_none=True))
