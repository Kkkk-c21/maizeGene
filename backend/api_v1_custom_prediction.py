"""Explicit real-time custom prediction facade over the existing frozen algorithm."""
from typing import Annotated
from fastapi import APIRouter, Depends
from pydantic import BaseModel, ConfigDict, Field
from .api_v1_function_prediction import GeneID, Region, Limit, Offset, operation
from .function_prediction_service import get_service, PredictionError

router=APIRouter(prefix='/api/v1/custom-predictions',tags=['Custom real-time prediction'])


class CustomRequest(BaseModel):
    model_config=ConfigDict(extra='forbid')
    seed_genes:list[GeneID]=Field(min_length=1,max_length=500)
    region:Region|None=None


@router.post('/validate')
def validate(body:CustomRequest,service=Depends(get_service)):
    with operation():return validate_references(body,service)


def validate_references(body,service):
    rows=[];engine=service.engine
    for gene in dict.fromkeys(body.seed_genes):
        native=engine.native(gene)
        known=(gene in service.coordinates if gene.startswith('Zm00001eb') else
               gene in engine.index or gene in service.v4_coordinates or gene in engine.forward)
        rows.append({'input_gene_id':gene,'gene_id_v5':gene if gene.startswith('Zm00001eb') and known else engine.forward.get(native),
                     'gene_id_v4':native,'known_gene':known,
                     'status':'UNKNOWN_GENE' if not known else 'UNMAPPED' if native is None else
                              'NO_NETWORK_SUPPORT' if native not in engine.index else 'VALID_REFERENCE'})
    return {'items':rows,'can_predict':any(r['status']=='VALID_REFERENCE' for r in rows),
            'reference_policy':'user reference genes are not automatically validated functional positives',
            'region':body.region.model_dump() if body.region else None}


@router.post('/predict')
def predict(body:CustomRequest,limit:Limit=20,offset:Offset=0,service=Depends(get_service)):
    with operation():
        checked=validate_references(body,service)
        if any(not r['known_gene'] for r in checked['items']):
            raise PredictionError(422,'UNKNOWN_REFERENCE_GENE','参考基因不在对应版本基因目录中',reference_validation=checked)
        result=service.predict(body.model_dump(exclude_none=True))
        if result.get('prediction_id') and (limit!=20 or offset):result=service.result(result['prediction_id'],limit,offset)
        return dict(result,reference_validation=checked,computation_mode='custom_realtime',
                    evidence_endpoint='/api/v1/function-prediction/predictions/{prediction_id}/candidates/{gene_id}/evidence')
