"""Export small actual API responses for layout work, without a web listener.

Requires external read-only data; never calls a language model or creates SD
rankings. Optional graph credentials must already be configured in environment.
"""
import argparse
import json
import os
from pathlib import Path
import re
import sys
from time import perf_counter

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))


def anonymize(value):
    if isinstance(value,dict):return {k:anonymize(v) for k,v in value.items()}
    if isinstance(value,list):return [anonymize(v) for v in value]
    if isinstance(value,str):
        # Original identifiers, scores, source rows and public DOI/PMID are preserved.
        return re.sub(r'[A-Za-z]:[\\/][^\n\r"<>]*?(?=["\n\r<>]|$)', '<LOCAL_DATA_PATH>', value)
    return value


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=ROOT/'docs/mock/backend_integration_v1')
    p.add_argument('--with-neo4j',action='store_true')
    args=p.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    from fastapi.testclient import TestClient
    from backend.main import app
    from backend.prediction_rank_store import RankingStore
    store=RankingStore()
    first=store.candidates('trait:kernel_development',status='SCORED',limit=1)['items'][0]
    gene=first['gene_id'];fid='trait:kernel_development'
    driver=None;graph_status='NOT_REQUESTED'
    app.state.neo4j_driver=None
    app.state.neo4j_database=os.getenv('NEO4J_DATABASE','neo4j')
    app.state.neo4j_error='Neo4j was not requested for this offline sample'
    if args.with_neo4j:
        from neo4j import GraphDatabase
        auth=os.getenv('NEO4J_AUTH','').partition('/')
        user=os.getenv('NEO4J_USER',auth[0] or 'neo4j')
        password=os.getenv('NEO4J_PASSWORD',auth[2])
        if password:
            try:
                driver=GraphDatabase.driver(os.getenv('NEO4J_URI','bolt://127.0.0.1:7688'),
                    auth=(user,password),connection_timeout=4,connection_acquisition_timeout=4,
                    max_transaction_retry_time=0)
                driver.verify_connectivity()
                app.state.neo4j_driver=driver;graph_status='CONNECTED_READ_ONLY'
            except Exception as exc:graph_status='UNAVAILABLE:'+type(exc).__name__
        else:graph_status='NO_CREDENTIALS'
    requests=[
      ('versions','GET','/api/v1/rankings/versions',None),
      ('functions','GET','/api/v1/rankings/functions?limit=3&kind=TRAIT',None),
      ('candidates','GET',f'/api/v1/rankings/functions/{fid}/candidates?status=SCORED&limit=3',None),
      ('gene_functions','GET',f'/api/v1/rankings/genes/{gene}/functions?limit=3',None),
      ('region','GET',f'/api/v1/rankings/functions/{fid}/candidates?limit=3&chromosome={first["chromosome"]}&start={first["start"]}&end={first["end"]}',None),
      ('evidence','GET',f'/api/v1/rankings/functions/{fid}/evidence?gene_id={gene}&limit=2',None),
      ('function_detail','GET',f'/api/v1/function-prediction/functions/{fid}',None),
      ('function_seeds','GET',f'/api/v1/function-prediction/functions/{fid}/seeds?limit=2',None),
      ('unknown_function','GET','/api/v1/rankings/functions/trait:not_registered/candidates',None),
      ('invalid_interval','GET',f'/api/v1/rankings/functions/{fid}/candidates?start=5',None),
      ('qa_capabilities','GET','/api/v1/qa/capabilities',None),
      ('qa_evidence','POST','/api/v1/qa/answer',{'question':'籽粒发育候选的网络证据是什么？','function_ids':[fid],'mode':'evidence','max_evidence':3}),
    ]
    if app.state.neo4j_driver:
        requests += [('gene_detail','GET',f'/genes/{gene}',None),
                     ('pan','GET',f'/api/v1/genes/{gene}/pan?limit=2&family_limit=1',None),
                     ('orthologs','GET',f'/api/v1/genes/{gene}/orthologs?limit=2',None),
                     ('gene_literature','GET',f'/genes/{gene}/literature?limit=2&include_semantic=false',None)]
    records=[]
    try:
        client=TestClient(app)
        for name,method,url,body in requests:
            start=perf_counter();response=client.request(method,url,json=body)
            data=response.json()
            example={'sample_type':'ANONYMIZED_ACTUAL_LOCAL_API_RESPONSE_NOT_SYNTHETIC',
                     'request':{'method':method,'url':url,'json':body},'status_code':response.status_code,
                     'response':anonymize(data)}
            path=args.output/(name+'.json')
            path.write_text(json.dumps(example,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
            records.append({'name':name,'method':method,'url':url,'status_code':response.status_code,
                            'elapsed_ms':round((perf_counter()-start)*1000,3)})
        spec=app.openapi()
        (ROOT/'docs/frontend_openapi_v1.json').write_text(json.dumps(spec,ensure_ascii=False,indent=2),encoding='utf-8')
        manifest={'release_id':store.versions()['active_release'],'gene_id':gene,
                  'graph_status':graph_status,'llm_called':False,'SD_scoring_called':False,
                  'HTTP_listener_started':False,'requests':records}
        (args.output/'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
        print(json.dumps(manifest,ensure_ascii=False,indent=2))
    finally:
        if driver:driver.close()
        app.state.neo4j_driver=None


if __name__=='__main__':main()
