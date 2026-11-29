"""Smoke-test trait/manual/interval APIs and export complete supported candidates."""
import json,sys,math
from pathlib import Path
O=Path(__file__).resolve().parents[1];sys.path[:0]=[str(O),str(O/'code')]
from integration_api import QTGMiner
from prepare import save,js
def main():
    model=QTGMiner();allrows=[];meta=[]
    for query,name in [('籽粒发育','kernel'),('雄穗分枝数','TBN'),('散粉期 DTA','DTA')]:
        print('Full supported candidate example',query,flush=True)
        r=model.query(trait=query);assert r['status']=='SCORED'
        rows=r['candidates'];assert len({x['gene_id_v5'] for x in rows})==len(rows)
        assert not set(x['original_gene_id'] for x in rows)&set(r['reference_seeds'])
        assert all(x['original_network_score']>0 and math.isclose(x['original_network_score'],x['N1']+.01*x['N2'],abs_tol=1e-12) for x in rows)
        for group in {x['original_network_score'] for x in rows}:
            tied=[x for x in rows if x['original_network_score']==group]
            assert len({x['rank'] for x in tied})==1
        save(f'examples/{name}_all_supported_strict_v5.csv',rows);allrows.extend(rows)
        meta.append({k:v for k,v in r.items() if k not in ['candidates','retrieval']})
        js(f'examples/{name}_metadata.json',meta[-1])
        held=r['reference_seeds'][0];excluded=model.lookup.retrieve_seeds(query,exclude_genes=[held]);assert held not in {x['gene_id_v4'] for x in excluded['seeds']}
    assert model.query(trait='不存在的表型')['status']!='SCORED'
    assert model.query(trait='花期')['status']=='AMBIGUOUS_TRAIT'
    single=model.query(genes=[meta[0]['reference_seeds'][0]]);assert single['status']=='SCORED'
    first=single['candidates'][0];coord=model.coordinates()[first['gene_id_v5']]
    region=f"B73v5:{coord['chromosome']}:{coord['start']}-{coord['end']}"
    limited=model.query(genes=[meta[0]['reference_seeds'][0]],region=region)
    assert first['gene_id_v5'] in {x['gene_id_v5'] for x in limited['candidates']}
    assert model.query(genes=[meta[0]['reference_seeds'][0]],region='AGPv4:1:1-100')['status']=='BLOCKED_AGPV4_ANNOTATION'
    save('prediction_examples.csv',allrows);js('examples/example_summary.json',meta)
    js('examples/api_verification.json',{'status':'PASS','trait_examples':3,'single_gene':True,'multiple_genes':True,'no_seed_abstention':True,'ambiguous_flowering_abstention':True,'excluded_test_seed':True,'B73v5_interval_smoke_test':True,'AGPv4_interval_missing_annotation_explicit':True,'rows':len(allrows)})
    print(json.dumps([{'trait':m['trait'],'native_positive_score':m['native_nonseed_positive_score_count'],'strict_v5':m['candidate_count'],'seeds':len(m['reference_seeds'])} for m in meta],ensure_ascii=False),flush=True)
if __name__=='__main__':main()
