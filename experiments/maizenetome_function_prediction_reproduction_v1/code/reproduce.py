"""Run only available author methods and reuse already completed evaluations."""
import csv,json,sys,gzip,time,urllib.request,traceback
from pathlib import Path
from collections import Counter
import numpy as np
O=Path(__file__).resolve().parents[1];sys.path.insert(0,str(O));sys.path.insert(0,str(O/'code'))
import integration_api as api
from prepare import P,E,H,F,OLD,S,sha,read,save,js,COMMIT

def main():
 started=time.perf_counter();predictor=api.Predictor();results=[];evaluation=[];examples=[];checks=[]
 # A new, public tillering case; the already completed62-seed extraction is not rerun.
 seeds=['Zm00001d033673','Zm00001d028129','Zm00001d042111']
 r=predictor.query(genes=seeds,network='slimcoexpression');g=predictor.graph('slimcoexpression')
 expected=set();raw=Path(predictor.config['slimcoexpression']['source_path'])
 with gzip.open(raw,'rt',encoding='utf-8') as f:
  next(f)
  for line in f:
   row=line.rstrip().split('\t');a,b=row[:2]
   if a in seeds or b in seeds:expected.update([a,b])
 assert expected=={x['original_gene_id'] for x in r['candidates']}|set(r['covered_seeds'])
 count=0
 with gzip.open(raw,'rt',encoding='utf-8') as f:
  next(f)
  for line in f:
   row=line.rstrip().split('\t');count+=row[0] in expected and row[1] in expected
 assert count==r['induced_edge_records']
 for target,symbol in [('Zm00001d003057','ZmALOG1'),('Zm00001d032696','ZmALOG2')]:
  results.append(dict(module='Directly Connected Network',case='NG Fig4a tillering',reference_genes='|'.join(seeds),network='slimcoexpression',target=target,target_symbol=symbol,target_in_one_hop=target in expected,candidate_count=r['candidate_count'],score='NA',rank='NA',status='METHOD_REPRODUCTION',validation='independent two-pass original-file scan matches sparse adapter; no full original website output'))
 save('examples/tillering_direct_candidates.csv',r['candidates']);checks.append({'name':'direct_raw_two_pass','status':'PASS','nodes':len(expected),'induced_edges':count})
 # The article's native single-gene module example; reuse original partitions.
 gene='Zm00001d042282';m=predictor.query(genes=[gene],network='slimcoexpression',method='module')
 module=O/predictor.config['slimcoexpression']['module'];native_modules=[set(line.split()) for line in module.read_text(encoding='utf-8').splitlines() if line.strip()]
 relevant=[x for x in native_modules if gene in x];union=set().union(*relevant) if relevant else set()
 assert set(x['original_gene_id'] for x in m['candidates'])==union-{gene}
 results.append(dict(module='Module Network',case='MP Element Search example',reference_genes=gene,network='slimcoexpression',candidate_count=m['candidate_count'],module_count=len(relevant),score='NA',rank='NA',status='METHOD_REPRODUCTION',validation='exact author membership reused; website module IDs/layout not verified'))
 save('examples/module_example_candidates.csv',m['candidates']);checks.append({'name':'module_original_membership','status':'PASS','modules':len(relevant),'candidates':len(union-{gene})})
 # The documented qPH7 neighbor check was already verified in the prior audit.
 old=json.loads((OLD/'validation_summary.json').read_text(encoding='utf-8'))
 results.append(dict(module='QTG Interaction Score',case='qPH7 input and adjacency only',reference_genes=251,network='slimcoexpression',candidate_count=209,score='0.6052183186171212 for screenshot Zm00001d020851 ONLY',rank='NA numerical score not recomputed',status='PARTIAL_REPRODUCTION',validation='reuse prior140 reference nodes and12 reference neighbors; QTG normalization BLOCKED'))
 # Compare all published S1 cells against available layers, preserving missingness.
 s1=read(O/'sources/pathway_table_s1.csv');pathrows=[]
 for network,column in [('interactome_highconf','interactome'),('interactome_lowconf','interactome'),('cotranslation','cotranslation'),('slimcoexpression','coexpression')]:
  try:graph=predictor.graph(network)
  except Exception as exc:
   results.append(dict(module='Pathway Mapping',case='S1 '+column,network=network,status='BLOCKED',reason=repr(exc)));continue
  available=0;matches=0;forbidden2=0
  for row in s1:
   rr=graph.pair(row['source'],row['target']);d=rr['distance'];covered=rr['status']!='NO_NETWORK_COVERAGE';observed=str(d) if d is not None else 'No Evidence'
   match=covered and observed==row[column]
   available+=covered;matches+=match;forbidden2+=row[column]=='2'
   pathrows.append(dict(source=row['source'],target=row['target'],network=network,published_column=column,published_value=row[column],distance_up_to_two=d if d is not None else 'NA',status=rr['status'],matches_when_covered=match if covered else 'NA',intermediate_count=len(rr['intermediates']),example_intermediates='|'.join(rr['intermediates'][:5]),literal_less2_support=d is not None and d<2,table_leq2_support=d is not None and d<=2))
  results.append(dict(module='Pathway Mapping',case='published S1 cells',network=network,test_pairs=len(s1),covered_pairs=available,matching_distance_cells=matches,expected_distance2_cells=forbidden2,status='PARTIAL_REPRODUCTION',score='unweighted hop distance only',validation='threshold<2 text contradicts S1/help distance2; source confidence/full-vs-slim network identity unverified'))
 save('examples/pathway_S1_comparison.csv',pathrows)
 # Trait-name -> verified KG seed export -> original one-hop set. No gene scores.
 for query,label in [('籽粒发育','kernel'),('散粉期 DTA','flowering_DTA'),('雄穗分枝数','TBN')]:
  print('Testing trait adapter',query,flush=True)
  result=predictor.query(trait=query)
  if result.get('status')=='METHOD_REPRODUCTION':
   ids=[x['original_gene_id'] for x in result['candidates']]
   assert len(ids)==len(set(ids)) and not set(ids)&set(result['seed_genes'])
   mapped=[x['gene_id_v5'] for x in result['candidates'] if x['gene_id_v5']]
   assert len(mapped)==len(set(mapped))
   assert all(x['original_score'] is None and x['rank'] is None for x in result['candidates'])
   save(f'examples/{label}_direct_candidates.csv',result['candidates'])
   examples.extend(result['candidates'])
   checks.append({'name':'trait_adapter_'+label,'status':'PASS','seeds':len(result['seed_genes']),'covered_seeds':len(result['covered_seeds']),'candidates':len(ids),'strict_v5_candidates':len(mapped)})
   # Excluded evaluation genes cannot re-enter through any KG evidence record.
   held=result['seed_genes'][0];excluded=predictor.retrieve_seeds(query,exclude_genes=[held])
   assert held not in {x['gene_id_v4'] for x in excluded['seeds']}
   if result['retrieval']['seeds'][0]['dois']:
    doi=result['retrieval']['seeds'][0]['dois'][0];filtered=predictor.retrieve_seeds(query,exclude_publications=[doi]);assert all(doi not in x['dois'] for x in filtered['seeds'])
  results.append(dict(module='Integration prototype',case=query,network='slimio_lowconf',reference_genes='|'.join(result.get('seed_genes',[])),reference_count=len(result.get('seed_genes',[])),covered_reference_count=len(result.get('covered_seeds',[])),candidate_count=result.get('candidate_count','NA'),strict_v5_candidates=result.get('strict_v5_candidates','NA'),score='NA no published direct-neighbor ranking',status=result['status'],validation='frozen KG exact endpoint and aliases; existing semantic RAG HTTP not executed'))
  js(f'examples/{label}_request_summary.json',{k:v for k,v in result.items() if k!='candidates'})
 assert predictor.query(trait='不存在的测试性状')['status']=='NO_VERIFIED_TRAIT_MATCH'
 assert predictor.query(genes=['Zm00001d042282'],method='qtg')['status']=='BLOCKED'
 assert predictor.query(genes=['Zm00001d042282'],region='agpv4:7:134000000-136000000')['status']=='BLOCKED_INTERVAL_ANNOTATION'
 save('prediction_examples.csv',examples)
 # All operational exact phenotype seed counts, distinct from performance claims.
 graph=predictor.graph('slimio_lowconf');avail=[]
 for trait in sorted({x['trait_id'] for x in predictor.kg['labels']}):
  rr=[x for x in predictor.kg['labels'] if x['trait_id']==trait and x['approved']];seeds={x['gene_id_v4'] for x in rr};covered=seeds&graph.index.keys()
  avail.append(dict(trait_id=trait,qualified_strict_reference_count=len(seeds),lowconf_covered_reference_count=len(covered),can_generate_direct_set=bool(covered),can_generate_original_QTG_score=False))
 save('trait_availability.csv',avail)
 # Reuse Section4; do not repeat1000 simulations or classify filtered-subgraph
 # recall as an unbiased whole-network test.
 previous=H/'kernel_development_INM_v1/reproduction_20261125_v1'
 for row in read(previous/'evaluation_summary.csv'):
  evaluation.append(dict(module='NG Section4',protocol=row['analysis'],n_repeats=row['n'],reference_count=45 if 'recall' in row['analysis'] else 62,test_count=17 if 'recall' in row['analysis'] else 'NA',candidate_scope='all62-seed pre-extracted7776-node network; filtering leakage risk',metric='neighbor recall' if 'recall' in row['analysis'] else 'permutation statistic',mean=row['mean'],sample_SD=row['sample_SD'],p_value=row['p_value'] or 'NA',status='REUSED_WITH_LIMITATIONS',source=str(previous/'evaluation_summary.csv')))
 paper=json.loads((OLD/'author_public_records.json').read_text(encoding='utf-8'))
 for layer in sorted({x['network_layer'] for x in paper['table_s3']}):
  rr=[x for x in paper['table_s3'] if x['network_layer']==layer];hits=sum(float(x['published_rank_pct'])<=30 for x in rr)
  evaluation.append(dict(module='QTG Interaction Score',protocol='published S3 rank percent <=30; transcribed not rescored',network=layer,test_count=len(rr),reference_count='NA not recoverable per case',candidate_scope='author1–2Mb QTL intervals, not whole genome',metric='benchmark genes with reported rank <=30%',mean=hits/len(rr),hits=hits,random_expectation='nominal0.30 budget fraction; actual candidate counts unavailable',status='AUTHOR_RESULT_REUSED_NOT_SCORE_REPRODUCTION',source='TableS3; MP supplement14–31'))
 save('evaluation_results.csv',evaluation);save('reproduction_results.csv',results)
 access=[]
 for url in ['http://minteractome.ncpgr.cn/','https://minteractome.ncpgr.cn/']:
  try:
   with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'MaizeGene-method-audit/1.0'}),timeout=6) as f:access.append(dict(url=url,status=f.status,bytes_read=len(f.read(500))))
  except Exception as exc:access.append(dict(url=url,status='UNAVAILABLE',error=repr(exc)))
 js('sources/live_website_access.json',access)
 sources=read(O/'source_manifest.csv');unchanged=[]
 for row in sources:
  if row.get('sha256'):assert sha(row['path'])==row['sha256'];unchanged.append(row['path'])
 js('independent_verification.json',{'status':'PASS_FOR_IMPLEMENTED_OPERATIONS_ONLY','historical_source_hashes_unchanged':len(unchanged),'checks':checks,'S1_published_pairs':len(s1),'QTG_score_status':'BLOCKED','website_output_equality':'NOT_VERIFIED','new_trainings':0,'new_candidate_score_formulas':0,'runtime_seconds':time.perf_counter()-started})
 print('COMPLETED_IMPLEMENTED_MODULES',json.dumps({'checks':checks,'prediction_example_rows':len(examples),'eligible_traits_with_lowconf_seed':sum(x['can_generate_direct_set'] for x in avail),'input_hashes_checked':len(unchanged)},ensure_ascii=False),flush=True)
if __name__=='__main__':main()
