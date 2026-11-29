"""Explain frozen test ranks and compare fixed networks without tuning."""
from common import *
from collections import Counter

def D3(engine):
 folds,valid=old_folds();registry=read(track(V/'gene_registry.csv','full v5 candidates'));genes=np.array([r['gene_id_v5'] for r in registry]);hub_cut=float(np.quantile(engine.degree,.9));rows=[]
 for f in folds:
  key=(f['cohort'],f['trait'],f['fold']);computed=key in valid;seeds=sorted(set(engine.reverse[g] for g in f['train'] if g in engine.reverse and engine.reverse[g] in engine.index))
  if computed:
   s=fold_score(f);ids=genes[~np.isin(genes,f['train'])];q,a,b,ix=engine.project(s,ids);m,pr=metrics(ids,q,f['test'],f['original_n']);pr={r['gene']:r for r in pr};idx={g:i for i,g in enumerate(ids)}
   ranked=q[q>0];threshold=np.sort(ranked)[-min(50,len(ranked))] if len(ranked) else None;possible=(q>=threshold) if threshold is not None else np.zeros(len(ids),bool);degree=np.full(len(ids),-1);degree[ix>=0]=engine.degree[ix[ix>=0]]
   min_distance=None
  for g in f['test']:
   native=engine.reverse.get(g);node=engine.index.get(native);r=pr.get(g,{}) if computed else {};i=idx.get(g) if computed else None
   n1=int(a[i]) if computed and i is not None and a[i]>=0 else None;n2=int(b[i]) if computed and i is not None and b[i]>=0 else None;lo=r.get('rank_min');hi=r.get('rank_max');distance=None
   if node is not None and seeds:
    if n1 and n1>0:distance=1
    elif n2 and n2>0:distance=2
    else:
     p=O/'cache'/('min_distance_'+hashlib.sha256(json.dumps(seeds).encode()).hexdigest()[:16]+'.npy')
     if p.exists():min_distance=np.load(p,allow_pickle=False)
     elif min_distance is None:min_distance=dijkstra(engine.graph,directed=False,unweighted=True,indices=[engine.index[x] for x in seeds],min_only=True);np.save(p,min_distance)
     distance=float(min_distance[node]) if np.isfinite(min_distance[node]) else 'UNREACHABLE'
   hit=hi is not None and hi<=500;extras=[]
   if not native:reason='F1_MAPPING'
   elif node is None:reason='F2_OUTSIDE_NETWORK'
   elif not seeds:reason='F3_NO_EFFECTIVE_REFERENCE'
   elif hit:reason='H0_DEFINITE_TOP500'
   elif not(n1 or n2):reason='F4_DISTANCE_GT2_OR_UNREACHABLE'
   elif not n1:reason='F5_ONLY_SECOND_HOP_SUPPORT'
   elif lo is not None and lo>500:reason='F6_FIRST_HOP_BUT_OUTRANKED'
   elif lo is not None and lo<=500<hi:reason='F7_BOUNDARY_TIE'
   else:reason='UNRESOLVED'
   if lo is not None and lo<=500<hi and reason!='F7_BOUNDARY_TIE':extras.append('F7_BOUNDARY_TIE')
   competitors=None;hub_count=None
   if computed and i is not None and q[i]>=0:
    high=(q>q[i])&(q>0);hub_count=int((high&(degree>=hub_cut)).sum());top=np.flatnonzero(high&(degree>=hub_cut));top=top[np.argsort(-q[top],kind='stable')[:5]];competitors=[{'gene':str(ids[t]),'score':float(q[t]/100),'degree':int(degree[t])} for t in top]
   out=dict(trait=f['trait'],cohort=f['cohort'],fold=f['fold'],gene_id_v5=g,original_gene_id=native,evaluation_status='COMPUTED121' if computed else 'NA_NO_SEED',strict_mapping=native is not None,in_native_network=node is not None,original_test_denominator=f['original_n'],requested_train_genes=len(f['train']),effective_reference_seeds=len(seeds),N1=n1,N2=n2,minimum_network_distance=distance,score=r.get('score'),rank_min=lo,rank_max=hi,tie_count=r.get('tie_count'),strictly_greater_score_genes=r.get('strictly_greater'),network_degree=None if node is None else int(engine.degree[node]),hub_degree_threshold90pct=hub_cut,higher_score_hub_competitor_count=hub_count,example_hub_competitors=competitors,main_reason=reason,secondary_factors=extras)
   if computed:
    out.update({k:v for k,v in r.items() if k.startswith('expected_hit@')});out['head50_possible_candidates']=int(possible.sum());out['head50_possible_hub_candidates']=int((possible&(degree>=hub_cut)).sum())
   rows.append(out)
 save('positive_gene_failure_diagnosis.csv',rows);summary=[]
 for scope in sorted({r['evaluation_status'] for r in rows}):
  for trait in ['ALL']+sorted({r['trait'] for r in rows if r['evaluation_status']==scope}):
   rr=[r for r in rows if r['evaluation_status']==scope and (trait=='ALL' or r['trait']==trait)];counts=Counter(r['main_reason'] for r in rr)
   for reason,count in counts.items():summary.append(dict(scope=scope,trait=trait,level='fold_gene_records',main_reason=reason,n=count,denominator=len(rr),fraction=count/len(rr)))
   grouped=defaultdict(list)
   for r in rr:grouped[r['trait'],r['gene_id_v5']].append(r)
   gene_causes=[]
   for key,gg in grouped.items():
    if any(r['main_reason']=='H0_DEFINITE_TOP500' for r in gg):cause='H0_TOP500_IN_SOME_FOLD'
    else:cause=sorted(Counter(r['main_reason'] for r in gg).items(),key=lambda x:(-x[1],x[0]))[0][0]
    gene_causes.append(cause)
   for reason,count in Counter(gene_causes).items():summary.append(dict(scope=scope,trait=trait,level='unique_trait_gene_modal_main',main_reason=reason,n=count,denominator=len(grouped),fraction=count/len(grouped)))
 save('failure_reason_summary.csv',summary);js('cache/D3_state.json',{'status':'COMPLETE','records':len(rows),'computed_records':sum(r['evaluation_status']=='COMPUTED121' for r in rows),'NA_records':sum(r['evaluation_status']!='COMPUTED121' for r in rows),'main_threshold':500,'main_reason_mutually_exclusive':True,'modal_gene_rule':'any definite Top500 -> H0; otherwise most frequent main reason, fixed lexical tie','hub_cutoff':'predeclared90th percentile native degree; descriptive, not causal'})
 print('D3_DONE',len(rows),flush=True)

def D4(low):
 high=Engine('high');folds,valid=old_folds();genes=np.array([r['gene_id_v5'] for r in read(track(V/'gene_registry.csv','full v5 universe'))]);rows=[]
 for eng in [low,high]:
  rows.append(dict(record_type='network',layer=eng.layer,nodes=len(eng.nodes),undirected_nonself_edges=eng.graph.nnz//2,degree_mean=float(eng.degree.mean()),degree_median=float(np.median(eng.degree)),degree90pct=float(np.quantile(eng.degree,.9)),degree_max=int(eng.degree.max()),isolates=int((eng.degree==0).sum()),strict_v5_coverage=sum(g in eng.mapping for g in eng.nodes)))
 common=np.array([g in low.reverse and low.reverse[g] in low.index and low.reverse[g] in high.index for g in genes])
 count=0
 for f in folds:
  if (f['cohort'],f['trait'],f['fold']) not in valid:continue
  count+=1;s_low=fold_score(f);requested=s_low['covered'];p=O/'cache'/('high_fold_'+hashlib.sha256(json.dumps(f,sort_keys=True).encode()).hexdigest()[:20]+'.npz')
  if p.exists():
   z=np.load(p,allow_pickle=False);s_high={'N1':z['N1'],'N2':z['N2'],'q':z['q'],'covered':z['covered'].tolist()}
  else:
   s_high=high.score(requested)
   if s_high:np.savez_compressed(p,N1=s_high['N1'],N2=s_high['N2'],q=s_high['q'],covered=np.array(s_high['covered']))
  full=~np.isin(genes,f['train'])
  for eng,s in [(low,s_low),(high,s_high)]:
   for space,mask in [('full_v5',full),('common_network_v5',full&common)]:
    base=dict(record_type='fold',layer=eng.layer,trait=f['trait'],cohort=f['cohort'],fold=f['fold'],space=space,requested_reference_count=len(requested),requested_reference_ids=requested)
    if s is None:rows.append(base|dict(status='NA_NO_SEED_COVERAGE_IN_LAYER'));continue
    ids=genes[mask];q,n1,n2,_=eng.project(s,ids);m,rank=metrics(ids,q,f['test'],f['original_n']);ix={g:i for i,g in enumerate(ids)}
    ties=[r['tie_count'] for r in rank if r['tie_count'] is not None];h1=sum(g in ix and n1[ix[g]]>0 for g in f['test'])
    rows.append(base|dict(status='COMPUTED',covered_reference_count=len(s['covered']),reference_coverage=len(s['covered'])/len(requested),first_hop_candidates=int((n1>0).sum()),first_hop_Recall=h1/f['original_n'],mean_scored_test_tie_size=float(np.mean(ties)) if ties else None,**m))
  if count%20==0:save('network_confidence_comparison.csv',rows);print('D4 folds',count,'/121',flush=True)
 save('network_confidence_comparison.csv',rows);js('cache/D4_state.json',{'status':'COMPLETE','folds':count,'rows':len(rows),'networks':['low','high'],'same_requested_reference_genes':True,'same_tests':True,'same_weights':[1,.01],'missing_high_reference_nodes_not_replaced':True,'common_space_gene_count_before_train_exclusion':int(common.sum())})
 print('D4_DONE',count,flush=True)
