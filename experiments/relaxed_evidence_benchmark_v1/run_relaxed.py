"""Four frozen exploratory contrasts; cached Gemma vectors only, no legacy parent."""
import csv,json,re,sys,time
from pathlib import Path
from collections import defaultdict,Counter
from hashlib import sha256
import numpy as np
from scipy.sparse.csgraph import dijkstra
O=Path(__file__).resolve().parent;V=O.parent/'rag_multitrait_optimization_v2'
sys.path.insert(0,str(V))
from prepare_v2 import old,read,sha,json_in,arms,refs
from evaluate_v2 import Network,cutstats,fuse
K=(50,100,500,1000)
def save(n,rr):
 rr=list(rr);cols=list(dict.fromkeys(k for r in rr for k in r))
 with (O/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,cols);w.writeheader();w.writerows({k:'NA' if v is None else v for k,v in r.items()} for r in rr)
def js(n,x):(O/n).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def good(v):return v not in ('','NA','nan','None')
def norm(v):return re.sub(r'[^a-z0-9]+',' ',v.lower()).strip()
def phrase(trait,english):
 if trait=='kernel_development':return ['kernel development','seed development','endosperm development','embryo development','defective kernel']
 if 'flowering' in trait or trait in ('floral_transition','days_to_anthesis','days_to_silking','days_to_tassel'):
  return ['flowering','floral transition','anthesis','silking','tassel emergence','vegetative to reproductive']
 return [norm(english)] if norm(english) else []
def main():
 start=time.perf_counter();v3=O.parent/'maize_multitrait_v0_3'
 prior=[r for r in read(V/'per_fold_metrics.csv') if r['cohort']=='v03_source_grouped_exploratory' and r['mode']=='strict' and r['space']=='frozen_full' and r['method']=='S11_semantic_INM_RRF' and r['status']=='COMPUTED']
 keys={(r['trait'],r['fold']) for r in prior};folds=[f for f in json_in(V/'frozen_protocol_folds.json') if f['cohort']=='v03_source_grouped_exploratory' and (f['trait'],f['fold']) in keys]
 assert len(folds)==92
 paths=[V/'gene_chunk_recipes.jsonl',V/'vectors.npy',V/'S11_context_vectors.npy',V/'per_fold_metrics.csv',V/'frozen_protocol_folds.json',v3/'gene_trait_functional_labels.csv',v3/'gene_trait_genetic_labels.csv',v3/'trait_registry.csv',old.COMMON]
 registry={r['trait_id']:r for r in read(v3/'trait_registry.csv')}
 qtl=O.parent/'maize_trait_kg_v0_2/cubic_trait_coverage_summary.csv';paths.append(qtl)
 crosswalk={t:t for t in registry}
 for r in read(qtl):crosswalk['cubic:'+r['trait_author_code']]=r['trait_id']
 targets={f['trait'] for f in folds}
 for r in registry.values():
  if r['source_namespace']=='GWAS_Atlas' and r['prior_crosswalk_status']=='EXACT_ENDPOINT':
   matches=[t for t in targets if norm(registry[t]['trait_name_en'])==norm(r['trait_name_en'])]
   if len(matches)==1:crosswalk[r['trait_id']]=matches[0]
 save('trait_crosswalk.csv',[dict(source_trait=s,target_trait=t,rule='prior explicit CUBIC endpoint crosswalk or exact Atlas endpoint; no broad-related trait expansion') for s,t in crosswalk.items() if t in targets and s!=t])
 input_hashes=[dict(path=str(p),sha256=sha(p)) for p in paths];save('input_hashes.csv',input_hashes)
 db=[json.loads(l) for l in (V/'gene_chunk_recipes.jsonl').open(encoding='utf-8')];genes=np.array([r['gene'] for r in db]);gi={g:i for i,g in enumerate(genes)}
 assert len(gi)==44303
 cross={r['gene_id_v5']:r['gene_id_original'] for r in read(old.COMMON)};common=np.isin(genes,list(cross))
 net=Network(cross);targets_net=np.array([net.v5[g] for g in genes[common]])
 fun=list(read(v3/'gene_trait_functional_labels.csv'));bylabel={(r['trait_id'],r['gene_id_v5']):r for r in fun}
 pools=defaultdict(list);admission=[]
 for r in fun:
  if r['trait_id'] in targets:
   pools[r['trait_id']].append(dict(gene=r['gene_id_v5'],weight=1.,kind='functional',sources=refs(r),id=r['evidence_ids']))
 allowed={'strict_from_audited_source','unique_reciprocal_coordinate','native_v5_position_or_reported_gene_candidate'}
 for r in read(v3/'gene_trait_genetic_labels.csv'):
  target=crosswalk.get(r['trait_id']);g=r['gene_id_v5']
  if target not in targets:continue
  reason=''
  if g not in gi or r['mapping_status'] not in allowed:reason='unresolved or non-strict v5 identity'
  elif not(refs(r) or good(r['association_study_id'])):reason='no traceable original publication/study'
  elif not good(r['original_phenotype']):reason='phenotype not recorded'
  w=.8 if r['original_grade'] in ('B1','fine_mapped','strong_genetic_validation') else .4
  admission.append(dict(evidence_id=r['evidence_id'],source_trait=r['trait_id'],target_trait=target,gene_id_v5=g,weight=w,
    status='NOT_ADMITTED' if reason else 'ELIGIBLE_AUXILIARY_ONLY',reason=reason or 'exact phenotype source and existing strict v5 mapping',
    doi=r['doi'],pmid=r['pmid'],study=r['association_study_id'],source=r['source_id'],source_locator=r['source_locator'],evidence_type=r['evidence_type']))
  if not reason:pools[target].append(dict(gene=g,weight=w,kind='genetic_association',sources=refs(r)|({'study:'+r['association_study_id']} if good(r['association_study_id']) else set()),id=r['evidence_id']))
 save('seed_admission.csv',admission)
 foldseeds={};stats=[];all_tbn=set()
 for f in folds:
  test=set(f['test']);blocked=set(f.get('source_keys',[]))
  for g in test:
   if (f['trait'],g) in bylabel:blocked|=refs(bylabel[f['trait'],g])
  weights={g:1. for g in f['train']};types={g:'historical_training_seed' for g in f['train']};drop=Counter()
  for r in pools[f['trait']]:
   if r['gene'] in test:drop['heldout_gene']+=1;continue
   if r['sources']&blocked:drop['test_publication']+=1;continue
   if r['weight']>weights.get(r['gene'],0):weights[r['gene']]=r['weight'];types[r['gene']]=r['kind']
  assert not test&weights.keys()
  usable={g:w for g,w in weights.items() if g in cross}
  foldseeds[f['trait'],f['fold']]=(usable,blocked)
  if f['trait']=='tassel_branch_number':all_tbn.update(usable)
  stats.append(dict(trait=f['trait'],fold=f['fold'],original_seed_n=len(f['train']),original_INM_n=len(set(f['train'])&cross.keys()),relaxed_seed_n=len(weights),relaxed_INM_n=len(usable),
      new_functional=sum(types[g]=='functional' for g in weights if g not in f['train']),new_genetic=sum(types[g]=='genetic_association' for g in weights if g not in f['train']),
      excluded_heldout_records=drop['heldout_gene'],excluded_test_paper_records=drop['test_publication'],weight_sum=sum(usable.values()),
      candidate_rule='Frozen universe retained; added auxiliary references remain in candidates; self-support is zero',
      broader_source_risk='Unknown derivation chains retained as exploratory'))
 save('seed_statistics.csv',stats)
 # Exact native SD, computed once for each needed reference with a small sparse BFS block.
 tbn=sorted(all_tbn);td=O/'cache/tbn_radius2.npy';ck=O/'cache/tbn_checkpoint.json'
 done=0
 if tbn:
  if ck.exists():
   st=json_in(ck);assert st['genes']==tbn;done=st['done'];dist=np.load(td,mmap_mode='r+')
  else:dist=np.lib.format.open_memmap(td,mode='w+',dtype=np.uint8,shape=(len(tbn),net.graph.shape[0]))
  for offset in range(done,len(tbn),16):
   ix=[net.v5[g] for g in tbn[offset:offset+16]]
   z=dijkstra(net.graph,directed=False,unweighted=True,indices=ix,limit=2)
   dist[offset:offset+len(ix)]=np.where(np.isfinite(z),z,3).astype(np.uint8)
   dist.flush();ck.write_text(json.dumps(dict(genes=tbn,done=offset+len(ix))),encoding='utf-8')
   if offset%160==0:print('SD_CACHE',offset+len(ix),'/',len(tbn),flush=True)
  tix={g:i for i,g in enumerate(tbn)}
 def network(weights,trait):
  result=np.full(len(genes),np.nan)
  if not weights:return result
  if trait!='tassel_branch_number':
   nodes=np.array([net.v5[g] for g in weights]);w=np.array(list(weights.values()))
   signal=np.asarray(net.graph[:,nodes]@(net.inv[nodes]*w)).ravel()
   result[common]=net.inv[targets_net]*signal[targets_net]/w.sum()
  else:
   direct=np.zeros(len(targets_net),dtype=np.int64);two=np.zeros(len(targets_net),dtype=np.int64)
   for g,w in weights.items():
    row=dist[tix[g],targets_net];units=int(round(5*w));assert np.isclose(units/5,w)
    direct+=units*(row==1);two+=units*(row==2)
   if all(w==1. for w in weights.values()):
    result[common]=(direct//5)+.01*(two//5)
   else:
    result[common]=(100*direct+two)/500.
  return result
 lex={s:i for i,s in enumerate(json_in(V/'encoding_vocabulary.json'))};vec=np.load(V/'vectors.npy',mmap_mode='r')
 cv=np.load(V/'S11_context_vectors.npy',mmap_mode='r');cx={tuple(v):i for i,v in enumerate(json_in(V/'S11_contexts.json'))}
 queries=json_in(V/'query_provenance.json')['queries']
 baseline_names={'semantic_S7':'S7','S11':'S11_cached_core','improved_semantic_INM_RRF':'S7_INM_RRF','S11_semantic_INM_RRF':'S11_cached_core_INM_RRF','INM_only':'INM'}
 metrics=[];positive=[];history={}
 for r in read(V/'per_fold_metrics.csv'):
  if (r['trait'],r['fold']) not in keys or r['cohort']!='v03_source_grouped_exploratory' or r['mode']!='strict' or r['method'] not in baseline_names:continue
  if (r['method']=='S11')!=(r['stage']=='chunk'):continue
  history[r['trait'],r['fold'],r['space'],baseline_names[r['method']]]=r
  metrics.append(r|dict(group='M0',method=baseline_names[r['method']]))
 for r in read(V/'positive_rank_bounds.csv'):
  if (r['trait'],r['fold']) in keys and r['cohort']=='v03_source_grouped_exploratory' and r['mode']=='strict' and r['method'] in baseline_names and ((r['method']=='S11')==(r['stage']=='chunk')):
   positive.append(r|dict(group='M0',method=baseline_names[r['method']]))
 coverage=[];samples=[];arrays={};sample_counts=Counter();audit_counts=Counter()
 for number,f in enumerate(folds,1):
  trait=f['trait'];q=vec[lex[queries[trait]['Q0'][0]]];score=vec@q;late=cv@q
  base=np.ones(len(genes),bool);base[[gi[g] for g in f['train']]]=False
  assert sha256('\n'.join(sorted(genes[base])).encode()).hexdigest()==f['candidate_hash']
  original_weights={g:1. for g in f['train'] if g in cross}
  relaxed,blocked=foldseeds[trait,f['fold']];n0=network(original_weights,trait);n1=network(relaxed,trait)
  strict=np.full(len(genes),np.nan);s11=strict.copy();info=strict.copy();info11=strict.copy();extra_genes=0;extra_items=0
  patterns=phrase(trait,registry[trait]['trait_name_en'])
  test=set(f['test'])
  for i,r in enumerate(db):
   atoms=[x['text'] for x in r['strict'] if not(f['mask_expr'] and x['source']=='expression')]
   ss=[t for t,s in arms(r,'strict',f['mask_expr'])['S7']]
   n=len(ss);a=sum(float(score[lex[t]]) for t in ss)
   if n:strict[i]=a/n;s11[i]=late[cx[tuple(atoms)]]
   kept=[]
   for x in r['extra']:
    source=x['source'];text=x['text']
    if source in ('experimental_label','genetic_association'):audit_counts['explicit_label_or_association_removed']+=1;continue
    pmids={'pmid:'+v for v in re.findall(r'PMID:(\d+)',text)}
    if pmids&blocked:audit_counts['known_test_paper_removed']+=1;continue
    # Exact target-name/family assertions are masked for heldout genes; remaining uncertain evidence is flagged.
    if r['gene'] in test and any(p and p in norm(text) for p in patterns):
     audit_counts['heldout_direct_target_assertion_removed']+=1;continue
    kept.append(x)
   b=sum(float(score[lex[x['text']]]) for x in kept);m=len(kept)
   if n+m:
    info[i]=(a+b)/(n+m)
    info11[i]=((float(s11[i])*len(atoms) if atoms else 0.)+b)/(len(atoms)+m)
   extra_genes+=m>0;extra_items+=m
  shared=base&common&np.isfinite(strict)
  coverage.append(dict(trait=trait,fold=f['fold'],added_information_genes=extra_genes,added_information_items=extra_items,
    E0_scored=int(np.isfinite(strict).sum()),relaxed_scored=int(np.isfinite(info).sum()),
    test_n=f['original_n'],E0_test_covered=sum(np.isfinite(strict[gi[g]]) for g in test),relaxed_test_covered=sum(np.isfinite(info[gi[g]]) for g in test),
    risk='source-uncertain functional knowledge and target-family proxies may remain; not independent validation'))
  for space,select in [('frozen_full',base),('shared_scored',shared)]:
   ids=genes[select]
   groups={'M1':(strict,s11,n1),'M2':(info,info11,n0),'M3':(info,info11,n1)}
   for group,(sem,context,net_score) in groups.items():
    methods={'S7':sem[select],'S11_cached_core':context[select],'INM':net_score[select],
      'S7_INM_RRF':fuse(sem[select],net_score[select]),'S11_cached_core_INM_RRF':fuse(context[select],net_score[select])}
    for name,z in methods.items():
     meta=dict(group=group,cohort=f['cohort'],space=space,trait=trait,fold=f['fold'],method=name)
     stats,ranks=cutstats(z,ids,f['test'],f['original_n']);metrics.append(meta|dict(status='COMPUTED',reason='',**stats))
     positive.extend(meta|dict(gene_id_v5=g,rank_min=lo,rank_max=hi) for g,lo,hi in ranks)
     if len(samples)<20 and sample_counts[name]<4 and group=='M3':
      j=len(samples);samples.append(meta|dict(index=j,test=f['test'],original_n=f['original_n']));arrays[f'{j}_genes']=ids;arrays[f'{j}_scores']=z;sample_counts[name]+=1
   if number==1:
    for name,z in [('S7',strict[select]),('S11_cached_core',s11[select]),('INM',n0[select]),('S7_INM_RRF',fuse(strict[select],n0[select])),('S11_cached_core_INM_RRF',fuse(s11[select],n0[select]))]:
     check,_=cutstats(z,ids,f['test'],f['original_n']);oldrow=history[trait,f['fold'],space,name]
     for k in K:assert np.isclose(check[f'Recall@{k}'],float(oldrow[f'Recall@{k}']),atol=1e-12)
     assert np.isclose(check['MRR'],float(oldrow['MRR']),atol=1e-11)
  if number%10==0:print('FOLDS',number,'/',len(folds),flush=True)
 save('per_fold_metrics.csv',metrics);save('positive_rank_bounds.csv',positive);save('functional_information_coverage.csv',coverage)
 np.savez_compressed(O/'cache/verification_samples.npz',**arrays);js('cache/verification_samples.json',samples)
 js('risk_audit.json',dict(counts=dict(audit_counts),unsafe_historical_parent_vectors_used=False,new_embeddings=0,
  slice_note='S7 unchanged mean. S11 uses original true contextual E0 core plus separately cached source slots as in the historical V2 E6 representation; no claim of newly contextualizing added evidence.',
  direct_target_screen='registered endpoint names/family assertions for test genes, known PMID source exclusion and explicit-label removal; uncertain indirect leakage may remain',
  network_changes='N weighted mean by sum of weights; SD sum of weighted distance1 + .01 distance2; self distance0 excluded',
  auxiliary_weights={'functional':1.0,'strong_genetic':.8,'GWAS_QTL_candidate':.4},seed_dedup='max weight per gene after test-gene and known-source exclusion'))
 for r in input_hashes:assert sha(Path(r['path']))==r['sha256']
 js('checkpoint.json',dict(stage='SCORES_COMPLETE',folds=92,traits=len(targets),seconds=time.perf_counter()-start,records=len(metrics)))
 print('SCORES_COMPLETE',len(metrics),'seconds',time.perf_counter()-start,flush=True)
if __name__=='__main__':main()
