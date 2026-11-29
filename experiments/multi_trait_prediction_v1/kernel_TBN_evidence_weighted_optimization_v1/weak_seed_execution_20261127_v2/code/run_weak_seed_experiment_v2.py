import os,sys,ast,csv,json,pickle,hashlib,time,shutil
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='4';os.environ['OMP_NUM_THREADS']='4';sys.dont_write_bytecode=True
import numpy as np
from scipy import sparse
from scipy.stats import rankdata,hypergeom
from scipy.special import gammaln
from scipy.sparse.csgraph import dijkstra
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';S=M/'kernel_TBN_evidence_weighted_optimization_v1';O=S/'weak_seed_execution_20261127_v2';OLD=S/'execution_20261127_v1';G=M/'GO_functional_ranking_full_v1';F=M/'GO_A2_INM_fusion_validation_v1';K=M/'kernel_development_INM_v1'
def rd(p):return list(csv.DictReader(Path(p).open(encoding='utf-8-sig',newline='')))
def cw(p,rs):
 rs=list(rs);keys=list(dict.fromkeys(k for r in rs for k in r))
 with Path(p).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rs)
def js(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str),encoding='utf-8')
def load(p):return pickle.load(Path(p).open('rb'))
def extract(path,names,scope):
 ns=[n for n in ast.parse(path.read_text(encoding='utf-8-sig')).body if isinstance(n,ast.FunctionDef) and n.name in names];assert len(ns)==len(names);exec(compile(ast.Module(body=ns,type_ignores=[]),str(path),'exec'),scope)
assert not (O/'results/per_round_metrics.csv').exists(),'Completed experiment must be reused'
protocol=json.loads((O/'config/predeclared_protocol.json').read_text());weak=json.loads((O/'config/admitted_weak_seeds.json').read_text());pool=json.loads((OLD/'config/pools.json').read_text());assert weak['TBN'] and not weak['kernel']
b=load(G/'cache/base.pkl');genes=b['genes'];idx={g:i for i,g in enumerate(genes)};meta=load(G/'cache/BP_metadata.pkl');terminal=sparse.load_npz(G/'cache/BP_terminal.npz');prop=sparse.load_npz(G/'cache/BP_propagated.npz');elig=np.flatnonzero(meta['eligible']);Pe=prop[:,elig];cnt=np.asarray(Pe.sum(axis=1)).ravel()
scope={'np':np,'rankdata':rankdata};extract(G/'code/common.py',{'avg_rank','rr','metrics'},scope);avg=scope['avg_rank'];rr=scope['rr'];metrics=scope['metrics']
es={'np':np,'hypergeom':hypergeom,'genes':genes,'gidx':idx,'meta':meta,'elig':elig,'Pe':Pe,'freq':meta['freq'][elig],'degree':cnt,'IC':meta['IC'][elig]};extract(G/'code/02_evaluate.py',{'bh','enrichment'},es)
identity=rd(F/'audit/strict_common_identity.csv');cv=sorted(r['gene_id_v5'] for r in identity);rev={r['gene_id_v5']:r['gene_id_original'] for r in identity};vmap={v:k for k,v in rev.items()};cgo=np.array([idx[g] for g in cv]);known={t:{r['gene_id_v5'] for r in b['registry'] if r['trait']==t and r['strict_v5_mapping']=='YES'} for t in ['kernel','TBN']};folds=json.loads((G/'config/fixed_splits_with_mapping.json').read_text());cw(O/'rankings/common_gene_identity_order.csv',[dict(common_index=i,gene_id_v5=g,gene_id_v4=rev[g]) for i,g in enumerate(cv)])
nodes=(K/'candidate_ranking_20261125_v1/cache/node_order.txt').read_text().splitlines();ni={g:i for i,g in enumerate(nodes)};cn=np.array([ni[rev[g]] for g in cv]);A=sparse.load_npz(K/'candidate_ranking_20261125_v1/cache/full_binary_undirected_no_selfloops.npz')
# Only four new, label-independent distance columns. Historical SD contributions are reused exactly.
distfile=O/'rankings/TBN_four_weak_seed_hops.npy'
if distfile.exists():dd=np.load(distfile)
else:dd=dijkstra(A,directed=False,indices=[ni[rev[g]] for g in weak['TBN']],unweighted=True,limit=2);np.save(distfile,dd)
weakSD=((dd==1)+.01*(dd==2)).T;assert np.all(weakSD[np.array([ni[rev[g]] for g in weak['TBN']]),np.arange(len(weak['TBN']))]==0)
refids=b['refids'];sim0=np.load(G/'cache/BP_gene_to_reference_BMA.npy');extra=sorted((set(pool['TBN'])|set(weak['TBN']))-set(refids));simfile=O/'rankings/BP_extra_reference_BMA.npy'
if simfile.exists():xs=np.load(simfile)
else:
 ns={'np':np,'sparse':sparse};exec((OLD/'code/reused_BMA_dynamic.py.txt').read_text(),ns);xs=ns['dynamic'](meta,terminal,[idx[g] for g in extra]);np.save(simfile,xs)
 for j,g in enumerate(extra):
  ts=meta['terminal'][idx[g]]
  if ts:assert np.isclose(xs[idx[g],j],np.mean(meta['IC'][ts]),rtol=3e-6)
  else:assert not np.any(xs[:,j])
sim=np.column_stack([sim0,xs]);refids=refids+extra;rc={g:j for j,g in enumerate(refids)};js(O/'config/semantic_reference_columns.json',dict(columns=refids,extra=extra,method='exact unchanged BP Resnik BMA'))
static={}
for t in ['kernel','TBN']:
 rs={r['gene_id_v5']:r for r in rd(G/('rag_a2_'+t.lower()+'_all44303.csv'))};static[t]=np.array([float(rs[g]['A0_score']) for g in genes])
def gos(gs,weights):
 usable=[j for j,g in enumerate(gs) if meta['present'][idx[g]]]
 if not usable:return np.zeros(len(genes))
 ww=np.asarray(weights,dtype=float)[usable];return np.asarray(sim[:,[rc[gs[j]] for j in usable]]@ww,dtype=float)/ww.sum()
def a2(a,e,s,mask):
 fn=.5*rr(e[mask])+.5*rr(s[mask]);v=.5/(60+avg(a[mask]))+.5*rr(fn);out=np.full(len(a),np.nan);out[mask]=v;return out
def fusion(a,z):return .5/(60+avg(a))+.5/(60+avg(z))
def weights(model,nbase,nweak):
 if model=='M2U':return np.ones(nbase),np.ones(nweak)
 if model=='M3U':return np.ones(nbase),np.full(nweak,.2)
 assert model=='M4U';assert nbase and nweak
 return np.full(nbase,.8/nbase),np.full(nweak,.2/nweak)
harm=np.r_[0,np.cumsum(1/np.arange(1,50001,dtype=float))];keys=['R20','R50','R100','R500','R1000','R1pct','R5pct','R10pct','R20pct']
def first_mrr(mt):
 lo=mt['rank_min'];hi=mt['rank_max'];low=int(lo.min());members=lo==low;m=int(hi[members][0]-low+1);q=int(members.sum());j=np.arange(1,m-q+2,dtype=float)
 logp=gammaln(m-j+1)-gammaln(q)-gammaln(m-j-q+2)-gammaln(m+1)+gammaln(q+1)+gammaln(m-q+1)
 return float(np.sum(np.exp(logp)/(low+j-1)))
check=metrics(np.array([1.,1.,0.]),[0],[1]);assert np.isclose(check['recalls'][0],.5) and np.isclose(check['AP'],.75) and np.isclose(first_mrr(check),.75)
rows=[];positive=[];seedaudit=[];cacheaudit=[];start=time.time()
# Kernel has no qualified matching weak layer. Reuse existing M1U metrics/ranks verbatim, no rescore.
for r in rd(OLD/'results/per_round_metrics.csv'):
 if r['trait']=='kernel' and r['model']=='M1U_diagnostic':r['model']='M1U';r['result_origin']='REUSED_SAVED_RESULT_UNCHANGED';rows.append(r)
for r in rd(OLD/'results/positive_ranks_all_rounds.csv'):
 if r['trait']=='kernel' and r['model']=='M1U_diagnostic':r['model']='M1U';positive.append(r)
for f in [f for f in folds if f['trait']=='TBN']:
 rep=f['repeat'];test=f['test_v5'];blocked=set(test)|set(f['test_original_ids']);q=[g for g in pool['TBN'] if g not in blocked and rev[g] not in blocked];w=[g for g in weak['TBN'] if g not in blocked and rev[g] not in blocked];basegs=sorted(set(f['train_v5'])|set(q));base4=sorted(set(f['train_original_ids'])|{rev[g] for g in q});allgs=basegs+w
 assert len(set(allgs))==len(allgs) and not(set(allgs)&set(test)) and not(set(base4)|{rev[g] for g in w})&set(f['test_original_ids'])
 old=np.load(OLD/f'rankings/TBN_{rep:03d}_complete_common_scores.npz');oldci=old['candidate_common_indices'];keep=np.array([cv[i] not in set(w) for i in oldci]);ci=oldci[keep];testpos={cv[k]:j for j,k in enumerate(ci)};ti=[testpos[g] for g in test];assert len(ti)==len(f['test_v5'])
 # Internal component rank pool exactly matches saved M1U; final evaluation pool is identical across all models.
 mask=np.ones(len(genes),bool);mask[[idx[g] for g in basegs]]=False
 ks=[20,50,100,500,1000]+[max(1,int(np.ceil(len(ci)*p))) for p in [.01,.05,.1,.2]];npzpath=O/f'rankings/TBN_{rep:03d}_complete_common_scores.npz'
 if npzpath.exists():vals=dict(np.load(npzpath));assert np.array_equal(vals['candidate_common_indices'],ci);ep={'selected_terms':'NA_RECOVERED_CACHE'}
 else:
  vals={'candidate_common_indices':ci};oldA=old['M1U_diagnostic_A2'][keep];oldN=old['M1U_diagnostic_INM'][keep];vals.update(M1U_A2=oldA,M1U_INM=oldN,M1U_Fusion=fusion(oldA,oldN))
  e,ep=es['enrichment'](allgs)
  for model in ['M2U','M3U','M4U']:
   wb,ww=weights(model,len(base4),len(w));wbv=np.array([wb[base4.index(rev[g])] for g in basegs]);wv=np.r_[wbv,ww];s=gos(allgs,wv);av=a2(static['TBN'],e,s,mask)[cgo[ci]];nv=wb[0]*oldN+weakSD[cn[ci]][:,[weak['TBN'].index(g) for g in w]]@ww
   assert np.isfinite(av).all() and np.isfinite(nv).all()
   vals.update({model+'_A2':av,model+'_INM':nv,model+'_Fusion':fusion(av,nv)})
  np.savez_compressed(npzpath,**vals)
 for model in ['M1U','M2U','M3U','M4U']:
  if model=='M1U':wb,ww=np.ones(len(base4)),np.zeros(len(w))
  else:wb,ww=weights(model,len(base4),len(w))
  for j,g4 in enumerate(base4):seedaudit.append(dict(trait='TBN',repeat=rep,model=model,gene_id_v4=g4,gene_id_v5=vmap.get(g4,'NA'),stratum='qualified_A1' if vmap.get(g4) in q else 'legacy_reference_not_reclassified_A1',weight=float(wb[j]),heldout=False))
  if model!='M1U':
   for j,g in enumerate(w):seedaudit.append(dict(trait='TBN',repeat=rep,model=model,gene_id_v4=rev[g],gene_id_v5=g,stratum='B3_LOW_CONFIDENCE',weight=float(ww[j]),heldout=False))
  for route in ['A2','INM','Fusion']:
   v=vals[model+'_'+route];mt=metrics(v,ti,ks);r=dict(trait='TBN',repeat=rep,model=model,route=route,status='COMPLETED',result_origin='SAVED_M1U_COMPONENTS_REMASKED_NO_RESCORE' if model=='M1U' else 'NEW_WEIGHTED_SEED_EXPERIMENT',candidate_count=len(ci),mapped_test_denominator=len(test),original_test_denominator=f['original_test_denominator'],unmapped_test='|'.join(f['unmapped_test_original']) or 'NA',reference_v5_count=len(basegs) if model=='M1U' else len(allgs),network_seed_count=len(base4) if model=='M1U' else len(base4)+len(w),GO_E_terms='NA_SAVED_BASELINE' if model=='M1U' else ep['selected_terms'],AP=float(mt['AP']),MRR=float(np.mean((harm[mt['rank_max']]-harm[mt['rank_min']-1])/(mt['rank_max']-mt['rank_min']+1))),MRR_first_relevant=first_mrr(mt))
   for j,key in enumerate(keys):r[key]=float(mt['recalls'][j]);r['EF_'+key]=float(mt['recalls'][j]/min(ks[j],len(ci))*len(ci))
   rows.append(r)
   for j,g in enumerate(test):
    p=dict(trait='TBN',repeat=rep,model=model,route=route,gene_id_v5=g,rank_min=int(mt['rank_min'][j]),rank_max=int(mt['rank_max'][j]),rank_mid=float(mt['rank_mid'][j]),direct_target_GO=bool(b['targetflags']['TBN'][idx[g]]),BP_available=bool(meta['present'][idx[g]]),score=float(v[ti[j]]))
    for z,key in enumerate(keys):p['expected_hit_'+key]=float(mt['hit_probs'][z,j])
    positive.append(p)
 cacheaudit.append(dict(trait='TBN',repeat=rep,all_candidates_equal=True,all_mapped_tests_present=True,no_test_reference_any_tier=True,baseline_A2_unchanged=bool(np.array_equal(vals['M1U_A2'],old['M1U_diagnostic_A2'][keep])),baseline_INM_unchanged=bool(np.array_equal(vals['M1U_INM'],old['M1U_diagnostic_INM'][keep])),GO_E_weighted_counts=False))
 if rep%10==0:print('TBN_COMPLETE',rep,'seconds',round(time.time()-start),flush=True)
cw(O/'results/per_round_metrics.csv',rows);cw(O/'results/positive_ranks_all_rounds.csv',positive);cw(O/'audit/seed_weights_every_fold.csv',seedaudit);cw(O/'audit/fold_candidate_and_reuse_checks.csv',cacheaudit)
metricscols=keys+['EF_'+k for k in keys]+['AP','MRR','MRR_first_relevant'];summary=[]
for trait in ['kernel','TBN']:
 for model in ['M1U','M2U','M3U','M4U']:
  for route in ['A2','INM','Fusion']:
   rs=[r for r in rows if r['trait']==trait and r['model']==model and r['route']==route];ps=[r for r in positive if r['trait']==trait and r['model']==model and r['route']==route];r=dict(trait=trait,model=model,route=route,status='COMPLETED_REUSED' if trait=='kernel' and rs else 'COMPLETED' if rs else 'BLOCKED_NO_ENDPOINT_MATCHING_WEAK_SEED',rounds=len(rs),candidate_min=min(int(x['candidate_count']) for x in rs) if rs else 'NA',candidate_max=max(int(x['candidate_count']) for x in rs) if rs else 'NA',mapped_denominator_min=min(int(x['mapped_test_denominator']) for x in rs) if rs else 'NA',mapped_denominator_max=max(int(x['mapped_test_denominator']) for x in rs) if rs else 'NA',Top50_unique_unambiguous=len({x['gene_id_v5'] for x in ps if int(x['rank_max'])<=50}) if rs else 'NA',Top50_unique_possible=len({x['gene_id_v5'] for x in ps if int(x['rank_min'])<=50}) if rs else 'NA')
   for key in metricscols:
    vs=[float(x[key]) for x in rs if x.get(key,'NA') not in ['NA','']];r[key+'_mean']=float(np.mean(vs)) if vs else 'NA';r[key+'_SD']=float(np.std(vs,ddof=1)) if vs else 'NA'
   summary.append(r)
cw(O/'results/model_comparison.csv',summary)
paired=[];pairdist=[]
for model,control in [('M2U','M1U'),('M3U','M2U'),('M4U','M2U'),('M3U','M1U'),('M4U','M1U')]:
 for route in ['A2','INM','Fusion']:
  aa={int(r['repeat']):r for r in rows if r['trait']=='TBN' and r['model']==model and r['route']==route};bb={int(r['repeat']):r for r in rows if r['trait']=='TBN' and r['model']==control and r['route']==route}
  for key in metricscols:
   diff=np.array([float(aa[k][key])-float(bb[k][key]) for k in sorted(aa)]);wins=int((diff>1e-12).sum());loss=int((diff< -1e-12).sum());paired.append(dict(trait='TBN',model=model,control=control,route=route,metric=key,mean_difference=float(diff.mean()),SD_difference=float(diff.std(ddof=1)),minimum=float(diff.min()),Q25=float(np.quantile(diff,.25)),median=float(np.median(diff)),Q75=float(np.quantile(diff,.75)),maximum=float(diff.max()),wins=wins,ties=100-wins-loss,losses=loss,interpretation='correlated development folds; no independent replicate significance test'))
   for rep,d in zip(sorted(aa),diff):pairdist.append(dict(trait='TBN',repeat=rep,model=model,control=control,route=route,metric=key,difference=float(d)))
cw(O/'results/paired_differences_summary.csv',paired);cw(O/'results/paired_differences_per_round.csv',pairdist)
frequencies=[];strata=[]
for model in ['M1U','M2U','M3U','M4U']:
 for route in ['A2','INM','Fusion']:
  pp=[r for r in positive if r['trait']=='TBN' and r['model']==model and r['route']==route]
  for g in sorted({r['gene_id_v5'] for r in pp}):
   rr0=[r for r in pp if r['gene_id_v5']==g];record=dict(trait='TBN',model=model,route=route,gene_id_v5=g,test_appearances=len(rr0),direct_target_GO=rr0[0]['direct_target_GO'],BP_available=rr0[0]['BP_available'],mean_rank=float(np.mean([r['rank_mid'] for r in rr0])),median_rank=float(np.median([r['rank_mid'] for r in rr0])))
   for key in keys:record[key+'_expected_hits']=sum(r['expected_hit_'+key] for r in rr0)
   record['Top50_unambiguous_rounds']=sum(r['rank_max']<=50 for r in rr0);frequencies.append(record)
  for direct in [False,True]:
   ps=[r for r in pp if r['direct_target_GO']==direct];r=dict(trait='TBN',model=model,route=route,direct_target_GO=direct,test_appearances=len(ps))
   for key in keys:r[key]=float(np.mean([x['expected_hit_'+key] for x in ps])) if ps else 'NA'
   strata.append(r)
cw(O/'results/positive_hit_frequencies.csv',frequencies);cw(O/'results/direct_GO_strata.csv',strata)
# Final seed exploration is generated only for new groups. Old full-seed scores are reused, never re-evaluated as validation.
t='TBN';oldrows={r['gene_id_v5']:r for r in rd(OLD/'rankings/TBN_M1U_diagnostic_full_seed_exploratory.csv')};basefull=sorted(known[t]|set(pool[t]));basefull4=sorted({r['original_gene_id'] for r in b['registry'] if r['trait']==t}|{rev[g] for g in pool[t]});allgs=basefull+weak[t];e,ep=es['enrichment'](allgs);nv0=np.array([float(oldrows[g]['INM_score']) for g in cv]);cand=np.array([i for i,g in enumerate(cv) if g not in set(allgs)]);fullaudit=[]
for model in ['M1U','M2U','M3U','M4U']:
 if model=='M1U':av=np.array([float(oldrows[g]['A2_score']) for g in cv]);nv=nv0.copy()
 else:
  wb,ww=weights(model,len(basefull4),len(weak[t]));wbv=np.array([wb[basefull4.index(rev[g])] for g in basefull]);sv=gos(allgs,np.r_[wbv,ww]);av=a2(static[t],e,sv,np.ones(len(genes),bool))[cgo];nv=wb[0]*nv0+weakSD[cn]@ww
 fv=fusion(av[cand],nv[cand]);vals={'A2':av[cand],'INM':nv[cand],'Fusion':fv};ranks={key:avg(v) for key,v in vals.items()};order=np.lexsort((np.array(cv)[cand],-fv));rs=[]
 for j in order:
  i=cand[j];g=cv[i];rs.append(dict(gene_id_v5=g,gene_id_v4=rev[g],A2_score=float(vals['A2'][j]),A2_rank=float(ranks['A2'][j]),INM_score=float(vals['INM'][j]),INM_rank=float(ranks['INM'][j]),fusion_score=float(fv[j]),fusion_rank=float(ranks['Fusion'][j]),direct_target_GO=bool(b['targetflags'][t][idx[g]]),BP_available=bool(meta['present'][idx[g]]),known_reference_seed=False,mapping_status='STRICT_RECIPROCAL_CROSS_SOURCE',scope='ALL_SEED_EXPLORATION_NEVER_VALIDATION'))
 cw(O/f'rankings/TBN_{model}_full_candidate_ranking.csv',rs);fullaudit.append(dict(trait=t,model=model,rows=len(rs),known_reference_excluded=len(allgs),reference_contains_legacy_unverified=True))
cw(O/'audit/final_candidate_counts.csv',fullaudit)
shutil.copyfile(__file__,O/'code/run_weak_seed_experiment_v2.py');js(O/'task_status.json',dict(status='CALCULATIONS_COMPLETE_AWAIT_INDEPENDENT_VALIDATION',TBN_completed=['M2U','M3U','M4U'],TBN_control='cached M1U components only; equal-candidate remask',kernel_blocked='334 records have mismatched final grain endpoints; no weak seed',old_groups_rescored=False));print('NEW_GROUPS_COMPLETE',O,flush=True)
