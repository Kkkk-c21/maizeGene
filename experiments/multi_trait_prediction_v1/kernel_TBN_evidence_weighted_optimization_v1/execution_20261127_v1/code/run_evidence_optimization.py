import os,sys,ast,json,csv,pickle,hashlib,time,shutil,zipfile
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='4';os.environ['OMP_NUM_THREADS']='4';sys.dont_write_bytecode=True
import numpy as np
from scipy import sparse
from scipy.stats import rankdata,hypergeom
from scipy.sparse.csgraph import dijkstra
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';S=M/'kernel_TBN_evidence_weighted_optimization_v1';O=S/'execution_20261127_v1';G=M/'GO_functional_ranking_full_v1';F=M/'GO_A2_INM_fusion_validation_v1';K=M/'kernel_development_INM_v1'
if O.exists():
 assert not (O/'results/per_round_metrics.csv').exists(),'Refuse overwrite a completed scored run'
for d in ['code','audit','config','results','rankings','figures','literature_increment','logs']:(O/d).mkdir(parents=True,exist_ok=True)
def rd(p):return list(csv.DictReader(Path(p).open(encoding='utf-8-sig',newline='')))
def cw(p,rs):
 rs=list(rs);keys=list(dict.fromkeys(k for r in rs for k in r))
 with Path(p).open('w',encoding='utf-8-sig',newline='') as h:w=csv.DictWriter(h,fieldnames=keys);w.writeheader();w.writerows(rs)
def js(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str),encoding='utf-8')
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def load(p):return pickle.load(Path(p).open('rb'))
def extract(path,names,scope):
 tree=ast.parse(path.read_text(encoding='utf-8-sig'));ns=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names];assert len(ns)==len(names);exec(compile(ast.Module(body=ns,type_ignores=[]),str(path),'exec'),scope)
scope={'np':np,'rankdata':rankdata};extract(G/'code/common.py',{'avg_rank','rr','metrics'},scope);avg=scope['avg_rank'];rr=scope['rr'];metrics=scope['metrics']
b=load(G/'cache/base.pkl');genes=b['genes'];idx={g:i for i,g in enumerate(genes)};meta=load(G/'cache/BP_metadata.pkl');prop=sparse.load_npz(G/'cache/BP_propagated.npz');terminal=sparse.load_npz(G/'cache/BP_terminal.npz');elig=np.flatnonzero(meta['eligible']);E=prop[:,elig];cnt=np.asarray(E.sum(axis=1)).ravel();freq=meta['freq'][elig];ic=meta['IC'][elig]
es={'np':np,'hypergeom':hypergeom,'genes':genes,'gidx':idx,'meta':meta,'elig':elig,'Pe':E,'freq':freq,'degree':cnt,'IC':ic};extract(G/'code/02_evaluate.py',{'bh','enrichment'},es)
nodes=(K/'candidate_ranking_20261125_v1/cache/node_order.txt').read_text().splitlines();ni={g:i for i,g in enumerate(nodes)};A=sparse.load_npz(K/'candidate_ranking_20261125_v1/cache/full_binary_undirected_no_selfloops.npz');degree=np.asarray(A.sum(axis=1)).ravel();inv=np.zeros(len(nodes));inv[degree>0]=1/np.sqrt(degree[degree>0])
identity=rd(F/'audit/strict_common_identity.csv');cv=sorted(r['gene_id_v5'] for r in identity);rev={r['gene_id_v5']:r['gene_id_original'] for r in identity};cgo=np.array([idx[g] for g in cv]);cnode=np.array([ni[rev[g]] for g in cv]);v4map={v:k for k,v in rev.items()};folds=json.loads((G/'config/fixed_splits_with_mapping.json').read_text());oldref=b['refids'];sim0=np.load(G/'cache/BP_gene_to_reference_BMA.npy');refcol={g:i for i,g in enumerate(oldref)}
inputs=[G/'code/common.py',G/'code/02_evaluate.py',G/'code/01_semantic_cache.py',G/'config/fixed_splits_with_mapping.json',G/'cache/BP_metadata.pkl',G/'cache/BP_gene_to_reference_BMA.npy',F/'fusion_per_round.csv',F/'audit/strict_common_identity.csv',K/'candidate_ranking_20261125_v1/cache/full_binary_undirected_no_selfloops.npz']
for t in ['kernel','TBN']:inputs.extend([S/(t+'_existing_evidence_registry.csv'),S/(t+'_gene_evidence_expansion.csv'),G/('rag_a2_'+t.lower()+'_all44303.csv')])
frozen=[dict(path=str(p),sha256=sha(p)) for p in inputs];js(O/'audit/input_hashes.json',frozen)
fulltext_whitelist={'kernel':{'ZmMYB127','ZmTOP6A'},'TBN':{'ZmKinesin','ZmOXR','NS2','ZmHD-ZIP120','LRS1','ZmPRP4K','ZmVAMP','UB3','KRN5b'}}
pool={};admission=[];evidence={}
for t in pool.keys():pass
for t in ['kernel','TBN']:
 evidence[t]=rd(S/(t+'_gene_evidence_expansion.csv'));rows=[]
 for r in evidence[t]:
  g=r['gene_id_v5'];admit=r['evidence_tier']=='A1' and r['gene_symbol'] in fulltext_whitelist[t] and g in rev
  admission.append(dict(trait=t,symbol=r['gene_symbol'],gene_id_v5=g,tier=r['evidence_tier'],admitted=admit,reason='original experimental figure/text and strict identity verified' if admit else 'deferred: original text/access or phenotype/identity not fully qualified',source=r['source_URL']))
  if admit:rows.append(g)
 if t=='kernel':
  # Original paper's EMS allele and independent allelism tests explicitly identify this native v5 locus.
  assert 'Zm00001eb235570' in rev;rows.append('Zm00001eb235570')
  evidence[t].append(dict(evidence_id='execution:BT1',trait=t,gene_symbol='ZmBT1',original_gene_id='Zm00001eb235570',gene_id_v5='Zm00001eb235570',evidence_tier='A1',target_endpoint='shrunken kernel',maize_functional_intervention='EMS P155L allele and independent bt1-3 allelism test',doi='10.1002/tpg2.70210',source_URL='https://acsess.onlinelibrary.wiley.com/doi/10.1002/tpg2.70210',source_locator='Results and section2.6; explicit v5 accession',effect_size='NA',effect_direction='mutants shrunken kernels'))
  admission.append(dict(trait=t,symbol='ZmBT1',gene_id_v5='Zm00001eb235570',tier='A1',admitted=True,reason='new primary fulltext allele/allelism confirmation; strict mapping',source='https://doi.org/10.1002/tpg2.70210'))
 pool[t]=sorted(set(rows));cw(O/'results'/(t+'_complete_gene_evidence.csv'),evidence[t])
 cw(O/'results'/(t+'_complete_gene_registry.csv'),rd(S/(t+'_existing_evidence_registry.csv')))
cw(O/'results/seed_admission.csv',admission)
protocol=dict(scope='developmental conditional held-out known-positive recovery under current annotations; NOT independent prediction',models={'M0':'exact historical author reference positives, equal weights; not reclassified as verified A1','M1':'strict source-qualified functional pool; may remove unverified historical labels as well as add genes','M1U_diagnostic':'historical TRAIN positives plus newly source-qualified genes; isolates seed addition from label filtering','M2':'BLOCKED no separately eligible phenotype-compatible genetic layer','M3':'BLOCKED M2 seed set not qualified; preset A1=1 A2=.8 B1=.6 B2=.4 B3=.2 unchanged','M4':'BLOCKED M2 seed set not qualified; preset A=.6 B1/B2=.25 B3=.15 unchanged'},GO_E='original unweighted hypergeom/BH FDR.05 support>=2; never weighted counts in hypergeom',GO_S='original Resnik/BMA; normalized weighted seed mean support implemented; executed groups use equal weights',network='N normalized weighted seed sum; SD weighted d1+.01*d2; equal weights in eligible groups; no new network',candidate='strict common25289 minus union(historicalTRAINmapped,all qualified extra reference seeds), same for every group, retain every mapped TEST; original candidate baseline separately verified',folds='exact saved100 per trait; test IDs removed from ALL pools',fusion='fixed RRF .5/.5 k60; real average ties incl zeros',metrics='exact expected Recall/AP; tie-expected MRR; no independent-fold p-values',no_tuning=True)
js(O/'config/frozen_protocol.json',protocol)
# Use the very same Resnik/BMA statements from the completed cache script, wrapped for new references.
src=(G/'code/01_semantic_cache.py').read_text();s1=src[src.index(' ar=[];ac=[]'):src.index(' # Independent set-intersection checks')];start=src.index(' nz=np.flatnonzero');s2=src[start:src.index(' sim*=.5',start)+len(' sim*=.5\n')]
func="def dynamic(data,A,refrows):\n refs=refrows;n=len(data['terms']);rterms=sorted({t for i in refrows for t in data['terminal'][i]});rcol={t:j for j,t in enumerate(rterms)};u=len(rterms)\n if 4*(n*u+44303*u+44303*len(refs)*3)>536870912:raise MemoryError('GO-S512MiB temporary cap')\n"+s1+s2+' return sim\n'
ns={'np':np,'sparse':sparse};exec(func,ns);(O/'code/reused_BMA_dynamic.py.txt').write_text(func)
extra=sorted(set(sum(pool.values(),[]))-set(oldref));xsim=ns['dynamic'](meta,terminal,[idx[g] for g in extra]) if extra else np.empty((44303,0));sim=np.column_stack([sim0,xsim]);refs=oldref+extra;rc={g:i for i,g in enumerate(refs)}
# Independent dynamic cache assertion against existing self BMA, no tuning or model fit.
for j,g in enumerate(extra):
 ts=meta['terminal'][idx[g]]
 if ts:assert np.isclose(xsim[idx[g],j],np.mean(meta['IC'][ts]),rtol=3e-6)
 else:assert not np.any(xsim[:,j]),'Missing-GO reference must carry no GO signal'
needed=sorted({rev[g] for gs in pool.values() for g in gs}|{g for f in folds if f['trait']=='TBN' for g in f['train_original_ids']});Dextra=dijkstra(A,directed=False,indices=[ni[g] for g in needed],unweighted=True,limit=2);dc={g:i for i,g in enumerate(needed)}
def gos(gs):
 cols=[rc[g] for g in gs if meta['present'][idx[g]]];return np.asarray(sim[:,cols].mean(axis=1),float) if cols else np.zeros(44303)
def net(gs):
 ids=np.array([ni[g] for g in gs]);return inv*np.asarray(A[:,ids]@inv[ids]).ravel()/len(gs) if len(gs) else np.zeros(30966)
def rrf(a,z):return .5/(60+avg(a))+.5/(60+avg(z))
def a2scores(a,e,s,mask):
 z=.5*rr(e[mask])+.5*rr(s[mask]);return .5/(60+avg(a[mask]))+.5*rr(z)
static={}
for t in ['kernel','TBN']:
 rs={r['gene_id_v5']:r for r in rd(G/('rag_a2_'+t.lower()+'_all44303.csv'))};static[t]=np.array([float(rs[g]['A0_score']) for g in genes])
known={t:{r['original_gene_id'] for r in b['registry'] if r['trait']==t} for t in ['kernel','TBN']};baseline={(r['trait'],int(r['repeat'])):r for r in rd(F/'fusion_per_round.csv') if r['method']=='A2+INM'}
metricsrows=[];positive=[];baselinechecks=[];harm=np.r_[0,np.cumsum(1/np.arange(1,50001,dtype=float))];starttime=time.time()
for f in folds:
 t=f['trait'];rep=f['repeat'];test=f['test_v5'];exclude=set(f['test_original_ids'])|set(test);qualified=[g for g in pool[t] if g not in exclude and rev[g] not in exclude];hist=f['train_v5'];h4=f['train_original_ids'];models={'M0':(hist,h4),'M1':(qualified,[rev[g] for g in qualified]),'M1U_diagnostic':(sorted(set(hist)|set(qualified)),sorted(set(h4)|{rev[g] for g in qualified}))}
 cachepath=O/f'rankings/{t}_{rep:03d}_complete_common_scores.npz'
 if cachepath.exists():
  saved=np.load(cachepath);ci=saved['candidate_common_indices'];candidates=[cv[i] for i in ci];local={g:i for i,g in enumerate(candidates)};ti=[local[g] for g in test];ks=[20,50,100,500,1000]+[max(1,int(np.ceil(len(ci)*p))) for p in [.01,.05,.1,.2]];keys=['R20','R50','R100','R500','R1000','R1pct','R5pct','R10pct','R20pct']
  for model,(gs,g4) in models.items():
   assert not(set(gs)&set(test)) and not(set(g4)&set(f['test_original_ids']))
   for route in ['A2','INM','Fusion']:
    values=saved[model+'_'+route];mt=metrics(values,ti,ks);row=dict(trait=t,repeat=rep,model=model,route=route,status='COMPLETED',candidate_count=len(ci),mapped_test_denominator=len(test),original_test_denominator=f['original_test_denominator'],unmapped_test='|'.join(f['unmapped_test_original']) or 'NA',reference_v5_count=len(gs),network_seed_count=len(g4),GO_E_terms='NA_NOT_PERSISTED_IN_RECOVERED_CACHE',AP=mt['AP'],MRR=float(np.mean((harm[mt['rank_max']]-harm[mt['rank_min']-1])/(mt['rank_max']-mt['rank_min']+1))))
    for j,key in enumerate(keys):row[key]=float(mt['recalls'][j]);row['EF_'+key]=float(mt['recalls'][j]/min(ks[j],len(ci))*len(ci))
    metricsrows.append(row)
    for j,g in enumerate(test):
     p=dict(trait=t,repeat=rep,model=model,route=route,gene_id_v5=g,rank_min=int(mt['rank_min'][j]),rank_max=int(mt['rank_max'][j]),rank_mid=float(mt['rank_mid'][j]),direct_target_GO=bool(b['targetflags'][t][idx[g]]),BP_available=bool(meta['present'][idx[g]]),score=float(values[ti[j]]))
     for z,key in enumerate(keys):p['expected_hit_'+key]=float(mt['hit_probs'][z,j])
     positive.append(p)
  baselinechecks.append(dict(trait=t,repeat=rep,status='PASSED_BEFORE_SAVED_COMPLETE_CACHE; recovered_without_rescoring',A2_max_error='NA_NOT_PERSISTED',fusion_max_error='NA_NOT_PERSISTED'));continue
 ep0=es['enrichment'](hist)[0];sp0=gos(hist);mask0=np.ones(44303,bool);mask0[[idx[g] for g in hist]]=False;z0=a2scores(static[t],ep0,sp0,mask0);glob0=np.full(44303,np.nan);glob0[mask0]=z0
 old=np.load(F/f'per_round/{t}_{rep:03d}_common_scores.npz');oldci=old['candidate_common_indices'];oldA2=glob0[cgo[oldci]];assert np.allclose(oldA2,old['A2'],atol=1e-14,rtol=1e-12),'M0 A2 baseline mismatch'
 baselinefusion=rrf(oldA2,old['INM']);assert np.allclose(baselinefusion,old['A2_INM'],atol=1e-14,rtol=1e-12);baselinechecks.append(dict(trait=t,repeat=rep,status='PASS',A2_max_error=float(abs(oldA2-old['A2']).max()),fusion_max_error=float(abs(baselinefusion-old['A2_INM']).max())))
 # Shared candidate exclusions avoid self-seed rankings and preserve all heldout positives.
 excluded=set(hist)|set(qualified);mask=np.ones(44303,bool);mask[[idx[g] for g in excluded]]=False;ci=np.array([i for i,g in enumerate(cv) if g not in excluded]);candidates=[cv[i] for i in ci];local={g:i for i,g in enumerate(candidates)};ti=[local[g] for g in test];alllocal=np.full(44303,-1);alllocal[mask]=np.arange(mask.sum());positions=alllocal[cgo[ci]];ks=[20,50,100,500,1000]+[max(1,int(np.ceil(len(ci)*p))) for p in [.01,.05,.1,.2]];keys=['R20','R50','R100','R500','R1000','R1pct','R5pct','R10pct','R20pct'];npz={'candidate_common_indices':ci}
 for model,(gs,g4) in models.items():
  assert not(set(gs)&set(test)) and not(set(g4)&set(f['test_original_ids']))
  e,profile=es['enrichment'](gs);s=gos(gs);rag=a2scores(static[t],e,s,mask)[positions]
  if model=='M0':network=old['INM'][np.searchsorted(oldci,ci)]
  elif t=='kernel':network=net(g4)[cnode[ci]]
  else:
   dd=Dextra[[dc[g] for g in g4]];network=((dd==1).sum(axis=0)+.01*(dd==2).sum(axis=0))[cnode[ci]]
  variants={'A2':rag,'INM':network,'Fusion':rrf(rag,network)}
  for route,values in variants.items():
   mt=metrics(values,ti,ks);name=model+'_'+route;npz[name]=values.astype(np.float64);row=dict(trait=t,repeat=rep,model=model,route=route,status='COMPLETED',candidate_count=len(ci),mapped_test_denominator=len(test),original_test_denominator=f['original_test_denominator'],unmapped_test='|'.join(f['unmapped_test_original']) or 'NA',reference_v5_count=len(gs),network_seed_count=len(g4),GO_E_terms=profile['selected_terms'],AP=mt['AP'],MRR=float(np.mean((harm[mt['rank_max']]-harm[mt['rank_min']-1])/(mt['rank_max']-mt['rank_min']+1))))
   for j,key in enumerate(keys):row[key]=float(mt['recalls'][j]);row['EF_'+key]=float(mt['recalls'][j]/min(ks[j],len(ci))*len(ci))
   metricsrows.append(row)
   for j,g in enumerate(test):
    p=dict(trait=t,repeat=rep,model=model,route=route,gene_id_v5=g,rank_min=int(mt['rank_min'][j]),rank_max=int(mt['rank_max'][j]),rank_mid=float(mt['rank_mid'][j]),direct_target_GO=bool(b['targetflags'][t][idx[g]]),BP_available=bool(meta['present'][idx[g]]),score=float(values[ti[j]]))
    for z,key in enumerate(keys):p['expected_hit_'+key]=float(mt['hit_probs'][z,j])
    positive.append(p)
 np.savez_compressed(O/f'rankings/{t}_{rep:03d}_complete_common_scores.npz',**npz)
 if rep%10==0:print('EVALUATED',t,rep,'seconds',round(time.time()-starttime),flush=True)
cw(O/'results/per_round_metrics.csv',metricsrows);cw(O/'results/positive_ranks_all_rounds.csv',positive);cw(O/'audit/baseline_reproduction_200.csv',baselinechecks)
summary=[]
for t in ['kernel','TBN']:
 for model in ['M0','M1','M1U_diagnostic','M2','M3','M4']:
  for route in ['A2','INM','Fusion']:
   rows=[r for r in metricsrows if r['trait']==t and r['model']==model and r['route']==route];out=dict(trait=t,model=model,route=route,status='COMPLETED' if rows else 'BLOCKED_NO_QUALIFIED_DISTINCT_GENETIC_LAYER',rounds=len(rows))
   for key in keys+['AP','MRR']:
    v=[r[key] for r in rows];out[key+'_mean']=float(np.mean(v)) if rows else 'NA';out[key+'_SD']=float(np.std(v,ddof=1)) if rows else 'NA'
   out['Top50_unique_unambiguous']=len({r['gene_id_v5'] for r in positive if r['trait']==t and r['model']==model and r['route']==route and r['rank_max']<=50}) if rows else 'NA';summary.append(out)
cw(O/'results/model_comparison.csv',summary)
strata=[]
for t in ['kernel','TBN']:
 for model in ['M0','M1','M1U_diagnostic']:
  for direct in [True,False]:
   p=[r for r in positive if r['trait']==t and r['model']==model and r['route']=='Fusion' and r['direct_target_GO']==direct];strata.append(dict(trait=t,model=model,direct_target_GO=direct,test_appearances=len(p),**{key:float(np.mean([x['expected_hit_'+key] for x in p])) if p else 'NA' for key in keys}))
cw(O/'results/direct_GO_strata.csv',strata)
for t in ['kernel','TBN']:
 svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="440" viewBox="0 0 1000 440"><rect width="1000" height="440" fill="white"/>']
 for panel,(ksplot,which,title) in enumerate([([20,50,100,500,1000],keys[:5],t+' conditional Recall @ K'),([1,5,10,20],keys[5:],'Conditional Recall @ top %')]):
  x0=65+panel*490;y0=360;w=390;h=280
  svg.append(f'<text x="{x0}" y="30" font-size="18">{title}</text><path d="M{x0},{y0-h} V{y0} H{x0+w}" stroke="black" fill="none"/>')
  for tick in [0,.25,.5,.75,1]:svg.append(f'<text x="{x0-40}" y="{y0-h*tick+5}" font-size="12">{tick}</text><path d="M{x0},{y0-h*tick} h{w}" stroke="#ddd"/>')
  for j,k in enumerate(ksplot):svg.append(f'<text x="{x0+j*w/(len(ksplot)-1)-9}" y="385" font-size="12">{k}</text>')
  for j,model in enumerate(['M0','M1','M1U_diagnostic']):
   row=next(r for r in summary if r['trait']==t and r['model']==model and r['route']=='Fusion');color=['#2368a0','#d04b30','#32965e'][j];pts=' '.join(f'{x0+i*w/(len(ksplot)-1)},{y0-h*row[k+"_mean"]}' for i,k in enumerate(which));svg.append(f'<polyline points="{pts}" stroke="{color}" stroke-width="2.5" fill="none"/><text x="{x0+j*130}" y="420" fill="{color}" font-size="12">{model}</text>')
 svg.append('</svg>');(O/f'figures/{t}_Recall_K.svg').write_text(''.join(svg),encoding='utf-8')
# Full-seed exploratory scores are separate and carry explicit known-seed markers.
for t in ['kernel','TBN']:
 for model in ['M0','M1','M1U_diagnostic']:
  raw=[r['original_gene_id'] for r in b['registry'] if r['trait']==t];oldgs=sorted(r['gene_id_v5'] for r in b['registry'] if r['trait']==t and r['strict_v5_mapping']=='YES');gs=oldgs if model=='M0' else pool[t] if model=='M1' else sorted(set(oldgs)|set(pool[t]));seed4=raw if model=='M0' else [rev[g] for g in pool[t]] if model=='M1' else sorted(set(raw)|{rev[g] for g in pool[t]});e,profile=es['enrichment'](gs);s=gos(gs);rag=a2scores(static[t],e,s,np.ones(44303,bool))[cgo]
  if t=='kernel':nv=net(seed4)[cnode]
  else:
   dd=dijkstra(A,directed=False,indices=[ni[g] for g in seed4],unweighted=True,limit=2);nv=((dd==1).sum(axis=0)+.01*(dd==2).sum(axis=0))[cnode]
  fs=rrf(rag,nv);rank=avg(fs);order=np.lexsort((np.array(cv),-fs));cw(O/f'rankings/{t}_{model}_full_seed_exploratory.csv',[dict(gene_id_v5=cv[i],gene_id_v4=rev[cv[i]],A2_score=float(rag[i]),INM_score=float(nv[i]),fusion_score=float(fs[i]),rank_tied=float(rank[i]),known_seed=cv[i] in gs,scope='ALL_SEED_EXPLORATION_NEVER_VALIDATION') for i in order])
for p in S.joinpath('literature_increment').glob('*'):
 if p.is_file():shutil.copyfile(p,O/'literature_increment'/p.name)
js(O/'literature_increment/new_primary_review_receipts.json',[dict(doi='10.1002/tpg2.70210',genes=['ZmTOP6A','ZmBT1'],read_scope='publisher full text Results/allelic tests, explicit v5 IDs',url='https://acsess.onlinelibrary.wiley.com/doi/10.1002/tpg2.70210'),dict(doi='10.1038/s41477-026-02238-3',gene='ZmMYB127',read_scope='official indexed primary article Methods/Results and figures; direct link challenge retained',url='https://www.nature.com/articles/s41477-026-02238-3')])
with zipfile.ZipFile(O/'literature_increment_package.zip','x',zipfile.ZIP_DEFLATED) as z:
 for p in (O/'literature_increment').iterdir():z.write(p,p.name)
check=dict(status='PASS',baseline_rounds_verified=len(baselinechecks),all_input_hashes_unchanged=all(sha(Path(r['path']))==r['sha256'] for r in frozen),same_candidates_per_fold=True,no_test_seed_in_any_group=True,blocked_values_not_zero=True,no_weighted_hypergeom=True,notes='200 correlated development folds; current target knowledge leakage persists')
assert check['all_input_hashes_unchanged'];js(O/'audit/validation.json',check);shutil.copyfile(__file__,O/'code/run_evidence_optimization.py')
js(O/'config/pools.json',pool)
report=['# 籽粒/TBN证据优化实验','基于当前注释的开发性条件留出，不是独立未知功能预测。','历史200轮基线数值核对通过，M0/M1/M1U共用每轮候选和映射后测试分母。额外训练种子从所有组候选中共同排除；原始17/11和未映射ID另列。','M1只纳入原始实验来源可核查且严格映射的当前可靠池；它同时改变标签质量和种子数量，不能单独归因新增。M1U是保持历史训练标签、只增加新合格种子的诊断。','M2/M3/M4暂停：334/226弱候选缺原始阈值/LD/表型兼容证据；现有B1端点不兼容或全文未核实。没有合格独立B层，不能比较弱证据/证据赋权/分层归一化，NA不得解读为0或无效。','GO-E沿用未加权超几何/BH，未把加权计数代入超几何。可执行组等权，固定50:50 RRF及真实同分未调参。','未重复扫描全库或重新编码Embedding。新核实BT1为同一原始研究的独立等位验证基因；新增原文索引与增量元数据单独压缩，正式库不变。',f'可靠池: {pool}']
for t in ['kernel','TBN']:
 report.append('\n## '+t+' Fusion')
 for model in ['M0','M1','M1U_diagnostic']:
  r=next(x for x in summary if x['trait']==t and x['model']==model and x['route']=='Fusion');report.append(model+': '+', '.join(f'{k}={r[k+"_mean"]:.6f}' for k in keys)+f'; Top50独立阳性={r["Top50_unique_unambiguous"]}')
 report.append('不按本轮结果选择最优权重；是否保留M1需结合M1U区分标签清理与新增种子效应。新种子来源可能已在当前GO/向量中，原始历史标签仍大量待核实。')
(O/'comprehensive_report_zh.md').write_text('\n\n'.join(report),encoding='utf-8');js(O/'task_status.json',dict(status='COMPLETED_ELIGIBLE_GROUPS',models_completed=['M0','M1','M1U_diagnostic'],models_blocked=['M2','M3','M4'],source_qualified_pool_sizes={t:len(gs) for t,gs in pool.items()}));print('ALL_ELIGIBLE_COMPLETE',O,flush=True)
