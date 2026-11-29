import os,sys,ast,csv,json,pickle,time,shutil,gzip
from pathlib import Path
from collections import defaultdict
os.environ['OPENBLAS_NUM_THREADS']='4';os.environ['OMP_NUM_THREADS']='4';sys.dont_write_bytecode=True
import numpy as np,pandas as pd
from scipy import sparse
from scipy.stats import rankdata
from scipy.special import gammaln
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';S=M/'kernel_TBN_evidence_weighted_optimization_v1';O=S/'ranking_optimization_v1';OLD=S/'execution_20261127_v1';G=M/'GO_functional_ranking_full_v1';K=M/'kernel_development_INM_v1/candidate_ranking_20261125_v1'
def rd(p):return list(csv.DictReader(Path(p).open(encoding='utf-8-sig',newline='')))
def cw(p,rs):
 rs=list(rs);keys=list(dict.fromkeys(k for r in rs for k in r))
 with Path(p).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rs)
def js(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str),encoding='utf-8')
def extract(p,names,ns):
 fun=[n for n in ast.parse(p.read_text(encoding='utf-8-sig')).body if isinstance(n,ast.FunctionDef) and n.name in names];assert len(fun)==len(names);exec(compile(ast.Module(body=fun,type_ignores=[]),str(p),'exec'),ns)
assert not (O/'results/method_comparison.csv').exists(),'Do not repeat completed evaluations'
protocol=json.loads((O/'config/predeclared_protocol.json').read_text());assert json.loads((O/'audit/preparation_status.json').read_text())['state']=='COMPLETE';assert all(x['status']=='COMPLETE' for x in json.loads((O/'audit/network_complete.json').read_text())['status'])
ns={'np':np,'rankdata':rankdata};extract(G/'code/common.py',{'avg_rank','rr','metrics'},ns);avg=ns['avg_rank'];rr=ns['rr'];metrics=ns['metrics'];b=pickle.load((G/'cache/base.pkl').open('rb'));b['targetflags']={t:np.asarray(v,dtype=bool) for t,v in b['targetflags'].items()};genes=b['genes'];idx={g:i for i,g in enumerate(genes)};assert genes==[r['gene_id_v5'] for r in rd(O/'cache/gene_id_order.csv')];meta=pickle.load((G/'cache/BP_metadata.pkl').open('rb'))
identity=rd(M/'GO_A2_INM_fusion_validation_v1/audit/strict_common_identity.csv');cv=sorted(r['gene_id_v5'] for r in identity);rev={r['gene_id_v5']:r['gene_id_original'] for r in identity};cg=np.array([idx[g] for g in cv]);nodes=(K/'cache/node_order.txt').read_text().splitlines();ni={g:i for i,g in enumerate(nodes)};cn=np.array([ni[rev[g]] for g in cv]);A=sparse.load_npz(K/'cache/full_binary_undirected_no_selfloops.npz');degree=np.load(O/'cache/network_degree.npy');pi=degree/degree.sum();cdegree=degree[cn];pool=json.loads((OLD/'config/pools.json').read_text());folds=json.loads((G/'config/fixed_splits_with_mapping.json').read_text());static={};pprs={}
for t in ['kernel','TBN']:
 rs={r['gene_id_v5']:r for r in rd(G/('rag_a2_'+t.lower()+'_all44303.csv'))};static[t]={'A0':np.array([float(rs[g]['A0_score']) for g in genes]),'Mechanism_Embedding':np.load(O/f'cache/{t}_mechanism_cosine.npy'),'BM25_Card':np.load(O/f'cache/{t}_BM25_card.npy')};pprs[t]=np.load(O/f'cache/{t}_M1U_PPR_all_nodes_100rounds.npy',mmap_mode='r')
def rrf(a,n):return .5/(60+avg(a))+.5/(60+avg(n))
def maxf(a,n):return np.maximum(.5/(60+avg(a)),.5/(60+avg(n)))
def signal_fusion(a,z):return .5/(60+avg(a))+.5*rr(z)
def recover_go(cached_a2,raw_a0,mask,global_indices):
 ar=np.full(len(genes),np.nan);ar[mask]=avg(raw_a0[mask]);a0term=.5/(60+ar[global_indices]);contrib=cached_a2-a0term;active=contrib>1e-15;rank=np.zeros(len(cached_a2));rank[active]=.5/contrib[active]-60;rounded=np.round(rank*2)/2
 assert np.max(np.abs(rank[active]-rounded[active]),initial=0)<1e-6;assert (rounded[active]>=1).all() and (rounded[active]<=mask.sum()).all();go=np.zeros(len(rank));go[active]=1/(60+rounded[active]);assert np.allclose(a0term+.5*go,cached_a2,rtol=1e-12,atol=1e-15)
 return go
pairs=protocol['fusion']['pairs']
def build(t,ci,old0a,old0n,olda,oldn,go,ppr):
 z={'A0':static[t]['A0'][cg[ci]],'M0_A2':old0a,'M1U_A2':olda,'M0_INM':old0n,'M1U_INM':oldn,'M0_Fusion_RRF':rrf(old0a,old0n),'M1U_PPR':ppr,'M1U_DCPPR':np.divide(ppr,pi[cn[ci]],out=np.zeros(len(ci)),where=pi[cn[ci]]>0),'Degree':cdegree[ci],'Mechanism_Embedding':static[t]['Mechanism_Embedding'][cg[ci]],'BM25_Card':static[t]['BM25_Card'][cg[ci]]}
 z['Hybrid_Retrieval']=signal_fusion(z['Mechanism_Embedding'],z['BM25_Card']);z['Hybrid_GO']=signal_fusion(z['Hybrid_Retrieval'],go)
 for a,n in pairs:z[a+'__'+n+'__RRF']=rrf(z[a],z[n]);z[a+'__'+n+'__MAX']=maxf(z[a],z[n])
 return z
keys=['R20','R50','R100','R500','R1000','R1pct','R5pct','R10pct','R20pct'];H=np.r_[0,np.cumsum(1/np.arange(1,50001,dtype=float))]
def first_mrr(mt):
 lo=mt['rank_min'];hi=mt['rank_max'];low=int(lo.min());members=lo==low;m=int(hi[members][0]-low+1);q=int(members.sum());j=np.arange(1,m-q+2,dtype=float);lp=gammaln(m-j+1)-gammaln(q)-gammaln(m-j-q+2)-gammaln(m+1)+gammaln(q+1)+gammaln(m-q+1);return float(np.sum(np.exp(lp)/(low+j-1)))
allmetrics=[];allpos=[];bias=[];baselinechecks=[];goaudit=[];oldmetrics={(r['trait'],int(r['repeat']),r['model'],r['route']):r for r in rd(OLD/'results/per_round_metrics.csv')};start=time.time()
for f in folds:
 t=f['trait'];rep=f['repeat'];old=np.load(OLD/f'rankings/{t}_{rep:03d}_complete_common_scores.npz');ci=old['candidate_common_indices'];candidate=[cv[i] for i in ci];local={g:i for i,g in enumerate(candidate)};test=f['test_v5'];ti=[local[g] for g in test];q=[g for g in pool[t] if g not in test and rev[g] not in f['test_original_ids']];refs=set(f['train_v5'])|set(q);refs4=set(f['train_original_ids'])|{rev[g] for g in q};assert not refs&set(test) and not refs4&set(f['test_original_ids']);assert not refs&set(candidate)
 mask=np.ones(len(genes),bool);mask[[idx[g] for g in refs]]=False;go=recover_go(old['M1U_diagnostic_A2'],static[t]['A0'],mask,cg[ci]);pp=pprs[t][cn[ci],rep-1];out=O/f'cache/{t}_{rep:03d}_all_method_scores.npz'
 if out.exists():saved=dict(np.load(out));assert np.array_equal(saved.pop('candidate_common_indices'),ci);z=saved
 else:
  z=build(t,ci,old['M0_A2'],old['M0_INM'],old['M1U_diagnostic_A2'],old['M1U_diagnostic_INM'],go,pp);assert np.array_equal(z['M0_Fusion_RRF'],old['M0_Fusion']);assert np.array_equal(z['M1U_A2__M1U_INM__RRF'],old['M1U_diagnostic_Fusion']);np.savez_compressed(out,candidate_common_indices=ci,**z)
 goaudit.append(dict(trait=t,repeat=rep,component_restored_from_cached_A2=True,positive_GO_component_candidates=int((go>0).sum()),missing_or_zero_GO_component_candidates=int((go==0).sum()),candidate_count=len(ci),all_mapped_tests_present=True,all_training_references_excluded=True))
 ks=[20,50,100,500,1000]+[int(np.ceil(len(ci)*p)) for p in [.01,.05,.1,.2]];degrank=rankdata(cdegree[ci]);dr=degrank-degrank.mean();drnorm=np.linalg.norm(dr);high=cdegree[ci]>=np.quantile(cdegree[ci],.75);connections=np.asarray(A[[ni[rev[g]] for g in test]][:,[ni[g] for g in sorted(refs4)]].sum(axis=1)).ravel()
 for method,v in z.items():
  assert v.shape==(len(ci),) and np.isfinite(v).all();mt=metrics(v,ti,ks);r=dict(trait=t,repeat=rep,method=method,candidate_count=len(ci),mapped_test_denominator=len(test),original_test_denominator=f['original_test_denominator'],unmapped_test='|'.join(f['unmapped_test_original']) or 'NA',network_reference_count=len(refs4),reference_v5_count=len(refs),AP=float(mt['AP']),MRR_legacy_mean_positive=float(np.mean((H[mt['rank_max']]-H[mt['rank_min']-1])/(mt['rank_max']-mt['rank_min']+1))),MRR_first_relevant=first_mrr(mt),scope='conditional_development_known_positive_recovery')
  for j,key in enumerate(keys):r[key]=float(mt['recalls'][j]);r['EF_'+key]=float(mt['recalls'][j]*len(ci)/min(ks[j],len(ci)))
  allmetrics.append(r)
  for j,g in enumerate(test):
   record=dict(trait=t,repeat=rep,method=method,gene_id_v5=g,gene_id_v4=rev[g],rank_min=int(mt['rank_min'][j]),rank_max=int(mt['rank_max'][j]),rank_mid=float(mt['rank_mid'][j]),score=float(v[ti[j]]),direct_target_GO=bool(b['targetflags'][t][idx[g]]),BP_available=bool(meta['present'][idx[g]]),network_degree=float(degree[ni[rev[g]]]),direct_train_seed_connections=int(connections[j]))
   for j2,key in enumerate(keys):record['expected_hit_'+key]=float(mt['hit_probs'][j2,j])
   allpos.append(record)
  # Bias uses expected Top50 membership at boundary ties, not ID-order displays.
  vr=rankdata(v);vr-=vr.mean();vn=np.linalg.norm(vr);rho=float(np.dot(vr,dr)/(vn*drnorm)) if vn>0 and drnorm>0 else 'NA';th=np.partition(v,len(v)-50)[len(v)-50];inc=(v>th).astype(float);eq=v==th;inc[eq]=(50-inc.sum())/eq.sum();bias.append(dict(trait=t,repeat=rep,method=method,score_log_degree_rank_Spearman=rho,background_mean_degree=float(cdegree[ci].mean()),expected_Top50_mean_degree=float(np.dot(inc,cdegree[ci])/50),background_high_degree_fraction=float(high.mean()),expected_Top50_high_degree_fraction=float(np.dot(inc,high)/50),background_BP_fraction=float(np.mean(meta['present'][cg[ci]])),expected_Top50_BP_fraction=float(np.dot(inc,meta['present'][cg[ci]])/50),expected_Top50_direct_target_GO_fraction=float(np.dot(inc,b['targetflags'][t][cg[ci]])/50)))
  basemap={'M0_A2':('M0','A2'),'M0_INM':('M0','INM'),'M0_Fusion_RRF':('M0','Fusion'),'M1U_A2':('M1U_diagnostic','A2'),'M1U_INM':('M1U_diagnostic','INM'),'M1U_A2__M1U_INM__RRF':('M1U_diagnostic','Fusion')}
  if method in basemap:
   model,route=basemap[method];previous=oldmetrics[t,rep,model,route];err=max(abs(r[k]-float(previous[k])) for k in keys+['AP']);assert err<1e-12;baselinechecks.append(dict(trait=t,repeat=rep,method=method,max_metric_error=err,status='PASS',source='SAVED_SCORES_NO_MODEL_RERUN'))
 if rep%10==0:print('EVALUATED',t,rep,'methods',len(z),'seconds',round(time.time()-start),flush=True)
cw(O/'results/per_round_metrics.csv',allmetrics);cw(O/'results/positive_per_round.csv',allpos);cw(O/'results/network_bias_per_round.csv',bias);cw(O/'audit/baseline_metric_reuse_checks.csv',baselinechecks);cw(O/'audit/GO_component_recovery.csv',goaudit)
df=pd.DataFrame(allmetrics);pf=pd.DataFrame(allpos);bf=pd.DataFrame(bias);metriccols=keys+['EF_'+k for k in keys]+['AP','MRR_legacy_mean_positive','MRR_first_relevant'];summary=[]
for (trait,method),sub in df.groupby(['trait','method'],sort=False):
 ps=pf[(pf.trait==trait)&(pf.method==method)];r=dict(trait=trait,method=method,rounds=len(sub),candidate_min=int(sub.candidate_count.min()),candidate_max=int(sub.candidate_count.max()),mapped_denominator_min=int(sub.mapped_test_denominator.min()),mapped_denominator_max=int(sub.mapped_test_denominator.max()),Top50_unique_unambiguous=int(ps.loc[ps.rank_max<=50,'gene_id_v5'].nunique()),Top50_unique_possible=int(ps.loc[ps.rank_min<=50,'gene_id_v5'].nunique()))
 for key in metriccols:r[key+'_mean']=float(sub[key].mean());r[key+'_SD']=float(sub[key].std(ddof=1))
 summary.append(r)
cw(O/'results/method_comparison.csv',summary)
pc=[('M1U_PPR','M1U_INM'),('M1U_DCPPR','M1U_PPR'),('M1U_DCPPR','M1U_INM'),('Mechanism_Embedding','A0'),('BM25_Card','Mechanism_Embedding'),('Hybrid_Retrieval','Mechanism_Embedding'),('Hybrid_GO','M1U_A2')]
for a,n in pairs:
 rrname=a+'__'+n+'__RRF';mm=a+'__'+n+'__MAX';pc.extend([(mm,rrname),(rrname,a),(mm,a),(rrname,n),(mm,n)])
paired=[];pairfull=[]
for trait in ['kernel','TBN']:
 for method,control in pc:
  aa=df[(df.trait==trait)&(df.method==method)].set_index('repeat');bb=df[(df.trait==trait)&(df.method==control)].set_index('repeat');assert np.array_equal(aa.index,bb.index)
  for key in metriccols:
   d=(aa[key]-bb[key]).to_numpy();wins=int((d>1e-12).sum());loss=int((d< -1e-12).sum());paired.append(dict(trait=trait,method=method,control=control,metric=key,mean_delta=float(d.mean()),SD_delta=float(d.std(ddof=1)),minimum=float(d.min()),Q25=float(np.quantile(d,.25)),median=float(np.median(d)),Q75=float(np.quantile(d,.75)),maximum=float(d.max()),wins=wins,ties=100-wins-loss,losses=loss))
   for rep,v in zip(aa.index,d):pairfull.append(dict(trait=trait,repeat=int(rep),method=method,control=control,metric=key,delta=float(v)))
cw(O/'results/paired_changes_summary.csv',paired);cw(O/'results/paired_changes_per_round.csv',pairfull)
freq=[];strata=[];changes=[]
for (trait,method,gene),sub in pf.groupby(['trait','method','gene_id_v5'],sort=False):
 r=dict(trait=trait,method=method,gene_id_v5=gene,test_appearances=len(sub),direct_target_GO=bool(sub.direct_target_GO.iloc[0]),BP_available=bool(sub.BP_available.iloc[0]),network_degree=float(sub.network_degree.iloc[0]),mean_rank=float(sub.rank_mid.mean()),median_rank=float(sub.rank_mid.median()),rank_min=float(sub.rank_min.min()),rank_max=float(sub.rank_max.max()),Top50_unambiguous_rounds=int((sub.rank_max<=50).sum()),no_direct_training_connections_rounds=int((sub.direct_train_seed_connections==0).sum()))
 for key in keys:r[key+'_expected_hits']=float(sub['expected_hit_'+key].sum())
 freq.append(r)
cw(O/'results/distinct_positive_hit_frequencies.csv',freq)
for (trait,method),sub in pf.groupby(['trait','method'],sort=False):
 for label,mask in [('DIRECT_TARGET_GO',sub.direct_target_GO),('NO_DIRECT_TARGET_GO_FOUND',~sub.direct_target_GO),('BP_PRESENT',sub.BP_available),('BP_MISSING',~sub.BP_available),('ZERO_DIRECT_TRAIN_CONNECTIONS',sub.direct_train_seed_connections==0)]:
  part=sub[mask];r=dict(trait=trait,method=method,stratum=label,test_appearances=len(part),distinct_genes=int(part.gene_id_v5.nunique()),interpretation='pooled test appearances; no-target-GO-found does not prove absence of leakage')
  for key in keys:r[key]=float(part['expected_hit_'+key].mean()) if len(part) else 'NA'
  strata.append(r)
cw(O/'results/GO_and_connection_strata.csv',strata)
for trait in ['kernel','TBN']:
 ref=pf[(pf.trait==trait)&(pf.method=='M1U_A2__M1U_INM__RRF')][['repeat','gene_id_v5','rank_mid']].rename(columns={'rank_mid':'baseline_rank_mid'});ss=pf[pf.trait==trait].merge(ref,on=['repeat','gene_id_v5'],validate='many_to_one');ss['rank_gain_vs_original_M1U_fusion']=ss.baseline_rank_mid-ss.rank_mid;changes.extend(ss.to_dict('records'))
cw(O/'results/positive_rank_changes.csv',changes)
bsummary=[]
for (trait,method),sub in bf.groupby(['trait','method'],sort=False):
 r=dict(trait=trait,method=method)
 for col in bf.columns:
  if col not in ['trait','repeat','method']:r[col+'_mean']=float(pd.to_numeric(sub[col],errors='coerce').mean())
 bsummary.append(r)
cw(O/'results/network_bias_summary.csv',bsummary)
# Candidate exploration, separate from leave-out metrics. Every method retains its own complete ranking.
fullcounts=[]
for t in ['kernel','TBN']:
 oldfull={model:{r['gene_id_v5']:r for r in rd(OLD/f'rankings/{t}_{model}_full_seed_exploratory.csv')} for model in ['M0','M1U_diagnostic']};allrefs={r['gene_id_v5'] for r in b['registry'] if r['trait']==t and r['strict_v5_mapping']=='YES'}|set(pool[t]);ci=np.array([i for i,g in enumerate(cv) if g not in allrefs]);get=lambda model,col:np.array([float(oldfull[model][cv[i]][col]) for i in ci]);olda=get('M1U_diagnostic','A2_score');oldn=get('M1U_diagnostic','INM_score');go=recover_go(olda,static[t]['A0'],np.ones(len(genes),bool),cg[ci]);fullp=np.load(O/f'cache/{t}_M1U_PPR_all_seed.npy')[cn[ci]];z=build(t,ci,get('M0','A2_score'),get('M0','INM_score'),olda,oldn,go,fullp)
 directory=O/f'rankings/{t}_full_seed';directory.mkdir(exist_ok=True);wide={'gene_id_v5':[cv[i] for i in ci],'gene_id_v4':[rev[cv[i]] for i in ci],'network_degree':cdegree[ci],'BP_available':meta['present'][cg[ci]],'direct_target_GO':b['targetflags'][t][cg[ci]]}
 for method,v in z.items():
  rank=avg(v);wide[method+'_score']=v;wide[method+'_rank_tied']=rank;order=np.lexsort((np.array(cv)[ci],-v));fn=directory/(method+'.csv.gz')
  with gzip.open(fn,'wt',encoding='utf-8',newline='') as f:
   w=csv.writer(f);w.writerow(['gene_id_v5','gene_id_v4','association_score','rank_tied','display_order_only','scope'])
   for j,i in enumerate(order):w.writerow([cv[ci[i]],rev[cv[ci[i]]],format(float(v[i]),'.17g'),format(float(rank[i]),'.17g'),j+1,'ALL_SEED_EXPLORATION_NOT_VALIDATION'])
 pd.DataFrame(wide).to_csv(O/f'rankings/{t}_all_method_full_candidate_scores.csv',index=False,float_format='%.17g');fullcounts.append(dict(trait=t,candidates=len(ci),excluded_known_reference=len(allrefs),methods=len(z),scope='ALL_SEED_EXPLORATION_NOT_VALIDATION'))
 # Full-genome static retrieval saved independently of network mapping availability.
 dz={'gene_id_v5':genes}
 for method,v in static[t].items():dz[method+'_score']=v;dz[method+'_rank_tied']=avg(v)
 v=signal_fusion(static[t]['Mechanism_Embedding'],static[t]['BM25_Card']);dz['Hybrid_Retrieval_score']=v;dz['Hybrid_Retrieval_rank_tied']=avg(v);pd.DataFrame(dz).to_csv(O/f'rankings/{t}_static_retrieval_all44303.csv',index=False,float_format='%.17g')
cw(O/'audit/full_candidate_counts.csv',fullcounts);shutil.copyfile(__file__,O/'code/ranking_opt_evaluate.py');js(O/'task_status.json',dict(status='CALCULATIONS_COMPLETE_AWAIT_INDEPENDENT_CHECK',traits=['kernel','TBN'],methods_per_trait=25,rounds_per_trait=100,historical_models_rescored=False,full_gene_embeddings_rebuilt=False));print('EVALUATION_COMPLETE',len(allmetrics),flush=True)
