import os
os.environ['OPENBLAS_NUM_THREADS']='4';os.environ['OMP_NUM_THREADS']='4'
from common import *
from scipy.stats import hypergeom
from collections import defaultdict
import time
base=load(O/'cache/base.pkl');genes=base['genes'];gidx={g:i for i,g in enumerate(genes)};refs=base['refids'];refcol={g:j for j,g in enumerate(refs)};meta=load(O/'cache/BP_metadata.pkl');Pbp=sparse.load_npz(O/'cache/BP_propagated.npz');elig=np.flatnonzero(meta['eligible']);Pe=Pbp[:,elig].tocsr();freq=meta['freq'][elig];degree=np.asarray(Pe.sum(axis=1)).ravel();IC=meta['IC'][elig];S=np.load(O/'cache/BP_gene_to_reference_BMA.npy',mmap_mode='r');branch_caches={b:np.load(O/f'cache/{b}_gene_to_reference_BMA.npy',mmap_mode='r') for b in BRANCHES};branch_meta={b:load(O/f'cache/{b}_metadata.pkl') for b in BRANCHES};folds=json.loads((O/'config/fixed_splits_with_mapping.json').read_text());ks=[20,50,100,500,1000];methods=['A0','A1','GO-E','GO-S','GO-Function','A2','A1_GO_diagnostic']
def bh(p):
 n=len(p);order=np.argsort(p);q=np.empty(n);q[order]=np.minimum(1,np.minimum.accumulate((p[order]*n/np.arange(1,n+1))[::-1])[::-1]);return q
assert np.allclose(bh(np.array([.01,.04,.03,.2])),[.04,.053333333333,.053333333333,.2])
assert np.isclose(hypergeom.sf(1,10,3,4),sum(math.comb(3,k)*math.comb(7,4-k)/math.comb(10,4) for k in range(2,4)))
def enrichment(train):
 idx=np.array([gidx[g] for g in train],dtype=int);usable=idx[meta['present'][idx]];n=len(usable);support=np.asarray(Pe[usable].sum(axis=0)).ravel();p=hypergeom.sf(support-1,meta['N_background'],freq,n) if n else np.ones(len(elig));q=bh(p);selected=(q<=.05)&(support>=2);w=np.where(selected,-np.log10(np.maximum(q,1e-300))*IC,0.);norm=np.linalg.norm(w)
 score=np.asarray(Pe@w).ravel()/np.sqrt(np.maximum(degree,1))/norm if norm>0 else np.zeros(len(genes));assert np.isfinite(score).all() and score.min()>=-1e-12 and score.max()<=1+1e-9
 return score,{'n_train_BP':n,'selected_terms':int(selected.sum()),'minimum_q':float(q.min()),'selected_indices':elig[selected].tolist(),'support':support,'p':p,'q':q,'weights':w,'selected_local':np.flatnonzero(selected)}
def semantic(train,branch='BP'):
 cols=[refcol[g] for g in train if branch_meta[branch]['present'][gidx[g]]]
 return np.asarray(branch_caches[branch][:,cols].mean(axis=1),dtype=float) if cols else np.zeros(len(genes))
def scores_for_candidates(a0,a1,e,s):
 fn=.5*rr(e)+.5*rr(s)
 return {'A0':a0,'A1':a1,'GO-E':e,'GO-S':s,'GO-Function':fn,'A2':.5/(60+avg_rank(a0))+.5*rr(fn),'A1_GO_diagnostic':.5/(60+avg_rank(a1))+.5*rr(fn)}
a_rank={}
for trait,path in [('kernel',P/'experiments/rag_gene_ranking_v1/rag_gene_ranking_v2/results/A0_A1_all44303.csv'),('TBN',M/'tassel_branch_number_RAG_v1/results/TBN_RAG_A0_A1_all44303.csv')]:
 rows={r['gene_id_v5']:r for r in rd(path)};a_rank[trait]=(np.array([float(rows[g]['A0_score' if trait=='kernel' else 'card_similarity']) for g in genes]),np.array([float(rows[g]['A1_score']) for g in genes]))
# Record inherited split provenance, not a newly generated seed.
kmeta=json.loads((M/'kernel_development_INM_v1/candidate_ranking_20261125_v1/kernel_prediction_metadata.json').read_text(encoding='utf-8-sig'));tmeta=json.loads((M/'tassel_branch_number_INM_v1/config/predeclared_network_LR_protocol.json').read_text())
js(O/'config/split_provenance.json',{'new_splits_generated':False,'assertion_rng_seed_only':20261126,'kernel_original_metadata':kmeta,'TBN_original_split_seed':tmeta['seed'],'fold_files_SHA256_in_input_manifest':True})
allmetrics=[];allpositive=[];allstrata=[];enrich_audit=[];supp=[]
start=time.time()
for number,f in enumerate(folds,1):
 trait=f['trait'];repeat=f['repeat'];checkpoint=O/f'evaluation/{trait}_{repeat:03d}_checkpoint.json'
 if checkpoint.exists():
  saved=json.loads(checkpoint.read_text());allmetrics+=saved['metrics'];allpositive+=saved['positive'];allstrata+=saved['strata'];enrich_audit.append(saved['enrichment']);supp+=saved['supplement'];continue
 train=f['train_v5'];test=f['test_v5'];tridx=np.array([gidx[g] for g in train]);mask=np.ones(len(genes),bool);mask[tridx]=False;cand=np.flatnonzero(mask);inverse=np.full(len(genes),-1);inverse[cand]=np.arange(len(cand));testglobal=np.array([gidx[g] for g in test]);testlocal=inverse[testglobal];assert (testlocal>=0).all() and len(cand)==f['candidate_count'];assert set(train).isdisjoint(test)
 e,ep=enrichment(train);s=semantic(train);a0,a1=a_rank[trait];z=scores_for_candidates(a0[cand],a1[cand],e[cand],s[cand]);target=np.asarray(base['targetflags'][trait])[testglobal];hasgo=meta['present'][testglobal]
 fm=[];fp=[];fs=[];sp=[]
 for method,vals in z.items():
  met=metrics(vals,testlocal,ks);entry={'trait':trait,'repeat':repeat,'method':method,'candidate_count':len(cand),'original_train_positive':len(f['train_original_ids']),'mapped_train_positive':len(train),'train_BP_annotated':ep['n_train_BP'],'original_test_denominator':f['original_test_denominator'],'mapped_test_denominator':len(test),'unmapped_test_count':len(f['unmapped_test_original']),'unmapped_test_original_ids':';'.join(f['unmapped_test_original']) or 'NA','test_without_BP_GO':int((~hasgo).sum()),'GO_E_selected_terms':ep['selected_terms'],'AP':met['AP'],'AP_threshold_grouped':met['AP_threshold_grouped'],'AP_original_coverage_lower_bound':met['AP']*len(test)/f['original_test_denominator'],'metric_scope':'current_annotation_conditional_heldout_known_gene_recovery'}
  for j,k in enumerate(ks):entry['Recall@'+str(k)]=float(met['recalls'][j]);entry['Expected_hits@'+str(k)]=float(met['expected_hits'][j]);entry['Recall_original_coverage_lower_bound@'+str(k)]=float(met['expected_hits'][j]/f['original_test_denominator'])
  fm.append(entry);ordr=np.argsort(-vals,kind='stable');display=np.empty(len(cand),int);display[ordr]=np.arange(1,len(cand)+1)
  for j,g in enumerate(test):
   v4=next(r['original_gene_id'] for r in base['registry'] if r['trait']==trait and r['gene_id_v5']==g)
   rec={'trait':trait,'repeat':repeat,'method':method,'original_gene_id':v4,'gene_id_v5':g,'mapping_status':'STRICT_V5','direct_target_GO':bool(target[j]),'BP_GO_available':bool(hasgo[j]),'score':float(vals[testlocal[j]]),'rank_min':int(met['rank_min'][j]),'rank_max':int(met['rank_max'][j]),'rank_mid':float(met['rank_mid'][j]),'display_rank':int(display[testlocal[j]])}
   for k,h in zip(ks,met['hit_probs'][:,j]):rec['expected_hit@'+str(k)]=float(h)
   rec['Top50_unambiguous']=int(met['rank_max'][j]<=50);rec['Top50_possible']=int(met['rank_min'][j]<=50);rec['Top50_display']=int(display[testlocal[j]]<=50);fp.append(rec)
  for v4 in f['unmapped_test_original']:
   rec={'trait':trait,'repeat':repeat,'method':method,'original_gene_id':v4,'gene_id_v5':'NA','mapping_status':'UNMAPPED_NOT_SCORED','direct_target_GO':'NA','BP_GO_available':'NA','score':'NA','rank_min':'NA','rank_max':'NA','rank_mid':'NA','display_rank':'NA'}
   for k in ks:rec['expected_hit@'+str(k)]='NA'
   rec.update({'Top50_unambiguous':'NA','Top50_possible':'NA','Top50_display':'NA'});fp.append(rec)
  groups={'DIRECT_TARGET_GO':target,'NO_DIRECT_TARGET_GO':~target,'NO_BP_GO':~hasgo,'NON_DIRECT_WITH_BP_GO':(~target)&hasgo}
  for gn,gm in groups.items():
   n=int(gm.sum());row={'trait':trait,'repeat':repeat,'method':method,'stratum':gn,'test_denominator':n}
   for j,k in enumerate(ks):row['Recall@'+str(k)]=float(met['hit_probs'][j,gm].sum()/n) if n else 'NA'
   fs.append(row)
 for branch in ['MF','CC']:
  ss=semantic(train,branch)[cand];mt=metrics(ss,testlocal,ks);row={'trait':trait,'repeat':repeat,'branch':branch,'mapped_test_denominator':len(test),'AP':mt['AP']}
  for j,k in enumerate(ks):row['Recall@'+str(k)]=float(mt['recalls'][j])
  sp.append(row)
 # Every gene has a per-round output. Only training positive rows are excluded from evaluation.
 erankall=avg_rank(e);srankall=avg_rank(s);erankeval=np.full(len(genes),np.nan);srankeval=erankeval.copy();erankeval[cand]=avg_rank(z['GO-E']);srankeval[cand]=avg_rank(z['GO-S']);extra={m:np.full(len(genes),np.nan) for m in ['GO-Function','A2','A1_GO_diagnostic']}
 for method in extra:extra[method][cand]=z[method]
 path=O/f'per_round/{trait}_{repeat:03d}_all44303.csv.gz'
 with gzip.open(path,'wt',encoding='utf-8',newline='',compresslevel=1) as h:
  w=csv.writer(h);w.writerow(['gene_id_v5','training_positive_excluded','BP_GO_missing','GO_E_score_math','GO_E_rank_all_tied','GO_E_rank_eval_tied','GO_S_score_math','GO_S_rank_all_tied','GO_S_rank_eval_tied','GO_Function_score_eval','A2_score_eval','A1_GO_diagnostic_score_eval'])
  for i,g in enumerate(genes):
   vals=[e[i],erankall[i],erankeval[i],s[i],srankall[i],srankeval[i],extra['GO-Function'][i],extra['A2'][i],extra['A1_GO_diagnostic'][i]]
   w.writerow([g,int(not mask[i]),int(not meta['present'][i])]+['NA' if not np.isfinite(v) else format(float(v),'.17g') for v in vals])
 profile=[{'GO_ID':meta['terms'][elig[j]],'GO_name':meta['names'][elig[j]],'train_support':int(ep['support'][j]),'n_train_BP':ep['n_train_BP'],'background_term_genes':int(freq[j]),'N_background':meta['N_background'],'p':float(ep['p'][j]),'q':float(ep['q'][j]),'IC':float(IC[j]),'weight':float(ep['weights'][j])} for j in ep['selected_local']]
 profilepath=O/f'per_round/{trait}_{repeat:03d}_GO_E_profile.json';js(profilepath,profile)
 ea={'trait':trait,'repeat':repeat,'n_original_train':len(f['train_original_ids']),'n_mapped_train':len(train),'n_train_BP':ep['n_train_BP'],'selected_terms':ep['selected_terms'],'minimum_q':ep['minimum_q'],'profile_source':'TRAIN_ONLY','train_IDs_SHA256':hashlib.sha256('\n'.join(sorted(train)).encode()).hexdigest()}
 js(checkpoint,{'metrics':fm,'positive':fp,'strata':fs,'enrichment':ea,'supplement':sp,'score_file':str(path),'score_file_SHA256':sha(path)})
 allmetrics+=fm;allpositive+=fp;allstrata+=fs;enrich_audit.append(ea);supp+=sp
 if repeat%10==0:print('EVALUATED',trait,repeat,'selected_GO_E',ep['selected_terms'],'elapsed_s',round(time.time()-start),flush=True)
cw(O/'recall_per_round.csv',allmetrics);cw(O/'evaluation/positive_per_round.csv',allpositive);cw(O/'evaluation/direct_GO_strata_per_round.csv',allstrata);cw(O/'evaluation/enrichment_profiles_per_round.csv',enrich_audit);cw(O/'evaluation/MF_CC_supplemental_per_round.csv',supp)
summary=[];freqs=[];paired=[];pairsummary=[]
for trait in ['kernel','TBN']:
 for method in methods:
  a=[x for x in allmetrics if x['trait']==trait and x['method']==method];assert len(a)==100
  unique={};rows=[x for x in allpositive if x['trait']==trait and x['method']==method]
  for r in [x for x in base['registry'] if x['trait']==trait]:
   pr=[x for x in rows if x['original_gene_id']==r['original_gene_id']];mapped=[x for x in pr if x['mapping_status']=='STRICT_V5'];rec={'trait':trait,'method':method,'original_gene_id':r['original_gene_id'],'gene_id_v5':r['gene_id_v5'],'original_test_appearances':len(pr),'mapped_test_appearances':len(mapped),'strict_v5_mapping':r['strict_v5_mapping'],'direct_target_GO':bool(base['targetflags'][trait][gidx[r['gene_id_v5']]]) if r['strict_v5_mapping']=='YES' else 'NA','BP_GO_available':bool(meta['present'][gidx[r['gene_id_v5']]]) if r['strict_v5_mapping']=='YES' else 'NA'}
   for k in ks:rec['sum_expected_hits@'+str(k)]=sum(x['expected_hit@'+str(k)] for x in mapped) if mapped else 'NA';rec['frequency_expected@'+str(k)]=rec['sum_expected_hits@'+str(k)]/len(mapped) if mapped else 'NA'
   for flag in ['unambiguous','possible','display']:rec['Top50_'+flag+'_rounds']=sum(x['Top50_'+flag] for x in mapped) if mapped else 'NA'
   freqs.append(rec);unique[r['original_gene_id']]=rec
  sr={'trait':trait,'method':method,'rounds':100,'mapped_test_denominator_min':min(x['mapped_test_denominator'] for x in a),'mapped_test_denominator_max':max(x['mapped_test_denominator'] for x in a),'original_test_denominator':a[0]['original_test_denominator'],'Top50_unique_unambiguous':sum(x['Top50_unambiguous_rounds']!='NA' and x['Top50_unambiguous_rounds']>0 for x in unique.values()),'Top50_unique_display':sum(x['Top50_display_rounds']!='NA' and x['Top50_display_rounds']>0 for x in unique.values()),'Top50_unique_possible':sum(x['Top50_possible_rounds']!='NA' and x['Top50_possible_rounds']>0 for x in unique.values()),'AP_mean':float(np.mean([x['AP'] for x in a])),'AP_SD':float(np.std([x['AP'] for x in a],ddof=1))}
  for k in ks:
   sr['Recall@'+str(k)+'_mean']=float(np.mean([x['Recall@'+str(k)] for x in a]));sr['Recall@'+str(k)+'_SD']=float(np.std([x['Recall@'+str(k)] for x in a],ddof=1));sr['Recall_original_lower_bound@'+str(k)+'_mean']=float(np.mean([x['Recall_original_coverage_lower_bound@'+str(k)] for x in a]))
  summary.append(sr)
  if method in ['A0','A1']:continue
  for baseline in ['A0','A1']:
   for x in a:
    y=next(z for z in allmetrics if z['trait']==trait and z['method']==baseline and z['repeat']==x['repeat']);pr={'trait':trait,'repeat':x['repeat'],'method':method,'baseline':baseline,'AP_difference':x['AP']-y['AP']}
    for k in ks:pr['Recall@'+str(k)+'_difference']=x['Recall@'+str(k)]-y['Recall@'+str(k)]
    paired.append(pr)
   pp=[x for x in paired if x['trait']==trait and x['method']==method and x['baseline']==baseline]
   for metric in ['AP']+['Recall@'+str(k) for k in ks]:
    v=np.array([x[metric+'_difference'] for x in pp]);pairsummary.append({'trait':trait,'method':method,'baseline':baseline,'metric':metric,'paired_difference_mean':float(v.mean()),'paired_difference_SD':float(v.std(ddof=1)),'difference_empirical_Q025':float(np.quantile(v,.025)),'difference_median':float(np.median(v)),'difference_empirical_Q975':float(np.quantile(v,.975)),'rounds_higher':int((v>1e-12).sum()),'rounds_equal':int((abs(v)<=1e-12).sum()),'rounds_lower':int((v< -1e-12).sum()),'inference':'descriptive_shared_positives_no_independent_round_pvalues'})
cw(O/'recall_comparison_100rounds.csv',summary);cw(O/'independent_positive_hits.csv',freqs);cw(O/'evaluation/paired_differences_per_round.csv',paired);cw(O/'evaluation/paired_difference_distribution.csv',pairsummary)
# Expose pure scoring helpers for the final all-seed stage without re-running evaluation.
dump(O/'cache/evaluation_complete.pkl',{'complete_traits':['kernel','TBN'],'summary':summary,'all_fold_count':200,'methods':methods});js(O/'audit/evaluation_completed.json',{'status':'COMPLETE','folds':200,'methods':methods,'all44303_per_fold_outputs':200,'no_weight_changes':True,'no_fusion_with_INM':True})
print('EVALUATION_COMPLETE',len(allmetrics),'rows elapsed_s',round(time.time()-start),flush=True)
