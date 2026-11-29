from common import *
from collections import defaultdict
import time
b=load(O/'cache/base.pkl');v5=b['common_v5'];v4=b['common_v4'];ix={g:i for i,g in enumerate(v5)};goix=b['common_GO_indices'];bp=b['BP_available_common'];gbase=b['GO_base'];orig_to_v5={r['original_gene_id']:r['gene_id_v5'] for r in b['registry'] if r['strict_v5_mapping']=='YES'};N=np.load(O/'cache/kernel_N_all_nodes_100rounds.npy',mmap_mode='r');SD=np.load(O/'cache/TBN_SD_all_nodes_100rounds.npy',mmap_mode='r');static={}
for trait,path in [('kernel',P/'experiments/rag_gene_ranking_v1/rag_gene_ranking_v2/results/A0_A1_all44303.csv'),('TBN',M/'tassel_branch_number_RAG_v1/results/TBN_RAG_A0_A1_all44303.csv')]:
 a={r['gene_id_v5']:r for r in rd(path)};static[trait]=np.array([float(a[g]['A1_score']) for g in v5])
records=[];positives=[];strata=[];identity=[];start=time.time()
for f in b['folds']:
 trait=f['trait'];r=f['repeat'];cp=O/f'evaluation/{trait}_{r:03d}_checkpoint.json'
 if cp.exists():
  saved=json.loads(cp.read_text());records+=saved['metrics'];positives+=saved['positive'];strata+=saved['strata'];identity+=saved['identity'];continue
 trainset=set(f['train_v5']);cand=np.array([i for i,g in enumerate(v5) if g not in trainset]);candidate_v5=[v5[i] for i in cand];local={g:j for j,g in enumerate(candidate_v5)};test=[local[g] for g in f['test_v5']];assert len(test)==f['mapped_test_denominator'] and set(candidate_v5).isdisjoint(trainset)
 a2all=np.full(len(v5),np.nan);eall=a2all.copy();seen=set()
 source=G/f'per_round/{trait}_{r:03d}_all44303.csv.gz'
 with gzip.open(source,'rt',encoding='utf-8',newline='') as h:
  for x in csv.DictReader(h):
   g=x['gene_id_v5']
   if g not in ix:continue
   assert (x['training_positive_excluded']=='1')==(g in trainset)
   if g not in trainset:a2all[ix[g]]=float(x['A2_score_eval']);eall[ix[g]]=float(x['GO_E_score_math']);seen.add(g)
 assert seen==set(candidate_v5) and np.isfinite(a2all[cand]).all() and np.isfinite(eall[cand]).all()
 net=(N[b['common_node_indices'],r-1] if trait=='kernel' else SD[b['common_TBN_indices'],r-1])[cand];a1=static[trait][cand];a2=a2all[cand];e=eall[cand]
 score={'A1':a1,'A2':a2,'GO-E':e,'INM':np.asarray(net),'A1+INM':rrf(a1,net),'A2+INM':rrf(a2,net)}
 npzpath=O/f'per_round/{trait}_{r:03d}_common_scores.npz';np.savez_compressed(npzpath,candidate_common_indices=cand,A1=a1,A2=a2,GO_E=e,INM=net,A1_INM=score['A1+INM'],A2_INM=score['A2+INM'])
 directall=np.asarray(gbase['targetflags'][trait])[goix];tg=directall[cand][test];bp_test=bp[cand][test];fm=[];fp=[];fs=[];fi=[]
 for method,vals in score.items():
  m=metrics(vals,test,KS);row={'trait':trait,'repeat':r,'method':method,'candidate_count':len(cand),'original_train_positive':len(f['train_original_ids']),'network_train_v4_count':len(f['train_original_ids']),'mapped_train_positive':len(trainset),'original_test_denominator':f['original_test_denominator'],'mapped_test_denominator':len(test),'unmapped_test_count':len(f['unmapped_test_original']),'unmapped_test_original_IDs':';'.join(f['unmapped_test_original']) or 'NA','network_zero_candidates':int((net==0).sum()),'AP':m['AP'],'AP_threshold_grouped':m['AP_threshold_grouped'],'AP_original_coverage_lower_bound':m['AP']*len(test)/f['original_test_denominator'],'scope':'current_annotation_conditional_heldout_known_positive_recovery'}
  for j,k in enumerate(KS):row['Recall@'+str(k)]=float(m['recalls'][j]);row['Expected_hits@'+str(k)]=float(m['expected_hits'][j]);row['Recall_original_coverage_lower_bound@'+str(k)]=float(m['expected_hits'][j]/f['original_test_denominator'])
  fm.append(row);display=np.empty(len(cand),int);display[np.argsort(-vals,kind='stable')]=np.arange(1,len(cand)+1)
  for j,g in enumerate(f['test_v5']):
   gi=ix[g];pr={'trait':trait,'repeat':r,'method':method,'gene_id_original':v4[gi],'gene_id_v5':g,'mapping_status':'STRICT_1TO1','score':float(vals[test[j]]),'rank_min':int(m['rank_min'][j]),'rank_max':int(m['rank_max'][j]),'rank_mid':float(m['rank_mid'][j]),'display_rank':int(display[test[j]]),'direct_target_GO':bool(tg[j]),'BP_available':bool(bp_test[j]),'network_score':float(net[test[j]]),'network_zero':bool(net[test[j]]==0),'Top50_unambiguous':int(m['rank_max'][j]<=50),'Top50_possible':int(m['rank_min'][j]<=50),'Top50_display':int(display[test[j]]<=50)}
   for z,k in enumerate(KS):pr['expected_hit@'+str(k)]=float(m['hit_probs'][z,j])
   fp.append(pr)
  for g in f['unmapped_test_original']:
   pr={'trait':trait,'repeat':r,'method':method,'gene_id_original':g,'gene_id_v5':'NA','mapping_status':'UNMAPPED_NOT_SCORED','score':'NA','rank_min':'NA','rank_max':'NA','rank_mid':'NA','display_rank':'NA','direct_target_GO':'NA','BP_available':'NA','network_score':'NA','network_zero':'NA','Top50_unambiguous':'NA','Top50_possible':'NA','Top50_display':'NA'}
   for k in KS:pr['expected_hit@'+str(k)]='NA'
   fp.append(pr)
  for group,mask in [('DIRECT_TARGET_GO',tg),('NO_DIRECT_TARGET_GO',~tg),('BP_AVAILABLE',bp_test),('BP_MISSING',~bp_test)]:
   n=int(mask.sum());sr={'trait':trait,'repeat':r,'method':method,'stratum':group,'test_denominator':n}
   for j,k in enumerate(KS):sr['Recall@'+str(k)]=float(m['hit_probs'][j,mask].sum()/n) if n else 'NA'
   fs.append(sr)
 for old in f['test_original_ids']:
  g=orig_to_v5.get(old,'NA');fi.append({'trait':trait,'repeat':r,'original_test_gene':old,'gene_id_v5':g,'included_in_shared_evaluation':g in local,'reason':'STRICT_V5_AND_IN_COMMON_NETWORK' if g in local else 'UNRESOLVED_STRICT_MAPPING_NOT_SCORED','original_test_denominator':f['original_test_denominator'],'mapped_test_denominator':len(test)})
 js(cp,{'metrics':fm,'positive':fp,'strata':fs,'identity':fi,'score_cache':str(npzpath),'score_cache_SHA256':sha(npzpath),'train_v4_SHA256':hashlib.sha256('\n'.join(sorted(f['train_original_ids'])).encode()).hexdigest()});records+=fm;positives+=fp;strata+=fs;identity+=fi
 if r%10==0:print('FUSION_EVALUATED',trait,r,'candidate',len(cand),'elapsed_s',round(time.time()-start),flush=True)
cw(O/'fusion_per_round.csv',records);cw(O/'evaluation/positive_per_round.csv',positives);cw(O/'evaluation/strata_per_round.csv',strata);cw(O/'evaluation/test_identity_by_round.csv',identity)
agg=[];freq=[];pairs=[];pairdist=[];strats=[]
for trait in ['kernel','TBN']:
 for method in METHODS:
  a=[x for x in records if x['trait']==trait and x['method']==method];assert len(a)==100;ps=[x for x in positives if x['trait']==trait and x['method']==method]
  for r in [x for x in b['registry'] if x['trait']==trait]:
   rows=[x for x in ps if x['gene_id_original']==r['original_gene_id']];mapped=[x for x in rows if x['mapping_status']=='STRICT_1TO1'];row={'trait':trait,'method':method,'gene_id_original':r['original_gene_id'],'gene_id_v5':r['gene_id_v5'],'original_test_appearances':len(rows),'mapped_test_appearances':len(mapped),'direct_target_GO':bool(gbase['targetflags'][trait][gbase['genes'].index(r['gene_id_v5'])]) if r['strict_v5_mapping']=='YES' else 'NA','BP_available':bool(bp[ix[r['gene_id_v5']]]) if r['strict_v5_mapping']=='YES' else 'NA'}
   for k in KS:row['sum_expected_hits@'+str(k)]=sum(x['expected_hit@'+str(k)] for x in mapped) if mapped else 'NA';row['frequency_expected@'+str(k)]=row['sum_expected_hits@'+str(k)]/len(mapped) if mapped else 'NA'
   for flag in ['unambiguous','possible','display']:row['Top50_'+flag+'_rounds']=sum(x['Top50_'+flag] for x in mapped) if mapped else 'NA'
   freq.append(row)
  frr=[x for x in freq if x['trait']==trait and x['method']==method];sr={'trait':trait,'method':method,'rounds':100,'candidate_min':min(x['candidate_count'] for x in a),'candidate_max':max(x['candidate_count'] for x in a),'original_test_denominator':a[0]['original_test_denominator'],'mapped_test_min':min(x['mapped_test_denominator'] for x in a),'mapped_test_max':max(x['mapped_test_denominator'] for x in a),'AP_mean':float(np.mean([x['AP'] for x in a])),'AP_SD':float(np.std([x['AP'] for x in a],ddof=1))}
  for flag in ['unambiguous','possible','display']:sr['Top50_unique_'+flag]=sum(x['Top50_'+flag+'_rounds']!='NA' and x['Top50_'+flag+'_rounds']>0 for x in frr)
  for k in KS:sr['Recall@'+str(k)+'_mean']=float(np.mean([x['Recall@'+str(k)] for x in a]));sr['Recall@'+str(k)+'_SD']=float(np.std([x['Recall@'+str(k)] for x in a],ddof=1));sr['Recall_original_lower_bound@'+str(k)+'_mean']=float(np.mean([x['Recall_original_coverage_lower_bound@'+str(k)] for x in a]))
  agg.append(sr)
  for group in ['DIRECT_TARGET_GO','NO_DIRECT_TARGET_GO','BP_AVAILABLE','BP_MISSING']:
   z=[x for x in strata if x['trait']==trait and x['method']==method and x['stratum']==group];r0={'trait':trait,'method':method,'stratum':group,'nonempty_rounds':sum(x['test_denominator']>0 for x in z)}
   for k in KS:
    v=np.array([x['Recall@'+str(k)] for x in z if x['Recall@'+str(k)]!='NA']);r0['Recall@'+str(k)+'_mean']=float(v.mean()) if len(v) else 'NA';r0['Recall@'+str(k)+'_SD']=float(v.std(ddof=1)) if len(v)>1 else 'NA'
   strats.append(r0)
 for baseline in ['A2','INM','A1+INM']:
  for r in range(1,101):
   x=next(x for x in records if x['trait']==trait and x['method']=='A2+INM' and x['repeat']==r);y=next(x for x in records if x['trait']==trait and x['method']==baseline and x['repeat']==r);z={'trait':trait,'repeat':r,'method':'A2+INM','baseline':baseline,'AP_difference':x['AP']-y['AP']}
   for k in KS:z['Recall@'+str(k)+'_difference']=x['Recall@'+str(k)]-y['Recall@'+str(k)]
   pairs.append(z)
  for metric in ['AP']+['Recall@'+str(k) for k in KS]:
   v=np.array([x[metric+'_difference'] for x in pairs if x['trait']==trait and x['baseline']==baseline]);pairdist.append({'trait':trait,'method':'A2+INM','baseline':baseline,'metric':metric,'mean_difference':float(v.mean()),'SD':float(v.std(ddof=1)),'empirical_Q025':float(np.quantile(v,.025)),'median':float(np.median(v)),'empirical_Q975':float(np.quantile(v,.975)),'rounds_win':int((v>1e-12).sum()),'rounds_tie':int((abs(v)<=1e-12).sum()),'rounds_loss':int((v< -1e-12).sum()),'inference':'shared_positive_repeats_no_independent_biological_pvalues'})
cw(O/'fusion_recall_comparison_100rounds.csv',agg);cw(O/'fusion_positive_hits.csv',freq);cw(O/'evaluation/strata_summary.csv',strats);cw(O/'evaluation/paired_differences_per_round.csv',pairs);cw(O/'evaluation/paired_difference_distribution.csv',pairdist);js(O/'audit/evaluation_completed.json',{'status':'COMPLETE','folds':200,'methods':METHODS,'same_candidates_within_every_fold':True,'no_test_seed_network_reference':True,'no_fullseed_table_for_validation':True})
print('FUSION_EVALUATION_COMPLETE',len(records),'metricrows',round(time.time()-start),'s',flush=True)
