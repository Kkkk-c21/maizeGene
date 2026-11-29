from pathlib import Path
import sys,csv,json,pickle,hashlib,math,statistics,collections
from io import StringIO
import numpy as np
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';F=M/'GO_A2_INM_fusion_validation_v1';G=M/'GO_functional_ranking_full_v1';I=M/'independent_benchmark_preparation_v1';K=M/'kernel_development_INM_v1';O=M/'GO_A2_INM_final_attribution_audit_v1'
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def pk(p):
 with Path(p).open('rb') as h:return pickle.load(h)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for z in iter(lambda:f.read(2097152),b''):h.update(z)
 return h.hexdigest()
def put(p,x):
 p=Path(p);v=x.encode('utf-8') if isinstance(x,str) else x
 if p.exists():
  if p.read_bytes()!=v:raise RuntimeError('Refuse overwrite '+str(p))
 else:p.write_bytes(v)
def js(p,x):put(p,json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False))
def cw(p,rows):
 rows=list(rows);s=StringIO(newline='');w=csv.DictWriter(s,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows);put(p,s.getvalue())
def close(a,b):return math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-13)
def q(v,f):return float(np.quantile(v,f)) if len(v) else 'NA'
assert json.loads((F/'audit/final_independent_validation.json').read_text())['status']=='PASS'
oldpaths={'kernel':M/'kernel_rag_inm_fusion_v1/results/fusion_main_A50_N50_k60_zero_tied_all25229.csv','TBN':M/'tassel_branch_number_RAG_INM_fusion_v1/results/TBN_RAG_INM_fusion_all_common.csv'}
newpaths={'kernel':F/'kernel_A2_INM_fusion.csv','TBN':F/'TBN_A2_INM_fusion.csv'}
paths=list(oldpaths.values())+list(newpaths.values())+[F/'fusion_positive_hits.csv',F/'evaluation/positive_per_round.csv',F/'evaluation/paired_differences_per_round.csv',F/'evaluation/paired_difference_distribution.csv',F/'evaluation/strata_per_round.csv',F/'audit/final_independent_validation.json',F/'audit/output_hashes.json',F/'audit/strict_common_identity.csv',F/'config/fixed_protocol.json',G/'evaluation/positive_per_round.csv',G/'independent_positive_hits.csv',G/'cache/base.pkl']+[G/f'cache/{b}_metadata.pkl' for b in ['BP','MF','CC']]+[I/'positive_evidence_registry.csv',M/'historical_issue_resolution_v1/02_kernel_id_audit.csv',M/'historical_issue_resolution_v1/02_tbn_id_audit.csv',K/'candidate_ranking_20261125_v1/results/kernel_scores_all_network_nodes.csv',P/'experiments/rag_gene_ranking_v1/rag_gene_ranking_v2/results/A0_A1_all44303.csv',M/'tassel_branch_number_RAG_v1/results/TBN_RAG_A0_A1_all44303.csv',K/'final_MaizeMine_mapping_20261125_v1/inputs/genes_to_alias_ids.csv']
cw(O/'audit/input_hashes_before.csv',[{'path':str(p),'bytes':p.stat().st_size,'sha256':sha(p)} for p in paths])
reg=rd(I/'positive_evidence_registry.csv');labels={t:{x['original_ID']:x for x in rd(M/('historical_issue_resolution_v1/02_kernel_id_audit.csv' if t=='kernel' else 'historical_issue_resolution_v1/02_tbn_id_audit.csv'))} for t in ['kernel','TBN']};strict=rd(F/'audit/strict_common_identity.csv');expected_pairs={r['gene_id_v5']:r['gene_id_original'] for r in strict};assert len(expected_pairs)==25289
new={};old={};reconcile=[];setdiff=[]
for trait in ['kernel','TBN']:
 new[trait]=rd(newpaths[trait]);old[trait]=rd(oldpaths[trait]);n={x['gene_id_v5']:x for x in new[trait]};z={x['gene_id_v5']:x for x in old[trait]};assert len(n)==len(new[trait])==25289 and len(z)==len(old[trait]);assert set(z)<=set(n);assert {g:x['gene_id_original'] for g,x in n.items()}==expected_pairs
 for x in old[trait]:assert expected_pairs[x['gene_id_v5']]==x['gene_id_original' if trait=='kernel' else 'gene_id_v4']
 add=set(n)-set(z);removed=set(z)-set(n);pos={x['gene_id_v5'] for x in reg if x['trait']==trait and x['strict_v5_mapping']=='YES'};controls={x['strict_v5_ID'] for x in labels[trait].values() if x['label']=='0' and x['strict_mapping_accepted']=='True'};assert add==pos|controls
 for g in sorted(add):
  x=n[g];setdiff.append({'trait':trait,'gene_id_original':x['gene_id_original'],'gene_id_v5':g,'set_change':'NEW_TABLE_ONLY','reason':'RESTORED_MAPPED_POSITIVE_SEED' if g in pos else 'RESTORED_MAPPED_AUTHOR_WEAK_CONTROL','known_positive':g in pos,'weak_control_not_true_negative':g in controls,'strict_mapping_status':x['mapping_status']})
 reconcile.append({'trait':trait,'old_rows':len(z),'new_rows':len(n),'common_IDs':len(set(z)&set(n)),'added_mapped_positives':len(add&pos),'added_mapped_weak_controls':len(add&controls),'new_other_additions':len(add-pos-controls),'old_only_removed':len(removed),'ID_pair_changes':0,'new_unique_v4':len({x['gene_id_original'] for x in n.values()}),'new_unique_v5':len(n),'mapping_rule_change_found':False,'old_scope':'nonseed mapped candidates' if trait=='kernel' else 'mapped candidates excluding57positive_and63weakcontrols','new_scope':'full strictcommon including mappedlabelrows; no label rows used as heldout seeds'})
cw(O/'candidate_set_reconciliation.csv',reconcile);cw(O/'tables/candidate_set_gene_differences.csv',setdiff)
# Lightweight traits/annotation/degree covariates, no composite score and no new ranking.
gb=pk(G/'cache/base.pkl');gx={g:i for i,g in enumerate(gb['genes'])};metas={b:pk(G/f'cache/{b}_metadata.pkl') for b in ['BP','MF','CC']};degree={r['gene_id_original']:int(r['degree_no_selfloops']) for r in rd(K/'candidate_ranking_20261125_v1/results/kernel_scores_all_network_nodes.csv')};rags={}
for trait,path in [('kernel',paths[-3]),('TBN',paths[-2])]:
 source=rd(path);rags[trait]={r['gene_id_v5']:{k:r[k] for k in ['GO_available','domain_available']+(['expression_available','observed_grain_tissues'] if trait=='kernel' else ['TBN_expression_available'])} for r in source}
background_degrees=np.array([degree[expected_pairs[g]] for g in sorted(expected_pairs)]);background_bp=np.array([metas['BP']['gene_annotation_count'][gx[g]] for g in sorted(expected_pairs)]);dq=np.quantile(background_degrees,[.25,.5,.75]);aq=np.quantile(background_bp,[.25,.5,.75]);cov={}
for trait in ['kernel','TBN']:
 for g,orig in expected_pairs.items():
  i=gx[g];a=rags[trait][g];count=int(metas['BP']['gene_annotation_count'][i]);d=degree[orig];cov[trait,g]={'network_degree':d,'degree_background_quartile':int(np.searchsorted(dq,d,side='left'))+1,'terminal_BP_GO_count':count,'BP_count_background_quartile':int(np.searchsorted(aq,count,side='left'))+1,'BP_available':bool(metas['BP']['present'][i]),'MF_available':bool(metas['MF']['present'][i]),'CC_available':bool(metas['CC']['present'][i]),'domain_available':a['domain_available']=='True','grain_expression_available':a['expression_available']=='True' if trait=='kernel' else 'NA_NO_TBN_TISSUES','grain_tissues_observed':int(a['observed_grain_tissues']) if trait=='kernel' else 'NA','direct_target_GO':bool(gb['targetflags'][trait][i])}
js(O/'audit/fixed_covariate_definitions.json',{'degree_quartile_edges_global_common':dq.tolist(),'BP_terminal_count_quartile_edges_global_common':aq.tolist(),'equal_values_same_bin':True,'groups_for_description_only':True,'no_annotation_completeness_composite_score':True,'TBN_relevant_expression_unavailable':'not treated as all-gene-low-quality','scope':'no new rank/fusion/model'})
# Attribution uses actual saved per-round ranks in their respective candidate universes.
fp=rd(F/'evaluation/positive_per_round.csv');gp=rd(G/'evaluation/positive_per_round.csv');fby={(r['trait'],int(r['repeat']),r['method'],r['gene_id_original']):r for r in fp};gby={(r['trait'],int(r['repeat']),r['method'],r['original_gene_id']):r for r in gp};freq=rd(F/'fusion_positive_hits.csv');changed={};selected=[]
for trait in ['kernel','TBN']:
 found={m:{r['gene_id_original'] for r in freq if r['trait']==trait and r['method']==m and r['Top50_unambiguous_rounds']!='NA' and int(r['Top50_unambiguous_rounds'])>0} for m in ['A2','A2+INM']}
 changed[trait]={'new':sorted(found['A2+INM']-found['A2']),'lost':sorted(found['A2']-found['A2+INM'])};assert len(changed[trait]['new'])==2 and len(changed[trait]['lost'])==1
 for change,ids in changed[trait].items():selected.extend((trait,g,change) for g in ids)
detail=[];gene_summary=[];representatives=[]
for trait,g,change in selected:
 rounds=sorted({int(r['repeat']) for r in fp if r['trait']==trait and r['gene_id_original']==g and r['mapping_status']=='STRICT_1TO1'});rows=[]
 for rep in rounds:
  a=fby[trait,rep,'A2',g];n=fby[trait,rep,'INM',g];f=fby[trait,rep,'A2+INM',g];go={m:gby[trait,rep,m,g] for m in ['A0','GO-E','GO-S','GO-Function','A2']};ac=.5/(60+float(a['rank_mid']));nc=.5/(60+float(n['rank_mid']));assert close(ac+nc,f['score']);a0c=.5/(60+float(go['A0']['rank_mid']));gfc=.5/(60+float(go['GO-Function']['rank_mid'])) if float(go['GO-Function']['score'])>0 else 0.;assert close(a0c+gfc,go['A2']['score']) and close(go['A2']['score'],a['score'])
  ec=.5/(60+float(go['GO-E']['rank_mid'])) if float(go['GO-E']['score'])>0 else 0.;sc=.5/(60+float(go['GO-S']['rank_mid'])) if float(go['GO-S']['score'])>0 else 0.;assert close(ec+sc,go['GO-Function']['score'])
  c=cov[trait,a['gene_id_v5']];row={'trait':trait,'gene_id_original':g,'gene_id_v5':a['gene_id_v5'],'change_in_distinct_Top50_set':change,'repeat':rep,'A2_rank_common_tied':float(a['rank_mid']),'A2_rank_min':int(a['rank_min']),'A2_rank_max':int(a['rank_max']),'INM_rank_common_tied':float(n['rank_mid']),'INM_rank_min':int(n['rank_min']),'INM_rank_max':int(n['rank_max']),'fusion_rank_common_tied':float(f['rank_mid']),'fusion_rank_min':int(f['rank_min']),'fusion_rank_max':int(f['rank_max']),'outer_A2_RRF_contribution':ac,'outer_INM_RRF_contribution':nc,'outer_INM_contribution_fraction':nc/(ac+nc),'saved_fusion_score':float(f['score']),'network_raw_score':float(n['score']),'A2_unambiguous_Top50':a['Top50_unambiguous']=='1','INM_unambiguous_Top50':n['Top50_unambiguous']=='1','fusion_unambiguous_Top50':f['Top50_unambiguous']=='1','inner_A2_A0_RRF_contribution':a0c,'inner_A2_GO_function_RRF_contribution':gfc,'inner_GO_function_GO_E_RRF_contribution':ec,'inner_GO_function_GO_S_RRF_contribution':sc,'inner_A0_full44303_rank':float(go['A0']['rank_mid']),'inner_GO_E_score_math':float(go['GO-E']['score']),'inner_GO_S_score_math':float(go['GO-S']['score']),'inner_GO_function_score':float(go['GO-Function']['score']),'saved_A2_score':float(a['score']),**c,'attribution_warning':'nested rank fusion is nonlinear; inner proportions are not multiplicative final feature causal shares'};detail.append(row);rows.append(row)
  if not c['BP_available']:assert ec==sc==gfc==0.
 qualifies=[r for r in rows if r['fusion_unambiguous_Top50'] and not r['A2_unambiguous_Top50']] if change=='new' else [r for r in rows if r['A2_unambiguous_Top50'] and not r['fusion_unambiguous_Top50']];assert qualifies;representative=min(qualifies,key=lambda x:x['repeat']);representatives.append(dict(representative))
 summary={'trait':trait,'gene_id_original':g,'gene_id_v5':rows[0]['gene_id_v5'],'change':change,'heldout_rounds':len(rows),'A2_unambiguous_Top50_rounds':sum(r['A2_unambiguous_Top50'] for r in rows),'fusion_unambiguous_Top50_rounds':sum(r['fusion_unambiguous_Top50'] for r in rows),'representative_earliest_discordant_round':representative['repeat'],**cov[trait,rows[0]['gene_id_v5']]}
 for field in ['A2_rank_common_tied','INM_rank_common_tied','fusion_rank_common_tied','outer_A2_RRF_contribution','outer_INM_RRF_contribution','outer_INM_contribution_fraction','inner_A2_A0_RRF_contribution','inner_A2_GO_function_RRF_contribution']:
  vals=[r[field] for r in rows];summary[field+'_min']=min(vals);summary[field+'_median']=statistics.median(vals);summary[field+'_max']=max(vals)
 gene_summary.append(summary)
cw(O/'changed_positive_rank_rrf_by_round.csv',detail);cw(O/'changed_positive_summary.csv',gene_summary);cw(O/'changed_positive_representative_rounds.csv',representatives)
# Reaggregate paired differences using saved scalar results, never run a fusion/ranking routine.
paired=rd(F/'evaluation/paired_differences_per_round.csv');paired_summary=[]
for trait in ['kernel','TBN']:
 for k in [50,100,500]:
  vals=[float(r['Recall@'+str(k)+'_difference']) for r in paired if r['trait']==trait and r['baseline']=='A2'];assert len(vals)==100
  paired_summary.append({'trait':trait,'metric':'Recall@'+str(k),'paired_mean_pp':100*statistics.mean(vals),'paired_SD_pp':100*statistics.stdev(vals),'empirical_Q025_pp':100*q(vals,.025),'median_pp':100*statistics.median(vals),'empirical_Q975_pp':100*q(vals,.975),'win_rounds':sum(v>1e-12 for v in vals),'tie_rounds':sum(abs(v)<=1e-12 for v in vals),'loss_rounds':sum(v< -1e-12 for v in vals),'interpretation':'correlated repeat splits, empirical distribution not independent biological CI'})
cw(O/'paired_fusion_vs_A2_audit.csv',paired_summary)
# Covariate strata of paired per-positive gains; all conditioning is descriptive.
exposures=[]
for (trait,rep,method,g),f in fby.items():
 if method!='A2+INM' or f['mapping_status']!='STRICT_1TO1':continue
 a=fby[trait,rep,'A2',g];n=fby[trait,rep,'INM',g];row={'trait':trait,'repeat':rep,'gene_id_original':g,'gene_id_v5':f['gene_id_v5'],**cov[trait,f['gene_id_v5']]}
 for k in [50,100,500]:row['delta_expected_hit@'+str(k)]=float(f['expected_hit@'+str(k)])-float(a['expected_hit@'+str(k)])
 row['fusion_Top50']=f['Top50_unambiguous']=='1';row['A2_Top50']=a['Top50_unambiguous']=='1';row['INM_Top50']=n['Top50_unambiguous']=='1';exposures.append(row)
strata=[]
for trait in ['kernel','TBN']:
 rows=[r for r in exposures if r['trait']==trait]
 for feature in ['direct_target_GO','BP_available','domain_available','grain_expression_available','degree_background_quartile','BP_count_background_quartile']:
  for val in sorted({str(r[feature]) for r in rows}):
   a=[r for r in rows if str(r[feature])==val];ids={r['gene_id_original'] for r in a};sr={'trait':trait,'stratum_feature':feature,'stratum_value':val,'unique_positive_genes':len(ids),'heldout_exposures':len(a),'network_degree_median':statistics.median(r['network_degree'] for r in a),'terminal_BP_GO_median':statistics.median(r['terminal_BP_GO_count'] for r in a),'fusion_unique_Top50':len({r['gene_id_original'] for r in a if r['fusion_Top50']}),'A2_unique_Top50':len({r['gene_id_original'] for r in a if r['A2_Top50']})}
   for k in [50,100,500]:sr['net_expected_hit_change@'+str(k)]=sum(r['delta_expected_hit@'+str(k)] for r in a);sr['mean_hit_change_per_exposure_pp@'+str(k)]=100*statistics.mean(r['delta_expected_hit@'+str(k)] for r in a)
   strata.append(sr)
cw(O/'annotation_degree_strata.csv',strata);cw(O/'tables/positive_paired_gain_by_round.csv',exposures)
# Final allseed nonseed head audit: select stored rankings only; no score/fusion recalculation.
finalattr=[];headsummary=[];coverage=[]
for trait in ['kernel','TBN']:
 rows=[r for r in new[trait] if r['known_all_seed_positive']=='False'];fhead=sorted(rows,key=lambda r:int(r['display_order_only']))[:50];aorder=sorted(rows,key=lambda r:(float(r['A2_common_rank_tied']),r['gene_id_v5']));norder=sorted(rows,key=lambda r:(float(r['INM_common_rank_tied']),r['gene_id_v5']));adis={r['gene_id_v5']:j+1 for j,r in enumerate(aorder)};ndis={r['gene_id_v5']:j+1 for j,r in enumerate(norder)};a50={r['gene_id_v5'] for r in aorder[:50]};n50={r['gene_id_v5'] for r in norder[:50]}
 for r in fhead:
  g=r['gene_id_v5'];ar=float(r['A2_common_rank_tied']);nr=float(r['INM_common_rank_tied']);ac=.5/(60+ar);nc=.5/(60+nr);assert close(ac+nc,r['fusion_score']);order=adis[g];category='ALREADY_A2_TOP50' if order<=50 else ('A2_51_100_NEAR_HEAD' if order<=100 else ('A2_101_500' if order<=500 else 'A2_BELOW500_NETWORK_PROMOTED'))
  finalattr.append({'trait':trait,'gene_id_original':r['gene_id_original'],'gene_id_v5':g,'fusion_display_order_in_nonseed':len([x for x in finalattr if x['trait']==trait])+1,'fusion_rank_full_common_tied':r['fusion_rank_tied'],'A2_original_full_genome_rank_tied':r['A2_full_genome_rank_tied'],'A2_common_rank_tied':ar,'INM_common_rank_tied':nr,'A2_nonseed_display_order':order,'INM_nonseed_display_order':ndis[g],'head_attribution_category':category,'outer_A2_RRF_contribution':ac,'outer_INM_RRF_contribution':nc,'outer_INM_fraction':nc/(ac+nc),'network_score':r['INM_original_score'],**cov[trait,g],'scope':'final_allseed_nonseed_head_not_holdout_validation'})
 for category in sorted({x['head_attribution_category'] for x in finalattr if x['trait']==trait}):headsummary.append({'trait':trait,'category':category,'gene_count':sum(x['trait']==trait and x['head_attribution_category']==category for x in finalattr)})
 groups={'COMMON_NONSEED_BACKGROUND':rows,'FINAL_FUSION_TOP50':fhead,'FINAL_A2_TOP50':aorder[:50],'FINAL_INM_TOP50':norder[:50]}
 for group,a in groups.items():
  c=[cov[trait,r['gene_id_v5']] for r in a];coverage.append({'trait':trait,'group':group,'genes':len(c),'BP_available_fraction':sum(x['BP_available'] for x in c)/len(c),'MF_available_fraction':sum(x['MF_available'] for x in c)/len(c),'CC_available_fraction':sum(x['CC_available'] for x in c)/len(c),'domain_available_fraction':sum(x['domain_available'] for x in c)/len(c),'grain_expression_available_fraction':sum(x['grain_expression_available'] is True for x in c)/len(c) if trait=='kernel' else 'NA_NO_TBN_TISSUES','terminal_BP_count_median':statistics.median(x['terminal_BP_GO_count'] for x in c),'network_degree_median':statistics.median(x['network_degree'] for x in c),'degree_top_background_quartile_fraction':sum(x['degree_background_quartile']==4 for x in c)/len(c),'note':'observational coverage; no composite completeness score or causal inference'})
cw(O/'final_Top50_attribution.csv',finalattr);cw(O/'final_Top50_head_source_summary.csv',headsummary);cw(O/'final_head_coverage_degree.csv',coverage)
js(O/'audit/audit_summary.json',{'set_reconciliation':reconcile,'changed_genes':changed,'paired_vs_A2':paired_summary,'final_head_categories':headsummary,'no_model_training_or_refusion_or_weight_optimization':True,'distinct_candidate_not_independent_evidence':True})
print('AUDIT_TABLES_COMPLETE',len(detail),'changedgene_rounds',flush=True)
for r in representatives:print(r['trait'],r['change_in_distinct_Top50_set'],r['gene_id_original'],r['gene_id_v5'],'round',r['repeat'],'ranks',r['A2_rank_common_tied'],r['INM_rank_common_tied'],r['fusion_rank_common_tied'],'RRF',r['outer_A2_RRF_contribution'],r['outer_INM_RRF_contribution'],'Nshare',r['outer_INM_contribution_fraction'],'degree',r['network_degree'],'BP',r['BP_available'],'innerA0_GO',r['inner_A2_A0_RRF_contribution'],r['inner_A2_GO_function_RRF_contribution'],flush=True)
