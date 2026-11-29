from io_utils import *
import collections
import numpy as np
nodes=(K/'candidate_ranking_20261125_v1/cache/node_order.txt').read_text(encoding='utf-8').splitlines();node_set=set(nodes);assert len(node_set)==30966
raw=K/'final_MaizeMine_mapping_20261125_v1/inputs/genes_to_alias_ids.csv';fw=collections.defaultdict(set);rv=collections.defaultdict(set)
with raw.open(encoding='utf-8-sig',newline='') as h:
 for v,_,g,_ in csv.reader(h):fw[g].add(v);rv[v].add(g)
official={}
for line in (P/'data/maizegdb/supplementary/xref/B73v4_to_B73v5_official.tsv').read_text(encoding='utf-8-sig').splitlines():
 a,b=line.split('\t',1);official[a]=[t for t in b.split(',') if t.strip()]
legacy=read(R/'corrected_identity_v1/audit/legacy_identity_lookup_used.csv');lm={z['input_term']:z['gene_id_v5'] for z in legacy};ks=json.loads((K/'candidate_ranking_20261125_v1/validation/splits_100.json').read_text(encoding='utf-8'));T=M/'tassel_branch_number_INM_v1';ts=json.loads((T/'validation/splits_100.json').read_text(encoding='utf-8'))
klabels=read(K/'kernel_evidence_reranking_v2/recovered_run_20261125_v3/audit/seed_feature_links.csv');finalk={z['gene_id_original'] for z in read(K/'final_MaizeMine_mapping_20261125_v1/tables/kernel_all_candidates_MaizeMine_final.csv')};finalt={z['gene_id_v4'] for z in read(T/'results/TBN_candidates_all_v4.csv')};tl=[]
with (T/'inputs/tbn-traingene-57pos+63neg.txt').open(encoding='utf-8-sig') as h:
 for line in h:
  label,g=line.strip().split('\t');tl.append({'gene_id_original':g,'label':label})
assert len(tl)==120 and len({z['gene_id_original'] for z in tl})==120
knownk={z['gene_id_original'] for z in klabels};knownt={z['gene_id_original'] for z in tl};foldchecks=[]
for trait,splits in [('kernel',ks),('TBN',ts)]:
 for s in splits:
  train=set(s['train_ids']) if trait=='kernel' else set(s['train_positive_ids'])|set(s['train_control_ids']);testpos=set(s['test_ids']) if trait=='kernel' else set(s['test_positive_ids']);testctrl=set() if trait=='kernel' else set(s['test_control_ids']);cand=node_set-train
  assert not train&(testpos|testctrl) and testpos|testctrl<=cand and len(cand)==(30921 if trait=='kernel' else 30870)
  foldchecks.append({'trait':trait,'repeat':s['repeat'],'training_positive':45 if trait=='kernel' else len(s['train_positive_ids']),'training_control':0 if trait=='kernel' else len(s['train_control_ids']),'excluded_training_total':len(train),'candidate_total':len(cand),'test_positive_total':len(testpos),'test_control_total':len(testctrl),'all_test_positive_retained':True,'all_test_control_retained':True,'test_positive_strict_v5':sum(bool(lm.get(g,'')) for g in testpos),'unmapped_test_positive_kept_in_v4':sum(not lm.get(g,'') for g in testpos),'duplicate_IDs':0})
write(O/'tables/02_per_fold_candidate_checks.csv',foldchecks)
for trait,labels,path in [('kernel',klabels,O/'02_kernel_id_audit.csv'),('TBN',tl,O/'02_tbn_id_audit.csv')]:
 rows=[]
 for z in labels:
  g=z['gene_id_original'];mapped=lm.get(g,'');targets=sorted(fw[g]);bad=not mapped
  if not targets:reason='absent_in_rawMaizeMine_export'
  elif len(targets)>1:reason='one_to_many_v4_to_v5' if all(len(rv[v])==1 for v in targets) else 'many_to_many'
  elif len(rv[targets[0]])>1:reason='many_to_one'
  else:reason='acceptedstrictmapping' if mapped else 'unresolved_crosssource_or_identity_condition'
  ntest=sum(g in (s['test_ids'] if trait=='kernel' else s['test_positive_ids'] if z['label']=='1' else s['test_control_ids']) for s in (ks if trait=='kernel' else ts))
  rows.append({'original_ID':g,'genome_version':'AGPv4_Zm00001d','label':'1' if trait=='kernel' else z['label'],'network_present':g in node_set,'strict_v5_ID':mapped or 'NA','strict_mapping_accepted':bool(mapped),'raw_MaizeMine_targets':'|'.join(targets) or 'NA','raw_forward_count':len(targets),'raw_reverse_source_counts':json.dumps({v:len(rv[v]) for v in targets}),'MaizeGDB_official_targets':'|'.join(official.get(g,[])) or 'NA','mapping_reason':reason,'one_to_many_observed':len(targets)>1,'gene_split_merge_retirement_confirmed':False,'life_cycle_note':'onev4-to-twov5crossreference observed; biologicalsplit/mergeeventnotindependentlydocumented' if len(targets)>1 else 'absenceofcrossreferenceisnotproofofgeneretirement' if not targets else 'noextraeventclaim','reliable_new_unique_official_match':False if bad else True,'test_appearances_100repeats':ntest,'original_v4_eval_dropped_for_unmapped':False,'in_final_novel_candidate_table':g in (finalk if trait=='kernel' else finalt),'mapping_source':str(raw),'secondary_official_source':str(P/'data/maizegdb/supplementary/xref/B73v4_to_B73v5_official.tsv'),'issue_state':'BLOCKED' if bad else 'NOT_A_BUG'})
 write(path,rows)
js(O/'audit/02_official_online_lookup_limit.json',{'queries':['Zm00001d015912 site:maizegdb.org','Zm00001d015912 site:plants.ensembl.org','Zm00001d052450 Zm00001eb'],'result_scope':'searchsnippetnotaccepted asmappingevidence','official_record_access':'MaizeGDBpages403/inaccessible; nofurtherretryafterfailures','new_map_accepted':False,'local_official_evidence_sufficient_for':'emptycorrespondenceandone-to-many, notuniqueresolution','lifecycle_split_retirement':'unconfirmed'})
# Reaggregateexistingranks; no scoregeneration/model fit.
ranks=read(M/'prediction_failure_audit_v1/tables/heldout_rank_and_support_diagnostics.csv');group=collections.defaultdict(list)
for z in ranks:group[(z['trait'],z['method'])].append(z)
kup={z['method']:z for z in read(K/'kernel_lr_reranking_v3/validation/summary_metrics.csv')};ra=next(z for z in read(K/'kernel_twohop_RA_v5/validation/evaluation_table_final.csv') if z['method']=='RA_twohop');tup={z['method']:z for z in read(T/'validation/summary_metrics.csv')};checks=[];recovered=[]
for (trait,model),values in group.items():
 up=tup[model] if trait=='TBN' else ra if model=='RA_twohop' else kup[model];n=11 if trait=='TBN' else 17;fold=collections.defaultdict(list)
 for z in values:fold[int(z['repeat'])].append(z)
 assert len(fold)==100 and all(len(v)==n and len({z['gene_id_v4'] for z in v})==n for v in fold.values())
 for kval in [20,50,100,500,1000]:
  if f'Recall@{kval}_mean' not in up:continue
  recall=[]
  for vals in fold.values():
   hit=sum(min(1,max(0,(kval-int(z['rank_min'])+1)/(int(z['rank_max'])-int(z['rank_min'])+1))) for z in vals);recall.append(hit/n)
  mean=float(np.mean(recall));sd=float(np.std(recall,ddof=1));old=float(up[f'Recall@{kval}_mean']);assert abs(mean-old)<1e-12 and abs(sd-float(up[f'Recall@{kval}_std']))<1e-12
  checks.append({'trait':trait,'model':model,'metric':f'Recall@{kval}','old_mean':old,'independently_reaggregated_mean':mean,'old_std':up[f'Recall@{kval}_std'],'independently_reaggregated_std':sd,'difference':mean-old,'metric_revision_needed':False,'status':'NOT_A_BUG'})
 aps=[]
 for vals in fold.values():
  byrank=collections.Counter(int(z['rank_max']) for z in vals);running=0;ap=0
  for last,count in sorted(byrank.items()):running+=count;ap+=(count/n)*(running/last)
  aps.append(ap)
 old=float(up.get('AP_mean',up.get('AP_known_positive_retrieval_mean')));assert abs(np.mean(aps)-old)<1e-12
 for gid in sorted({z['gene_id_v4'] for z in values}):
  zz=[z for z in values if z['gene_id_v4']==gid];recovered.append({'trait':trait,'method':model,'gene_id_v4':gid,'heldout_appearances':len(zz),'Top50_display_hits':sum(int(z['rank_display'])<=50 for z in zz),'Top50_expected_hits':sum(min(1,max(0,(50-int(z['rank_min'])+1)/(int(z['rank_max'])-int(z['rank_min'])+1))) for z in zz)})
 # Monotonicitywithinrecordedtestpositives ischecked; fullbackgroundscores needtheiroriginalsource/code, notfabricatedfrompositiveranks.
 for vals in fold.values():
  vals=sorted(vals,key=lambda z:int(z['rank_display']));scores=[float(z['score']) for z in vals];assert all(scores[j]>=scores[j+1]-1e-12 for j in range(len(scores)-1))
write(O/'tables/02_old_metrics_vs_independent_reaggregation.csv',checks);write(O/'tables/02_independent_gene_recovery.csv',recovered)
ksmall=read(O/'02_kernel_id_audit.csv');tsmall=read(O/'02_tbn_id_audit.csv');assert sum(truth(z['strict_mapping_accepted']) for z in ksmall)==60 and sum(truth(z['strict_mapping_accepted']) and z['label']=='1' for z in tsmall)==53 and sum(truth(z['strict_mapping_accepted']) and z['label']=='0' for z in tsmall)==59
js(O/'audit/02_validation.json',{'status':'PASS','perfold_test_retention_checks':len(foldchecks),'recall_reaggregations':len(checks),'AP_reaggregations':len(group),'original_metrics_match':True,'duplicate_positive_IDs':0,'unmapped_v4_test_dropped':0,'kernel_train_exclusion':45,'TBN_train_exclusion':'46positive+50trainingcontrols=96, deliberatepredeclaredcommoncandidateprotocol','candidate_counts':{'kernel':30921,'TBN':30870},'new_unique_mapping_recovered':0,'mapping_cases_blocked':2,'new_model_or_score_runs':0,'scope_limit':'rankingdirectioncheckedwithinrecordedtestpositives plusoriginalprotocol/code; no fullbackgroundrescore'})
put(O/'02_evaluation_consistency.md','# 阶段二：ID与评价集合\n\n独立复核见audit/02_validation.json；旧值与轻量重汇总值并排保存，未发现需改算法的Recall程序错误，未生成伪称修正版性能。\n\n籽粒62原始/62在网/60严格v5；每轮只排除45训练阳性，候选30921，17测试保留；最终30904候选排除全部62，因此不能用最终表验证。\n\nTBN57阳性+63作者对照全在网，严格v5为53+59。每轮训练46阳性+50对照，排除全部96训练标签，候选30870；11测试阳性+13对照均保留。注意不是只排除46种子：这是先前预注册的所有方法共同口径，不能静默改成30920。最终30846新候选排除全部120标签，不是测试候选集。\n\n原v4评价没有按v5映射过滤，映射失败未导致分母丢失；已知标签没有重复ID，累计命中与独立基因数分开。N Top20及TBN SD Top50的展示命中与期望命中差异来自边界并列，非Recall错误。AP按同分阈值分组独立重算一致。\n\n两个籽粒ID仍BLOCKED：Zm00001d015912在MaizeMine无记录、MaizeGDB对应空；Zm00001d052450在两个官方来源均指向Zm00001eb196310及Zm00001eb196320。可确认一对多映射关系，不能凭此确认生物学拆分/合并或淘汰事件。在线官方记录不可访问，搜索摘要不用于补图。未强配、未修改全局60/62映射。\n')
print('STAGE2_PASS',len(checks),flush=True)
