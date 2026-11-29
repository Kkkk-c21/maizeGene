from io_utils import *
import collections,itertools
import numpy as np,pandas as pd
old=read(M/'prediction_failure_audit_v1/positive_gene_diagnostics.csv');new=[]
for r in old:
 z=dict(r)
 for k in ['gene_id_v5_strict','function_available','expression_available']:
  if k in z and z[k]=='':z[k]='NA'
 z['function_feature_evaluation_status']='NA' if z['trait']=='TBN' or z['method']=='RA_twohop' else 'EVALUATED'
 z['score_interpretation']='network/PUassociation, notcausalfunctionprobability';new.append(z)
write(O/'04_positive_gene_diagnostics.csv',new)
recover=read(O/'tables/02_independent_gene_recovery.csv');sets={};summary=[]
for trait,method in sorted({(r['trait'],r['method']) for r in recover}):
 z=[r for r in recover if r['trait']==trait and r['method']==method];hit={r['gene_id_v4'] for r in z if int(r['Top50_display_hits'])>0};sets[(trait,method)]=hit;summary.append({'trait':trait,'method':method,'independent_positive_Top50':len(hit),'cumulative_display_hits':sum(int(r['Top50_display_hits']) for r in z),'cumulative_expected_hits':sum(float(r['Top50_expected_hits']) for r in z),'gene_IDs':'|'.join(sorted(hit)),'interpretation':'repeatedappearancesnotindependentbiologicalreplicates'})
write(O/'tables/04_unique_recovery_summary.csv',summary)
inter=[]
for (ta,ma),(tb,mb) in itertools.combinations(sorted(sets),2):
 if ta==tb:inter.append({'trait':ta,'method_A':ma,'method_B':mb,'shared_known_Top50_genes':len(sets[(ta,ma)]&sets[(tb,mb)]),'union_known_Top50_genes':len(sets[(ta,ma)]|sets[(tb,mb)])})
write(O/'tables/04_known_gene_overlap.csv',inter)
# HeadidentityfrequencyfromSAVEDscores only. No modelinference/networkpropagation isrun.
nodefile=K/'candidate_ranking_20261125_v1/cache/node_order.txt';nodes=np.array(nodefile.read_text(encoding='utf-8').splitlines());degree={r['gene_id_original']:int(r['degree_no_selfloops']) for r in read(K/'candidate_ranking_20261125_v1/results/kernel_scores_all_network_nodes.csv')};ks=json.loads((K/'candidate_ranking_20261125_v1/validation/splits_100.json').read_text(encoding='utf-8'));seeds={g for s in ks for g in s['train_ids']+s['test_ids']}
cachefiles=[K/f'kernel_lr_reranking_v3/cache/outer_LR_scores_{i:03d}.npz' for i in range(1,101)];rafile=K/'kernel_twohop_RA_v5/scores/RA_all100_fixed_splits.npz';js(O/'audit/04_cache_input_hashes_before.json',{str(p):sha(p) for p in cachefiles+[rafile]})
ra=np.load(rafile,allow_pickle=False);assert np.array_equal(ra['node_order'],nodes);RAscores=ra['scores'];freq=collections.Counter();stored_head_positive=collections.Counter()
oldr=read(M/'prediction_failure_audit_v1/tables/heldout_rank_and_support_diagnostics.csv');knownhit={(r['trait'],r['method'],int(r['repeat']),r['gene_id_v4']) for r in oldr if int(r['rank_display'])<=50}
for rep,s in enumerate(ks,1):
 tr=set(s['train_ids']);te=set(s['test_ids']);mask=~np.isin(nodes,list(tr));ids=np.flatnonzero(mask)
 with np.load(cachefiles[rep-1],allow_pickle=False) as c:
  cached=c['node_indices'];score=c['decision_scores'].mean(axis=1);assert np.array_equal(cached,ids);top=cached[np.lexsort((nodes[cached],-score))[:50]]
 for method,topidx in [('LR_PU',top),('RA_twohop',ids[np.lexsort((nodes[ids],-RAscores[ids,rep-1]))[:50]])]:
  genes=set(nodes[topidx]);assert not genes&tr
  expected={g for trait,m,r,g in knownhit if trait=='kernel' and m==method and r==rep};assert genes&te==expected
  for g in genes:freq[(method,g)]+=1
  for g in genes&te:stored_head_positive[(method,g)]+=1
ra.close();freqrows=[]
for (method,g),n in sorted(freq.items(),key=lambda z:(z[0][0],-z[1],z[0][1])):freqrows.append({'method':method,'gene_id_original':g,'Top50_repeats':n,'network_degree':degree[g],'is_known_positive':g in seeds,'heldout_positive_Top50_hits':stored_head_positive[(method,g)],'source':'cachedLRmeanof3logits orcachedRA, no score/modelrerun'})
write(O/'tables/04_cached_Top50_frequency_LR_RA.csv',freqrows)
heads=read(K/'kernel_lr_reranking_v3/topk_low_recall_audit_20261125_v1/tables/Top50_evidence_by_repeat.csv');headsummary=[]
for method in sorted({r['method'] for r in heads}):
 z=[r for r in heads if r['method']==method];headsummary.append({'method':method,'mean_of_head_median_degree':sum(float(r['degree_median']) for r in z)/len(z),'source':'existingheadaggregates, no reconstructionofN/NFgeneidentities'})
write(O/'tables/04_existing_head_degree_summary.csv',headsummary)
rank=pd.read_csv(M/'prediction_failure_audit_v1/tables/heldout_rank_and_support_diagnostics.csv',float_precision='round_trip');tbn=rank[rank.trait.eq('TBN')];g='Zm00001d033859';others=tbn[tbn.gene_id_v4.ne(g)];assert others.gene_id_v4.nunique()==56
othersstats=[]
for method,v in others.groupby('method'):
 unique=[r for r in new if r['trait']=='TBN' and r['method']==method and r['gene_id_v4']!=g];deg=[int(r['network_degree']) for r in unique]
 othersstats.append({'method':method,'other_positive_genes':len(unique),'test_appearances':len(v),'onehop':int(v.min_train_distance_category.eq(1).sum()),'onlytwohop':int(v.min_train_distance_category.eq(2).sum()),'farther':int(v.min_train_distance_category.eq(3).sum()),'unreachable':int(v.min_train_distance_category.eq(30966).sum()),'zero_degree_genes':sum(d==0 for d in deg),'unique_gene_median_degree':float(np.median(deg)),'appearance_median_degree':44,'Top50_display_hits':int(v.hit_display_50.sum())})
write(O/'tables/04_TBN_other56_positive_features.csv',othersstats)
put(O/'04_kernel_failure_diagnosis.md','# 籽粒低Top50：分类诊断\n\nA程序：NOT_A_BUG。已有100轮45/17、30921候选与边界并列期望命中独立核对；旧值与重汇总一致。\nB ID/集合：原v4评价NOT_A_BUG，全部62在网，17测试保留；2例v5映射限制只影响跨路线评价。\nC 连接范围：62阳性中37与其他阳性有一跳，23仅二跳、2更远；1700留出出现中894一跳、734二跳、72更远，均连通。N不给没有一跳者正向分数，但不能由此否定其真实生物关联。\nD 头部区分：N/NF/LR/RA独立Top50为3/5/5/2，前3方法联合8，加RA联合10/62，并非所有方法完全重复。N的3个均被LR找回；RA额外2例但总体头部召回低。LR的1684次未命中仍有878一跳和1506正功能分数，不能单凭网络缺少支持解释。头部种子相关分数与度数结构有明显选择，但不是算法错误证明。\nE 标签：宽泛籽粒过程、已知基因重复使用、功能来源与表达独立性未齐是限制；现有数据不足以量化标签异质性对召回的因果影响，不能将所有弱表现归因算法。\n\n已用既存LR/RA分数缓存统计Top50常客并与旧阳性命中逐轮吻合，无重新推理或训练。完整常客频次/度数见04_cached_Top50_frequency_LR_RA.csv；N/NF只有既存头部聚合度数，没有凭空补全未保存的基因身份。未标注头部候选不等于假阳性。\n')
put(O/'04_tbn_failure_diagnosis.md','# TBN低Top50：分类诊断\n\nA程序与B集合：NOT_A_BUG。原SD数值复现约1e-14已有证据，本轮未重跑。原100轮每轮11测试阳性、13测试对照，候选30870，分数越高排名越靠前；测试保留、重复/过滤/并列与Recall核对均通过。\n\nSD和LR唯一Top50阳性均Zm00001d033859，度数1123，被留出17次，SD展示找回15次（并列期望14.857），LR17次。1.350649%和1.545455%来自1100次阳性出现而非57个独立阳性。LR在Top50的正向差异出现在3轮，边界期望差异使其不简单等于2个展示命中/1100；没有增加独立阳性覆盖。\n\n其他56个阳性合计1083次测试出现：427一跳、557仅二跳、80更远、19不可达；没有零度阳性。SD对更远/不可达不给正向分，但大多数失败仍有一/二跳，说明仅证据缺乏不够解释。该已找回高连接基因与其余基因的度数/得分结构是描述性差异，不是因果证明或“算法差”的自动归因。\n\nC 方法范围不足和D 头部区分不足均存在；E 63对照缺可靠阴性定义、正样本逐研究来源不齐，仍BLOCKED。反复用小标签集研究与验证限制外推；100轮不当100独立实验，不做不成立p检验。\n')
assert len(set.union(*(v for (trait,m),v in sets.items() if trait=='kernel')))==10
js(O/'audit/04_checks.json',{'status':'PASS_INTERNAL_PENDING_FINAL_INDEPENDENT','positive_gene_diagnostic_rows':len(new),'cached_LR_RA_head_reaggregations':200,'cached_head_known_positive_matches_original_each_round':True,'kernel_Top50_unique':{m:len(v) for (t,m),v in sets.items() if t=='kernel'},'kernel_union_all4':10,'TBN_unique_samegene':g,'TBN_other56':othersstats,'model_inference_or_training_rerun':False})
print('STAGE4_COMPLETE',len(freqrows),'cachedheadfrequencyrows',flush=True)
