from common import *
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.stats import spearmanr
O=M/'prediction_failure_audit_v1';T=M/'tassel_branch_number_INM_v1';C=K/'candidate_ranking_20261125_v1';old=K/'kernel_lr_reranking_v3/topk_low_recall_audit_20261125_v1'
for d in ['code','tables','logs']:(O/d).mkdir(parents=True,exist_ok=True)
put(O/'code/failure_audit.py',Path(__file__).read_bytes());put(O/'code/common.py',(M/'research_quality_review_20261126/code/common.py').read_bytes())
A=sparse.load_npz(C/'cache/full_binary_undirected_no_selfloops.npz').astype(np.int32);nodes=(C/'cache/node_order.txt').read_text(encoding='utf-8').splitlines();ix={g:i for i,g in enumerate(nodes)};deg=np.diff(A.indptr);ncomp,comp=connected_components(A,directed=False);compcounts=np.bincount(comp);avg_neighbor_degree=np.divide(A@deg,deg,out=np.zeros(len(deg),float),where=deg>0)
seeds=(K/'inputs/62kernel.txt').read_text(encoding='utf-8').splitlines();sidx=np.array([ix[g] for g in seeds]);sid={g:i for i,g in enumerate(seeds)}
V=A[:,sidx];one=A[sidx][:,sidx].toarray()>0;common=(V.T@V).toarray();two=common>0;same=comp[sidx,None]==comp[sidx][None,:]
KD=np.where(one,1,np.where(two,2,np.where(same,3,30966)));np.fill_diagonal(KD,30966)
ksplit=json.loads((C/'validation/splits_100.json').read_text(encoding='utf-8'));kmap=pd.read_csv(K/'kernel_evidence_reranking_v2/recovered_run_20261125_v3/audit/seed_feature_links.csv',keep_default_na=False);maps=dict(zip(kmap.gene_id_original,kmap.gene_id_b73v5))
kr=pd.read_csv(old/'tables/heldout_gene_ranks_and_evidence_5100.csv',float_precision='round_trip');ra=pd.read_csv(K/'kernel_twohop_RA_v5/validation/RA_heldout_ranks_1700.csv',float_precision='round_trip');kr=pd.concat([kr,ra],ignore_index=True);kr['trait']='kernel';kr=kr.rename(columns={'gene_id_original':'gene_id_v4','actual_rank':'rank_display','rank_first_tied':'rank_min','rank_last_tied':'rank_max'});kr['method']=kr.method.replace({'LR':'LR_PU','LR-PU':'LR_PU'})
# Derive onlylocalconnectivity categories; no networkscore or100-model rerun.
fold=[]
for s in ksplit:
 tr=np.array([sid[g] for g in s['train_ids']]);assert len(tr)==45 and len(s['test_ids'])==17
 for g in s['test_ids']:
  i=sid[g];dist=int(KD[i,tr].min());fold.append({'trait':'kernel','repeat':s['repeat'],'gene_id_v4':g,'train_positive':45,'test_positive':17,'candidate_count':30921,'min_train_distance_category':dist,'onehop_train_seed_count':int(one[i,tr].sum()),'twohop_train_seed_count':int(((KD[i,tr]==2)).sum()),'shared_neighbor_walk_count':int(common[i,tr].sum())})
D=pd.read_csv(T/'inputs/sd-slimiolow-57tbnposgenes.txt',sep='\t').set_index('Gene');tl=pd.read_csv(T/'inputs/tbn-traingene-57pos+63neg.txt',sep='\t',names=['label','gene_id_v4']);tp=tl[tl.label.eq(1)].gene_id_v4.tolist();tcols=list(D.columns);td=D.loc[tp].to_numpy(np.int32);tc={g:i for i,g in enumerate(tcols)}
tfull=td.copy()
for i,g in enumerate(tp):tfull[i,tc[g]]=30966
ts=json.loads((T/'validation/splits_100.json').read_text(encoding='utf-8'))
for s in ts:
 cols=[tc[g] for g in s['train_positive_ids']]
 for g in s['test_positive_ids']:
  z=D.loc[g].to_numpy()[cols];m=int(z.min());fold.append({'trait':'TBN','repeat':s['repeat'],'gene_id_v4':g,'train_positive':len(cols),'test_positive':len(s['test_positive_ids']),'candidate_count':30870,'min_train_distance_category':1 if m==1 else 2 if m==2 else 30966 if m==30966 else 3,'min_train_distance_exact_TBN':m,'onehop_train_seed_count':int((z==1).sum()),'twohop_train_seed_count':int((z==2).sum()),'author_SD_score_to_train':float((z==1).sum()+.01*(z==2).sum())})
tr=pd.read_csv(T/'validation/test_positive_ranks.csv',float_precision='round_trip');tr=tr[tr.method.isin(['SD_author','LR_L2'])].copy();tr['trait']='TBN'
rr=pd.concat([kr,tr],ignore_index=True);ff=pd.DataFrame(fold);assert len(ff)==2800 and len(ff[ff.trait.eq('kernel')])==1700
rr=rr.merge(ff,on=['trait','repeat','gene_id_v4'],validate='many_to_one',suffixes=('','_support'));assert rr[['rank_display','rank_min','rank_max']].notna().all().all()
for k in [20,50,100,500,1000]:rr['hit_display_'+str(k)]=rr.rank_display.le(k);rr['hit_expected_'+str(k)]=np.clip((k-rr.rank_min+1)/(rr.rank_max-rr.rank_min+1),0,1)
assert (rr[rr.trait.eq('kernel')&rr.method.eq('N')].onehop_train_seed_count==rr[rr.trait.eq('kernel')&rr.method.eq('N')].training_seed_neighbors).all()
legacy=pd.read_csv(R/'corrected_identity_v1/audit/legacy_identity_lookup_used.csv',keep_default_na=False);lm=dict(zip(legacy.input_term,legacy.gene_id_v5));allrows=[]
for (trait,method,g),v in rr.groupby(['trait','method','gene_id_v4']):
 idx=ix[g];nearest=int(KD[sid[g]].min()) if trait=='kernel' else int(tfull[tp.index(g)].min());n1=int(one[sid[g]].sum()) if trait=='kernel' else int((tfull[tp.index(g)]==1).sum());row={'trait':trait,'method':method,'gene_id_v4':g,'gene_id_v5_strict':maps.get(g,'') if trait=='kernel' else lm.get(g,''),'network_degree':int(deg[idx]),'mean_neighbor_degree':float(avg_neighbor_degree[idx]),'component_size':int(compcounts[comp[idx]]),'minimum_to_other_known_positives':nearest,'direct_other_known_positive_count':n1,'test_appearances':len(v),'onehop_test_appearances':int(v.min_train_distance_category.eq(1).sum()),'only_twohop_test_appearances':int(v.min_train_distance_category.eq(2).sum()),'farther_connected_test_appearances':int(v.min_train_distance_category.eq(3).sum()),'unreachable_test_appearances':int(v.min_train_distance_category.eq(30966).sum()),'median_heldout_rank':v.rank_display.median(),'rank_p10':v.rank_display.quantile(.1),'rank_p90':v.rank_display.quantile(.9)}
 for k in [20,50,100,500,1000]:row[f'Top{k}_display_hits']=int(v[f'hit_display_{k}'].sum());row[f'Top{k}_expected_hits']=float(v[f'hit_expected_{k}'].sum())
 if trait=='kernel':
  row['function_available']=bool(v.function_available.dropna().iloc[0]) if v.function_available.notna().any() else None;row['expression_available']=bool(v.expression_available.dropna().iloc[0]) if v.expression_available.notna().any() else None
 allrows.append(row)
diag=pd.DataFrame(allrows);csv(O/'positive_gene_diagnostics.csv',diag);csv(O/'tables/heldout_rank_and_support_diagnostics.csv',rr);csv(O/'tables/fold_positive_network_support.csv',ff)
coverage=[]
for trait,pop,dist in [('kernel',seeds,KD),('TBN',tp,tfull)]:
 mins=dist.min(axis=1);actual=ff[ff.trait.eq(trait)]
 coverage.append({'trait':trait,'known_positive':len(pop),'network_covered':sum(g in ix for g in pop),'strict_v5_mapped':sum(bool(maps.get(g,'')) for g in pop) if trait=='kernel' else sum(bool(lm.get(g,'')) for g in pop),'isolated_positive':sum(deg[ix[g]]==0 for g in pop),'has_direct_other_positive':int((mins==1).sum()),'only_twohop_to_other_positive':int((mins==2).sum()),'farther_than_two_connected':int(((mins>2)&(mins<30966)).sum()),'unreachable_from_all_other_positives':int((mins==30966).sum()),'heldout_positive_appearances':len(actual),'fold_onehop':int(actual.min_train_distance_category.eq(1).sum()),'fold_only_twohop':int(actual.min_train_distance_category.eq(2).sum()),'fold_farther_connected':int(actual.min_train_distance_category.eq(3).sum()),'fold_unreachable':int(actual.min_train_distance_category.eq(30966).sum())})
csv(O/'network_coverage_comparison.csv',pd.DataFrame(coverage))
methods=[];recovered=[];missed=[];uncert=[]
for (trait,method),v in rr.groupby(['trait','method']):
 d=diag[(diag.trait==trait)&(diag.method==method)];hits=v[v.hit_display_50];genes=sorted(set(hits.gene_id_v4));den=17 if trait=='kernel' else 11;means=v.groupby('repeat').hit_expected_50.sum()/den
 row={'trait':trait,'method':method,'positive_count':62 if trait=='kernel' else 57,'positive_appearances':len(v),'display_Top50_hits':len(hits),'expected_Top50_hits':v.hit_expected_50.sum(),'mean_Recall50':means.mean(),'sd_repeat_Recall50':means.std(ddof=1),'unique_Top50_genes_display':len(genes),'Top50_gene_IDs':'|'.join(genes),'median_all_heldout_rank':v.rank_display.median(),'zero_degree_positive_appearances':sum(deg[ix[g]]==0 for g in v.gene_id_v4),'onehop_hit50':int((v.hit_display_50&v.min_train_distance_category.eq(1)).sum()),'onlytwohop_hit50':int((v.hit_display_50&v.min_train_distance_category.eq(2)).sum()),'far_or_unreachable_hit50':int((v.hit_display_50&v.min_train_distance_category.gt(2)).sum())};methods.append(row)
 for g,z in hits.groupby('gene_id_v4'):recovered.append({'trait':trait,'method':method,'gene_id_v4':g,'Top50_hit_appearances':len(z),'test_appearances':int(d[d.gene_id_v4.eq(g)].test_appearances.iloc[0]),'share_of_all_Top50_hits':len(z)/len(hits)})
 for recovered_flag in [False,True]:
  z=v[v.hit_display_50.eq(recovered_flag)];degree_values=np.array([deg[ix[g]] for g in z.gene_id_v4]);missed.append({'trait':trait,'method':method,'Top50_hit':recovered_flag,'appearances':len(z),'unique_genes':z.gene_id_v4.nunique(),'median_degree':float(np.median(degree_values)) if len(z) else None,'onehop_appearances':int(z.min_train_distance_category.eq(1).sum()),'onlytwohop_appearances':int(z.min_train_distance_category.eq(2).sum()),'farther_or_unreachable':int(z.min_train_distance_category.gt(2).sum()),'positive_function_score_appearances':int(z.function_score.fillna(0).gt(0).sum()) if 'function_score' in z else None})
 rho=spearmanr(d.network_degree,d.median_heldout_rank).statistic
 uncert.append({'trait':trait,'method':method,'Recall50_repeat_p05':means.quantile(.05),'Recall50_repeat_median':means.median(),'Recall50_repeat_p95':means.quantile(.95),'degree_vs_median_rank_Spearman_descriptive':None if not np.isfinite(rho) else rho,'not_independent_repeats':True,'significance_test_performed':False})
csv(O/'tables/Top50_method_diagnostics.csv',pd.DataFrame(methods));csv(O/'tables/Top50_recovery_concentration.csv',pd.DataFrame(recovered));csv(O/'tables/missed_vs_recovered_network_support.csv',pd.DataFrame(missed));csv(O/'tables/descriptive_uncertainty.csv',pd.DataFrame(uncert))
pair=[]
a=tr[tr.method.eq('SD_author')].set_index(['repeat','gene_id_v4']);b=tr[tr.method.eq('LR_L2')].set_index(['repeat','gene_id_v4']);assert set(a.index)==set(b.index)
met=pd.read_csv(T/'validation/per_repeat_metrics.csv');
for col in ['Recall@20','Recall@50','Recall@100','Recall@500','AP_known_positive_retrieval']:
 z=met.pivot(index='repeat',columns='method',values=col);delta=z.LR_L2-z.SD_author;pair.append({'metric':col,'mean_LR_minus_SD':delta.mean(),'repeat_sd':delta.std(ddof=1),'better_repeats':int(delta.gt(1e-12).sum()),'worse_repeats':int(delta.lt(-1e-12).sum()),'equal_repeats':int(delta.abs().le(1e-12).sum()),'p05':delta.quantile(.05),'median':delta.median(),'p95':delta.quantile(.95),'p_value':'not calculated, repeated splits dependent'})
csv(O/'tables/TBN_paired_descriptive_differences.csv',pd.DataFrame(pair))
# Reuse existingbaselinevalues verbatim, notre-runrandomization.
csv(O/'tables/TBN_existing_baseline_summary.csv',pd.read_csv(T/'validation/summary_metrics.csv'));csv(O/'tables/kernel_existing_baseline_summary.csv',pd.read_csv(K/'kernel_lr_reranking_v3/validation/summary_metrics.csv'))
def table(data,cols):
 return '\n'.join(['|'+'|'.join(cols)+'|','|'+'|'.join(['---']*len(cols))+'|']+['|'+'|'.join(str(clean(z.get(c,''))) for c in cols)+'|' for z in data])
for trait,fn in [('kernel','kernel_failure_analysis.md'),('TBN','tbn_failure_analysis.md')]:
 cv=next(z for z in coverage if z['trait']==trait);mr=[z for z in methods if z['trait']==trait];ms=[z for z in missed if z['trait']==trait and not z['Top50_hit']]
 text='# '+('籽粒发育' if trait=='kernel' else 'TBN')+' Top50低召回专项审计\n\n没有重新评分、训练或重复100轮。基于既有逐轮阳性排名，补算已有二值图上的已知种子一/二跳关系和连通分量。二跳只指最短距离2；更远不等于微效、无关联不等于网络错误。\n\n'+json.dumps(clean(cv),ensure_ascii=False,indent=2)+'\n\n'+table(mr,['method','display_Top50_hits','expected_Top50_hits','mean_Recall50','unique_Top50_genes_display','Top50_gene_IDs'])+'\n\n未进入Top50的留出记录：\n\n'+table(ms,['method','appearances','onehop_appearances','onlytwohop_appearances','farther_or_unreachable','median_degree','positive_function_score_appearances'])
 if trait=='kernel':
  text+='\n\nA：25/62没有其他已知种子的一跳连接，但这不是没有二跳或更远网络信息。N本身只用一跳，该部分天然不给正向N分数。RA扩展至二跳后既有表现仍差，不能把增加网络半径当作已解决。\n\nB：大量Top50未找回记录仍有一跳/功能支持；原固定LR分数缺口分解显示网络项约占68.8%，表达贡献很小，说明已有证据未转化为头部区分能力。NF和LR有功能证据仍不能在大背景中稳定进入头部，单纯缺失值不能解释。度数归一化也可能偏好低度数的强种子邻居，相关性与分组比较均为描述性，不是因果结论。\n\nC：原始v4评价保留全部62个已知阳性，映射失败的2个没有被从原网络留出评价中排除。它们阻塞的是严格v5跨路线融合，不解释原v4 N/NF/LR低召回。N Top20字典序1命中与期望0.5命中的已知差异来自边界并列；NF/LR Top50未发现此类边界并列。多次复用62基因做方法研究有选择偏差。\n\n主要结论：一跳覆盖范围限制与头部排序区分不足共同存在；无法从现有已知标签召回确定未标注高排名基因是真假阳性，也不能区分网络缺边与未记录生物联系。\n'
 else:
  text+='\n\n每轮96训练标签=46阳性+50对照，24测试标签=11阳性+13对照；候选30966−96=30870，全部测试保留。Recall分母11，Top50期望命中处理边界并列，展示命中按v4ID稳定破并列；独立基因按v4ID去重。不存在以57作为逐轮分母或把独立基因数当累计命中的混用。\n\n同一阳性反复被留出、反复找回；累计命中与独立覆盖不同，但这是重复划分指标的定义，不是把平均Recall算错。重复100轮不是100个独立生物实验，给出分布不做独立样本p检验。\n\nA：SD只为距离1/2给分，距离>=3或不可达没有该方法的正向证据；孤立阳性也不可被SD邻近性优先排序。\n\nB：具有一跳或二跳联系却未进入Top50的记录见表。相对度数/随机基线SD仍提取了部分种子特异信息，但这些信息没有普遍转化为头部独立阳性覆盖。LR Recall@500较高不能证明Top50难题解决。\n\nC：63个0标签只可称作者对照，文件未给逐基因阴性实验定义；现有来源审阅不能确认生物学真阴性，影响LR条件分类与标签集ROC解释。全网络留出召回用未标注背景，不能称真实Precision。120标签全在网内，原v4评价不受4阳性和4对照严格v5失败影响。\n\n主要结论：当前直接证据支持头部区分与已知阳性集中性是重要限制；部分阳性确有方法范围之外/孤立问题。弱对照与小标签集合限制外推，不能单独归因于网络错误或标签错误。\n'
 put(O/fn,text)
summary={'network_nodes':len(nodes),'components':ncomp,'coverage':coverage,'methods':methods,'recovery_concentration':recovered,'TBN_paired':pair,'historical_scores_and_models_rerun':False,'statistical_independent_split_tests':False,'mapping_failures_excluded_from_original_v4_evaluation':0}
js(O/'audit_summary.json',summary)
put(O/'failure_reason_summary.md','# 失败原因分类与边界\n\nA（方法可用网络证据不足）：一跳N对没有一跳训练连接的基因不给分；TBN SD对>=3/不可达不给分。不能推断微效、真实无功能或网络错误。\n\nB（头部排序利用/区分不足）：许多未找回基因有一/二跳或功能信息，且RA扩展未改善，LR深部召回提高但Top50仍集中；因此不能靠补齐网络覆盖就解释全部低召回。\n\nC（标签/ID/评价）：原v4分母与候选未因v5映射失败而丢弃阳性；严格融合存在映射和知识泄漏阻塞。TBN对照生物学阴性定义未确认；重复划分依赖，不做100独立实验解释。\n\n目前最有证据的结论是“网络证据作用范围+头部排序区分不足+小标签/评价外推限制”，不能凭现有数据给出单一原因的因果归因。详见两性状报告与逐基因/逐轮表。\n')
put(O/'task_status.md','# 任务一：完成\n\n已复用N/NF/LR/RA和TBNSD/LR既有逐轮输出，仅轻量计算已知种子连接类别；原100轮模型、网络预测、RAG和融合结果均未重跑或修改。\n')
print(json.dumps(clean(summary),ensure_ascii=False,indent=2),flush=True)
