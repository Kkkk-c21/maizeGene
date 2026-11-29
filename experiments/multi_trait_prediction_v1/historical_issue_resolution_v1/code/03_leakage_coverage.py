from io_utils import *
import re
import numpy as np,pandas as pd
records=read(M/'fusion_validation_feasibility_v2/tables/known_gene_target_information_screen.csv');classified=[]
for z in records:
 trait=z['trait'];go=json.loads(z['GO_target_records']);dom=json.loads(z['domain_target_records'])
 for a in go:
  direct=(trait=='kernel' and bool(re.search(r'(?:endosperm|embryo|seed).*(?:development|maturation|dormancy)',a['name'],re.I))) or (trait=='TBN' and bool(re.search(r'tassel.*branch.*number|tassel branching',a['name'],re.I)))
  classified.append({'trait':trait,'gene_id_v5':z['gene_id_v5'],'channel':'GO','evidence_id':a['end_id'],'text':a['name'],'evidence_class':'DIRECT_TARGET_KNOWLEDGE_IN_INPUT' if direct else 'INDIRECT_TARGET_RELATED_BIOLOGY','source_label_leak_confirmed':False,'source_scope':'annotationnameconfirmed; exactprimarylabelstudy/time/provenancedependenceunconfirmed','handling':'reviewsourceandGOdescendantclosure; maskdirecttargetassertionsforpredictiontest' if direct else 'retainifsourceindependent; notautomaticallydeletealltraitrelatedGO'})
 for a in dom:
  classified.append({'trait':trait,'gene_id_v5':z['gene_id_v5'],'channel':'InterPro_Pfam','evidence_id':a['end_id'],'text':a['annotation_name'],'evidence_class':'INDIRECT_TARGET_RELATED_DOMAIN','source_label_leak_confirmed':False,'source_scope':'domainnamebyitselfisnotcausaltraitvalidation','handling':'retainauditedindirectfeature, source-specificreviewratherthanblanketdelete'})
 if truth(z['PMIDtitle_target_context']):classified.append({'trait':trait,'gene_id_v5':z['gene_id_v5'],'channel':'PMID_titles','evidence_id':'cardbibliography','text':z['matched_lines'],'evidence_class':'POTENTIAL_UNATTRIBUTED_TARGET_KNOWLEDGE','source_label_leak_confirmed':False,'source_scope':'bibliographictitleisnotnecessarilygene-specificfunctionalclaim','handling':'tracegene/claim/source; cannotdeclareexperimentalfunctionfromtitleorautomaticmention'})
write(O/'tables/03_evidence_classification.csv',classified)
config={'diagnostic_schemes':['existing_A1','card_only','no_expression','no_GO','no_domain'],'rules':'fixedpriorweights, dropnamedtermwithoutretuningorrenormalizing; noRRFrecalculation; originalfilesunchanged','missing':'retainedexistingneutral.5score, notrawvaluezero; noimputation','sorting':'diagnosticscoredesc thenv5IDasc; exacttiesstable','universes':'all44303andstrictcommoncandidateuniverse separately','known_labels_used_to_select_rules':False,'diagnostic_output_not_productionranking':True}
js(O/'audit/03_fixed_ablation_protocol.json',config)
coverage=[];distributions=[];missingpolicy=[];absummary=[];headrows=[];states={}
for trait,afile,ffile in [('kernel',R/'rag_gene_ranking_v2/results/A0_A1_all44303.csv',M/'kernel_rag_inm_fusion_v1/results/fusion_main_A50_N50_k60_zero_tied_all25229.csv'),('TBN',M/'tassel_branch_number_RAG_v1/results/TBN_RAG_A0_A1_all44303.csv',M/'tassel_branch_number_RAG_INM_fusion_v1/results/TBN_RAG_INM_fusion_all_common.csv')]:
 fields=['gene_id_v5','card_percentile','GO_percentile','domain_percentile','expression_component','GO_available','domain_available','A1_score']+(['A1_rank','expression_available','A0_score'] if trait=='kernel' else ['rag_rank','TBN_expression_available','card_similarity'])
 a=pd.read_csv(afile,usecols=fields,float_precision='round_trip');f=pd.read_csv(ffile,float_precision='round_trip');names=a.gene_id_v5.to_numpy();assert a.gene_id_v5.is_unique and len(a)==44303 and f.gene_id_v5.is_unique
 common=set(f.gene_id_v5);assert common<=set(names);a['expr_available']=a['expression_available' if trait=='kernel' else 'TBN_expression_available'];a['card_component']=.5*a.card_percentile;a['GO_component']=.2*a.GO_percentile;a['domain_component']=.2*a.domain_percentile;a['expression_contribution']=.1*a.expression_component
 assert np.max(np.abs(a.A1_score-a[['card_component','GO_component','domain_component','expression_contribution']].sum(axis=1)))<1e-15
 scores={'existing_A1':a.A1_score.to_numpy(),'card_only':a.card_percentile.to_numpy(),'no_expression':(a.A1_score-a.expression_contribution).to_numpy(),'no_GO':(a.A1_score-a.GO_component).to_numpy(),'no_domain':(a.A1_score-a.domain_component).to_numpy()}
 for uni,mask in [('all44303',np.ones(len(a),bool)),('strict_common',a.gene_id_v5.isin(common).to_numpy())]:
  ids=names[mask];s=a[mask].reset_index(drop=True);N=len(s);avail={'GO':s.GO_available.to_numpy(bool),'InterPro_Pfam':s.domain_available.to_numpy(bool),'expression':s.expr_available.to_numpy(bool)};baseord=np.lexsort((ids,-scores['existing_A1'][mask]));orderings={k:np.lexsort((ids,-v[mask])) for k,v in scores.items()}
  for method,order in orderings.items():
   for k in [20,50,100]:
    top=order[:k];base=set(ids[baseord[:k]]);hits=set(ids[top]);absummary.append({'trait':trait,'universe':uni,'scheme':method,'K':k,'overlap_with_existing_A1':len(base&hits),'changed_count':k-len(base&hits),'known_positive_performance_used':False})
    for field,available in avail.items():coverage.append({'trait':trait,'universe':uni,'ranking':method,'K':k,'field':field,'top_count':int(available[top].sum()),'top_fraction':float(available[top].mean()),'background_count':int(available.sum()),'background_total':N,'background_fraction':float(available.mean()),'top_minus_background_pp':float(100*(available[top].mean()-available.mean()))})
    if k==100:
     for i in top:headrows.append({'trait':trait,'universe':uni,'diagnostic_scheme':method,'gene_id_v5':ids[i],'diagnostic_score':float(scores[method][mask][i]),'diagnostic_rank':int(np.where(order==i)[0][0]+1),'not_a_new_production_ranking':True})
  for field,available in avail.items():
   for has in [False,True]:
    vv=s.loc[available==has,'A1_score'].to_numpy();distributions.append({'trait':trait,'universe':uni,'group':field,'available':has,'genes':len(vv),'A1_min':float(vv.min()) if len(vv) else 'NA','A1_p25':float(np.quantile(vv,.25)) if len(vv) else 'NA','A1_median':float(np.median(vv)) if len(vv) else 'NA','A1_p75':float(np.quantile(vv,.75)) if len(vv) else 'NA','A1_max':float(vv.max()) if len(vv) else 'NA'})
  joint=avail['GO']&avail['InterPro_Pfam']&(avail['expression'] if trait=='kernel' else True)
  for has in [False,True]:
   vv=s.loc[joint==has,'A1_score'].to_numpy();distributions.append({'trait':trait,'universe':uni,'group':'joint_all_trait_available_channels','available':has,'genes':len(vv),'A1_min':float(vv.min()) if len(vv) else 'NA','A1_p25':float(np.quantile(vv,.25)) if len(vv) else 'NA','A1_median':float(np.median(vv)) if len(vv) else 'NA','A1_p75':float(np.quantile(vv,.75)) if len(vv) else 'NA','A1_max':float(vv.max()) if len(vv) else 'NA'})
  if uni=='strict_common':
   ff=f.set_index('gene_id_v5').loc[ids];fusionorder=np.argsort(ff.fusion_rank.to_numpy())
   for k in [20,50,100]:
    top=fusionorder[:k]
    for field,available in avail.items():coverage.append({'trait':trait,'universe':uni,'ranking':'existing_fusion_readonly','K':k,'field':field,'top_count':int(available[top].sum()),'top_fraction':float(available[top].mean()),'background_count':int(available.sum()),'background_total':N,'background_fraction':float(available.mean()),'top_minus_background_pp':float(100*(available[top].mean()-available.mean()))})
 for field,col,available in [('GO','GO_percentile',a.GO_available.to_numpy(bool)),('InterPro_Pfam','domain_percentile',a.domain_available.to_numpy(bool)),('expression','expression_component',a.expr_available.to_numpy(bool))]:
  missing=a.loc[~available,col].to_numpy();present=a.loc[available,col].to_numpy();assert not len(missing) or np.allclose(missing,.5,atol=1e-15)
  missingpolicy.append({'trait':trait,'field':field,'missing_genes':len(missing),'missing_score':.5 if len(missing) else 'NA','observed_genes':len(present),'observed_less_than_neutral':int((present<.5-1e-12).sum()),'observed_equal_to_neutral':int((np.abs(present-.5)<=1e-12).sum()),'observed_greater_than_neutral':int((present>.5+1e-12).sum()),'implicit_constant_zero_penalty':False,'interpretation':'neutralmissingcannotearnlargepositiveevidencetail; mayoutscoreobservedzeroquerymatches; noassumedbiologicalzero'})
 if trait=='TBN':
  for method in ['no_expression','no_domain']:assert np.array_equal(np.lexsort((names,-scores[method])),np.lexsort((names,-scores['existing_A1'])))
 states[trait]={'all_genes':len(a),'common_genes':len(f),'no_expression_or_domain_TBN_rank_change':False if trait=='TBN' else 'not_constantcomponents','diagnostics_only':True}
write(O/'03_coverage_bias.csv',coverage);write(O/'tables/03_score_distribution_by_coverage.csv',distributions);write(O/'tables/03_missingness_scoring_policy.csv',missingpolicy);write(O/'tables/03_fixed_ablation_comparison.csv',absummary);write(O/'tables/03_diagnostic_Top100_not_production.csv',headrows)
# Saveheadreadableevidenceonly, neveruseknownlabelperformanceforchoosingablation.
lines=['# 固定消融诊断（不是新增生产排名）','','同原A1权重，只移除指定项、不调权或重新归一化；未重算RRF、未重建Embedding，未依据已知阳性选方案。卡片本身仍含GO/表达/PMID信息，删除外接项不代表彻底去除该类知识。','','|性状|候选范围|方案|Top20重合|Top50重合|Top100重合|','|---|---|---|---:|---:|---:|']
for trait in ['kernel','TBN']:
 for uni in ['all44303','strict_common']:
  for method in config['diagnostic_schemes']:
   z=[v for v in absummary if v['trait']==trait and v['universe']==uni and v['scheme']==method];lines.append('|'+ '|'.join([trait,uni,method]+[str(next(v['overlap_with_existing_A1'] for v in z if v['K']==k)) for k in [20,50,100]])+'|')
lines+=['','缺失分量是0.5中性，不是0：不存在对每个缺失基因统一扣成0的规则；但缺失基因不能获得高正向证据尾部，而有注释但查询得分0的基因有时低于中性，亦可出现反向优待缺失。详见missingness_scoring_policy与分布表。','','TBN表达项与结构域项均为常数，去除它们不改变名次。TBN头部结构域覆盖高不能归因于这个常数项的直接加分；可能来自卡片/GO、网络共同集合和注释共现。籽粒去表达/GO/Domain的变化仅用于诊断，不能据此宣布准确率或Recall改善。']
put(O/'03_ablation_summary.md','\n'.join(lines)+'\n')
put(O/'03_leakage_audit.md','# 泄漏与可用生物学特征分开\n\n已核对既有卡片、GO、Domain和文献来源记录。03_evidence_classification.csv逐条保留实词及来源；不能把所有性状相关词都当错误。\n\n1. DIRECT_TARGET_KNOWLEDGE_IN_INPUT：如GO:2000014 regulation of endosperm development明确给出与籽粒目标过程的关系。它是输入中已有目标知识，但是否与构建阳性的同一实验来源/时间重叠仍须追踪，不冒称已证实逐基因训练测试标签泄漏。\n2. INDIRECT_TARGET_RELATED_BIOLOGY：通用花序发育对TBN分枝数是间接功能线索，结构域/激素/表达并非自动因果标签。保留可核实、来源独立的间接特征，不整体删除所有GO或生物学词。\n3. POTENTIAL_UNATTRIBUTED_TARGET_KNOWLEDGE：PMID标题和普通自动提及可能只是共用注释/图谱文献，未经基因—性状—实验审校不能升级成直接功能证据。\n4. 文献来源交集：TBN标签汇编论文PMID37633966确实进入检索集，属于已确认论文来源重叠；逐个57阳性的最初功能研究仍不完整。不能把该重叠等同所有候选均已实验验证。\n\n旧向量的输入是完整卡片，功能/GO/PMID标题已参与编码，BM25词遮蔽不能删除神经向量中的知识。GO注释名称存在，但版本化父子DAG/namespace未齐，后代术语检查未完成。当前不能证明目标知识隔离。\n')
put(O/'03_validation_feasibility.md','# 严格融合验证：BLOCKED\n\n已有文件足够做已知知识检索、覆盖和消融诊断，并复用网络单路留出；不够证明严格的目标知识隔离。当前静态RAG的已知基因找回只能称知识检索，融合TopK交集只说明探索性排序变化。\n\n若保留现有神经卡片通道，须对源/目标审校后改变的比较文档按统一规则重编码；不能仅编码阳性。若完全移除旧向量，可以研究新建的目标/来源屏蔽结构化检索，但这仍需逐基因标签论文、版本化GO后代闭包与人工审校，不是现有完整向量的合法验证替代。间接生物学特征应按出处保留，不为消除所有相关性而全部删除。\n\n当前不能建立有证据的时间外/外部独立标签：2026快照不能用于验证早年已知发现而声称时间独立；仅year或抓取日期不足。须独立来源/新研究与冻结的早期网络/注释/文献版本，并明确原ID与严格映射子集分母。\n\n本轮没有融合Recall/AP，没有选权重或训练模型；固定消融不能解决科学验证阻塞。\n')
js(O/'audit/03_checks.json',{'status':'PASS_INTERNAL_PENDING_FINAL_INDEPENDENT','states':states,'known_label_performance_not_used':True,'original_fusion_not_recomputed':True,'TBN_dropping_constant_expression_and_domain_rank_identical':True,'diagnostic_scores_not_productionranking':True,'strict_validation_state':'BLOCKED'})
print('STAGE3_COMPLETE',json.dumps(states,ensure_ascii=False),flush=True)
