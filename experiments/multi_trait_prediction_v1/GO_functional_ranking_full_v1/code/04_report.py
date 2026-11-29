from common import *
from itertools import combinations
from collections import Counter
assert json.loads((O/'audit/final_rankings_completed.json').read_text())['status']=='COMPLETE'
base=load(O/'cache/base.pkl');gidx={g:i for i,g in enumerate(base['genes'])};summary=rd(O/'recall_comparison_100rounds.csv');per=rd(O/'recall_per_round.csv');strata=rd(O/'evaluation/direct_GO_strata_per_round.csv');hits=rd(O/'independent_positive_hits.csv');enrich=rd(O/'evaluation/enrichment_profiles_per_round.csv');diagnostics=rd(O/'go_evidence_diagnostics.csv');bias=rd(O/'audit/final_annotation_count_bias.csv');ks=[20,50,100,500,1000];methods=['A0','A1','GO-E','GO-S','GO-Function','A2','A1_GO_diagnostic']
# Exhaustive paired comparisons, without model re-runs or parameter choice.
pairs=[];dist=[]
for trait in ['kernel','TBN']:
 d={(x['method'],int(x['repeat'])):x for x in per if x['trait']==trait}
 for a,b in combinations(methods,2):
  for n in range(1,101):
   row={'trait':trait,'repeat':n,'method':b,'baseline':a}
   for k in ks:row['Recall@'+str(k)+'_difference']=float(d[b,n]['Recall@'+str(k)])-float(d[a,n]['Recall@'+str(k)])
   row['AP_difference']=float(d[b,n]['AP'])-float(d[a,n]['AP']);pairs.append(row)
  q=[x for x in pairs if x['trait']==trait and x['method']==b and x['baseline']==a]
  for metric in ['AP']+['Recall@'+str(k) for k in ks]:
   v=np.array([x[metric+'_difference'] for x in q]);dist.append({'trait':trait,'method':b,'baseline':a,'metric':metric,'mean':float(v.mean()),'SD':float(v.std(ddof=1)),'empirical_Q025':float(np.quantile(v,.025)),'median':float(np.median(v)),'empirical_Q975':float(np.quantile(v,.975)),'rounds_higher':int((v>1e-12).sum()),'rounds_lower':int((v< -1e-12).sum()),'rounds_equal':int((abs(v)<=1e-12).sum()),'interpretation':'shared-positive descriptive differences; quantiles are not confidence intervals'})
cw(O/'evaluation/paired_all_methods_per_round.csv',pairs);cw(O/'evaluation/paired_all_methods_distribution.csv',dist)
summstrata=[]
for trait in ['kernel','TBN']:
 for method in methods:
  for group in ['DIRECT_TARGET_GO','NO_DIRECT_TARGET_GO','NO_BP_GO','NON_DIRECT_WITH_BP_GO']:
   a=[x for x in strata if x['trait']==trait and x['method']==method and x['stratum']==group];r={'trait':trait,'method':method,'stratum':group,'rounds_total':100,'rounds_nonempty':sum(int(x['test_denominator'])>0 for x in a)}
   for k in ks:
    v=np.array([float(x['Recall@'+str(k)]) for x in a if x['Recall@'+str(k)]!='NA']);r['Recall@'+str(k)+'_mean']=float(v.mean()) if len(v) else 'NA';r['Recall@'+str(k)+'_SD']=float(v.std(ddof=1)) if len(v)>1 else 'NA'
   summstrata.append(r)
cw(O/'evaluation/direct_GO_strata_summary.csv',summstrata)
coverage=rd(O/'go_coverage_summary.csv');present=np.logical_or.reduce([load(O/f'cache/{b}_metadata.pkl')['present'] for b in BRANCHES]);allrow=dict(coverage[0]);allrow.update({'branch':'ANY_BP_MF_CC','raw_input_gene_coverage_total':30337,'genes_with_valid_annotation':int(present.sum()),'genes_without_branch':int((~present).sum()),'unique_propagated_terms':sum(int(x['unique_propagated_terms']) for x in coverage),'propagated_gene_term_pairs':sum(int(x['propagated_gene_term_pairs']) for x in coverage),'terminal_gene_term_pairs':sum(int(x['terminal_gene_term_pairs']) for x in coverage),'GO_E_fixed_eligible_terms':'NA_NOT_A_COMBINED_BRANCH_TEST'})
with (O/'go_coverage_summary.csv').open('w',encoding='utf-8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(coverage[0]));w.writeheader();w.writerows(coverage+[allrow])
lines=['# 全规模GO功能关联排序及条件性留出评价','', '日期：2026-11-26。所有数字来自固定方案的两性状各100轮及已保存逐轮结果。状态以audit/final_independent_validation.json为准。','', '**评价名称：基于当前注释的条件性留出已知基因找回率。不是无泄漏未知功能预测Recall，也不能与INM网络留出合并为融合提升。**','', '## 数据、版本与协议','', f'- 44303个B73v5；原GO边187842，原覆盖30337，解析后任一BP/MF/CC覆盖{int(present.sum())}。OBO为本地release2026-07-26；注释图自报20260719。不是历史时间外输入。', '- BP/MF/CC分开；is_a和同命名空间part_of向祖先传播。alt_id转正名；obsolete仅单一replaced_by链可转，无唯一替代排除，不用consider猜配。', '- 导出缺每条qualifier及标准GO证据码。代码过滤可识别NOT，但源字段不存在，不能证明上游NOT已完全排除；core evidence_code为来源标签，不能冒称EXP/IEA。旧v3/v4 GAF未冒充当前v5注释。', '- 籽粒每轮45/17，严格映射全体60/62；TBN真实既有划分46/11，映射53/57。TBN63弱对照不作为真实阴性，不用于GO画像。每轮仅排除映射训练阳性，保留全部映射留出阳性和其他44303背景基因。', '- 主Recall/AP分母为每轮可映射测试阳性；原始17/11分母的覆盖受限结果另列，不静默删除无法映射记录。候选数、原分母、映射分母和未映射ID逐轮保存。', '- A0/A1静态原分数重新限定同一候选集合并计算有效名次；不借用此前全阳性静态检索Recall。','', '## 固定算法','', '- GO-E：背景为全局BP注释基因；候选术语全局频数>=5且<=20%背景、IC>0。单侧超几何+固定术语族BH，q<=0.05且训练支持>=2。权重−log10(q)×IC；候选二元传播向量与训练加权画像做余弦，按全部eligible术语数量归一化。无显著术语时全0，不放宽阈值。', '- GO-S：IC(t)=ln(N_BP/frequency(t))；Resnik(a,b)=max IC(common ancestors)。基因对BMA=.5[mean_a max_b Resnik + mean_b max_a Resnik]。使用最具体的直接断言集合，避免把所有祖先当独立终端。候选分数为与BP可用训练阳性的BMA均值；MF/CC独立补充，不据表现改主方案。', '- 缓存为44303×113候选到固定参考基因的标签无关函数值；每轮仅取训练列。计算IC用全局注释，不使用性状测试标签。MICA集合交集、自身BMA、暴力基因对及并列AP枚举断言已通过；无44303平方矩阵。', '- RRF常数60，平均并列名次。GO功能=.5RRF(GO-E)+.5RRF(GO-S)；A2=.5RRF(A0)+.5RRF(GO功能)；A1+GO仅诊断重复计分。GO零信号/缺失不贡献正向RRF，无GO原始分数显示NA、数学排序按同分0并明确缺失，不能把它当生物学零。', '- 主Recall为并列边界随机次序下期望命中；主AP是同分组内随机排列的精确期望排序AP，另存阈值分组AP。Top50主独立数要求整组名次都<=50；仅可能进入/按ID展示进入分别保存。ID只决定展示次序，不能制造RRF名次差异。100轮共享同一批基因，只报均值、样本SD和经验配对差异，无独立轮次显著性检验。','', '## 同协议100轮结果（百分比均值±SD；独立数为明确Top50不同阳性）','', '| 性状 | 方法 | R@20 | R@50 | R@100 | R@500 | R@1000 | AP | Top50独立数 |','|---|---|---:|---:|---:|---:|---:|---:|---:|']
for trait in ['kernel','TBN']:
 for method in methods:
  r=next(x for x in summary if x['trait']==trait and x['method']==method);vals=[f"{100*float(r['Recall@'+str(k)+'_mean']):.2f}±{100*float(r['Recall@'+str(k)+'_SD']):.2f}" for k in ks]
  lines.append('| '+trait+' | '+method+' | '+' | '.join(vals)+f" | {float(r['AP_mean']):.5f}±{float(r['AP_SD']):.5f} | {r['Top50_unique_unambiguous']} |")
lines+=['', '完整14行均值/SD见recall_comparison_100rounds.csv，逐轮1400行见recall_per_round.csv。逐基因被测试次数、期望命中频率、明确/可能/展示命中见independent_positive_hits.csv；其中“independent”指不同ID，不是独立实验验证。','', '## A2是否改善（不进行事后改权重）','']
for trait in ['kernel','TBN']:
 a=next(x for x in summary if x['trait']==trait and x['method']=='A2');b=next(x for x in summary if x['trait']==trait and x['method']=='A1');e=[x for x in enrich if x['trait']==trait]
 lines.append(f"- {trait}：A2相对同协议A1的R@20/50/100/500/1000平均差（百分点）为 "+' / '.join(f"{100*(float(a['Recall@'+str(k)+'_mean'])-float(b['Recall@'+str(k)+'_mean'])):+.2f}" for k in ks)+f"。GO-E选中术语数范围{min(int(x['selected_terms']) for x in e)}–{max(int(x['selected_terms']) for x in e)}，无显著画像轮次{sum(int(x['selected_terms'])==0 for x in e)}/100。")
 lines.append('  Top50/100/500较A1更高的轮次：'+'；'.join(f"{k}: "+str(next(x['rounds_higher'] for x in dist if x['trait']==trait and x['method']=='A2' and x['baseline']=='A1' and x['metric']=='Recall@'+str(k)))+'/100' for k in [50,100,500])+'。这是相关重复划分的描述，不是独立重复显著性。')
lines+=['', '## 直接GO知识与无GO限制','']
bp=load(O/'cache/BP_metadata.pkl')
for trait in ['kernel','TBN']:
 rr=[r for r in base['registry'] if r['trait']==trait and r['strict_v5_mapping']=='YES'];d=sum(base['targetflags'][trait][gidx[r['gene_id_v5']]] for r in rr);miss=sum(not bp['present'][gidx[r['gene_id_v5']]] for r in rr)
 lines.append(f'- {trait}映射阳性中直接目标GO（指定根及is_a/part_of后代）{d}/{len(rr)}，缺BP注释{miss}/{len(rr)}。')
 for method in ['A0','A1','GO-E','GO-S','A2']:
  a=[x for x in summstrata if x['trait']==trait and x['method']==method and x['stratum']=='NON_DIRECT_WITH_BP_GO'][0];value=a['Recall@50_mean'];lines.append(f"  {method}非直接且有BP的分层R@50："+('NA（无此分母）' if value=='NA' else f'{100*value:.2f}%')+'。')
for trait in ['kernel','TBN']:
 for method in ['GO-E','GO-S','A2']:
  hh=[x for x in hits if x['trait']==trait and x['method']==method and x['Top50_unambiguous_rounds']!='NA' and int(x['Top50_unambiguous_rounds'])>0]
  nd=sum(x['direct_target_GO']=='True' for x in hh)
  lines.append(f'- {trait}/{method} Top50明确找回不同阳性{len(hh)}个，其中直接目标GO组{nd}个。')
lines.append('- 籽粒GO-E和A2的Top50新增找回均落在直接目标GO组；该头部改善不能排除答案注释驱动。TBN没有精确目标GO不代表其间接GO或卡片/文献不存在目标知识。')
lines+=['- 本体中未找到明确TBN数量/雄穗分枝GO术语，TBN直接目标GO集合预设为空，不能把泛inflorescence development冒称TBN直接答案。此处直接组为NA，不是0Recall；这不排除GO间接注释、文献或A0旧卡片的目标知识。', '- 分层见evaluation/direct_GO_strata_summary.csv。当前GO本身、训练阳性标签和旧Embedding可能含目标结论；即使非直接GO组改善，也不能证明无泄漏。无法以这些结果确定对直接答案的因果依赖，需要来源隔离后的输入和合法外部标签。', '- 缺BP注释者在GO-only无法获得正向关联证据；数学0大并列不应误作找回。A2仍可能使用A0通道，本轮实际命中频率应以逐基因表为准，不从缺失推出真实功能阴性。','', '## 注释数量偏差与稳定性','', '| 性状 | 方法 | BP注释基因内：分数与最具体GO数量Spearman |','|---|---|---:|']
for r in bias:
 if r['method'] in ['GO-E','GO-S','A2']:lines.append(f"| {r['trait']} | {r['method']} | {r['Spearman_score_vs_terminal_GO_count']} |")
lines+=['', 'GO-E余弦与BMA平均旨在减少注释数直接累加优势，但不能据公式宣称偏差消失。相关性反映覆盖/生物学关联混合，不能当纯因果偏差。GO-E/GO-S稳定性按100轮SD及配对差异完整呈现，不据其结果重新选择方法或参数；所有方法间配对文件已保存，经验2.5/97.5分位不是置信区间。','', '## 全种子探索排名','']
final=json.loads((O/'audit/final_rankings_completed.json').read_text())
for trait,s in final['traits'].items():lines.append(f"- {trait}：全部{s['all_genes']}行、已知映射种子{s['all_mapped_positive_seeds']}、排除这些种子后候选{s['final_novel_candidates']}。Top20/50/100/500/1000位于final_candidates；完整行包含GO-E匹配q/术语、GO-S参考基因/匹配术语/MICA、GO缺失与种子标记。")
lines+=['- “候选”仅指不在当前严格映射种子清单中，不保证未知功能；未映射原始阳性仍有ID歧义。TopK恰好K行，若跨并列则标记，ID只控制序列化。', '- 全种子排名完成于留出评价之后，未回头评价同一批种子。未新增独立功能证据，所以A2只提供候选探索，不构成独立验证的新功能发现。本轮完全未融合INM，也未改已有25229/25177融合表。','', '## 文件与可复核性','', '- go_coverage_summary.csv；go_e/go_s_full_ranking_kernel/tbn.csv；rag_a2_kernel/tbn_all44303.csv。','- per_round/*all44303.csv.gz：200份逐轮全基因评分/评价名次和排除标志；*_GO_E_profile.json：仅训练阳性画像。','- recall_per_round.csv、recall_comparison_100rounds.csv、independent_positive_hits.csv、go_evidence_diagnostics.csv。','- config固定协议/原划分映射/原随机种子来源；audit输入哈希、环境、正确性断言、输出/代码版本哈希及独立校验。','- 无历史输入修改、服务器/Neo4j/网站/jxcgj操作或Embedding重建。']
put(O/'GO_full_scale_report_zh.md','\n'.join(lines)+'\n')
put(O/'task_status.md','# 任务状态\n\n数据/缓存、200轮条件性留出评价、两性状全种子44303行探索排名、TopK与证据解释均完成。\n\n最终交付数值与哈希是否通过独立校验，以audit/final_independent_validation.json为准；未PASS不得称校验成功。\n\n限制：当前注释及旧卡片存在已知目标知识；不是无泄漏未知功能预测。NOT与标准证据码源字段缺失；原未映射阳性保留NA及双分母。无新增独立功能验证。\n\n算法、权重、FDR、100轮划分未据结果调整。\n')
js(O/'audit/code_version_SHA256.json',{str(p.relative_to(O)):sha(p) for p in sorted((O/'code').glob('*.py'))})
print('REPORT_AND_ALL_PAIR_DIAGNOSTICS_COMPLETE',flush=True)
