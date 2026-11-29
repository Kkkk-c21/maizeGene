"""Independently verify exported bounds/recalls and write the final report."""
import json,sys,math,platform
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
O=Path(__file__).resolve().parents[1];sys.path[:0]=[str(O),str(O/'code')]
from prepare import read,save,js,sha,V2,COMMIT

def main():
 metrics=read(O/'per_fold_metrics.csv');pos=read(O/'positive_rank_bounds.csv');traits=read(O/'trait_metrics.csv');compare=[r for r in read(O/'method_comparison.csv') if r['status']!='SUMMARY_MATCHED_FOLDS']
 groups=defaultdict(list)
 for p in pos:groups[p['cohort'],p['trait'],p['fold'],p['space']].append(p)
 keys=[(r['cohort'],r['trait'],r['fold'],r['space']) for r in metrics];assert len(keys)==len(set(keys))
 pkeys=[(r['cohort'],r['trait'],r['fold'],r['space'],r['gene_id_v5']) for r in pos];assert len(pkeys)==len(set(pkeys))
 checked=0
 for row in metrics:
  if row['status']!='COMPUTED':continue
  pp=groups[row['cohort'],row['trait'],row['fold'],row['space']];den=int(row['original_test_denominator']);n=int(row['candidates'])
  assert len(pp)==int(row['test_ids_observed'])<=den
  for label,k in [('50',50),('100',100),('500',500),('1000',1000)]+[(str(p)+'pct',math.floor(p*n/100)) for p in [1,5,10,20,30]]:
   expected=0.;sure=0;may=0
   for p in pp:
    if p['status']!='SCORED':
     assert p['rank_min']=='NA' and p['rank_max']=='NA';continue
    lo=int(p['rank_min']);hi=int(p['rank_max']);assert 1<=lo<=hi<=int(row['positive_score_candidates'])
    hit=len(range(lo,min(hi,k)+1))/(hi-lo+1) if k>=lo else 0.
    expected+=hit;sure+=hi<=k;may+=lo<=k
   assert np.isclose(expected/den,float(row['Recall@'+label]),atol=1e-13)
   assert sure==int(row['definite_hits@'+label]) and may==int(row['possible_hits@'+label]);checked+=1
 verify=json.loads((O/'sources/original_verification.json').read_text(encoding='utf-8'));assert verify['rows']==30966 and verify['max_author_error']<1e-12
 api_check=json.loads((O/'examples/api_verification.json').read_text(encoding='utf-8'));assert api_check['status']=='PASS'
 src=read(O/'source_manifest.csv')
 for r in src:assert sha(r['path'])==r['sha256']
 evaluated=[r for r in metrics if r['status']=='COMPUTED' and r['space']=='full_v5'];cohorts=Counter(r['cohort'] for r in evaluated)
 distinct_traits=len({r['trait'] for r in evaluated});paired=[r for r in compare if r['status']=='COMPARABLE_FIXED_SPLIT']
 paired_groups=defaultdict(list)
 for r in paired:paired_groups[r['cohort'],r['baseline_method'],int(r['K'])].append(r)
 paired_summary=[]
 for (c,m,k),rr in paired_groups.items():
  paired_summary.append(dict(cohort=c,baseline=m,K=k,folds=len(rr),baseline_mean=float(np.mean([float(r['baseline_Recall']) for r in rr])),QTG_mean=float(np.mean([float(r['QTG_Recall']) for r in rr])),mean_difference_pp=100*float(np.mean([float(r['paired_difference']) for r in rr])),wins=sum(r['result']=='IMPROVED' for r in rr),ties=sum(r['result']=='TIED' for r in rr),losses=sum(r['result']=='DECLINED' for r in rr)))
 # Summary rows supplement, rather than replace, all per-fold comparison rows.
 for r in paired_summary:compare.append(dict(row_type='paired_summary',status='SUMMARY_MATCHED_FOLDS',**r))
 save('method_comparison.csv',compare)
 example=json.loads((O/'examples/example_summary.json').read_text(encoding='utf-8'))
 macro=[]
 for c in cohorts:
  rr=[r for r in traits if r['cohort']==c and r['space']=='full_v5'];rrfold=[r for r in evaluated if r['cohort']==c]
  d=dict(cohort=c,traits=len(rr),folds=len(rrfold),test_appearances=sum(int(r['original_test_denominator']) for r in rrfold))
  for k in [50,100,500,1000]:d['macro@'+str(k)]=float(np.mean([float(r['Recall@'+str(k)]) for r in rr]));d['micro@'+str(k)]=sum(float(r['expected_hits@'+str(k)]) for r in rrfold)/d['test_appearances']
  macro.append(d)
 percent=lambda v:f'{100*float(v):.2f}%'
 lines=['# QTG-Miner原始网络评分复用V1','',
 '## 结论','',
 f"原作者公开sd.pl评分已逐基因复现：30,966行、57个原始阳性参考，最大绝对误差{verify['max_author_error']:.3g}；与历史TBN原始网络分数最大差{verify['max_historical_error']:.3g}。原始文件Git blob SHA与当前作者提交{COMMIT}一致。历史TBN的SD_author已是同一方法，本轮没有重新开发评分模型。",
 '本轮唯一网络分数是Score=N1+0.01*N2。最短距离1和2分别计数一次，距离0、>2、不可达贡献0；无向、无权，无GO/Domain/Embedding或新融合权重。为避免浮点累加把同分拆开，以100*N1+N2的整数百分之一表示同一原公式。所有等分保持同一竞争排名，并报告rank_min/rank_max。',
 '',
 '## 作者协议核查','',
 'README/selectTBNsd.pl先抽取阳性参考行、转置成57列，再由sd.pl逐行计分。63个作者对照仅标注输出类别，不参与该SD参考计数，不能解释为已被实验排除TBN功能的真阴性。公开评分包含参考种子本身；本轮没有拿该全种子输出计算独立AUC。',
 '原文Results写57正/63对照，Fig2c用52正、62对照与26,044背景；Methods的ML部分写32正/55对照、143特征，80:20随机划分20次评估五个分类器，NN均值AUC约0.93。这些口径不同，不能把NN AUC当SD独立预测表现。Methods链接highconf SD数据，但公开仓库名称、30966节点矩阵及既有全列BFS核查对应lowconf；本轮明确复用公开仓库lowconf实现，保留论文文字不一致。',
 '原文明确给出1和0.01，但没有从已取得材料确认其权重选择实验。本轮不搜索。论文12个QTL候选还使用SDw=(SDg+SDd+SDv)/3，DEG/变异项参考区间最大SDg；并报告7个QTL基因获功能验证。本轮只实现公开原始SDg，不冒称重现带DEG/变异的QTL优先级、NN、全部7/12实验验证或MaizeNetome网站QTGFinder归一化。','',
 '## 冻结评价集合','',
 f"实际读取76表型、174个冻结划分；{len(evaluated)}折、{distinct_traits}个表型可计算，另外{sum(r['status']=='NA' for r in metrics)}折为NA，原因均为当前严格映射后无有效网络参考种子。原扩展网络队列92折中实际可算{cohorts.get('v03_source_grouped_exploratory',0)}折，另32个历史折可算{cohorts.get('historical_frozen_7',0)}折。未更换划分、测试阳性或评价分母，未把NA写0。",
 '三种候选空间分别保存：full_v5为44,303全基因空间排除当折训练标签；network_strict_v5为当前严格双向映射且在网的子空间；historical_frozen为旧协议候选空间并逐折检查原candidate_hash。每行保留原始测试分母，并另报空间内条件Recall。百分比TopK使用floor(p×本行完整候选空间大小)，不拿正分候选集合大小充当全基因组百分比分母。',
 '零分与缺网络/缺严格映射分别标记，零分不排名，也不随机提升进TopK。实际候选预算=min(请求K,正分候选数)，同预算随机基线为实际K/候选空间×测试覆盖比例；一跳与二跳候选集合也按相同候选数量计算随机基线和富集倍数。确定命中用rank_max≤K，可能命中用rank_min≤K，期望按边界同分组均匀抽取，不按ID打破并列。',
 '评价参考只来自各折train，不从操作性全局种子池或RAG补种子；测试ID明确排除，沿用冻结来源分组/网络重叠标记。历史开发性数据反复使用，来源分组不等于网络构建知识完全隔离，不能称为未知功能独立验证。','',
 '## 优先性状：扩展队列，全V5候选空间','',
 '|表型|有效折|一跳Recall|一二跳集合Recall|平均正分候选数|R@50|R@100|R@500|R@1000|','|---|---:|---:|---:|---:|---:|---:|---:|---:|']
 for t in ['kernel_development','tassel_branch_number','days_to_anthesis']:
  rr=[r for r in traits if r['trait']==t and r['cohort']=='v03_source_grouped_exploratory' and r['space']=='full_v5']
  for r in rr:lines.append('|'+ '|'.join([t,r['folds'],percent(r['first_hop_Recall']),percent(r['two_hop_candidate_Recall']),f"{float(r['mean_two_hop_candidate_count']):.1f}"]+[percent(r['Recall@'+str(k)]) for k in [50,100,500,1000]])+'|')
 lines+=['','|表型|R@1%|R@5%|R@10%|R@20%|R@30%|','|---|---:|---:|---:|---:|---:|']
 for r in traits:
  if r['trait'] in ['kernel_development','tassel_branch_number','days_to_anthesis'] and r['cohort']=='v03_source_grouped_exploratory' and r['space']=='full_v5':lines.append('|'+r['trait']+'|'+'|'.join(percent(r['Recall@'+str(k)+'pct']) for k in [1,5,10,20,30])+'|')
 lines+=['','二跳集合很大时集合找回率高并不代表头部排序好。籽粒整体二跳集合可覆盖全部当折阳性，但Top500仅约20.83%；TBN集合约94.29%，Top50为0；DTA集合约65%，Top500仍为0。没有用这些开发结果调整参数。不同表型全部结果见trait_metrics.csv，不仅展示改善性状。','',
 '## 宏/微平均（分别按队列，全V5空间）','',
 '|队列|表型数|折数|测试出现次数|宏R50|宏R100|宏R500|宏R1000|微R50|微R100|微R500|微R1000|','|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
 for r in macro:lines.append('|'+ '|'.join([r['cohort'],str(r['traits']),str(r['folds']),str(r['test_appearances'])]+[percent(r[f'{m}@{k}']) for m in ['macro','micro'] for k in [50,100,500,1000]])+'|')
 lines+=['','宏平均对每个已计算表型等权；微平均按原始测试出现次数。多折重复共享基因，不作为独立生物学重复，不计算虚假的独立性显著性。','',
 '## 与历史方法比较','',
 'V2 fixed_branches.py实际载入SlimIO-lowconf二值全图；非TBN使用既有度数归一化一跳N，TBN已经用N1+0.01N2。不存在可核验的同折“原INM高置信基线”，对应项为NA，未新造高置信算法替代。S11+INM直接复用历史严格屏蔽分组指标，没有重新融合。',
 '严格映射本轮采用上一轮三源双向唯一规则，在lowconf覆盖22,823个v5，旧V2使用25,289个历史映射。121有效折中106折的原生参考、候选空间和测试分母可配对；15折的参考映射发生变化，单独列数不输出配对提升结论。即便配对折，候选的映射/可评分覆盖也与旧流水线不同，差异不能全部归因于算法。',
 '',
 '|队列|旧方法|K|可比折|旧Recall|QTG Recall|差值百分点|胜/平/负|','|---|---|---:|---:|---:|---:|---:|---|']
 for r in sorted(paired_summary,key=lambda r:(r['cohort'],r['baseline'],r['K'])):
  lines.append('|'+ '|'.join([r['cohort'],r['baseline'],str(r['K']),str(r['folds']),percent(r['baseline_mean']),percent(r['QTG_mean']),f"{r['mean_difference_pp']:+.3f}",f"{r['wins']}/{r['ties']}/{r['losses']}"])+'|')
 lines+=['','因此只报告上述同折同候选空间的观察差异，不能宣称所有性状普遍优于S11融合，更不能把旧TBN本来相同的SD算法包装成新增改进。','',
 '## 可调用接口与完整正分候选','',
 '|生产示例表型|当前冻结准入参考|原生正分候选|严格v5正分候选|映射损失|','|---|---:|---:|---:|---:|']
 for r in example:lines.append('|'+ '|'.join([r['trait'],str(len(r['reference_seeds'])),str(r['native_nonseed_positive_score_count']),str(r['candidate_count']),str(r['mapping_loss_count'])])+'|')
 lines+=['','生产示例与留出评价严格分开：示例复用上一轮保守approved_training_global参考库，因此仅1/1/4个参考，不能解释为所有已知功能基因仅有这些数量；评价使用当折冻结train，不因全局测试并集而再额外排空参考。',
 '接口支持单/多v4ID、严格v5ID、登记的自然语言表型及同义词；“花期”需明确DTA/DTS等，不自动混合。既有RAG可传检索ID，语义提及不直接成为功能种子。当前自动来源是冻结功能知识图谱导出，未连接正式Neo4j或在线RAG服务。无合格参考返回证据不足。',
 '可选区间支持显式B73v5坐标，例如B73v5:7:1000000-2000000；先完整原始图评分、再严格映射并用本地v5基因注释取重叠基因，不混用坐标。AGPv4区间缺少已核实注释时返回BLOCKED，不把CUBIC v3或v5坐标套到原v4图。',
 '```powershell',
 '& D:\\cyq\\maizeGene\\.venv\\Scripts\\python.exe integration_api.py --trait "籽粒发育"',
 '& D:\\cyq\\maizeGene\\.venv\\Scripts\\python.exe integration_api.py --genes Zm00001d013603 Zm00001d042282',
 '```','',
 '可以进入离线/测试环境的网站接口集成；尚未部署。正式上线前需确认生产参考基因准入与表型歧义交互、版本化映射、现有RAG检索对接、缓存和输出展示、公开代码/数据的适用发布许可及小样本评价限制。网络分数是潜在功能关联分数，不是概率、独立预测准确率或已验证因果功能。',
 '',
 '## 来源与未完成事项','',
 '- [作者sd.pl](https://github.com/hanlinqian/TBNnetwork/blob/'+COMMIT+'/sd.pl)：第20–36行原始计分，README给出1/0.01。六份本地原件与同一提交Git blob完全一致。',
 '- [QTG-Miner原文](https://doi.org/10.1038/s41467-023-41022-1)，PMID37633966，PMC10460418；Methods“ML and SD algorithms…”原文XML与摘录保存在sources。',
 '- 未重训ML、未重算历史100轮模型、未加GO/Domain或新增融合；仅补算原式所需且无缓存的距离≤2列。',
 '- 原论文标签/图示/网络版本差异未解决；带DEG/变异的12个QTL结果未重新计算；无匹配高置信基线；AGPv4区间注释缺失；语义复杂自然语言和正式网站端到端尚未验证。',
 '- **本轮复用QTG-Miner公开SD算法，不能证明与MaizeNetome网站QTGFinder内部评分相同。**',
 '',
 f'独立复算{checked}个Recall条目，并核对确定/可能命中、唯一键、固定分母与零分弃权；{len(src)}份输入SHA256未变。完整逐基因评分核验、种子角色、逐折分数与排名区间均保留。']
 (O/'summary.md').write_text('\n'.join(lines),encoding='utf-8')
 js('independent_verification.json',{'status':'PASS','public_score_verification':verify,'recomputed_Recall_entries':checked,'per_fold_unique_keys':len(keys),'positive_unique_keys':len(pkeys),'historical_hashes_checked':len(src),'macro_micro':macro,'comparable_folds':len({(r['cohort'],r['trait'],r['fold']) for r in paired}),'API':api_check,'code_sha256':{str(p.relative_to(O)):sha(p) for p in [O/'integration_api.py',*sorted((O/'code').glob('*.py'))]},'new_model_fits':0,'new_fusions':0})
 js('environment.json',{'python':sys.version,'executable':sys.executable,'platform':platform.platform(),'original_commit':COMMIT,'weights':[1,.01],'percent_budget':'floor(p*N_evaluation_space)','tie_rule':'exact hundredth score groups; expected and definite separately','zero':'unranked','random_seed':'NA deterministic; frozen original splits untouched'})
 needed=['summary.md','source_manifest.csv','original_score_verification.csv','seed_manifest.csv','per_fold_metrics.csv','positive_rank_bounds.csv','trait_metrics.csv','method_comparison.csv','prediction_examples.csv','integration_api.py','run.log']
 for name in needed:assert (O/name).exists() and (O/name).stat().st_size>0
 print('FINAL_VERIFIED',json.dumps({'evaluated_folds':len(evaluated),'traits':distinct_traits,'cohorts':dict(cohorts),'checked_recalls':checked,'author_max_error':verify['max_author_error'],'paired_folds':len({(r['cohort'],r['trait'],r['fold']) for r in paired})}),flush=True)
 print('MACRO_MICRO',json.dumps(macro,ensure_ascii=False),flush=True)
if __name__=='__main__':main()
