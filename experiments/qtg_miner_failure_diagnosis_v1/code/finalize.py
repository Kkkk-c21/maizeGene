"""Independent read-only validation and concise Chinese synthesis; no scoring runs."""
from common import *
import pandas as pd
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score

checks=[]
def check(name, condition, details=''):
 checks.append({'check':name,'pass':bool(condition),'details':details})
 assert condition,(name,details)
def md(df):
 cols=list(df.columns)
 def cell(x):return f'{x:.4f}' if isinstance(x,(float,np.floating)) else str(x)
 return '| '+' | '.join(cols)+' |\n| '+' | '.join(['---']*len(cols))+' |\n'+'\n'.join('| '+' | '.join(cell(x) for x in row)+' |' for row in df.itertuples(index=False,name=None))

states={k:load(O/'cache'/f'D{k}_state.json') for k in range(1,7)}
check('six_modules_completed',all(v['status'].startswith('COMPLETE') for v in states.values()))
tables={n:pd.read_csv(O/(n+'.csv')) for n in ['original_fig2c_reproduction','original_sd_holdout_metrics','tbn_seed_comparison','seed_count_sensitivity','positive_gene_failure_diagnosis','failure_reason_summary','network_confidence_comparison','candidate_space_comparison','version_mapping_impact']}
manifests={}
for k in range(1,7):
 for r in read(O/f'input_manifest_D{k}.csv'):
  if r['path'] in manifests:check('consistent_input_hash_'+Path(r['path']).name,manifests[r['path']]['sha256']==r['sha256'])
  manifests[r['path']]=r
unchanged=[]
for r in manifests.values():
 ok=sha(r['path'])==r['sha256'];unchanged.append(ok)
check('all_registered_inputs_unchanged',all(unchanged),str(len(manifests)))
save('input_manifest.csv',manifests.values())
sources=[]
for r in read(OLD/'source_manifest.csv'):
 if Path(r['path']).exists():
  check('previous_source_hash_'+Path(r['path']).name,sha(r['path'])==r['sha256'])
  sources.append(r)
receipt=load(O/'sources/agpv4_annotation_receipt.json')
check('downloaded_annotation_receipt_hash',sha(O/'sources/Zea_mays.AGPv4.36.gff3.gz')==receipt['sha256'])
for p in sorted((O/'sources').iterdir()):
 if not p.is_file():continue
 url=receipt['url'] if p.name.endswith('.gff3.gz') else 'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10460418/supplementaryFiles'
 sources.append(dict(path=str(p),role='new official download/extracted source or derivation metadata',url=url,bytes=p.stat().st_size,sha256=sha(p)))
save('source_manifest.csv',sources)

labels=native_labels();nativepos={g for g,y in labels.items() if y==1}
source=pd.read_csv(T/'inputs/tbnresult_57pos_weight_1_0.01.txt',sep='\t',header=None,names=['gene','score','label'])
check('author_raw_unique30966',len(source)==30966 and source.gene.is_unique)
recon=source[source.score.gt(0)].groupby('label').size().to_dict()
check('uniform_positive_score_filter_52_62_26044',recon=={'0':62,'1':52,'Background':26044},str(recon))
effects=tables['original_fig2c_reproduction'];er=effects[(effects.record_type=='effect')&(effects.cohort=='all_original_scores')&(effects.comparison=='positive_vs_weak_control')].iloc[0]
lab=source[source.label.isin(['0','1'])]
check('independent_AUC',np.isclose(roc_auc_score(lab.label.eq('1'),lab.score.round(2)),er.ROC_AUC,atol=1e-13))
splits=load(O/'cache/author_holdout_splits20.json')
check('20_splits45_12_disjoint',len(splits)==20 and all(len(s['train'])==45 and len(s['test'])==12 and set(s['train']).isdisjoint(s['test']) and set(s['train'])|set(s['test'])==nativepos for s in splits))
# Independent interval formula from author distances for one complete holdout.
d=pd.read_csv(track(T/'inputs/sd-slimiolow-57tbnposgenes.txt','independent cached distance verification'),sep='\t',index_col=0)
s=splits[0];dist=d[s['train']].to_numpy();score=pd.Series(100*(dist==1).sum(1)+(dist==2).sum(1),index=d.index).drop(s['train']);bounds=[];ind={}
for k in [50,100,500,1000]:
 hits=0
 for g in s['test']:
  x=score[g]
  if x>0:
   greater=int((score>x).sum());equal=int((score==x).sum());hits+=max(0,min(equal,k-greater))/equal
 ind[k]=hits/12
hold=tables['original_sd_holdout_metrics'];first=hold[hold['repeat']==1].iloc[0]
descriptive=effects[effects.record_type=='descriptive_retrieval'].iloc[0]
check('holdout_round1_independent_tie_formula',all(np.isclose(ind[k],first['Recall@'+str(k)],atol=1e-13) for k in ind),str(ind))
diag=tables['positive_gene_failure_diagnosis'];comp=diag[diag.evaluation_status=='COMPUTED121'];na=diag[diag.evaluation_status!='COMPUTED121']
check('fold_gene_unique',not diag.duplicated(['trait','cohort','fold','gene_id_v5']).any())
check('computed121_209_records',len(comp)==209 and comp[['trait','cohort','fold']].drop_duplicates().shape[0]==121)
check('q_formula_for_scored_genes',np.allclose(comp.loc[comp.score.notna(),'score'],comp.loc[comp.score.notna(),'N1']+.01*comp.loc[comp.score.notna(),'N2']))
check('one_primary_reason_each',diag.main_reason.notna().all())
check('positive_ranks_valid',bool(((comp.rank_min.dropna()>=1)&(comp.rank_max.dropna()>=comp.rank_min.dropna())).all()))
folds,valid=old_folds();bykey={(f['cohort'],f['trait'],f['fold']):f for f in folds}
for key,g in comp.groupby(['cohort','trait','fold']):
 f=bykey[key];check('test_set_'+str(key),set(g.gene_id_v5)==set(f['test']) and int(g.original_test_denominator.iloc[0])==f['original_n'])
 check('train_test_disjoint_'+str(key),set(f['train']).isdisjoint(f['test']))
check('NA_no_seed_preserved',na.N1.isna().all() and na.score.isna().all() and na.effective_reference_seeds.eq(0).all(),str(len(na)))
seed=tables['seed_count_sensitivity'];computedseed=seed[seed.status=='COMPUTED']
check('seed_candidates_fixed',computedseed.candidate_count.nunique()==1 and int(computedseed.candidate_count.iloc[0])==44299)
for _,r in computedseed.iterrows():
 check('seed_test_exclusion',set(states[2]['fixed_test_fold']['test']).isdisjoint({load(MN/'cache/strict_identity.json')['v4_to_v5'][x] for x in json.loads(r.reference_genes)}))
check('seedcount_large_sizes_NA',set(seed.loc[seed.status.eq('NA_INSUFFICIENT_QUALIFIED_POOL'),'requested_n'])=={5,10,20,30,40})
net=tables['network_confidence_comparison'];nf=net[net.record_type.eq('fold')]
check('network484_records',len(nf)==484 and nf.status.eq('COMPUTED').all())
for key,g in nf.groupby(['cohort','trait','fold','space']):
 check('paired_network_inputs_'+str(key),g.requested_reference_ids.nunique()==1 and g.test_denominator.nunique()==1 and g.candidate_count.nunique()==1)
scope=tables['candidate_space_comparison'];ss=scope[scope.record_type=='frozen_scope'];qtl=scope[scope.record_type=='published_QTL_fixed7']
for key,g in ss.groupby(['cohort','trait','fold']):
 check('fixedK_scope_invariance_'+str(key),all(g['Recall@'+str(k)].max()-g['Recall@'+str(k)].min()<1e-12 for k in [50,100,500,1000]))
check('seven_real_QTL_four_scopes',len(qtl)==28 and qtl.test_inside_published_interval.astype(str).str.lower().eq('true').all())
check('allseven_QTL_not_author_seed',set(qtl.test_gene).isdisjoint(nativepos))
check('D5_no_distance_recompute',states[5]['distance_recomputations']==0)
mapping=tables['version_mapping_impact'];mv=mapping[mapping.record_type=='matched_version_control']
check('same_mappable_test_counts_per_round',mv.groupby('repeat').test_denominator.nunique().eq(1).all())
for _,g in mv.groupby('repeat'):
 check('fullV5_vs_network_fixedK_equal',all(np.isclose(g[g.condition=='V5_full44303_background']['Recall@'+str(k)].iloc[0],g[g.condition=='V5_strict_network_background']['Recall@'+str(k)].iloc[0]) for k in [50,100,500,1000]))
check('mapping_57_records_preserved',len(mapping[mapping.record_type=='author_positive_mapping'])==57)
for name in ['Fig2c_score_positive_reconstruction.png','failure_reason_distribution.png','network_confidence_comparison.png','real_QTL_candidate_scope.png']:
 p=O/'figures'/name;check('figure_saved_'+name,p.exists() and p.stat().st_size>10000)

priority=nf[(nf.space=='full_v5')&(nf.cohort=='v03_source_grouped_exploratory')&nf.trait.isin(['kernel_development','tassel_branch_number','days_to_anthesis'])]
priority_summary=priority.groupby(['trait','layer'])[['Recall@50','Recall@500','Recall@1000','candidate_recall','positive_score_candidates']].mean().reset_index()
holdsum=hold[['Recall@50','Recall@100','Recall@500','Recall@1000','Recall@1pct','Recall@5pct','Recall@10pct','Recall@20pct','Recall@30pct']].agg(['mean','std']).T.reset_index(names='metric')
seedsummary=computedseed.groupby(['record_type','group','requested_n'])[['Recall@50','Recall@500','Recall@1000','candidate_recall']].mean().reset_index()
qshow=qtl[qtl.scope=='D_real_published_QTL'][['case','test_gene','candidate_count','rank_min','rank_max','rank_percentile_min','rank_percentile_max']]
ms=mapping[mapping.record_type!='author_positive_mapping'].groupby(['record_type','condition'])[['effective_train_n','test_denominator','Recall@50','Recall@500','Recall@1000']].mean().reset_index()
reason=comp.main_reason.value_counts().rename_axis('main_reason').reset_index(name='n');reason['fraction']=reason.n/len(comp)
unique_seeds={str(n):computedseed[(computedseed.record_type=='seed_count')&(computedseed.requested_n==n)].reference_genes.nunique() for n in [1,3]}
jsondata={'status':'PASS','checks':checks,'checked_input_files':len(manifests),'all_input_hashes_unchanged':True,'validation_type':'independent arithmetic and structural checks, not scientific independent validation','D1_round1_independent_Recall':ind,'seedcount_distinct_subsets':unique_seeds,'code_sha256':{p.name:sha(p) for p in (O/'code').glob('*.py')},'output_rows':{k:len(v) for k,v in tables.items()}}
js('independent_verification.json',jsondata)

report=f'''# QTG-Miner预测性能差距诊断 V1

## 核心结论
精确复现SD公式不等于复现独立预测效能。公开57种子全量评分中，57作者正例对63作者弱对照的描述性ROC-AUC为 **{er.ROC_AUC:.4f}**。论文约0.93的结果属于NN机器学习评价，不能转移到SD全基因组预测。当前低头部召回同时受二跳弱信号、种子组成、网络覆盖、候选范围和大量同分影响，不能归为单一程序错误。

## D1：原作者评价与新留出诊断
对原始30966行评分统一保留Score>0，精确得到Fig2c对应 **52正例、62弱对照、26044背景**。这是一致规则的数值重建，无人为逐基因删除。官方Source Data工作簿没有Fig2c页，因此不能称已获得作者原始绘图命令或完成图中P值逐项核验。全量为57/63/30846；补充表11明确ML准入标记为32正例、55对照，解释了与SD标签57/63的差异。

使用全部57种子的结果仅是描述性：正例/弱对照AUC {er.ROC_AUC:.4f}，Cohen d {er.Cohens_d:.4f}，双侧等方差Student t检验P={er.two_sided_Student_p:.6g}。同批57正例的描述性R@50={descriptive['Recall@50']:.2%}、R@500={descriptive['Recall@500']:.2%}、R@1000={descriptive['Recall@1000']:.2%}，不属于独立预测。均值差异显著不意味着排序区分能力强；背景未标注，亦非真实阴性。所有对照的AUC、Cliff差异及统计检验见original_fig2c_reproduction.csv。

新增诊断固定随机种子20261129，仅划分57个阳性，20轮，每轮45训练/12留出；20%的57向上取整为12。这不是论文原SD评价，也不是历史46/11混合标签划分。训练种子排除出候选，零分弃权，不按ID打破同分。

{md(holdsum)}

每轮分母12、原始网络候选30921。并列组[a,b]在TopK中的期望命中为clip((K-a+1)/(b-a+1),0,1)，同时保留确定/可能命中和实际同规模随机基线。随机R@50={hold['random@50'].mean():.3%}、R@500={hold['random@500'].mean():.3%}；模型平均为随机约{hold['enrichment@50'].mean():.2f}倍及{hold['enrichment@500'].mean():.2f}倍，说明有排序信号，但绝对头部召回仍低。全部20轮名单已冻结于cache/author_holdout_splits20.json。

## D2：种子数量和组成
当前严格TBN功能标签11个，作者57个与之仅重叠3个。依据已有逐条玉米实验及目标端点审校，作者池中可直接按同一严格标准准入的仅vt2、spi1、UB3；其他作者标签保留，未重新升级。固定已冻结来源分组block_01_01的7个测试基因，排除其论文来源后，A当前严格池4个、B作者端点合格池3个、C核实并集4个；A=C。候选44299，所有比较完全一致，测试基因均未作为参考。

{md(seedsummary)}

1和3种子规模各重复100次，但实际分别仅{unique_seeds['1']}及{unique_seeds['3']}种不同子集；B的3种子对照实际始终同一组合。它们不是100个独立生物学重复。5/10/20/30/40规模因合格池不足全部NA。同数量下B在该固定测试集R@500高于A抽样均值，但Top50均为0；增加到4种子并未改善头部。证据支持“组成和竞争背景重要”，不支持“种子越多越好”或对未经审校57个作者基因作严格标签结论。

## D3：121折逐基因失败归因
计算完成121折、209条折—测试基因记录；另有53个无有效种子划分，保留{len(na)}条NA测试记录，不与有效结果混合。主原因按顺序互斥，成功以确定Top500为阈值；二跳基因遇边界并列时主记F5、另记F7，不重复累加。

{md(reason)}

F1映射失败；F2网络无覆盖；F3无有效参考；F4大于二跳或不可达；F5仅二跳支持；F6已有一跳但500个以上竞争基因更高；F7跨Top500边界同分；H0确定命中。完整表保存精确最短距离、N1/N2、节点度数、同分组、严格更高分基因数及高度数竞争实例。逐性状和去重性状—基因统计见failure_reason_summary.csv，不能把209条展开记录当209个独立基因。

在不超过57个种子的本轮设置中，纯二跳分数最多0.57，始终低于一个一跳带来的1分；少种子时分数还更离散。这是原公式本身的优先级，不是实现错误。较多F5及大量同分说明“有网络信息”并不意味着能进入很小的TopK。高度数竞争仅为描述性证据，未宣称因果归因。

## D4：highconf与lowconf
原论文Methods写highconf，公开仓库矩阵/文件名指向lowconf，差异仍保留。固定同一请求种子、测试、参数，缺失高置信种子不替换；两网络均按无向无权、移除自环后计算。全部121折分别输出完整44303空间和两网共同覆盖空间；未覆盖测试仍在原分母。

{md(net[net.record_type=='network'][['layer','nodes','undirected_nonself_edges','degree_median','degree90pct','degree_max','strict_v5_coverage']])}

优先三性状在扩展来源分组各5折、完整V5空间的均值：

{md(priority_summary)}

highconf在籽粒部分头部指标较高，但TBN的R@500下降到0，DTA二跳覆盖显著下降。不存在所有性状统一占优的网络，不能事后选各性状最好网络再宣称改进。

## D5：候选范围能解释什么
121折完全复用已存评分，不重新求距离。完整V5、严格网络、正分集合三个范围中，**121/121折的固定R@50/100/500/1000均相同**：零分及无覆盖基因原已弃权，删去它们不改变正分排序。Top百分比预算则随候选分母改变，必须分开解释。

另用论文Supplementary Data1真实V4 QTL坐标和论文版本AGPv4.36 GFF，复核7个克隆基因；这7个不在57参考种子中。没有围绕测试基因人工构造窗口。此组是原研究回顾性案例，单独报告，不与121折混合；只比较SDg，未添加原SDw的DEG/变异奖励。

{md(qshow)}

七基因在原始注释全基因空间均不进Top1000；进入真实49–277个候选的QTL区间后，6/7确定进入Top50，7/7进入Top500。但区域内排名仍为第6至109–113名，排名百分位没有一致改善，SDg并未精确识别因果基因。区域内正分候选只有38–164，Top500超过全部区域候选总数，本身不能衡量头部区分能力；按实际正分输出规模在完整区间随机抽取的期望为59.21%–77.55%。真实区间减少竞争能够解释很大的固定TopK表面差距，却不能消除区域内排序不足。每行保存原始区间、分母、同分、百分位及实际预算随机期望。

## D6：V4到V5的损失
原网络30966节点中严格映射22823（{22823/30966:.2%}），8143不保留；57作者正例中严格一对一50，另2多对一、4一对多、1未映射。所有原ID及异常类别保留。未将映射后的子图重新建图，始终在完整V4图计算，随后投影到V5，以免混入拓扑改变。

{md(ms)}

20轮平均45参考减少到39.7个；同原生候选、同12测试的种子损失对照R@500仍8.75%，R@1000由15.25%降为14.86%。这只表示本组对照的有限影响，不能推断无映射损失。测试平均仅10.3/12可严格映射，未映射名单单独列出。相同可映射种子/测试下，移除未映射竞争背景使条件R@500从10.42%变为11.75%；恢复原12测试分母后，V5该指标10.00%。条件分母与原始分母不可混用。保留基因的原始SD分数不因映射改变，排名变化来自候选背景及种子/测试损失的分离效应。

## 已确认、受支持解释及未解决项
- **已确认**：原评分可精确复现；图2c数量可由统一正分过滤重建；NN AUC不能充当SD留出性能；多数有效折测试记录仅二跳；固定K不能仅靠去掉零分改善；真实QTL范围显著降低竞争；严格映射存在明确损失；两置信网络有性状依赖的取舍。
- **有证据支持的解释**：参考池组成、纯二跳弱贡献及粗粒度同分限制头部排序，广泛候选空间放大竞争；高度数候选可能参与竞争，不能仅凭相关性认定它是唯一原因。
- **待核实/限制**：作者Fig2c原始逐基因绘图源及过滤命令没有公开于所获SourceData；作者57正例尚未全按同一严格端点重新审校，因此大种子规模严格组成对照NA；论文highconf与仓库lowconf使用差异未被消解；未复现SDw的表达/变异组合奖励；不存在新的独立外部验证，本轮不优化模型。

## 校验与来源
独立校验通过{len(checks)}项；合并输入清单{len(manifests)}份文件SHA256在本轮前后保持一致。额外用作者距离矩阵与独立同分区间公式核对首轮4项Recall，并独立核算AUC。该技术校验不等同于科学独立验证。原始失败日志保留（GFF首次解析头断言失败、依据真实header最小修复后成功）；未更换输入版本。

论文：[QTG-Miner，Nature Communications 2023](https://doi.org/10.1038/s41467-023-41022-1)；代码：[TBNnetwork固定提交](https://github.com/hanlinqian/TBNnetwork/tree/a1ba9a2a0668c56d477d295c660b4a66ef64da57)；[Europe PMC官方补充包](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10460418/supplementaryFiles)；[Ensembl Plants AGPv4.36注释](https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-36/gff3/zea_mays/Zea_mays.AGPv4.36.gff3.gz)。所有新下载文件仅位于本实验目录。

结论：当前应保留“已知种子驱动的网络功能关联与QTL候选辅助排序”的定位，不能把全种子分布差异或区域缩小后的高Recall解释为全基因组独立预测准确率。本轮诊断到此停止。
'''
(O/'summary.md').write_text(report,encoding='utf-8')
# Final log keeps all module logs rather than replacing them.
parts=[]
for n in ['fetch_sources.log','annotation_fetch.log','annotation_parse_retry.log','D1_D2_run.log','D3_D4_run.log','D5_D6_run.log']:
 if (O/n).exists():parts.append('['+n+']\n'+(O/n).read_text(encoding='utf-8-sig',errors='replace'))
(O/'run.log').write_text('\n'.join(parts)+f'\nFINAL VERIFICATION PASS: {len(checks)} checks, {len(manifests)} hashes unchanged\n',encoding='utf-8')
print('INDEPENDENT_VERIFICATION_PASS',len(checks),'checks;',len(manifests),'input hashes unchanged',flush=True)
print(holdsum.to_string(index=False));print(priority_summary.to_string(index=False));print(qshow.to_string(index=False));print('REPORT',O/'summary.md')
