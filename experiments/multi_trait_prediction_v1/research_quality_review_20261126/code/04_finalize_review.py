from common import *
import difflib
O=M/'research_quality_review_20261126';F=M/'prediction_failure_audit_v1';V=M/'fusion_validation_feasibility_v2';H=M/'plant_height_data_preparation_v1';(O/'audit').mkdir(exist_ok=True)
put(O/'audit/finalization_initial_error.txt',"Initial script-writer failed before executing analysis: SyntaxError invalid character U+FF1B, caused by nested triple-single-quote strings. Minimal repair: write the unchanged finalizer directly with a literal PowerShell here-string. One retry only.\n")
def revise(p,new):
 old=p.read_bytes();b=new if isinstance(new,bytes) else new.encode('utf-8')
 if old==b:return
 archive=O/'audit/initial_reporting_versions'/p.relative_to(M);archive.parent.mkdir(parents=True,exist_ok=True)
 if not archive.exists():archive.write_bytes(old)
 diff=''.join(difflib.unified_diff(old.decode('utf-8-sig').splitlines(True),b.decode('utf-8').splitlines(True),fromfile=str(p)+' before',tofile=str(p)+' corrected'))
 dp=O/'audit/initial_reporting_versions'/(str(p.relative_to(M)).replace('\\','__').replace('/','__')+'.diff');dp.parent.mkdir(parents=True,exist_ok=True)
 if not dp.exists():dp.write_text(diff,encoding='utf-8')
 p.write_bytes(b)
fd=F/'tables/missed_vs_recovered_network_support.csv';d=pd.read_csv(fd,keep_default_na=False);d.loc[d.method.isin(['RA_twohop','SD_author','LR_L2']),'positive_function_score_appearances']='';revise(fd,d.to_csv(index=False))
for fn in ['kernel_failure_analysis.md','tbn_failure_analysis.md']:
 p=F/fn;lines=p.read_text(encoding='utf-8').splitlines()
 for i,line in enumerate(lines):
  if line.startswith('|RA_twohop|') or line.startswith('|SD_author|') or line.startswith('|LR_L2|'):
   cells=line.split('|')
   if len(cells)==9:cells[-2]='NA';lines[i]='|'.join(cells)
 revise(p,'\n'.join(lines)+'\n\n注：RA与TBN未构建该功能评分，功能项为NA，不能解释为缺失功能或数值0。\n')
for p in [O/'code/01_failure_audit.py',F/'code/failure_audit.py']:
 s=p.read_text(encoding='utf-8').replace("if 'function_score' in z else None","if 'function_score' in z and z.function_score.notna().any() else None");revise(p,s)
hp=H/'plant_height_label_inventory.csv';inv=pd.read_csv(hp,keep_default_na=False);inv=inv.rename(columns={'reported_QTL_interval':'reported_QTL_raw_field'});inv['QTL_interval_start_verified']='';inv['QTL_interval_end_verified']='';inv['QTL_raw_field_status']=inv.reported_QTL_raw_field.map(lambda x:'missing_placeholder' if str(x).strip() in {'','-','NA','nan'} else 'unverified_raw_not_causal_interval');revise(hp,inv.to_csv(index=False))
p=H/'preparation_summary.json';hs=json.loads(p.read_text(encoding='utf-8'));hs.pop('source_QTL_interval_nonblank_rows',None);hs['raw_QTL_placeholder_dash_records']=112;hs['verified_QTL_interval_records']=0;hs['QTL_interval_status']='112nonemptyrawfieldsareall dashplaceholders, noactualintervalsimported';revise(p,json.dumps(clean(hs),ensure_ascii=False,indent=2))
for p in [O/'code/03_plant_height_preparation.py',H/'code/plant_height_preparation.py']:
 s=p.read_text(encoding='utf-8').replace("'reported_QTL_interval':z['original_reported_qtl']","'reported_QTL_raw_field':z['original_reported_qtl']").replace("'source_QTL_interval_nonblank_rows':int(e.original_reported_qtl.ne('').sum())","'raw_QTL_placeholder_dash_records':int(e.original_reported_qtl.eq('-').sum()),'verified_QTL_interval_records':0");revise(p,s)
master=P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0/papers_master.csv';fields=pd.read_csv(master,nrows=0).columns.tolist();js(V/'tables/temporal_metadata_audit.json',{'gene_embedding_createdAt':'2026-08-16T16:45:52','annotation_release':'20260719','paper_master_columns':fields,'paper_time_fields':[x for x in fields if x in ['year','publication_date','pub_date','retrieved_at']],'exact_publication_date_available':False,'retrieved_at_is_not_publication_date':True,'known_label_primary_study_dates_complete':False,'GO_namespace_parent_DAG_available':False,'PPTO_ontology_is_NOT_GO_parent_DAG':True,'reencoding_scale':'exact scientificallyminimalcount unknownuntilsource/ontologyaudit; fullcommonuniverseup_to44303; no reencodingrun'})
put(V/'tables/reencoding_cost_boundary.md','# 重编码规模边界\n\n当前没有可证明完整的最小受污染文档清单。已映射标签卡片筛查只是下界，不能只重编码47/38个或62/57个阳性。移除旧神经卡片通道则重编码需求为0，但新检索仍须来源与目标屏蔽审计；保留神经通道需按统一规则处理所有比较文档，最多44303基因。先做20文档来源审核，不输出预测性能。GO后代闭包和逐基因来源未齐，无法给出科学有效的更小精确数量。\n')
license_rows=[{'resource':'existingGWASAtlasmaizesnapshot','source':'https://ngdc.cncb.ac.cn/gwas/download','local_path':str(P/'experiments/gene_trait_v1/height_ranker_v0_1/inputs/gwas_association_result_for_maize.txt.gz'),'license_status':'explicitlicense notfoundinreviewedlocalmanifest/report, redistributionunconfirmed','download_this_run':False},{'resource':'existingMaizeGDBGO/Domain/expression','source':'retaineddataset_release/sourceIDs','local_path':str(P/'data/maizegdb'),'license_status':'notindependentlyverifiedthisrun','download_this_run':False},{'resource':'functionalpaperPubMedmetadata','source':'PMID25465405/31834482/39823309','local_path':str(H/'references/light_source_verification.json'),'license_status':'publicmetadatareadonly, nofulltextredistribution','download_this_run':False}];csv(H/'tables/data_source_and_license_status.csv',pd.DataFrame(license_rows))
put(H/'tables/QTL_and_label_scope_notes.md','# 标签和区间口径\n\n4469是记录数，不是因果基因数。旧4464条中3条功能案例对应3基因；GWAS B级42条对应39个关联候选、38可严格进网。428条C级及3726条U级GWAS记录不升级为阳性。补充5条包括br2另一论文、双靶联合干预、研究级GWAS及表达数据集，不重复增加P1单基因。\n\n原original_reported_qtl非空112条全部是“-”占位符，已保留raw字段，确认QTL区间为0。SNP坐标不是QTL区间，关联候选不是因果基因。\n')
coverage=pd.read_csv(F/'network_coverage_comparison.csv');fold=pd.read_csv(F/'tables/fold_positive_network_support.csv');rank=pd.read_csv(F/'tables/heldout_rank_and_support_diagnostics.csv');unmapped=pd.read_csv(V/'tables/unresolved_known_labels_exact_reasons.csv');phcov=pd.read_csv(H/'plant_height_network_coverage.csv');ph=pd.read_csv(H/'plant_height_label_inventory.csv',keep_default_na=False)
assert coverage.known_positive.sum()==119 and coverage.network_covered.sum()==119 and len(fold)==2800
for trait,m,pos in [('kernel','N',17),('kernel','NF',17),('kernel','LR_PU',17),('kernel','RA_twohop',17),('TBN','SD_author',11),('TBN','LR_L2',11)]:
 z=rank[(rank.trait==trait)&(rank.method==m)];assert len(z)==100*pos and z.groupby('repeat').size().eq(pos).all() and not z.duplicated(['repeat','gene_id_v4']).any()
tbn=rank[rank.trait.eq('TBN')];assert set(tbn[tbn.hit_display_50].gene_id_v4)=={'Zm00001d033859'}
assert len(unmapped[unmapped.trait.eq('kernel')])==2 and len(unmapped[unmapped.trait.eq('TBN')&unmapped.label.eq(1)])==4 and len(unmapped[unmapped.trait.eq('TBN')&unmapped.label.eq(0)])==4
assert len(ph)==4469 and set(ph.QTL_interval_start_verified)=={''} and hs['direct_function_unique_genes']==3
assert phcov[phcov.group.eq('direct_function_cases')].strict_network_covered.iloc[0]==2 and phcov[phcov.group.eq('legacy29_weak_GWAS_training_seeds')].strict_network_covered.iloc[0]==29
protected=[K/'candidate_ranking_20261125_v1/cache/full_binary_undirected_no_selfloops.npz',K/'candidate_ranking_20261125_v1/validation/splits_100.json',K/'kernel_lr_reranking_v3/validation/per_repeat_metrics.csv',K/'kernel_twohop_RA_v5/validation/RA_heldout_ranks_1700.csv',M/'tassel_branch_number_INM_v1/validation/test_positive_ranks.csv',M/'tassel_branch_number_INM_v1/validation/splits_100.json',R/'rag_gene_ranking_v2/results/A0_A1_all44303.csv',P/'experiments/gene_trait_v1/height_ranker_v0_2/ranker.py',P/'experiments/gene_trait_v1/height_ranker_v0_2/v0_2_run_manifest.json',P/'experiments/gene_trait_v1/height_ranker_v0_1/height_trait_evidence.csv',P/'embeddings/maize-gene-emb-768-full/maize_gene_emb.npy'];js(O/'audit/protected_input_current_hashes.json',{str(p):sha(p) for p in protected})
checks={'status':'PASS','known_positive_network_coverage':'62/62kernel,57/57TBN','old100roundmodels_or_scores_rerun':False,'heldout_rank_rows_checked':len(rank),'fold_support_rows':len(fold),'TBN_unique_Top50_ID':'Zm00001d033859','mapping_failures_retained':10,'height_inventory_records':len(ph),'QTL_placeholders_not_counted_as_intervals':True,'unassessed_function_scores_kept_missing':True,'height_direct_cases_strict_network_eligible':2,'height_legacy29_weak_seeds_network_eligible':29,'sealed_labels_opened':False,'newEmbedding_or_fusion_metrics_generated':False,'reporting_normalizations':'onlynewoutputs: missingfunctioncolumnsNA anddashQTLplaceholders; initialversionsanddiffspreserved','no_independent_repeat_p_tests':True};js(O/'audit/quality_checks.json',checks)
status='''# MaizeGene科研质量复核：三项任务汇总

三项审计与准备任务完成；严格融合预测验证、株高监督模型训练因前提不足未执行。没有重跑100轮、重建Embedding或生成株高新排名，没有打开封存测试标签。

## 一、为什么Top50找回率低

全部已知阳性在网内：籽粒62/62、TBN57/57，不是大规模节点覆盖失败。

|性状|有其他阳性一跳连接|仅二跳|更远但连通|与其他阳性不可达|
|---|---:|---:|---:|---:|
|籽粒62基因|37|23|2|0|
|TBN57基因|24|28|4|1|

实际逐轮：籽粒1700次留出出现中894有一跳、734仅二跳、72更远；TBN1100次中444有一跳、557仅二跳、80更远、19不可达。两性状阳性均无零度节点；TBN不可达阳性没有其他阳性参考，不能称孤立节点。

籽粒N/NF/LR/RA的Top50独立找回数分别3/5/5/2。LR的1684次未命中里仍有878次一跳支持、1506次正功能相似性。没有一跳是N的限制，但大量有证据者仍未进头部，不能仅用缺边解释；RA扩大至二跳也未解决。

TBN SD和LR都只找回Zm00001d033859。该基因被留出17次，SD展示命中15次，LR17次；SD期望命中14.857142857/1100=1.350649%，LR17/1100=1.545455%。每轮分母11、候选30870均核实，边界并列解释SD的数字差异，不是错误过滤。该基因度数1123，未命中记录度数中位44，仅为描述性差异，不构成因果证明。SD的1085次未命中里429有一跳、557有二跳；信息不全不是全部原因。

原v4评价保留全部阳性，不受v5映射失败影响。TBN63作者对照没有可确认的逐基因阴性实验定义，限制LR解释。100轮是相关的重复划分，未做100独立实验显著性检验。现有证据不足以把失败归结为单一网络错误、微效基因或标签错误。

## 二、融合还缺什么才能证明有效

目前只可合法报告Level1已有知识检索，以及复用网络单路标签隔离评价。Level2目标知识屏蔽和Level3外部/时间外验证均未通过。

- 旧向量已编码GO/功能/PMID标题。屏蔽BM25关键词不能清除知识，需要移除旧神经通道或统一重编码改变的比较文档，不能只处理阳性。
- 缺逐基因阳性与对照原始研究、版本化GO后代DAG/namespace、论文排除清单、证据时间/版本和新独立标签。
- 卡片向量2026年创建，注释2026年快照，不能用于早年发现并声称时间外预测。paper master有year和retrieved_at，没有精确发表日期；抓取日期不是发现日期。
- 籽粒Zm00001d015912未在原MaizeMine导出；Zm00001d052450一对多到Zm00001eb196310/196320。每轮严格v5测试阳性15–17；TBN8–11（原分母11）。不得静默排除后沿用原分母。
- 最终非种子融合表不含测试阳性，不能计算留出Recall。当前没有新融合Recall/AP。

若仅允许一次低成本前置验证，优先TBN来源/屏蔽闸门：距离缓存和标签汇编论文可追溯，先做20文档来源审校；闸门不通过就停止。选择基于可追溯性，不是已有性能。

## 三、株高能否正式开始建模

可以进入探索性网络数据准备，尚不具备正式监督因果预测和独立评价条件。

旧v0.2是Top5 Domain/Ortholog/Pan相似性与覆盖组内百分位排序，29个GWAS弱种子。44303基因中38071可评分、6232弃权、37613探索候选。没有INM评分、LR训练或表达模态；源码、配置及输出哈希通过。旧榜仅组内有效，不可改名为INM全网株高排名，旧已揭示案例不可再当盲测。

准备4469条资源记录，而非4469阳性：既有功能案例3基因（fzt、br2、par1），严格反向映射进INM仅2个；par1旧模型分裂未强配。39个B级GWAS候选中38严格在网内；旧29弱训练种子全部进网，但不是29个因果阳性。原QTL字段112个非空值全部是“-”，确认导入QTL区间为0。

两个节间条件分别有22548/22453个正值记录，另有营养分生组织记录。原始零值、阈值、重复冲突、样本时期与测量来源未解决，暂不当定量模型特征。GO35主题术语、Domain14主题描述只作辅助，激素通路不自动构成株高阳性。

下一步：先补直接功能阳性和独立研究、成熟株高终点与群体隔离；再以冻结弱种子探索INM关联/SD、度数及随机基线；条件足够后才考虑LR/PU和RAG。当前没有新株高预测榜。

## 文件入口

- ../prediction_failure_audit_v1/：两性状报告、positive_gene_diagnostics.csv、network_coverage_comparison.csv和逐轮表。
- ../fusion_validation_feasibility_v2/：泄漏清单、精确映射原因、两性状可行性、三层协议和最小输入。
- ../plant_height_data_preparation_v1/：原型审计、标签清单、网络覆盖、模型计划、RAG配置及来源核查。
- 本目录critical_findings.md、next_experiments.md、blocked_tasks.md、codex_handoff.md和audit/quality_checks.json。
'''
put(O/'overall_status.md',status)
put(O/'critical_findings.md','# 核心科研问题\n\n1. 全部119阳性在网内，低Top50并非节点覆盖失败；方法支持范围和头部区分均有限。\n2. TBN两个Top50指标集中于同一个基因反复命中，不能理解成独立阳性覆盖扩大。\n3. 映射失败不影响原v4评价，却阻塞v5融合；2个籽粒和8个TBN标签失败有精确原因。\n4. 旧向量保留目标知识，关键词删除无效，需来源/时间隔离和独立标签。\n5. 株高3个P1案例仅2个严格进网；29弱GWAS种子不能冒充因果阳性，旧v0.2不是INM模型。\n6. QTL占位符不是区间；节间表达阈值/来源未齐，不是完整零值矩阵。\n')
put(O/'next_experiments.md','# 按优先级的下一步\n\nP0：TBN57/63逐基因原论文与对照定义；扩充独立株高功能阳性；映射歧义不强配；补版本化GO本体和证据时间。\n\nP1：TBN20文档来源/目标屏蔽审校，旧神经分量移出，未通过前不报融合性能；通过后预注册原第1划分及映射分母。株高先冻结P1/P2分层种子、按研究隔离，再比较网络关联/SD与度数随机基线。\n\nP2：足够独立标签后才做LR/PU、表达增量及RAG融合；统一处理确需重编码的比较集合；解决节间元数据、阈值与映射重复冲突。\n\n不依赖已复用100轮反复寻优，不把未知基因当真阴性。\n')
put(O/'blocked_tasks.md','# 未执行与原因\n\n- 严格融合Recall/AP：旧向量/GO目标知识、标签原论文来源未隔离；GO后代闭包、时间证据不足。\n- 时间外/外部验证：缺先于发现的完整快照与独立阳性集。\n- 株高监督模型：P1严格进网仅2例；P2不能替代P1；旧测试已揭示。\n- 定量表达接入：样本阶段、原始零/缺失、阈值、重复冲突及测量原ID来源缺失。\n- TBN对照阴性定义：仅0标签，未取得逐基因实验排除证据。\n\n这些是方法学阻塞，不通过重复调试或降低标准解决。独立盘点已完成。\n')
put(O/'codex_handoff.md',r'''# 继续工作入口

项目D:\cyq\maizeGene。新目录均在experiments\multi_trait_prediction_v1。先读本目录overall_status.md和audit/quality_checks.json，不重复原100轮。

- prediction_failure_audit_v1/tables/fold_positive_network_support.csv：2800阳性留出网络支持；positive_gene_diagnostics.csv：逐基因方法诊断。
- fusion_validation_feasibility_v2/tables/unresolved_known_labels_exact_reasons.csv：2籽粒+8TBN标签失败；config/target_masking_specification_v1.json：未认证的屏蔽规范。
- plant_height_data_preparation_v1/plant_height_label_inventory.csv：4469资源记录；plant_height_network_coverage.csv：P1/P2与旧种子分开；config/future_plant_height_RAG_queries.json仅配置。
- 本目录code/01_failure_audit.py、02_fusion_feasibility.py、03_plant_height_preparation.py、04_finalize_review.py保存代码。同目录输出拒绝覆盖不同内容；新计算先新版本目录并冻结协议。
- 图缓存kernel_development_INM_v1/candidate_ranking_20261125_v1/cache/full_binary_undirected_no_selfloops.npz；TBN作者距离tassel_branch_number_INM_v1/inputs/sd-slimiolow-57tbnposgenes.txt。
- 原MaizeMine输入kernel_development_INM_v1/final_MaizeMine_mapping_20261125_v1/inputs/genes_to_alias_ids.csv。

只读检查命令：

    Get-Content -LiteralPath 'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\research_quality_review_20261126\overall_status.md' -Encoding UTF8
    Import-Csv -LiteralPath 'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\fusion_validation_feasibility_v2\tables\unresolved_known_labels_exact_reasons.csv'

Python D:\cyq\maizeGene\.venv\Scripts\python.exe -B。不要打开sealed_test标签，不修改历史输入、网站、Neo4j、服务器、jxcgj。当前没有后台模型任务。
''')
put(O/'task_status.md','# 三项审计与准备：完成\n\n严格融合与株高监督训练因前提不足未执行，没有后台训练或新Embedding/预测榜。检查见audit/quality_checks.json。\n')
for root,log in [(F,'failure_audit_run.log'),(V,'fusion_feasibility_run.log'),(H,'height_preparation_run.log')]:put(root/'logs'/log,(O/log).read_bytes())
js(O/'audit/output_hashes.json',{str(p.relative_to(M)):sha(p) for root in [F,V,H,O] for p in root.rglob('*') if p.is_file() and p.name!='output_hashes.json' and p.suffix!='.log'})
print(json.dumps(checks,ensure_ascii=False,indent=2),flush=True);print('COMPLETE',O/'overall_status.md',flush=True)
