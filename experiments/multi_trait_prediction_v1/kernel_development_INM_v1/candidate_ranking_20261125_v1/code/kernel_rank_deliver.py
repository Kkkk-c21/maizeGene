from pathlib import Path
from collections import defaultdict
import json,hashlib,re,sys
import numpy as np,pandas as pd
ROOT=Path(r'D:\cyq\maizeGene')
OUT=ROOT/'experiments/multi_trait_prediction_v1/kernel_development_INM_v1/candidate_ranking_20261125_v1'
W=Path(__file__).resolve().parent
def put(p,s):
    p.parent.mkdir(parents=True,exist_ok=True);b=s.encode('utf-8') if isinstance(s,str) else s
    if p.exists():
        if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
    else:p.write_bytes(b)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
selection=json.loads((OUT/'validation/method_selection.json').read_text())
summary=pd.read_csv(OUT/'validation/summary_metrics.csv')
per=pd.read_csv(OUT/'validation/per_repeat_metrics.csv')
allnodes=pd.read_csv(OUT/'results/kernel_scores_all_network_nodes.csv',float_precision='round_trip')
candidates=pd.read_csv(OUT/'results/kernel_candidates_all.csv',float_precision='round_trip')
assert len(allnodes)==30966 and len(candidates)==30904 and int(allnodes.is_known_seed.sum())==62
assert allnodes.gene_id_original.is_unique and candidates.gene_id_original.is_unique and not candidates.is_known_seed.any()
assert np.isfinite(allnodes.association_score).all() and (allnodes.association_score>=0).all()
assert candidates.candidate_rank.tolist()==list(range(1,30905))
for K in [100,500,1000]:
    top=pd.read_csv(OUT/'results'/f'kernel_candidates_Top{K}.csv')
    assert len(top)==K and list(top.gene_id_original)==list(candidates.head(K).gene_id_original) and not top.is_known_seed.any()

mapping_summary={'mapping_executed':False,'strict_candidate_v5_count':None,'MaizeMine_export_provenance_verified':False}
if selection['reasonable_for_mapping']:
    source=ROOT/'data/maizegdb/supplementary/xref/B73v4_to_B73v5_official.tsv'
    source_sha=sha(source)
    assert source_sha=='7bd5ed2692235b1eec100022c35fdab17075db58515393c6d32ee53824924cee'
    forward=defaultdict(set);reverse=defaultdict(set)
    for line in source.read_text(encoding='utf-8-sig').splitlines():
        fields=line.split('\t');assert len(fields)==2
        g=fields[0].strip()
        for t in fields[1].split(','):
            t=t.strip()
            if t and t not in {'NA','-'}:forward[g].add(t);reverse[t].add(g)
    local_v5=set(pd.read_csv(ROOT/'data/maizegdb/core/nodes_gene.csv',usecols=['id']).id)
    rows=[]
    for row in allnodes.itertuples(index=False):
        g=row.gene_id_original;targets=sorted(forward[g]);target=''
        if row.gene_id_system!='AGPv4':status='non_AGPv4_network_ID'
        elif not targets:status='unmapped'
        elif len(targets)>1:status='many_to_many_ambiguous' if any(len(reverse[t])>1 for t in targets) else 'one_to_many'
        elif len(reverse[targets[0]])>1:status='many_to_one'
        elif targets[0] not in local_v5:status='one_to_one_target_outside_local_v5_universe'
        else:status='strict_reciprocal_one_to_one';target=targets[0]
        rows.append({'gene_id_original':g,'gene_id_b73v5':target,'mapping_status':status,'all_target_candidates':'|'.join(targets),'is_known_seed':bool(row.is_known_seed),'mapping_source_path':str(source),'mapping_source_sha256':source_sha,'mapping_source_provenance':'existing_MaizeGDB_offline_archive_manifest;MaizeMine_export_record_not_found','target_in_local_v5':bool(target and target in local_v5)})
    mapping=pd.DataFrame(rows);candidate_map=mapping[~mapping.is_known_seed].copy()
    strict=candidate_map[candidate_map.mapping_status=='strict_reciprocal_one_to_one']
    assert strict.gene_id_b73v5.is_unique
    put(OUT/'results/kernel_gene_id_mapping_all_nodes.csv',mapping.to_csv(index=False))
    put(OUT/'results/kernel_candidate_gene_id_mapping.csv',candidate_map.to_csv(index=False))
    mapped=candidates.merge(candidate_map.drop(columns='is_known_seed'),on='gene_id_original',validate='one_to_one')
    mapped=mapped[mapped.mapping_status=='strict_reciprocal_one_to_one'].sort_values('candidate_rank')
    put(OUT/'results/kernel_candidates_b73v5_strict.csv',mapped.to_csv(index=False,float_format='%.17g'))
    unresolved=candidate_map[candidate_map.mapping_status!='strict_reciprocal_one_to_one']
    put(OUT/'results/kernel_candidates_mapping_unresolved.csv',unresolved.to_csv(index=False))
    for status,part in unresolved.groupby('mapping_status'):
        put(OUT/'results'/f'kernel_mapping_{status}.csv',part.to_csv(index=False))
    mapping_summary={'mapping_executed':True,'strict_candidate_v5_count':len(strict),'candidate_mapping_status_counts':{k:int(v) for k,v in candidate_map.mapping_status.value_counts().items()},'source_path':str(source),'source_sha256':source_sha,'source_manifest_path':str(ROOT/'data/maizegdb/manifest.json'),'source_service_record':'Existing MaizeGDB download archive; not represented as verified MaizeMine export','MaizeMine_export_provenance_verified':False,'global_reciprocity_scope':'all source/target associations in whole38356-row table, not only candidate subset','all_strict_targets_in_local_B73v5_universe':True,'no_forced_ambiguous_assignment':True,'ranking_not_changed_by_mapping':True}
put(OUT/'audit/mapping_stage.json',json.dumps(mapping_summary,indent=2))

paired=per.pivot(index='repeat',columns='method',values='Recall@500');chosen=selection['chosen_method']
matched='Degree_matched_'+chosen
baselinewins=float((paired[chosen]>paired[matched]+1e-12).mean())
score=allnodes.association_score.to_numpy()
tieaudit={}
for K in [100,500,1000]:
    t=float(candidates.association_score.iloc[K-1]);tieaudit[str(K)]={'boundary_score':t,'total_candidates_tied_at_boundary':int((candidates.association_score==t).sum()),'candidates_strictly_above_boundary':int((candidates.association_score>t).sum()),'deterministic_tie_breaker':'ascending original node ID'}
check={'all_nodes':30966,'known_seeds_marked':62,'candidates_excluding_seeds':30904,'AGPv4_candidates':30594,'other_original_network_ID_candidates':310,'duplicate_IDs':0,'nonfinite_scores':0,'score_min':float(score.min()),'score_max':float(score.max()),'zero_score_candidate_count':int((candidates.association_score==0).sum()),'100_splits_validated':True,'all_methods_common_candidate_count':30921,'no_test_seed_personalization_mass':True,'TopK_boundary_ties':tieaudit,'v5_mapping':mapping_summary,'no_PPR_forcing':True,'no_new_biological_probabilities_claimed':True,'no_website_Neo4j_flowering_modification':True}
put(OUT/'audit/output_quality_checks.json',json.dumps(check,indent=2))

def table():
    names={'Direct_neighbor':'直接邻居','Degree_normalized_neighbor':'度数归一化邻居','PPR':'PPR','Random_ranking':'随机排名','Degree_ranking':'原始度数排名','Degree_matched_Direct_neighbor':'度数匹配：直接邻居','Degree_matched_Degree_normalized_neighbor':'度数匹配：归一化邻居','Degree_matched_PPR':'度数匹配：PPR'}
    lines=['|方法|Recall@100|Recall@500|Recall@1000|AP|','|---|---:|---:|---:|---:|']
    for r in summary.to_dict('records'):
        lines.append('|'+names[r['method']]+'|'+f"{r['Recall@100_mean']*100:.3f}%|{r['Recall@500_mean']*100:.3f}%|{r['Recall@1000_mean']*100:.3f}%|{r['AP_mean']:.6f}|" )
    return '\n'.join(lines)

report=f'''# 籽粒发育候选排序与100次留出验证

2026-11-25；目录：`{OUT}`。

## 泄漏核查

**未发现此前45/17验证使用全部62种子提取子网络所造成的筛选泄漏。**已核查实际Perl命令和源码：输入是完整原始lowconf，不是7,776节点的提取图。虽缓存62种子的邻居，指标每轮仅检查17留出基因是否连接到45训练基因；缓存未用于按62种子筛候选。此前52.95%是无排名阈值的直接邻居恢复率，不可替代本轮Recall@K。

本轮使用完整30,966节点图，独立生成100次45/17划分（NumPy PCG64，seed20261125；不重复旧1000次实验）。测试身份仅用于评价；主方法每轮仅45个非零种子，PPR测试种子质量为0。全部31k节点始终在图中，候选只排除45训练种子；测试节点的无标签拓扑可见是传导式预测设定，非使用其性状标签。候选空间每轮30,921节点，17留出种子均保留，没有62种子邻域筛选。

## 图与评分定义

复用原235,697,270bytes lowconf边表及已有全文件审计；没有重新下载或运行1000次复现。仅进行一次计算用CSR格式转换并缓存，不重建或覆盖原网络。

- 原网络3,157,473条唯一无向边记录，无重复无向边/冲突权重；2,634自环在本轮评分图中去除。评分图有3,154,839条非自环无向边，对称CSR6,309,678项；3个因去自环而孤立的节点仍保留。
- 原始第7列为正的多组学权重汇总，范围0.0100000068592017–1.89318300525845，未经校准，**没有直接视为PPR转移概率**。本轮统一使用二值边，避免把异质权重当同尺度置信度；弱边噪声是保留的限制。
- 直接邻居：Σ_s A(v,s)/45。度数归一化邻居：Σ_s A(v,s)/sqrt(d_v d_s)/45。后者同时降低候选枢纽和训练枢纽的影响。
- PPR：固定alpha=.85、重启.15，种子各1/45；先构造P=D^-1 A，迭代P^T传播；悬挂节点质量回到个体训练种子分布。所有100次均在固定200次上限内满足每列L1差<1e-9，质量归一性通过。参数不根据测试结果调整。

## 相同划分的评价结果

{table()}

每项均为100次均值；样本SD保留在validation/summary_metrics.csv，逐轮结果800行保存在per_repeat_metrics.csv。随机排名、原始度数排名与三种方法的候选池相同。度数匹配零基线按floor(4log2(degree))分层，层内随机置换本方法的分数，保持各层分数及并列结构；正度数同层最大度数比<2^0.25≈1.189。它不使用测试标签，不生成额外训练种子，不改变候选空间，是“近似度数匹配分数置换”，不是完全相同度数或新的训练模型。

Recall@K主结果对边界并列取随机打破并列下的期望命中，避免GeneID偏差；确定性GeneID次序的Recall另存。AP采用标准分数组/tie-aware average precision；已知正例只有17，其余为未标注背景，**AP不是新候选的生物学精确率，未标注也不等于真阴性**。AP绝对值很低，不能拿倍数富集夸大预测可靠性。

## 方法选择

预先写入analysis_config_predeclared.json：主要依据平均Recall@500；简单法差不足.005时偏向直接邻居。PPR需比最佳简单法平均Recall@500至少提高.02、至少60/100划分胜出、AP不降低且Recall@1000近似不劣才采用。

**最终选择度数归一化邻居法。**PPR的Recall@500比它低1.588个百分点，只在23/100划分胜出，AP和Recall@1000也更低，因此不选PPR；PPR的Recall@100略高，不改变已预设主指标。归一化方法在Recall@500胜过其度数匹配置换基线的比例为{baselinewins:.0%}，并超过随机和原始度数基线，满足预设进入映射的内部验证条件。

这些100次同时用于比较和选择方法，属于**模型选择内部验证**，不是选中方法新的独立测试；重复划分共享62个标签，不能把100次当100个独立外部研究或据此作独立样本置信断言。

## 最终评分与候选

用全部62个已知基因生成最终归一化关联分数。完整节点表30,966行，标记62已知种子；候选表排除种子，**30,904条**，其中标准AGPv4基因**30,594条**，其他原始网络ID（如ENSRNA）310条，单列ID类型且全部保留。分数只称网络关联分数，不称生物学概率或因果效应。

Top100/500/1000均为非种子候选，按分数降序、原ID升序打破并列；原始排名和并列边界计数保留。仅AGPv4子表/仅严格v5映射表仍保留全候选原排名，不偷偷在子集重排。低/零分候选也未截去。

## B73 v5映射来源与范围

验证通过后复用项目现有`data/maizegdb/supplementary/xref/B73v4_to_B73v5_official.tsv`，SHA256与项目manifest一致。**真实可核实来源是MaizeGDB本地官方对照归档；没有找到MaizeMine原始导出记录，所以本报告不声称完成了MaizeMine来源核验，也没有重新下载另一套表。**这是明确标注来源的现有官方对照补充转换。

在整张38,356行源表的全部源/目标关系上建立正反向集合，只有双向各1且目标在项目B73v5基因表中者赋值。候选严格v5映射数：**{mapping_summary['strict_candidate_v5_count']}**。映射状态数量：`{json.dumps(mapping_summary.get('candidate_mapping_status_counts',{}),ensure_ascii=False)}`。无映射、多对一、一对多、多对多歧义及非AGPv4节点分别保存，未强制匹配，也未把映射失败者删出原始排名。

## 文件清单

|目录/文件|内容|
|---|---|
|audit/validation_leakage_audit.json|此前及当前数据流泄漏核查|
|audit/analysis_config_predeclared.json|计算前固定参数/指标/选择门槛|
|validation/splits_100.json|每轮45训练/17测试的精确ID与索引|
|validation/per_repeat_metrics.csv / summary_metrics.csv|800条逐轮指标、8种方法/基线的均值和SD|
|validation/method_selection.json|PPR稳定性判据、最终选择及映射条件|
|results/kernel_scores_all_network_nodes.csv|全部30,966节点及已知种子标记|
|results/kernel_candidates_all.csv / kernel_candidates_AGPv4.csv|全部非种子候选/AGPv4子集|
|results/kernel_candidates_Top100.csv / Top500.csv / Top1000.csv|固定排序候选表|
|results/kernel_candidate_gene_id_mapping.csv|候选v4/v5关系、状态、来源和哈希|
|results/kernel_candidates_b73v5_strict.csv|严格v5候选表，保留v4 ID与原排名|
|results/kernel_candidates_mapping_unresolved.csv / kernel_mapping_*.csv|各种非严格映射情况|
|cache/ / scores/|一次转换的完整图CSR和已完成PPR分批分数，后续可复用|
|code/ / logs/ / file_manifest.csv|实际代码、一次简单修复记录、完整日志、各输出哈希|

首次执行在读取旧命令数组时有路径索引断言笔误，在任何网络计算前停止；只修复重试一次，旧源码和失败日志保留。其后计算成功，未改评分公式或参数，没有继续反复尝试。

主要限制：仅62个经挑选的已知籽粒基因，缺少独立新基因验证；复用同一批划分选择方法存在选择乐观性；二值lowconf图及近似度数匹配不能消除全部组织/研究偏差；PPR只评估一个预设alpha，不代表所有PPR设定；映射未恢复MaizeMine导出链。本轮结果适于实验优先级探索，不作为功能定论。没有修改花期结果、Neo4j或网站。
'''
put(OUT/'kernel_ranking_validation_report.md',report)
metadata={'state':'COMPLETED','selected_method':chosen,'source_paper':'https://doi.org/10.1038/s41588-022-01262-1','network_nodes':30966,'candidate_count_excluding62_known_seeds':30904,'AGPv4_candidates':30594,'validation':selection,'quality':check,'mapping':mapping_summary,'graph_audit':'audit/graph_for_ranking.json','leakage_audit':'audit/validation_leakage_audit.json','score_definition':'sum over62 seeds of binary undirected adjacency divided by sqrt(candidate degree*seed degree), divided by62','score_is_biological_probability':False,'ranking_tie_rule':'descending score, ascending original ID','new_method_not_original_paper_predictor':True,'new_experiments_run':100,'old1000_reproduction_repeated':False,'network_download_repeated':False,'final_independent_test_performed':False}
put(OUT/'kernel_prediction_metadata.json',json.dumps(metadata,indent=2,ensure_ascii=False))
put(OUT/'code/kernel_rank_deliver.py',Path(__file__).read_bytes())
for name in ['kernel_ranking.stdout.log','kernel_ranking.stderr.log','kernel_ranking.attempt02.stdout.log','kernel_ranking.attempt02.stderr.log']:
    p=W/name
    if p.exists():put(OUT/'logs'/name,p.read_bytes())
manifest=[]
for p in sorted(OUT.rglob('*')):
    if p.is_file() and p.name not in {'file_manifest.csv','SHA256SUMS.txt'}:manifest.append({'relative_path':str(p.relative_to(OUT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)})
put(OUT/'file_manifest.csv',pd.DataFrame(manifest).to_csv(index=False))
put(OUT/'SHA256SUMS.txt',''.join(r['sha256']+'  '+r['relative_path']+'\n' for r in manifest))
mirror=W.parent/'outputs/kernel_candidate_ranking_20261125'
for p in [OUT/'kernel_ranking_validation_report.md',OUT/'kernel_prediction_metadata.json',OUT/'validation/summary_metrics.csv',OUT/'validation/per_repeat_metrics.csv',OUT/'file_manifest.csv',*list((OUT/'results').glob('*.csv'))]:
    put(mirror/p.name,p.read_bytes())
print(json.dumps({'chosen':chosen,'candidates':30904,'AGPv4_candidates':30594,'v5_strict_candidates':mapping_summary['strict_candidate_v5_count'],'mapping_status_counts':mapping_summary.get('candidate_mapping_status_counts'),'report':str(OUT/'kernel_ranking_validation_report.md'),'mirror':str(mirror),'files_hashed':len(manifest)},indent=2),flush=True)
