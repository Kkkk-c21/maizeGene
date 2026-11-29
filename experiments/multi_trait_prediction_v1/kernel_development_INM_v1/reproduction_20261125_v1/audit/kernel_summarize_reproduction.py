from pathlib import Path
from collections import Counter
import json,hashlib,re,math,csv,io
import numpy as np,pandas as pd
ROOT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_development_INM_v1')
RUN=ROOT/'reproduction_20261125_v1'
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
audit=json.loads((RUN/'audit/network_schema_counts.json').read_text(encoding='utf-8'))
receipt=json.loads((RUN/'audit/perl_execution_receipt.json').read_text(encoding='utf-8'));assert receipt['state']=='completed'
download=json.loads((RUN/'audit/lowconf_download_receipt.json').read_text(encoding='utf-8'))
seeds=(ROOT/'inputs/62kernel.txt').read_text().splitlines();seedset=set(seeds)
background=(RUN/'inputs/background_nodes.txt').read_text().splitlines();bgset=set(background)
neighbors={g:set(v) for g,v in json.loads((RUN/'inputs/seed_neighbors.json').read_text()).items()}
hold=pd.read_csv(RUN/'corrected_results/holdout_45_17.tsv',sep='\t');assert len(hold)==1000
for r in hold.itertuples(index=False):
    tr=set(r.train_ids.split('|'));te=set(r.test_ids.split('|'));control=set(r.control_train_ids.split('|'))
    assert len(tr)==45 and len(te)==17 and not tr&te and tr|te==seedset
    assert len(control)==45 and control<=bgset and not control&seedset
    hit=sum(bool(neighbors[g]&tr) for g in te);ctrl=sum(bool(neighbors[g]&control) for g in te)
    assert hit==r.hits and ctrl==r.control_hits
    assert abs(hit/17-r.recall)<1e-12 and abs(ctrl/17-r.control_recall)<1e-12
null=pd.read_csv(RUN/'corrected_results/permutation_null.tsv',sep='\t');assert len(null)==1000 and np.isfinite(null.weight).all()
for r in null.itertuples(index=False):
    ids=r.gene_ids.split('|');assert len(ids)==len(set(ids))==62 and set(ids)<=bgset
log=(RUN/'logs/corrected_net_pvalue.stdout.log').read_text()
observed=float(re.search(r'ObservedWeight:\s*([\d.eE+-]+)',log).group(1));exceed=int(re.search(r'ExceedancesIncludingTies:\s*(\d+)',log).group(1))
assert int((null.weight>=observed).sum())==exceed
p=(exceed+1)/1001
original_p_text=(RUN/'logs/original_net_pvalue.stdout.log').read_text()
original_p=float(re.search(r'Pvalue:\s*([\d.eE+-]+)',original_p_text).group(1))
original_hold=float((RUN/'logs/original_holdout_single_uncontrolled.stdout.log').read_text().strip())

# Independently verify extracted graph and the observed seed-to-seed statistic.
index={g:i for i,g in enumerate(background)};parent=list(range(len(background)));size=[1]*len(background)
def find(x):
    while parent[x]!=x:parent[x]=parent[parent[x]];x=parent[x]
    return x
def union(a,b):
    a=find(a);b=find(b)
    if a!=b:
        if size[a]<size[b]:a,b=b,a
        parent[b]=a;size[a]+=size[b]
node_ids=set();edge_count=0;loops=0;seed_pair_sum=0.;seed_edges=0
extract=RUN/'original_results/kernel_neighborhood_induced_edges.tsv'
with extract.open() as f:
    assert f.readline().rstrip()=='source\ttarget\tweight'
    for line in f:
        a,b,weight=line.rstrip('\r\n').split('\t');w=float(weight);assert math.isfinite(w)
        node_ids.add(a);node_ids.add(b);edge_count+=1;loops+=a==b;union(index[a],index[b])
        if a!=b and a in seedset and b in seedset:seed_pair_sum+=w;seed_edges+=1
assert seedset<=node_ids and abs(seed_pair_sum-observed)<1e-8
components=Counter(find(index[g]) for g in node_ids);seed_components=Counter(find(index[g]) for g in seeds)
with (RUN/'corrected_results/extracted_nodes.tsv').open('x',encoding='utf-8',newline='') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['node_id','is_known_kernel_seed','id_system'])
    w.writerows([g,g in seedset,'AGPv4' if re.fullmatch(r'Zm00001d\d{6}',g) else 'other_original_network_ID'] for g in sorted(node_ids))
metrics={
 'state':'COMPLETED_REPRODUCTION_AND_EVALUATION_ONLY','date_local':'2026-11-25',
 'network':audit,
 'extraction':{'nodes':len(node_ids),'edge_records':edge_count,'self_loops':loops,'connected_components':len(components),'largest_component_nodes':max(components.values()),'known_seeds_in_extracted_graph':62,'known_seed_component_count':len(seed_components),'all62_in_one_extracted_component':len(seed_components)==1,'seed_seed_nonself_edges':seed_edges,'seed_seed_weight_sum_independently_checked':seed_pair_sum,'source_result_path':str(extract),'original_output_reused_no_rebuild':True},
 'corrected_45_17':{'iterations':1000,'random_seed':20261125,'train_genes':45,'test_genes':17,'mean_recall':float(hold.recall.mean()),'sample_SD_recall':float(hold.recall.std(ddof=1)),'median_recall':float(hold.recall.median()),'min_recall':float(hold.recall.min()),'max_recall':float(hold.recall.max()),'mean_hits_of17':float(hold.hits.mean()),'recall_definition':'Held-out known gene has at least one direct edge to a training seed; no ranking threshold.','splits_and_hit_counts_independently_verified':True,'paper_reference_mean_approx':.52,'paper_reference_max_approx':.82,'mean_difference_from_paper_reference_pp':float((hold.recall.mean()-.52)*100),'max_difference_from_paper_reference_pp':float((hold.recall.max()-.82)*100)},
 'uniform_nonseed_control':{'mean_recall':float(hold.control_recall.mean()),'sample_SD_recall':float(hold.control_recall.std(ddof=1)),'max_recall':float(hold.control_recall.max()),'mean_paired_recall_difference':float((hold.recall-hold.control_recall).mean()),'repeats_seed_recall_greater_than_control':int((hold.recall>hold.control_recall).sum()),'definition':'45 unique uniform random network nodes outside62 known seeds; same17 held-out targets within each repeat.','functional_unrelatedness_verified':False,'is_added_evaluation_control_not_literal_original_code':True},
 'corrected_significance':{'statistic':'sum of total weights on distinct unordered seed-seed pairs; self-loops excluded as in original weightsum','observed_weight':observed,'iterations':1000,'random_seed':20261125,'background_nodes':len(background),'background_includes_original_non_AGPv4_nodes':True,'sampling':'62 actual distinct network IDs per iteration, without replacement','exceedances_including_ties':exceed,'p_plus_one':p,'smallest_resolvable_p':1/1001,'null_weight_min':float(null.weight.min()),'null_weight_mean':float(null.weight.mean()),'null_weight_max':float(null.weight.max()),'null_weight_sample_SD':float(null.weight.std(ddof=1)),'all_draws_validated_unique_and_in_background':True,'null_degree_matched':False},
 'original_native_results':{'net_pavlue_reported_Pvalue':original_p,'Pvalue_valid':False,'Pvalue_reason':'Original null uses integer indices as Gene IDs; null weights are spuriously0.','original_45_17_single_uncontrolled_recall_percent':original_hold,'original_holdout_native_repetitions':1,'original_hash_iteration_split_is_controlled':False,'interpretation':'One native original behavior check, not the paper1000-repeat validation; main1000-repeat evaluation uses corrected explicit shuffle.'},
 'restrictions':{'PPR_or_new_candidate_ranking_run':False,'v5_mapping_run':False,'website_Neo4j_server_modified':False,'original_scripts_modified':False,'deep_learning_run':False},
 'next_stage':'Resource and reproducible validation basis ready; new whole-network scoring can be evaluated next, but no ranking method has yet been selected or validated against a degree baseline.',
 'limitations':['Uniform null does not match seed degrees; significance can reflect hub connectivity.','Repeated holdouts share62 genes; recall is internal known-gene recovery, not prospective accuracy or causal validation.','Original published control identities and RNG state unavailable; random control here is not proven functionally unrelated.','Lowconf retains2634 self-loop records and310 non-AGPv4 IDs. No network filtering was silently added.','Monte Carlo1000 supports resolution1/1001, not a numerical reproduction of reported P<1e-16.']
}
put(RUN/'reproduction_metrics.json',json.dumps(metrics,indent=2,ensure_ascii=False))
rows=[{'analysis':'corrected45_17_known_seed_neighbor_recall','n':1000,'mean':metrics['corrected_45_17']['mean_recall'],'sample_SD':metrics['corrected_45_17']['sample_SD_recall'],'max':metrics['corrected_45_17']['max_recall'],'p_value':None},
 {'analysis':'added_uniform_nonseed_control_recall','n':1000,'mean':metrics['uniform_nonseed_control']['mean_recall'],'sample_SD':metrics['uniform_nonseed_control']['sample_SD_recall'],'max':metrics['uniform_nonseed_control']['max_recall'],'p_value':None},
 {'analysis':'corrected_seed_edge_weight_permutation','n':1000,'mean':metrics['corrected_significance']['null_weight_mean'],'sample_SD':metrics['corrected_significance']['null_weight_sample_SD'],'max':metrics['corrected_significance']['null_weight_max'],'p_value':p}]
put(RUN/'evaluation_summary.csv',pd.DataFrame(rows).to_csv(index=False,float_format='%.17g'))
report=f'''# INM籽粒网络：原方法复现与修正评价

2026-11-25；完成本轮授权范围，不包含候选排序、PPR、v5映射或网站接入。

## 数据与网络

官方来源：[GSE199932 lowconf原文件]({download['url']})。压缩包65,709,376bytes，SHA256 `{download['compressed_sha256']}`；gzip CRC和长度通过。原始解压235,697,270bytes，SHA256 `{download['uncompressed_sha256']}`。没有使用highconf替代；只下载/解压一次，全部7字段逐行检查。

- 全网络**{audit['nodes']:,}节点、{audit['edge_records']:,}条唯一无向边记录（含{audit['self_loops']:,}自环）**；无重复无向边、无冲突权重、总权重无NaN/Inf；权重范围{audit['min_weight']:.10g}–{audit['max_weight']:.10g}。各组学列的na表示该层关系未提供，保留原样。
- 62唯一AGPv4种子覆盖**62/62**。网络中30,656个ID符合Zm00001d格式，另310为ENSRNA等原始ID；为保持原脚本背景，未擅自删节点。
- 按原版net-direct.pl实际执行，得到邻域诱导网络**{len(node_ids):,}节点、{edge_count:,}边**，自环{loops:,}；62种子位于{len(seed_components)}个提取网络连通分量。种子间非自环边{seed_edges}，权重和{observed:.12g}。
- 提取网络保存于`original_results/kernel_neighborhood_induced_edges.tsv`。修正版net-direct只增加输入/输出校验及路径参数，不改提取逻辑；因此复用这份提取结果，没有再建一份同样网络。

## 原始代码与修正版结果

|项目|原始Perl原生运行|修正版/独立核对|
|---|---|---|
|显著性|报告P={original_p:g}；**无效**，数字索引未转换为GeneID|真实网络ID、每轮62个不重复、固定seed20261125、1000次|
|45/17|仅一次未控制哈希顺序的行为检查：{original_hold:.6f}%|显式shuffle，保存1000份45/17划分；不冒称原版也重复1000次|
|网络提取|实际输出原始邻域诱导网络|提取逻辑保持原样并复用；节点/边/种子连接及观测权重独立核对|

修正后主结果：

- **45/17邻居恢复率：{hold.recall.mean()*100:.4f}% ± {hold.recall.std(ddof=1)*100:.4f}%**（1000次，样本SD）；最大{hold.recall.max()*100:.4f}%，中位数{hold.recall.median()*100:.4f}%，平均命中{hold.hits.mean():.4f}/17。
- 对论文约52%均值、82%最高值，差分别为{(hold.recall.mean()-.52)*100:+.4f}、{(hold.recall.max()-.82)*100:+.4f}个百分点；这些是约数参考，未换seed或改数据追求一致。
- 新增评价对照：每次从62种子以外的真实网络节点，无放回取45个，以同17个留出基因评价；召回{hold.control_recall.mean()*100:.4f}% ± {hold.control_recall.std(ddof=1)*100:.4f}%。**未证明这些节点生物学功能无关**，不是原Perl提供的原论文对照名单。此处不是候选排序。
- **修正置换P={p:.12g}** =({exceed}+1)/(1000+1)，含ties的上尾检验。观测种子间权重{observed:.12g}，随机集合权重均值{null.weight.mean():.12g}、最大{null.weight.max():.12g}；{exceed}/1000随机值≥观测值。每个抽样集合的62个真实ID均已核对唯一且在网络中。
- 1000次置换最低可分辨P为1/1001，不能写成P=0或P<1e-16。原论文若另有统计过程，当前脚本并未提供，本次不补造。

召回定义仍为“17留出已知基因是否与45训练种子有直接边”，不是预测准确率、因果验证或概率。1000次重复共享同一62基因集，不是1000个独立外部测试。

## 修复与复用范围

原始文件`../original_section4`保持原字节，执行前后SHA一致。三个修正版在corrected_code，差异在diffs。

1. net-pavlue：整数索引改为真实ID；无放回shuffle；srand(20261125)；加入输入校验和完整null抽样日志。原weightsum种子两两边权和定义保留，仍不计自环。比较符改为≥，使用加一校正。
2. 45+17test：用明确且可复现的shuffle替代哈希顺序；显式核查62唯一且全部覆盖，每轮保存45训练/17测试。网络只加载一次，缓存种子邻居，重复1000次不再读网络1000遍；逐轮命中及新增随机对照均已用独立Python实现核实，非修改指标。
3. net-direct：只增加检查和网络路径参数，提取逻辑未变，已通过Perl语法检查。正式大网络结果直接复用原版原生执行输出。

运行使用已安装Git Perl及核心List::Util，无安装新环境。所有Perl任务成功退出，原始/修正stdout、stderr、命令、耗时、随机种子和解释器信息均保存在logs及audit。没有发生需要重试的执行错误。

## 下一步与限制

**已具备开展全网络候选评分方法比较的数据基础**：lowconf核实、62种子完整、固定划分及原方法评价均已保存。但本轮未验证邻居排名/度数/PPR孰优，不能直接指定一个方法为最终预测器。下一轮可复用这些固定划分先比较方法，再用全部62种子排序并排除种子；需事先明确是否只对30,656个标准AGPv4基因评分。当前未开展排序、Top表、v5映射或网站接入。

主要限制：随机置换未按度数匹配，显著性可能受枢纽结构影响；对照不是经证明无关的阴性基因；原作者完整随机状态/对照名单未恢复；保留lowconf弱边、自环与RNA等原ID；不把原版无效P或内部恢复率当作新基因功能概率。

旧目录`../run_status.json`仍是上次暂停的历史记录，未覆盖；本轮当前状态和指标见本目录reproduction_metrics.json。
'''
put(RUN/'reproduction_report.md',report)
put(RUN/'audit/kernel_summarize_reproduction.py',Path(__file__).read_bytes())
manifest=[]
for path in sorted(RUN.rglob('*')):
    if path.is_file() and path.name not in {'file_manifest.csv','SHA256SUMS.txt'}:manifest.append({'path':str(path.relative_to(RUN)).replace('\\','/'),'bytes':path.stat().st_size,'sha256':sha(path)})
put(RUN/'file_manifest.csv',pd.DataFrame(manifest).to_csv(index=False))
put(RUN/'SHA256SUMS.txt',''.join(r['sha256']+'  '+r['path']+'\n' for r in manifest))
mirror=Path(__file__).resolve().parent.parent/'outputs/kernel_INM_reproduction_20261125'
for name in ['reproduction_report.md','reproduction_metrics.json','evaluation_summary.csv','file_manifest.csv']:
    put(mirror/name,(RUN/name).read_bytes())
print(json.dumps({'network_nodes':audit['nodes'],'network_edges':audit['edge_records'],'seeds_covered':audit['seed_covered'],'extracted_nodes':len(node_ids),'extracted_edges':edge_count,'holdout_mean_recall':float(hold.recall.mean()),'holdout_SD':float(hold.recall.std(ddof=1)),'holdout_max':float(hold.recall.max()),'control_mean':float(hold.control_recall.mean()),'p_plus_one':p,'report':str(RUN/'reproduction_report.md'),'mirror':str(mirror)},indent=2),flush=True)
