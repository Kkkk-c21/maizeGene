from pathlib import Path
import json,hashlib,csv,io,re
W=Path(__file__).resolve().parent
ROOT=Path(r'D:\cyq\maizeGene')
OUT=ROOT/'experiments/multi_trait_prediction_v1/kernel_development_INM_v1'
SRC=W/'github_audit/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section4'
COMMIT='4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb'
def put(p,data):
    p.parent.mkdir(parents=True,exist_ok=True)
    data=data.encode('utf-8') if isinstance(data,str) else data
    if p.exists():
        if p.read_bytes()!=data:raise RuntimeError('Refuse overwrite '+str(p))
    else:
        with p.open('xb') as f:f.write(data)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def csv_text(rows):
    out=io.StringIO(newline='');writer=csv.DictWriter(out,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows);return out.getvalue()

seed=W/'kernel_62_verified.txt';raw=seed.read_bytes()
assert len(raw)==930
assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()=='bf15a637c5727e982e3d3fc75dd0fca5b5b67455'
genes=raw.decode('utf-8').splitlines();assert len(genes)==len(set(genes))==62 and all(re.fullmatch(r'Zm00001d\d{6}',g) for g in genes)
put(OUT/'inputs/62kernel.txt',raw)
for src in sorted(SRC.rglob('*')):
    if src.is_file():put(OUT/'original_section4'/src.relative_to(SRC),src.read_bytes())

issues=[
 {'file':'net-pavlue.pl','lines':'14-15,18,23,29-34,53-64','severity':'SUBSTANTIVE_STOP','finding':'Random null samples are integer indices, not Gene IDs; @allgene is built but never used to convert the samples. weightsum concatenates indices and looks them up in a Gene-ID keyed edge hash.','effect':'Null weights are0 for this alphabetic Gene-ID key scheme. If observed weight is nonnegative, greater-than counting outputs0 regardless of genuine enrichment.','proposed_only_not_implemented':'Sample unique Gene IDs without replacement from the intended background; use the same statistic for observed and null.'},
 {'file':'net-pavlue.pl','lines':'31-32','severity':'SUBSTANTIVE_STOP','finding':'Independent rand draws sample with replacement; duplicate selections possible.','effect':'Null is not a set of62 distinct genes, unlike the observed seed set.','proposed_only_not_implemented':'Draw62 unique IDs after checking background membership; retain sampled sets and fixed RNG seed.'},
 {'file':'net-pavlue.pl','lines':'46-52','severity':'STATISTICAL_REVIEW','finding':'Uses strict greater-than and n/B, allowing a printed0 p-value with no finite-sampling correction.','effect':'Ties excluded; a1000-permutation frequency alone cannot substantiate P<1e-16.','proposed_only_not_implemented':'Predefine an upper-tail rule including ties and report (1+exceedances)/(B+1); distinguish other possible unpublished statistical tests.'},
 {'file':'45+17test.pl','lines':'10-18,36','severity':'REPRODUCIBILITY','finding':'Uses Perl hash iteration order, with no explicit shuffle or recorded seed; denominator is hardcoded17.','effect':'Not a controlled or documented uniform45/17 split. Invalid/missing/duplicate seeds are not rejected.','proposed_only_not_implemented':'Validate62 unique network-covered seeds, explicitly shuffle with fixed seed, and save every45/17 partition and actual denominator.'},
 {'file':'45+17test.pl','lines':'19-37','severity':'INTERPRETATION','finding':'Measures whether held-out genes appear as immediate neighbors of training seeds; prints only hit percentage.','effect':'No degree/neighborhood-size baseline, control sampling, ranking metrics or PPR validation is provided.','proposed_only_not_implemented':'Keep original neighbor-hit recall separately; compare ranking methods on identical held-out partitions before choosing a new scorer.'},
 {'file':'net-direct.pl','lines':'14-32','severity':'METHOD_CONFIRMED','finding':'Reads low-confidence integrated network; first selects all endpoints of edges touching seeds, then extracts induced edges between selected nodes, weight column7.','effect':'Cannot substitute high-confidence network silently. This is a seed-neighborhood induced subnetwork, not just seed-seed edges.','proposed_only_not_implemented':'Confirm exact lowconf input and its header/edge schema before execution.'},
 {'file':'all_three_scripts','lines':'file open statements','severity':'ROBUSTNESS','finding':'Input opens are not checked with or die.','effect':'Missing network may lead to warnings and empty/misleading output instead of a hard failure.','proposed_only_not_implemented':'Validate all inputs and fail fast; do not treat empty output as a completed reproduction.'},
]
put(OUT/'original_code_audit.csv',csv_text(issues))
resources=[
 {'resource':'Section4 original scripts and analysis','path':str(OUT/'original_section4'),'status':'REUSED_existing_snapshot_and_live_directory_verified','details':'Fixed commit '+COMMIT+'; three Perl scripts read; no source files modified.'},
 {'resource':'62kernel seed IDs','path':str(OUT/'inputs/62kernel.txt'),'status':'OBTAINED_OFFICIAL_ONCE','details':'62 unique AGPv4 IDs;930bytes;Git blob SHA1 bf15a637c5727e982e3d3fc75dd0fca5b5b67455.'},
 {'resource':'Existing integrated highconf network','path':str(ROOT/'data/raw/GSE199932/edge-slimio-highconf.txt'),'status':'EXISTS_NOT_EQUIVALENT_TO_REQUIRED_LOWCONF','details':'220190438bytes; prior source receipt establishes highconf. Not used as a replacement.'},
 {'resource':'Official highconf gzip already downloaded','path':str(ROOT/'experiments/multi_trait_prediction_v1/flowering_reproduction/full_prediction_20261123/inputs/GSE199932_edge-slimio-highconf.txt.gz'),'status':'EXISTS_NO_REPEAT_DOWNLOAD','details':'62497697bytes; unchanged, not substituted for lowconf.'},
 {'resource':'Section4 required lowconf integrated network','path':'GSE199932 / edge-slimio-lowconf.txt','status':'NOT_VERIFIED_LOCAL_NO_DOWNLOAD_AFTER_SUBSTANTIVE_STOP','details':'All three scripts require lowconf. No verified local copy found in scoped inventory; downloading/building deferred at stop condition.'},
 {'resource':'Existing v4-v5 official mapping TSV','path':str(ROOT/'data/maizegdb/supplementary/xref/B73v4_to_B73v5_official.tsv'),'status':'EXISTS_MAPPING_NOT_RUN','details':'1197480bytes; catalogued under MaizeGDB. No claim it is the requested MaizeMine pair export without provenance review.'},
 {'resource':'MaizeMine AGPv4 ID inventory','path':str(ROOT/'experiments/multi_trait_prediction_v1/flowering_reproduction/full_prediction_20261123/inputs/maizemine_agpv4_gene_ids.txt'),'status':'EXISTS_ID_LIST_NOT_PAIR_MAPPING','details':'243696bytes; ID universe alone is not a v4-v5 mapping file.'},
]
for r in resources:
    p=Path(r['path'])
    if p.is_file():r['details']+=' SHA256='+sha(p)
put(OUT/'resource_inventory.csv',csv_text(resources))
status={'date_local':'2026-11-25','state':'PAUSED_SUBSTANTIVE_ORIGINAL_CODE_ERROR','stop_requested_by_user_policy':True,'cause':'net-pavlue.pl null sampling uses integer indexes as Gene IDs, invalidating significance calculation','seed_gene_count':62,'seed_unique_count':62,'seed_id_system':'AGPv4','network_extraction_executed':False,'original_45_17_reproduction_executed':False,'significance_test_executed':False,'new_method_validation_executed':False,'PPR_or_other_prediction_executed':False,'prediction_gene_count':None,'strict_v5_success_count':None,'evaluation_metrics':None,'raw_original_scripts_modified':False,'fixes_applied':False,'environment_modified':False,'historical_experiments_modified':False,'website_Neo4j_server_modified':False,'input_seed_sha256':sha(OUT/'inputs/62kernel.txt'),'source_commit':COMMIT,'next_step':'Review the documented substantive null-sampling fix and verify original lowconf network; then rerun controlled45/17 comparison before final scoring. No corrections or prediction launched.'}
put(OUT/'run_status.json',json.dumps(status,indent=2,ensure_ascii=False))
report=f'''# INM籽粒发育预测：资源与原代码预检

日期：2026-11-25。状态：**按用户停止条件暂停，未运行验证或候选预测**。

## 复现情况

已复用固定仓库提交`{COMMIT}`下的analysis.md及三个Perl脚本，并用GitHub连接器复核当前INM的Section4目录。已读取全部原始脚本，未改写源码。项目未定位到62kernel原件，故只从[固定原始文件](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/{COMMIT}/Section4/data/62kernel.txt)取一次930字节文本；Git blob哈希与仓库一致，确认62个唯一AGPv4 Gene ID，保存在inputs/62kernel.txt。

发现显著性脚本的实质性逻辑错误后，依用户“原论文代码存在实质性问题则暂停并报告”停止后续流程，没有静默纠正后继续。该停止条件优先于“必要时修正”的一般要求。本轮没有模型/排名运行、没有环境安装或大型下载。

## 直接代码依据

1. **确认的实质性错误**：[net-pavlue.pl第29–34行](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/{COMMIT}/Section4/code/net-pavlue.pl#L29-L34)写入int(rand(num))索引，但第14–15行边表以GeneID拼接为键；第53–64行weightsum直接拼接传入索引，并未通过第18/23行已构造的allgene数组取GeneID。对Zm00001d等非纯数字ID，这些随机索引键无法匹配，随机权重错误为0。对非负观测量，脚本会输出P=0；该输出不是有效富集证据。
2. 第31–32行还为有放回随机抽样，可能重复，不能对应62个不同种子的集合。第46–52行仅用严格大于和n/B；1000次频率估计本身不能支持P<1e-16。论文可能另用统计过程，当前脚本无法证明。建议修复需用同一背景中无放回的真实GeneID集合、明确尾部及ties，并采用有限置换校正；**尚未实施**。
3. [45+17test.pl第10–18行](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/{COMMIT}/Section4/code/45%2B17test.pl#L10-L18)按Perl哈希遍历顺序取45/17，没有显式shuffle或可复现种子；第36行固定除17。不能将哈希随机化等同于经过核实的可控均匀划分。当前输出只是17留出基因出现在45训练种子邻居集合中的召回百分比，不含候选排名或度数基线。
4. [net-direct.pl第14–32行](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/{COMMIT}/Section4/code/net-direct.pl#L14-L32)先收集接触种子的边端点，再取该节点集合内的诱导边，使用第7列权重。它与另两个脚本明确读取**edge-slimio-lowconf.txt**。不能用highconf文件默默替代。
5. 三份脚本均未对open使用or die；缺网络文件可能产生警告和空输出，不能将此类输出算复现成功。

## 资源复用与待确认数据

- 原始脚本/分析说明：original_section4/；原件保留，修复未实施。
- 原作者62种子：inputs/62kernel.txt，SHA256 `{status['input_seed_sha256']}`。
- 已存在GSE199932 highconf正文和官方gzip，未重复下载/构建，未用作lowconf替代。三个脚本所需原低置信整合网络在已核查资源中尚未定位为可验证原件；发现代码停止条件后没有再启动大型获取。
- 已找到MaizeGDB归档的v4-v5对照TSV和MaizeMine AGPv4 ID清单。后者不是成对映射，不能冒充MaizeMine官方映射导出。本轮未执行映射，之后需先核对对照来源，再基于完整源/目标关系筛严格双向1:1，其余单列。

完整路径、字节/哈希及状态见resource_inventory.csv。不声称排除所有别名数据文件，只报告已核查且可确认来源的文件。

## 评价指标、预测与映射数量

|项目|本次结果|
|---|---|
|62已知种子|62唯一ID，已核实原文件|
|45/17验证、原网络提取|未运行|
|原显著性P值|未计算，原脚本不具有效计算前提|
|邻居/度数/PPR比较|未运行，尚无方法选择依据|
|候选基因/Top100/500/1000|未生成，预测数量为未计算，不能填0或编造|
|严格v5映射成功数|未计算|

没有生成预测结果或评价指标占位文件。原论文报告的约52%平均邻居召回及最高82%仅为论文参考，不是本次运行结果。

## 建议下一步（未执行）

先核准上述实质性修复，并确认原lowconf输入；保留原算法失败版本与修复diff。修复范围应明确：真实GeneID无放回抽样、显式固定随机种子和45/17索引记录、有效置换P值及文件校验。随后在**同一组留出划分**上比较邻居排序、度数基线和PPR，报告留出种子的Recall@100/500/1000、排名指标及相对基线差异，不把未注释基因当真阴性。验证后才用全部62种子做全网络关联排序并排除种子，最后做严格v5映射。所有新增评分均标为网络关联分数，与原论文复现分开；不称概率。

未修改花期文件、原始数据、网站、Neo4j或服务器。没有开展无关文献检索、深度模型训练或环境排查。
'''
put(OUT/'kernel_INM_preflight_report.md',report)
put(OUT/'audit/save_kernel_preflight.py',Path(__file__).read_bytes())
records=[]
for p in sorted(OUT.rglob('*')):
    if p.is_file() and p.name!='SHA256SUMS.txt':records.append((str(p.relative_to(OUT)),sha(p)))
put(OUT/'SHA256SUMS.txt',''.join(h+'  '+n+'\n' for n,h in records))
mirror=W.parent/'outputs/kernel_development_INM_v1';mirror.mkdir(parents=True,exist_ok=True)
for name in ['kernel_INM_preflight_report.md','run_status.json','resource_inventory.csv','original_code_audit.csv','SHA256SUMS.txt']:
    put(mirror/name,(OUT/name).read_bytes())
print(json.dumps({'state':status['state'],'report':str(OUT/'kernel_INM_preflight_report.md'),'seeds':len(genes),'predictions':None,'v5_mapped':None,'original_code_changed':False,'mirror':str(mirror)},indent=2))
