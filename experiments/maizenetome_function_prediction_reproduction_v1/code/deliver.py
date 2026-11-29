"""Finalize the audit from saved results; no network scoring or experiments."""
import csv,json,sys,platform,importlib.metadata,re
from pathlib import Path
from collections import Counter
O=Path(__file__).resolve().parents[1];sys.path.insert(0,str(O/'code'));sys.path.insert(0,str(O))
from prepare import read,save,js,sha,P,E,H,OLD,COMMIT
import integration_api as api

def main():
 results=read(O/'reproduction_results.csv');network=read(O/'network_inventory.csv');traits=read(O/'trait_availability.csv');e=read(O/'evaluation_results.csv')
 # Correct metadata from original control_train_ids, not a numerical metric change.
 for row in e:
  if row['module']=='NG Section4' and 'recall' in row['protocol']:row['reference_count']=45;row['test_count']=17
 save('evaluation_results.csv',e)
 algorithms=[
 {'module':'Directly Connected Network','status':'METHOD_REPRODUCTION','original_implementation':'Section4/code/net-direct.pl lines1–34','formula':'V_S=union endpoints of E incident to S; E_S={(u,v) in E:u,v in V_S}; candidates=V_S minus S','parameters':'native undirected edges, no new confidence threshold; selected input layer fixed','original_score':'NA; no published aggregate gene score or ranking','native_validation':'independent raw two-pass extraction:32 nodes130 edge records29 nonseed candidates','website_equivalence':'NOT_VERIFIED; compatible with help, backend unavailable','limitations':'NG Fig4a twoALOG genes absent in this slimcoexpression one-hop set; paper example not fully reproduced'},
 {'module':'QTG Interaction Score','status':'BLOCKED','original_implementation':'website form POST cgi-bin/qtgfinder.py; not in inspected GitHub tree','formula':'published first step mean shortest distance to QTL-related elements; subsequent normalization against all-node shortest distances unspecified','parameters':'QTL interval AGPv4, related genes, selected network, optional mutation/DE annotations','original_score':'one archived value only; not recomputed','native_validation':'reuse prior qPH7 input/adjacency check only','website_equivalence':'NO executable original scoring backend','limitations':'normalizer, missing/self distances, background, score direction and ties unresolved; no whole-genome mode verified'},
 {'module':'Pathway Mapping','status':'PARTIAL_REPRODUCTION','original_implementation':'MP supplement PDF3–4; help3.3; unweighted NG NetInfo.r5,17','formula':'unweighted distances up to2 via direct edge or shared intermediate; retain both literal<2 and S1<=2 flags','parameters':'same native layer, no edge strength->distance conversion','original_score':'hop distance only, not a per-gene association score','native_validation':'54 published S1 pairs checked in4 available layers; pair-level outputs saved','website_equivalence':'NOT_VERIFIED; threshold/confidence/full-vs-slim ambiguous','limitations':'3D and full coexpression edge layers unavailable; no novel whole-genome gene ranking implied'},
 {'module':'Module Network','status':'METHOD_REPRODUCTION','original_implementation':'9 author precomputed module files; Section1/networkconstruction.md MCL14-137 --abc','formula':'union original module memberships containing supplied seeds; exclude seeds from candidates','parameters':'reuse original partitions; no reclustering, inflation or new filtering','original_score':'NA; module membership itself has no gene score','native_validation':'MP example Zm00001d042282: original1 module,6 other genes exactly matched','website_equivalence':'module IDs/layout/SQL backend not checked','limitations':'stored memberships omit some graph nodes; reason not inferred; Module Hit Fisher enrichment is documented separately, not implemented here'}]
 save('algorithm_inventory.csv',algorithms)
 predictor=api.Predictor()
 assert predictor.query(trait='花期')['status']=='AMBIGUOUS_TRAIT'
 for q in ['籽粒发育','雄穗分枝数','散粉期 DTA']:
  seed=predictor.retrieve_seeds(q);assert seed['status']=='OK'
  g=seed['seeds'][0];excluded=predictor.retrieve_seeds(q,exclude_genes=[g['gene_id_v5']]);assert g['gene_id_v5'] not in {r['gene_id_v5'] for r in excluded['seeds']}
 assert predictor.query(trait='不在登记表中的全新表型')['status']=='NO_VERIFIED_TRAIT_MATCH'
 # Do not confuse author benchmarks/transcribed ranks with fresh predictive tests.
 low=next(n for n in network if n['network']=='slimio_lowconf')
 direct_examples=[r for r in results if r['module']=='Integration prototype']
 ready=sum(r['can_generate_direct_set']=='True' for r in traits)
 lines=['# MaizeNetome通用功能关联预测复现与集成V1','',
 '结论：已完成原始一跳邻域方法和作者预计算MCL模块成员检索的可运行原型；Pathway Mapping为部分复现；QTG Interaction Score精确评分仍受阻。没有把自拟评分、MaizeNet的LLS求和或QTG-Miner机器学习冒充MaizeNetome。没有新增模型训练或权重。','',
 '## 四个模块的真实方法与状态','',
 '|模块|本轮状态|实际完成|','|---|---|---|',
 '|Directly Connected Network|METHOD_REPRODUCTION|严格复用Section4一跳端点集合与邻域诱导边规则；原始边权保留，没有新造基因评分|',
 '|Module Network|METHOD_REPRODUCTION|9套MCL原始分组，按种子找成员；没有重新聚类|',
 '|Pathway Mapping|PARTIAL_REPRODUCTION|原生无权距离1/2、共同中间节点及54对S1逐层核对；未获得完整网站规则|',
 '|QTG Interaction Score|BLOCKED|已有公式仅描述平均最短距离及全网背景归一化；后半步和边界条件未公开|','',
 '直接邻域：先保留与至少一个参考基因相连的边的全部端点，再提取这些端点之间的原始边；候选为端点集合减去参考基因。多种子取并集、节点去重、原始边和自环保留。原Perl不定义候选综合分数、候选排序或数量上限。独立接口也不擅自对边权求和、取最大值或按连接数排序；original_score、rank为NA，原始边权位于network_evidence。ID排序仅用于稳定展示。','',
 '作者模块由MCL14-137构建，公开命令为mcl <edge-abc> --abc -o <module-file>，未显式给出inflation参数。优先复用分组，不能把Section2/module.pl误作聚类器：该脚本统计重复基因是否同模块。Module Hit另用Fisher富集，帮助页默认最少3个命中、最小模块5节点；网站背景及多重检验实装未取得，本轮没有用猜测的Fisher结果给候选排名。','',
 'Pathway Mapping补充方法说至少一个转录组/翻译组/PPI层距离小于2才支持，但S1和帮助页明确展示距离2为一个中间节点的关系。原NetInfo.r用make_graph(...,directed=F)，只输入前两列，再distances(p)，因此该公开脚本的距离是无权跳数，没有把权重反转当距离。本轮把<2和<=2两种标志同时保留；候选基因发现与输入基因之间的路径补边分别记录。不能将路径展示直接宣称全基因组新基因评分。','',
 'QTG第一步是区间候选到相关元素的平均最短距离，第二步使用该候选到全网基因的距离归一化；未确认是何种统计量/函数、有效参考集合、不可达与自距离处理。正文说高分更好，存档帮助页说低分更强，方向也不能擅自统一。网站表单要求AGPv4 QTL区间和相关基因，差异表达/变异字段用于标注；全网背景归一化不等于已验证全基因组候选模式。','',
 '## 原始案例核对','',
 '公开NG分蘖案例采用Tb1/Gt1/Tru1三个原生ID，在当前Slim Co-expression中获得32节点、130条诱导边、29个非种子；独立两遍原始文件扫描与稀疏接口完全一致。但ZmALOG1/2均未进入此单跳集合，因此没有成功完整复原Fig4a。无法据此判断是图示关系范围、full/slim层或版本原因，保留待核实，不扩大跳数以凑图。','',
 'MP原例Zm00001d042282在当前公开Slim Co-expression模块表命中1个模块，除本身外6个成员与原始文件逐项一致；网站实际输出/模块编号尚未核验。qPH7以前已核验251个输入、140个在网参考及截图首基因的12个直接参考邻居，本轮直接复用，没有重跑已完成检查。0.6052183186171212仅为截图中Zm00001d020851的作者分数，不是本轮计算结果。','',
 '|S1候选层|54对中双端覆盖|覆盖对的距离值一致数|','|---|---:|---:|']
 for r in results:
  if r['module']=='Pathway Mapping' and r.get('covered_pairs'):lines.append(f"|{r['network']}|{r['covered_pairs']}|{r['matching_distance_cells']}|")
 lines+=['','低置信PPI与翻译层在双端覆盖的S1记录上完全一致；高置信PPI和Slim Co-expression不完全一致。S1没有标清这些具体文件的置信版本及full/slim选择，缺失端点没有伪装为真实无连接。未覆盖对、缺3D层和阈值矛盾阻止网站级完整一致性认证。','',
 '## 网络、映射与复用','',
 f"完整登记10种层/置信配置，6套边表可直接计算，9套预计算模块可用。SlimIO低置信原始网络{low['node_count']}节点、{low['edge_records']}条边记录（含{low['self_loops']}自环），严格三源双向映射{low['strict_v5_count']}个v5基因，占原节点{100*float(low['strict_v5_fraction']):.2f}%，占44,303个v5基因{100*int(low['strict_v5_count'])/44303:.2f}%。详见network_inventory.csv。",
 '映射复用MaizeGDB正反向表与MaizeMine官方导出的交集，并在三源并集上要求全局双向唯一。与更早仅用单源/双源的25,289映射口径不同，不能无解释混用。本轮先在完整原生图上计算，再赋v5；未映射及歧义候选仍保留原ID。26308个全局严格配对并不意味着全部26308都在某个网络中。',
 '新增下载仅包括确实缺失的9套模块及低置信Interactome边表，全部核对作者Git blob SHA。其余网络、文献补充材料、标签、Section4/5历史结果均复用。未用MaizeNet2019的LLS网络与评分代替本项目；未用Section5分类器作为通用关联算法。','',
 '## 作者评价与历史复用','',
 'Section4原45/17的1000轮结果保留：平均邻居找回率52.95%±9.71%，45个均匀随机非种子参考背景24.23%±11.15%；原数字索引显著性脚本P=0无效，修正后的1000次置换P=1/1001。这些留出曾在全部62种子预先提取的7776节点集合上进行，具有筛选泄漏风险，不视为严格整网预测评价，也不重复运行。','',
 'MaizeNetome QTG作者用36个花期与19个株高基准基因、1–2Mb局部区间，报告Top30%最高约49%。按已取得S3的印出百分比直接计数，翻译层26/55=47.27%、Slim Co-expression25/55=45.45%，与正文49%仍有口径差异，不能调整阈值强行匹配。qPH7发表名次4/209（宽区间、翻译层）、1/52（窄区间、Co-expression）只作作者结果复用；缺完整分数和参考规则，未声称重算复现。Top30%名义随机预算为30%，每个区间实际候选数和并列判定不全，精确随机基线为NA。','',
 '## 独立接口与三个性状测试','',
 '|输入精确表型|合格种子/在网种子|原生候选|严格v5候选|','|---|---:|---:|---:|']
 for r in direct_examples:lines.append(f"|{r['case']}|{r['reference_count']}/{r['covered_reference_count']}|{r['candidate_count']}|{r['strict_v5_candidates']}|")
 lines += ['',
 f'共有{ready}个已有精确表型至少有1个冻结准入、严格映射且在lowconf中的参考基因，可生成邻域候选集合；这不是{ready}项已经独立验证的预测模型。',
 '自然语言入口目前复用冻结知识图谱功能证据导出及精确表型/同义词登记；宽口径“花期”返回歧义、要求选择DTA/DTS等。严格沿用approved_training_global，因此自动参考池为保守子集，不能误说只有上述数量的生物学已知基因。单/多原始v4或严格v5 ID可直接调用。已有RAG可将检索ID传给retrieved_gene_ids，但普通语义命中不能提升为功能种子；本轮未调用在线RAG、未新编码、未访问正式Neo4j，复杂任意自然语言的在线全链路尚未验证。',
 '来源隔离参数exclude_genes同时支持v4/v5，exclude_publications排除已知测试论文。测试证明留出ID/论文不会经冻结功能记录重新进入参考池；本轮仅作接口验证，没有新算Recall或宣称独立功能验证。没有合格参考或没有网内覆盖时弃权。AGPv4区间注释未核实，region参数明确返回BLOCKED_INTERVAL_ANNOTATION，不拿AGPv3 CUBIC或v5坐标硬筛。QTG请求返回BLOCKED。','',
 '示例（在本实验目录运行；不会启动正式服务）：','',
 '```powershell',
 '& D:\\cyq\\maizeGene\\.venv\\Scripts\\python.exe integration_api.py --trait "籽粒发育" --method direct',
 '& D:\\cyq\\maizeGene\\.venv\\Scripts\\python.exe integration_api.py --genes Zm00001d042282 --network slimcoexpression --method module',
 '```','',
 '## 部署前仍需完成','',
 '先取得作者QTG计算函数、真实版本的网络/SD背景、完整案例数值和网站输出，解决路径阈值与层版本差异；确认AGPv4区间注释；审查生产种子准入与表型歧义交互；将已有RAG/知识图谱只读检索与本原型连接并作端到端测试；确认第三方代码、数据和派生结果的发布许可。随后再经用户确认部署。本轮没有改网站、服务器、正式知识库或历史实验。','',
 '文章Crossref历史存档登记CC BY-NC-ND4.0；公开GitHub未见明确LICENSE，网站公开可访问不等于后端/数据库发布授权。原始资料仅本地缓存并保留归属，未重新公开发布。','',
 '## 资料定位','',
 '- [NG原文](https://doi.org/10.1038/s41588-022-01262-1)：Methods“Integrative omics”及“Network characteristics”；本地publisher_article_text.txt181、211行。',
 '- [原始net-direct.pl](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/'+COMMIT+'/Section4/code/net-direct.pl)：1–34行。',
 '- [网络构建/MCL命令](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/'+COMMIT+'/Section1/networkconstruction.md)。',
 '- [NetInfo.r](https://github.com/hanlinqian/IntegrativeNetworkMap/blob/'+COMMIT+'/Section1/code/NetInfo.r)：5行无向建图、17行无权距离。',
 '- [MP原文](https://doi.org/10.1016/j.molp.2023.08.002)和[原始补充材料](https://ars.els-cdn.com/content/image/1-s2.0-S1674205223002186-mmc1.pdf)：PDF3–4页方法、5–8页S1、9–13页S2、14–31页S3、32页S4。',
 '- 存档帮助页2.2/2.3/3.1/3.3/4.5/4.6；表单明确指向cgi-bin/qtgfinder.py。完整真实路径和哈希见source_manifest.csv。',
 '- 出版社正文直连403；方法以本地原始补充材料、NG原文及原仓库为依据。当前网站HTTP403、HTTPS SSL中断，未取得可比网站输出。','',
 '独立核验记录见independent_verification.json，限定为本轮确实实现的操作，不认证未取得公式的QTG或网站一致性。']
 (O/'summary.md').write_text('\n'.join(lines),encoding='utf-8')
 missing='''# 需要向作者索取的最小资料

1. `cgi-bin/qtgfinder.py`中读取QTL候选、参考元素、最短距离、归一化及排序的函数和依赖；若不能给代码，请给出完整公式。特别说明全网背景、不可达、自距离、无覆盖参考、有效参考数、分数方向、并列及候选过滤。
2. qPH7宽区间251个参考的完整候选输出：209个候选的原始score、rank、有效参考数、所选networktype、网络/SD文件版本和哈希。窄区间52候选同样保存；截图首值不能替代完整校验数据。
3. `pathwaymapping.php`实际调用的Python/SQL函数：阈值是<2还是<=2，full/Slim层选择、高低置信映射、无覆盖和中间节点规则；以及S1对应的4个精确网络文件。当前缺完整Co-expression和3D原始层，未下载大文件凑数。
4. `netc.php`邻接查询函数/SQL：单/多参考的并集或交集、是否提取邻域诱导边、是否去自环/去重复、分页上限及排序。Section4代码完整可复用，但尚不能证明网站实装完全相同。
5. `module_search.php/module_hit.php`模块编号到公开MCL文件行号的对应、最小模块过滤及Fisher背景/校正规则。公开9套MCL分组已经取得，不需要索要整个网站或重新聚类。
6. B73 AGPv4基因坐标注释的确切版本及QTL区间候选定位规则；没有该文件，不能混用CUBIC AGPv3或B73v5坐标。
7. 后端代码、网络数据及派生结果公开展示的适用许可。此次仅作本地原型，未发布第三方源代码。

其他尚未完成：在线RAG/知识图谱的复杂自然语言意图识别、生产种子资格策略、网站端到端输出一致性和部署。可用功能不受这些阻塞影响，已完成直接邻域与原模块成员检索。
'''
 (O/'missing_resources.md').write_text(missing,encoding='utf-8')
 for row in read(O/'source_manifest.csv'):
  if row.get('sha256'):assert sha(row['path'])==row['sha256']
 required=['summary.md','source_manifest.csv','algorithm_inventory.csv','network_inventory.csv','reproduction_results.csv','evaluation_results.csv','prediction_examples.csv','integration_api.py','missing_resources.md','run.log']
 for f in required:assert (O/f).is_file() and (O/f).stat().st_size>0
 ver=json.loads((O/'independent_verification.json').read_text(encoding='utf-8'));ver.update(required_files_checked=required,delivery_input_hashes_rechecked=True,natural_language_ambiguity_test='PASS',v5_exclusion_test='PASS',algorithm_status_counts=dict(Counter(x['status'] for x in algorithms)),code_sha256={str(p.relative_to(O)):sha(p) for p in [O/'integration_api.py',O/'code/prepare.py',O/'code/reproduce.py',O/'code/deliver.py']})
 js('independent_verification.json',ver)
 js('environment.json',{'python':sys.version,'executable':sys.executable,'platform':platform.platform(),'numpy':importlib.metadata.version('numpy'),'scipy':importlib.metadata.version('scipy'),'original_commit':COMMIT,'model_training':False,'new_scores':False})
 print('DELIVERY_COMPLETE',json.dumps({'qualified_exact_endpoints_with_seed':ready,'networks_ready':sum(n['status']=='REUSABLE_NATIVE_NETWORK' for n in network),'module_files':9,'algorithm_status_counts':ver['algorithm_status_counts'],'candidate_examples':[{'trait':r['case'],'native':r['candidate_count'],'v5':r['strict_v5_candidates']} for r in direct_examples]},ensure_ascii=False),flush=True)
if __name__=='__main__':main()
