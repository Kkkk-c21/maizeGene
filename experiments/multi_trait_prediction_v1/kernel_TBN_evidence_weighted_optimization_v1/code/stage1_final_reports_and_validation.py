import csv,json,re,hashlib,shutil,pickle,collections,sys
from pathlib import Path
import numpy as np
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'kernel_TBN_evidence_weighted_optimization_v1';K=M/'kernel_development_INM_v1'
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def wr(p,rs):
 rs=list(rs);keys=list(dict.fromkeys(k for r in rs for k in r))
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rs)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
backup=O/'audit/before_final_consistency_refinement';backup.mkdir(exist_ok=True)
for name in ['kernel_existing_evidence_registry.csv','TBN_existing_evidence_registry.csv','kernel_gene_evidence_expansion.csv','TBN_gene_evidence_expansion.csv','evidence_tier_summary.csv','historical_positive_overlap_audit.csv','external_literature_search_results.csv','literature_duplicate_audit.csv','literature_increment_candidates.csv']:
 p=O/name;dst=backup/name
 if not dst.exists():shutil.copyfile(p,dst)
raw=rd(M/'independent_benchmark_preparation_v1/positive_evidence_registry.csv');oldids={t:{r['original_gene_id'] for r in raw if r['trait']==t} for t in ['kernel','TBN']};oldv5={t:{r['gene_id_v5'] for r in raw if r['trait']==t and r['strict_v5_mapping']=='YES'} for t in oldids}
common=rd(M/'GO_A2_INM_fusion_validation_v1/audit/strict_common_identity.csv');reverse={r['gene_id_v5']:r['gene_id_original'] for r in common};nodes=set((K/'candidate_ranking_20261125_v1/cache/node_order.txt').read_text().splitlines());base=pickle.load((M/'GO_functional_ranking_full_v1/cache/base.pkl').open('rb'));bp=pickle.load((M/'GO_functional_ranking_full_v1/cache/BP_metadata.pkl').open('rb'));idx={g:i for i,g in enumerate(base['genes'])};sources={}
for t in ['kernel','TBN']:
 e=rd(O/(t+'_gene_evidence_expansion.csv'))
 for r in e:
  g=r['gene_id_v5'];rawid=r['original_gene_id'];r['new_distinct_gene_vs_historical_positive']=('NO' if rawid in oldids[t] or g in oldv5[t] else ('YES_STRICTLY_MAPPED' if g!='NA' else ('YES_NONPROTEIN_LOCUS_OUTSIDE44303' if rawid=='zma-miR156h' else 'UNCONFIRMED_IDENTITY_DO_NOT_COUNT_AS_NEW_IN_GENOME')))
  if r['doi']=='10.1016/j.cj.2024.12.002':r['title']='ZmADT2 regulates maize kernel development via the auxin signaling pathway';r['source_excerpt']='NA_PUBLIC_PRIMARY_ABSTRACT_PARAPHRASE_IN_NOTES';r['notes']+='; primary public abstract reports mmsu reduced kernel/endosperm and auxin-rescued phenotype'
  if r['doi']=='10.1016/j.jia.2026.11.018':r['title']='ZmMORF3 orchestrates mitochondrial RNA editing and kernel development through ZmMORF1/8-PPR module in maize';r['source_excerpt']='NA_MAIN_TEXT_NOT_RETRIEVED'
 wr(O/(t+'_gene_evidence_expansion.csv'),e);sources[t]=e
# Refresh all literal-mention counts after conservative DOI/PMID-only de-duplication.
registries={};summary=[];overlap=[];rstats={};order=['A1','A2','B1','B2','B3','C','待核实','U']
for t in ['kernel','TBN']:
 regs=rd(O/(t+'_existing_evidence_registry.csv'));mentions=collections.Counter(r['gene_id_v5'] for r in rd(O/'tables'/(t+'_automatic_gene_mentions_pending.csv')))
 for r in regs:
  g=r['gene_id_v5'];r['automatic_literal_mentions_pending']=mentions[g] if g!='NA' else 0
  if r['highest_evidence_tier'] in ['U','待核实'] and not int(r['curated_evidence_record_count']):r['highest_evidence_tier']='待核实' if mentions[g] or r['historical_author_positive']=='True' else 'U';r['all_evidence_tiers']=r['highest_evidence_tier']
  selected=[e for e in sources[t] if (g!='NA' and e['gene_id_v5']==g) or g=='NA' and e['original_gene_id'] in r['original_gene_ids'].split('|')]
  # Original author seven genes have both functional experiments and mapped QTL source support.
  if t=='TBN' and any(e['doi']=='10.1038/s41467-023-41022-1' and e['evidence_tier']=='A1' for e in selected):r['all_evidence_tiers']='|'.join(x for x in order if x in set(r['all_evidence_tiers'].split('|'))|{'B1'})
  original=[x for x in r['original_gene_ids'].split('|') if x in nodes];d=reverse.get(g)
  r['in_INM_original_source_ID']=bool(original) if any(x.startswith('Zm00001d') for x in r['original_gene_ids'].split('|')) else 'NA_NOT_ORIGINAL_V4'
  r['in_INM_strict_v5_common']=bool(d);r['in_INM_lowconf']=bool(original or d) if original or d or r['in_INM_original_source_ID'] is False else 'NA_UNRESOLVED_ID'
  if g in idx:r['GO_BP_terminal_IDs']='|'.join(bp['terms'][i] for i in bp['terminal'][idx[g]]) or 'NA'
  else:r['GO_BP_terminal_IDs']='NA'
  if r['historical_author_positive']=='True' or selected:
   overlap.append(dict(trait=t,gene_id_v5=g,original_ids=r['original_gene_ids'],historical_test_positive=r['historical_author_positive']=='True',historical_weak_control=r['historical_weak_control']=='True',GWAS_candidate=int(r['GWAS_source_rows'])>0,curated_evidence=bool(selected),automatic_mentions_pending=int(r['automatic_literal_mentions_pending']),highest_tier=r['highest_evidence_tier'],new_gene_identity_status='|'.join(sorted({e['new_distinct_gene_vs_historical_positive'] for e in selected})) or 'NA',future_independent_validation=False,reentry_risk='fold-wide exclusion needed for all evidence layers; no seeds added in Stage1'))
 wr(O/(t+'_existing_evidence_registry.csv'),regs);registries[t]=regs
 for tier in order:
  hi=[r for r in regs if r['highest_evidence_tier']==tier];support=[r for r in regs if tier in r['all_evidence_tiers'].split('|')]
  summary.append(dict(trait=t,evidence_tier=tier,unique_entities_highest_tier=len(hi),unique_entities_any_support=len(support),strict_v5_highest_tier=sum(r['gene_id_v5']!='NA' for r in hi),strict_INM_common_highest_tier=sum(r['in_INM_strict_v5_common'] for r in hi),historical_author_positive_in_tier=sum(r['historical_author_positive']=='True' for r in hi),count_unit='unique source gene entities; unresolved/nonprotein separate from confirmed protein-gene IDs',source='curated primary/Pilot10; Atlas GWAS source rows; actual current GO-BP; literal mentions remain pending',caveat='B2=0 verified repeat-support candidates in current row export, not a claim of no replication in literature; related phenotypes preserved'))
 a1=[r for r in regs if r['highest_evidence_tier']=='A1'];cur=sources[t];newmapped={e['gene_id_v5'] for e in cur if e['evidence_tier']=='A1' and e['new_distinct_gene_vs_historical_positive']=='YES_STRICTLY_MAPPED'}
 rstats[t]=dict(original_labels=len([r for r in raw if r['trait']==t]),original_strict_v5=len(oldv5[t]),A1_source_entities=len(a1),A1_unique_v5=sum(r['gene_id_v5']!='NA' for r in a1),A1_INM_common=sum(r['in_INM_strict_v5_common'] for r in a1),A1_new_strict_v5_vs_old=len(newmapped),A1_new_common_vs_old=sum(g in reverse for g in newmapped),A1_identity_unconfirmed_new_entities=sum(e['evidence_tier']=='A1' and e['new_distinct_gene_vs_historical_positive'].startswith('UNCONFIRMED') for e in cur),A1_new_nonprotein=sum(e['evidence_tier']=='A1' and e['new_distinct_gene_vs_historical_positive'].startswith('YES_NONPROTEIN') for e in cur),curated_records=len(cur),curated_unique_mapped_gene_ids=len({e['gene_id_v5'] for e in cur if e['gene_id_v5']!='NA'}),GWAS_any_candidate_genes=sum(int(r['GWAS_source_rows'])>0 for r in regs),weak_control_count=sum(r['historical_weak_control']=='True' for r in regs),curated_A1_in_weak_control=sum(r['highest_evidence_tier']=='A1' and r['historical_weak_control']=='True' for r in regs),GWAS_historical_positive_overlap=sum(r['trait']==t and r['historical_test_positive'] and r['GWAS_candidate'] for r in overlap),A1_curated_list=[dict(symbol=r['gene_symbols'],v5=r['gene_id_v5'],old_label=r['historical_author_positive'],common=r['in_INM_strict_v5_common']) for r in a1])
wr(O/'evidence_tier_summary.csv',summary);wr(O/'historical_positive_overlap_audit.csv',overlap)
# Every claimed external search record must correspond to a primary source actually browsed this stage.
checked={'10.1016/j.jia.2026.11.018','10.1016/j.cj.2024.12.002','10.3724/sp.j.1006.2026.63022','10.1111/nph.71543','10.1038/s41477-026-02238-3','10.1093/plcell/koaa008','10.1016/j.molp.2021.11.013','10.1371/journal.pgen.1008764','10.1038/s41477-025-02007-8','10.1111/j.1365-313x.2009.03802.x','10.1111/pbi.14463','10.3390/ijms23052586','10.3389/fpls.2023.1183697','10.1038/s41467-023-41022-1'}
cat=rd(O/'tables/library_identity_catalogue.csv');bydoi={r['doi'].lower():r for r in cat if r['doi']!='NA'};bypmid={r['pmid']:r for r in cat if r['pmid']!='NA'};ext=[r for r in rd(O/'external_literature_search_results.csv') if r['doi'].lower() in checked];dup=[]
for r in ext:
 match=bydoi.get(r['doi'].lower()) or bypmid.get(r['pmid']);r['in_existing_library']=bool(match);r['existing_key']=match['publication_key'] if match else 'NA';r['source_channel']='official PubMed/PMC/journal pages via web tool; direct EuropePMC API blocked'
 dup.append(dict(doi=r['doi'],pmid=r['pmid'],title=r['title'],existing_key=r['existing_key'],confirmed_duplicate=bool(match),basis='EXACT_DOI_OR_PMID' if match else 'NO_IDENTIFIER_MATCH; title similarity not enough alone'))
wr(O/'external_literature_search_results.csv',ext);wr(O/'literature_duplicate_audit.csv',dup);inc=[dict(r,increment_status='METADATA_ONLY_PENDING_COMPLETE_AUTHORS_AND_LEGAL_FULLTEXT') for r in ext if not r['in_existing_library']];wr(O/'literature_increment_candidates.csv',inc)
(O/'literature_increment/metadata_increment.json').write_text(json.dumps(inc,ensure_ascii=False,indent=2),encoding='utf-8')
local=json.loads((O/'audit/local_literature_search_summary.json').read_text());oldstats=json.loads((O/'audit/evidence_expansion_summary.json').read_text());stats=dict(date='2026-11-27',traits=rstats,local_search=local,external=dict(actually_browsed_primary_publications=len(ext),confirmed_missing_from_entire_local_library=len(inc),kernel_missing=sum(r['trait']=='kernel' for r in inc),TBN_missing=sum(r['trait']=='TBN' for r in inc),API_status='FAILED_STOPPED; minimal empty-export recovery and web-source fallback',fulltext_increment_payloads_downloaded=0,metadata_only_not_complete_library_import=True))
(O/'audit/final_stage1_statistics.json').write_text(json.dumps(stats,ensure_ascii=False,indent=2),encoding='utf-8')
# Exact text-only duplicate matching is now a REVIEW queue, never an automatic merge.
groups=collections.defaultdict(list)
for r in cat:groups[re.sub('[^a-z0-9]','',r['title'].lower())].append(r)
titlepairs=[]
for group in groups.values():
 if len(group)>1:
  for r in group[1:]:titlepairs.append(dict(key1=group[0]['publication_key'],key2=r['publication_key'],title=r['title'],status='TITLE_ONLY_POTENTIAL_DUPLICATE; author/year verification required; records retained'))
if titlepairs:wr(O/'tables/title_only_potential_duplicates_NOT_MERGED.csv',titlepairs)
duplocal=rd(O/'tables/library_duplicate_audit_local.csv')
for r in duplocal:r['duplicate_basis']='EXACT_DOI_OR_PMID_ONLY; NOT_TITLE_ONLY'
wr(O/'tables/library_duplicate_audit_local.csv',duplocal)
# Resource inventory: true raw/clean/FAISS scopes and read-only endpoints.
resources=[dict(component='EuropePMC原始采集库',path=str(P/'maize_literature/01_数据/01_原始数据/maize_papers.csv'),scale=225007,use='whole title+abstract search; original library unchanged'),dict(component='清洗分类文献主表',path=str(P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0/papers_master.csv'),scale=72467,use='whole title+abstract and existing screening flags; not all records in vector index'),dict(component='标题摘要FAISS',path=str(P/'embeddings/literature-full-v1/faiss/index.faiss'),scale='71767x768',use='existing frozen-query search Top3000 each; no full embedding regeneration'),dict(component='文献语义接口',path=str(P/'backend/literature_api.py'),scale='encode_query/find_similar_papers',use='prior protocol and query resources reused; no backend change/start'),dict(component='基因文献接口',path=str(P/'backend/gene_literature.py'),scale='identity+curated/automatic distinction',use='official aliases/strict legacy resources reused; no automatic functional promotion'),dict(component='基因文献证据',path=str(P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0/gene_trait_evidence.csv'),scale='existing mixed manual/automatic evidence',use='human review status preserved; 344 keyword related rows inspected, mostly pending'),dict(component='QTG-Miner作者原文',path=str(M/'independent_benchmark_preparation_v1/references/TBN_QTG_Miner_author_article.xml'),scale='7 validated QTGs plus65 known source genes statement',use='7 exact v4 accession IDs extracted; failed Data11 not downloaded again')]
wr(O/'tables/literature_resource_inventory.csv',resources)
# Documentation distinguishes source entities, strict IDs and biological independence.
def tier_table(t):
 return '\n'.join('|'+ '|'.join(str(r[k]) for k in ['evidence_tier','unique_entities_highest_tier','unique_entities_any_support','strict_v5_highest_tier','strict_INM_common_highest_tier'])+'|' for r in summary if r['trait']==t)
def aset(t):return '、'.join(r['symbol'] for r in rstats[t]['A1_curated_list'])
report=f'''# Stage 1：籽粒/TBN证据资源与历史未命中审计

2026-11-27。**审计与可追溯证据扩充完成；外部增量资源为部分完成。没有训练、加权模型、权重选择、重划分、重新网络评分或新Recall试验。** 文献等级A1/A2不是RAG算法A1/A2。仅有来源记录也不等于可用于无泄漏预测。

## 当前资源及可复用范围

作者标签仍是籽粒62、TBN57；严格v5为60、53，原始未映射者不删除。它们并不等同于62/57条已独立确认单基因实验。TBN63个历史对照保留“弱对照”角色；未核实真实功能阴性。没有可确认的籽粒真实阴性集合。

本轮已审校A1来源实体：籽粒{rstats['kernel']['A1_source_entities']}、TBN{rstats['TBN']['A1_source_entities']}；其中严格v5且可进入现有INM共同空间的不同基因分别 **{rstats['kernel']['A1_INM_common']}、{rstats['TBN']['A1_INM_common']}**。这些是本轮核实下限，不是全领域总数。未解决映射/非编码靶标另列，不能冒充可入模蛋白基因。相对旧作者标签，新增且严格映射A1为 **{rstats['kernel']['A1_new_strict_v5_vs_old']}、{rstats['TBN']['A1_new_strict_v5_vs_old']}**；身份未解决者不计为已确认新增独立基因。

籽粒A1来源名单：{aset('kernel')}。

TBN A1来源名单：{aset('TBN')}。

## 证据层级与重叠

计数按来源基因实体去重；最高层互斥，“任何支持层”允许重叠。A1仍须进一步按早期胚致死、胚乳/糊粉层、灌浆/大小等端点分层；TBN按主分枝数，分枝区长度、耳长、穗行数和定性花序结构分别保留。联合干预NAC128/130不计两条孤立A1。miR156h不是44303蛋白基因之一。

### 籽粒

|层级|最高层实体|任何支持层|严格v5最高层|INM共同最高层|
|--|--:|--:|--:|--:|
{tier_table('kernel')}

### TBN

|层级|最高层实体|任何支持层|严格v5最高层|INM共同最高层|
|--|--:|--:|--:|--:|
{tier_table('TBN')}

本地GWAS导出涉及334个籽粒相关候选（最终大小、粒重、穗行数等，**不能全部等同发育缺陷阳性**）和226个TBN候选，主要为B3。当前未在同一端点的已映射基因上核实可升B2的独立重复支持；0是“本轮已核实数”，不是文献中不存在多群体/多研究。重复环境/Study ID不能充当独立群体，精细定位区间也不能把全部基因变成因果阳性。原始阈值、LD和效应量未逐篇核实；这些源导出不是替代原始补充候选表。

## 文献扩充

全量扫描原始225007和清洗72467条。按明确DOI/PMID合并为{local['deduplicated_library_records']}条身份记录；无标识同标题保留待审，不能宣称这些都为独立研究。籽粒/TBN分别得到{local['hits']['kernel']['candidate_publications']}、{local['hits']['TBN']['candidate_publications']}条检索候选。使用关键词、已知基因名/别名/历史ID以及现有FAISS的两个冻结查询各Top3000；机制扩展检索有独立标记。原始库中未入FAISS者也参与关键词检索。

6千/3千是检索候选，不是审定相关研究。自动提及保留在pending表，不自动成为A1或C功能结论。当前实质审校扩充记录为籽粒23、TBN18条，论文/基因可重复；准确基因去重和映射在统计JSON及主表。

从本地QTG-Miner全文找到7个已验证QTG：ZmKinesin(d042795)、ZmOXR(d052219)、NS2(d052598)、ZmHD-ZIP120(d020804)、LRS1(d012295)、ZmPRP4K(d012452)、ZmVAMP(d025939)。证据包括EMS/CRISPR，主分枝数方向和原文图表已记录；未从图形臆测数值效应。它们来自同一论文、INM引导发现，不能算7个独立研究或新的盲测集。[原始研究](https://doi.org/10.1038/s41467-023-41022-1)

另外，UB3的TBN转基因验证、KRN5b的Fig2e TBN编辑结果等按实际端点登记；有耳部表型的标题不自动证明TBN。ZmABI19、ZmGRAS11存在官方ID候选歧义；ZmEMF1a本地身份未解决，均未强制匹配。DEK36旧候选引用实际是QTL/异源互补研究，未升级；原作者标签保留。证据可信度、遗传效应及算法评分各为独立字段。

## 历史未命中与泄漏

复用96900条既存逐轮排名、生成3821行逐基因诊断，覆盖GO/A2、共同空间融合、旧N/NF/LR、PU抽样、RA和作者SD/LR。全部保存了协议名，不能跨候选空间直接比较。原17/11测试和映射后分母分别记录；未映射排名填NA。

原籽粒62基因中37有其他已知阳性一跳连接，23仅二跳，2更远。N不能给无直接边者正向分，但LR许多未命中仍有直接连接/功能证据，头部区分也有限。旧N/NF/LR/RA Top50独立找回3/5/5/2个，合并10个。TBN原SD/LR Top50反复命中同一高连接基因d033859，未增加独立阳性覆盖；其余基因多数仍有一/二跳证据，不能一概归因网络缺失。详见两个missed_positive_diagnosis表及冻结历史报告。

现共同空间历史融合的Top50不同阳性：籽粒A2/INM/融合为4/3/5；TBN为10/1/11。它们是当前注释条件性找回，并非新增独立预测证据。新表只汇总原有Recall，增加从保存排名推导的期望MRR和描述性随机富集；按追加任务，不新增百分位Recall或重新评价。

弱GWAS候选与历史测试阳性重叠：籽粒{rstats['kernel']['GWAS_historical_positive_overlap']}、TBN{rstats['TBN']['GWAS_historical_positive_overlap']}个。回填弱层时必须对整条证据流水线按每轮留出ID排除，不能只排网络种子。固定性状查询是通用性状词；本轮基因名检索是有意的标签知情证据审计，不能作为独立发现评价。旧GO画像/网络逐轮种子隔离已有独立代码校验；当前GO、卡片和文献可能含测试答案，静态Embedding不能因此被称为无泄漏。

## 下一阶段准入

已有资源足以整理更可靠的开发队列、设计预先固定的证据分层实验；**尚不足以声明独立预测提升、自动学习最优权重或把新增审阅文献直接作为未来独立验证集**。优先补：（1）65个TBN原始知识基因到57个网内标签的逐项来源及未核实文献；此前失败两次的Data11未再请求。（2）334/226候选对应原始GWAS补充表、效应/阈值/LD及群体重用信息。（3）ABI19、GRAS11、PAT7、EMF1a等源模型/序列与严格官方映射。（4）先冻结端点一致队列及未来证据隔离协议，再开展下一阶段。

外部增量仅部分完成：实际网页核查{len(ext)}篇原始来源/元数据，其中{len(inc)}篇在全量本地身份目录无DOI/PMID匹配。EuropePMC直连无有效记录，首次空导出IndexError已最小修复，未继续重复请求；PubMed/期刊网页替代核查已记录。增量包目前是部分元数据和证据索引，未伪称已取得完整原文、作者和全部补充表。

## 输出及校验

本目录包括要求的16个CSV/MD主输出和code/audit/references/tables/retrieval/literature_increment。历史输入SHA256复核与独立检查见 `audit/final_independent_validation.json`。只有新实验目录有写入。未训练、未改变权重、未修改正式文献库、网站、服务器、Neo4j或jxcgj。
'''
(O/'stage1_optimization_audit_report_zh.md').write_text(report,encoding='utf-8')
lit=f'''# 本地文献扩充及增量说明

这是检索与证据整理，不是系统综述完成声明，也不是新模型评价。日期2026-11-27。

|项目|籽粒|TBN|
|--|--:|--:|
|全库检索候选记录（DOI/PMID去重）|{local['hits']['kernel']['candidate_publications']}|{local['hits']['TBN']['candidate_publications']}|
|其中自动识别到的不同v5基因（普通提及，非功能证据）|{local['hits']['kernel']['gene_mentions_unique']}|{local['hits']['TBN']['gene_mentions_unique']}|
|人工来源审校证据记录|23|18|
|已审校A1、严格v5/INM共同空间|{rstats['kernel']['A1_INM_common']}|{rstats['TBN']['A1_INM_common']}|
|相对原标签新增且严格映射A1|{rstats['kernel']['A1_new_strict_v5_vs_old']}|{rstats['TBN']['A1_new_strict_v5_vs_old']}|
|已有GWAS导出候选（相关端点另记）|334|226|
|外部缺失文献元数据候选|{sum(r['trait']=='kernel' for r in inc)}|{sum(r['trait']=='TBN' for r in inc)}|

未完成全部6281/3177条候选的人工相关性裁定，因此“审定相关文献总数”和穷尽功能基因总数为NA。自动提及与全文中被引用的其他基因都不升级为实验支持。新B1审校、B2/B3/C及重叠见 evidence_tier_summary.csv；不能把334/226全部称为新增独立遗传因果基因。source-level candidate来源于既存Atlas导出，原始补表尚待补齐。

内含：全库命中表、逐字提及pending、120篇多路优先审查名单、逐基因审校、DOI/PMID重复审计、仅标题候选重复队列、原始资源清单。仅标题未有作者/年份证据时不自动合并。

外部直连失败细节与回退边界见 audit/external_failure_and_fallback.json。只修复空表导出一次，未重试整个网络检索；未重复失败TBN Data11。增量目录保留有来源的部分元数据，未修改正式库，未下载或重新计算225007篇文献向量。未获得完整原文时不编造图表位置/效应/候选清单；新元数据可用DOI继续核实。
'''
(O/'literature_expansion_report_zh.md').write_text(lit,encoding='utf-8')
# Preserve current implementation and historical failure information in the new experiment.
workspace=Path(__file__).parent
for name in ['stage1_local_evidence_search.py','stage1_external_literature.py','stage1_historical_diagnostics.py','stage1_finalize_evidence.py','stage1_final_reports_and_validation.py']:
 src=workspace/name;shutil.copyfile(src,O/'code'/name)
(O/'logs/external_API_attempt1_failure.log').write_text('IndexError: list index out of range at stage1_external_literature.py cw(): no usable records; direct API per-query errors not persisted. No full direct-API rerun. Empty output repaired once through curated web-source fallback.\n',encoding='utf-8')
# Independent structural validation, direct source reaggregation and immutable input hashes.
checks=[]
def check(n,v,detail=''):checks.append(dict(check=n,pass_check=bool(v),detail=detail))
before=rd(O/'audit/input_hashes_before.csv')
for r in before:check('historical input unchanged: '+r['role'],sha(Path(r['path']))==r['sha256'])
sidecar=P/'embeddings/maize-gene-emb-768-full/maize_gene_ids.txt';vectors=P/'embeddings/maize-gene-emb-768-full/maize_gene_emb.npy';vids=sidecar.read_text(encoding='utf-8-sig').splitlines();V=np.load(vectors,mmap_mode='r',allow_pickle=False)
check('embedding real shape and ID universe',V.shape==(44303,768) and len(set(vids))==44303 and set(vids)==set(base['genes']))
for t,regs in registries.items():
 check(t+' complete gene universe preserved',sum(r['gene_id_v5']!='NA' for r in regs)==44303 and {r['gene_id_v5'] for r in regs if r['gene_id_v5']!='NA'}==set(vids))
 check(t+' original author labels retained',sum(r['historical_author_positive']=='True' for r in regs)==(62 if t=='kernel' else 57))
 check(t+' all highest-tier counts sum to registry',sum(int(r['unique_entities_highest_tier']) for r in summary if r['trait']==t)==len(regs))
 check(t+' A1 strict unique count independently checked',len({e['gene_id_v5'] for e in sources[t] if e['evidence_tier']=='A1' and e['gene_id_v5']!='NA'})==rstats[t]['A1_unique_v5'])
 check(t+' unknown ID never assigned by semantic retrieval',all(r['mapping_status']!='SEMANTIC_MAPPING' for r in sources[t]))
 check(t+' no declared independent validation',all(r['independent_validation_eligible']=='False' for r in sources[t]))
 h=rd(O/(t+'_library_literature_hits.csv'));check(t+' hit publication keys unique',len(h)==len({x['publication_key'] for x in h})==local['hits'][t]['candidate_publications'])
 check(t+' automatic mention not promoted',all(r['evidence_tier']=='待核实' and r['primary_function_reviewed']=='False' for r in rd(O/'tables'/(t+'_automatic_gene_mentions_pending.csv'))))
for t in ['kernel','TBN']:
 diag=rd(O/(t+'_missed_positive_diagnosis.csv'));check(t+' ranks preserve NA for unmapped',all(r['rank_mean']=='NA' for r in diag if r['evaluable_test_appearances']=='0'))
check('all seven author QTGs recovered with explicit exact IDs',len([e for e in sources['TBN'] if e['doi']=='10.1038/s41467-023-41022-1'])==7)
check('63 weak controls preserved',sum(r['historical_weak_control']=='True' for r in registries['TBN'])==63)
check('C auxiliary does not assert experimental causality',all(r['usable_functional_positive']=='False' for regs in registries.values() for r in regs if r['highest_evidence_tier']=='C'))
check('no unverified candidate cited as DEK36 causal source',all(r['evidence_tier']=='待核实' for r in sources['kernel'] if r['gene_symbol']=='DEK36'))
check('known API failed subtask reported not silently complete',(O/'audit/external_failure_and_fallback.json').exists())
expected=['kernel_existing_evidence_registry.csv','TBN_existing_evidence_registry.csv','evidence_tier_summary.csv','historical_positive_overlap_audit.csv','kernel_missed_positive_diagnosis.csv','TBN_missed_positive_diagnosis.csv','historical_metrics_extended.csv','stage1_optimization_audit_report_zh.md','kernel_library_literature_hits.csv','TBN_library_literature_hits.csv','kernel_gene_evidence_expansion.csv','TBN_gene_evidence_expansion.csv','external_literature_search_results.csv','literature_increment_candidates.csv','literature_duplicate_audit.csv','literature_expansion_report_zh.md']
check('all16 requested main outputs exist and nonempty',all((O/x).is_file() and (O/x).stat().st_size for x in expected))
validation=dict(status='PASS' if all(r['pass_check'] for r in checks) else 'FAIL',check_count=len(checks),checks=checks,failed_checks=[r for r in checks if not r['pass_check']],independence_scope='separate source/hash/count implementation, not blinded biological second-reviewer adjudication',model_runs=0,new_Recall_trials=0,external_resource_status='PARTIALLY_COMPLETED')
(O/'audit/final_independent_validation.json').write_text(json.dumps(validation,ensure_ascii=False,indent=2),encoding='utf-8')
assert validation['status']=='PASS',validation['failed_checks']
(O/'task_status.md').write_text('Stage1 evidence/resource audit and historical aggregation: COMPLETE\nLocal broad literature retrieval and bounded source adjudication: COMPLETE_WITH_SCOPE_LIMITS\nExternal increment: PARTIALLY_COMPLETED (direct API failed/stopped; partial metadata fallback)\nWeighted model/training/new Recall: NOT_RUN\nIndependent validation readiness: BLOCKED_PENDING_PROTOCOL_AND_SOURCE_ISOLATION\n',encoding='utf-8')
outputs=[dict(path=str(p.relative_to(O)),bytes=p.stat().st_size,sha256=sha(p)) for p in O.rglob('*') if p.is_file() and p.name!='final_output_hashes.json']
(O/'audit/final_output_hashes.json').write_text(json.dumps(outputs,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(validation=validation['status'],checks=len(checks),traits={t:{k:v for k,v in r.items() if k!='A1_curated_list'} for t,r in rstats.items()},local_hits={t:v['candidate_publications'] for t,v in local['hits'].items()},external_checked=len(ext),external_missing=len(inc)),ensure_ascii=False,indent=2),flush=True)
