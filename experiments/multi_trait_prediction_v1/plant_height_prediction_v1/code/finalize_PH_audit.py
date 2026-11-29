import csv,json,re,hashlib,collections,shutil,difflib,ast
from pathlib import Path
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'plant_height_prediction_v1';H=P/'experiments/gene_trait_v1'
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def write(p,rows):
 with p.open('w',encoding='utf-8-sig',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def sha(p):
 z=hashlib.sha256()
 with p.open('rb') as h:
  while b:=h.read(2**20):z.update(b)
 return z.hexdigest()
# Preserve audit-only intermediate files before correcting two metadata classifications.
for rel in ['PH_evidence_registry.csv','PH_network_GO_coverage.csv','tables/mapping_status_records.csv','audit/PH_audit_summary.json']:
 dst=O/'audit'/('initial_'+Path(rel).name);assert not dst.exists();shutil.copyfile(O/rel,dst)
p=O/'code/run_PH_admission_audit.py';original=p.read_text(encoding='utf-8-sig');fixed=original.replace("if valid not in v5nodes:valid='';basis='UNRESOLVED'","if valid and valid not in v5nodes:valid='';basis='UNRESOLVED'")
assert original!=fixed
(O/'audit/audit_parser_before_metadata_fix.py.txt').write_text(original,encoding='utf-8')
p.write_text(fixed,encoding='utf-8');(O/'audit/audit_parser_metadata_fix.diff').write_text(''.join(difflib.unified_diff(original.splitlines(True),fixed.splitlines(True),fromfile='initial_audit_parser',tofile='fixed_audit_parser')),encoding='utf-8')
rs=read(O/'PH_evidence_registry.csv');cv=read(O/'PH_network_GO_coverage.csv');sn=json.loads((O/'audit/PH_audit_summary.json').read_text(encoding='utf-8'))
mapfile=M/'kernel_development_INM_v1/final_MaizeMine_mapping_20261125_v1/inputs/genes_to_alias_ids.csv'
f=collections.defaultdict(set);rev=collections.defaultdict(set)
with mapfile.open(encoding='utf-8-sig',newline='') as h:
 for g,_,d,*rest in csv.reader(h):f[d].add(g);rev[g].add(d)
v3={}
with (P/'data/maizegdb/supplementary/xref/B73v3_to_B73v4_official.tsv').open(encoding='utf-8-sig',newline='') as h:
 for row in csv.reader(h,delimiter='\t'):v3[row[0]]=set(re.findall(r'Zm00001d\d+',row[1]))
changed=0
for r in rs:
 if r['mapping_status']!='UNRESOLVED':continue
 raw=r['gene_id_original'];new='UNRESOLVED'
 if re.fullmatch('Zm00001d[0-9]+',raw):new='ONE_TO_MANY_OR_REVERSE_AMBIGUOUS' if f.get(raw) else 'UNMAPPED'
 elif raw in v3:new='V3_PATH_AMBIGUOUS_OR_UNMAPPED'
 elif r['mapping_candidates_v5']!='NA':new='AMBIGUOUS_ALIAS'
 if new!=r['mapping_status']:r['mapping_status']=new;changed+=1
write(O/'PH_evidence_registry.csv',rs)
ms=read(O/'tables/mapping_status_records.csv');byid={r['audit_record_id']:r for r in rs}
for r in ms:r['mapping_status']=byid[r['audit_record_id']]['mapping_status']
write(O/'tables/mapping_status_records.csv',ms)
# Re-examine flagged card contexts, retaining tissue-name mentions separately from target answers.
ns={};code=ast.parse((O/'code/run_PH_admission_audit.py').read_text(encoding='utf-8'))
fn=next(n for n in code.body if isinstance(n,ast.FunctionDef) and n.name=='documents')
exec(compile(ast.Module(body=[fn],type_ignores=[]),'<existing_stream_reader>','exec'),{'json':json},ns)
A={r['gene_id_v5'] for r in rs if r['evidence_tier_current']=='A'}
cardpath=Path(r'D:\cyq\1\plant-kg-audit-baseline-20260812\PlantKG-data\maizegdb\embeddings\graphrag_index.json')
direct=re.compile(r'plant height|plant stature|short.stature|\bdwarf\b|stunted',re.I)
cardextra={};Atexts=[]
for d in ns['documents'](cardpath):
 g=d.get('geneId',d.get('gene_id',''))
 if g not in {r['gene_id_v5'] for r in cv}:continue
 t=d.get('text','');found=list(direct.finditer(t));cardextra[g]={'card_direct_PH_text_flag':bool(found),'card_direct_PH_contexts':' || '.join(' '.join(t[max(0,z.start()-100):min(len(t),z.end()+150)].split()) for z in found[:8]) or 'NA'}
 if g in A:Atexts.append({'gene_id_v5':g,'original_card_text':t,'source_path':str(cardpath),'source_text_sha256':hashlib.sha256(t.encode()).hexdigest()})
for r in cv:
 r.update(cardextra.get(r['gene_id_v5'],{'card_direct_PH_text_flag':'NA','card_direct_PH_contexts':'NA'}))
 if r['card_direct_PH_text_flag'] is True:r['embedding_leakage_status']='EXPLICIT_HEIGHT_RELATED_TEXT_PRESENT_NOT_AUTOMATIC_FUNCTIONAL_EVIDENCE'
 elif r['card_PH_keyword_flag']=='True':r['embedding_leakage_status']='BROADER_KEYWORD_ONLY_CHECK_CONTEXT; TISSUE_NAME_NOT_DIRECT_FUNCTIONAL_ANSWER'
 else:r['embedding_leakage_status']='NO_EXPLICIT_HEIGHT_STRING_FOUND; INDIRECT_OR_TITLE_KNOWLEDGE_LEAKAGE_NOT_EXCLUDED'
write(O/'PH_network_GO_coverage.csv',cv)
write(O/'references/A_functional_gene_card_source_texts.csv',Atexts)
# Find and hash every input named in the old public manifest, without inspecting label contents.
manifest=json.loads((H/'height_ranker_v0_1/height_input_manifest.json').read_text(encoding='utf-8-sig'))
up=[]
for key,v in manifest['inputs'].items():
 p=Path(v['path']);ok=p.is_file();actual=sha(p) if ok else 'NA'
 up.append({'input_role':key,'original_path':str(p),'exists':ok,'historical_sha256':v['sha256'],'current_sha256':actual,'matches_historical':actual==v['sha256'] if ok else 'NA','access':'hash only; historical source content not modified'})
write(O/'audit/v01_all_manifest_inputs_inventory.csv',up)
# Line-level references for the already completed height rankers.
loc=[]
for p in [H/'height_ranker_v0_2/ranker.py',H/'height_ranker_v0_2/run_height.py',H/'height_ranker_v0_2/ranker_config.json']:
 for n,line in enumerate(p.read_text(encoding='utf-8-sig').splitlines(),1):
  if re.search(r'^def |jaccard|top_k|topk|percentile|reference|round\(|rank|similar|coverage_group|train_gene|seed',line,re.I):loc.append({'file':str(p),'line':n,'code':line})
write(O/'references/v02_code_line_evidence.csv',loc)
sn.update(mapping_status_record_counts=dict(collections.Counter(r['mapping_status'] for r in rs)),mapping_status_metadata_rows_refined=changed,A_card_explicit_PH_text=sum(r['card_direct_PH_text_flag'] is True for r in cv if r['gene_id_v5'] in A),A_card_tissue_keyword_only=sum(r['card_PH_keyword_flag']=='True' and r['card_direct_PH_text_flag'] is False for r in cv if r['gene_id_v5'] in A),old_manifest_all_inputs_found=sum(r['exists'] for r in up),old_manifest_total_inputs=len(up),old_manifest_hash_mismatches=[r['input_role'] for r in up if r['exists'] and not r['matches_historical']])
(O/'audit/PH_audit_summary.json').write_text(json.dumps(sn,ensure_ascii=False,indent=2),encoding='utf-8')
# Bounded source review receipts: summarized facts only, not copied articles.
receipts=[
 {'gene':'br2','doi':'10.1007/s00299-019-02498-8','url':'https://pubmed.ncbi.nlm.nih.gov/31834482/','check':'primary abstract rechecked: maize insertion allele changes PH/EH and internodes; exact measurement landmarks NA'},
 {'gene':'fzt/dcl101','doi':'10.1105/tpc.114.132670','url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC4311206/','check':'primary Results/Fig1 rechecked: short maize mutants, internode analysis at maturity; whole PH measurement landmarks NA'},
 {'gene':'par1','doi':'10.1093/plcell/koaf017','url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC11780886/','check':'prior PH fulltext evidence reused, local primary abstract rechecked; new PMC request challenged; no retry loop; native v5 kept but strict v4 merge rejected'},
 {'gene':'rth1','doi':'10.1104/pp.105.062174','url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC1176433/','check':'indexed original Results plus official MaizeGDB: stunted field mutant, not quantitative mature PH; direct PMC challenge and author PDF content-type failure, stopped after two attempts; no quantitative claim','database_url':'https://maizegdb.org/gene_center/gene/Zm00001eb051220'},
 {'gene':'GI1','doi':'10.1111/pce.12067','url':'https://onlinelibrary.wiley.com/doi/10.1111/pce.12067','check':'primary Methods/Fig5c: maize Mu mutants taller; prop roots to flag leaf after anthesis/silking; separate height endpoint'},
 {'gene':'ZmMADS1','doi':'10.1104/pp.16.00285','url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC5074603/','check':'primary Fig6E/7E maize OE/RNAi height, flowering context; not standardized mature PH'},
 {'gene':'ZmGA20ox3 + ZmGA20ox5','doi':'10.1111/pbi.13797','url':'https://onlinelibrary.wiley.com/doi/10.1111/pbi.13797','check':'primary Fig4 R2 field PH/EH/internodes; joint suppression not two independent single-gene positives'},
 {'gene':'cr4','doi':'10.1126/science.273.5280.1406','url':'https://pubmed.ncbi.nlm.nih.gov/8703079/','check':'primary abstract verifies maize epidermis/aleurone; PH-specific statement not established in checked primary material; retain GWAS B / PH functional pending'}]
(O/'references/source_review_receipts.json').write_text(json.dumps(receipts,ensure_ascii=False,indent=2),encoding='utf-8')
(O/'audit/train29_local_literature_screen_receipt.json').write_text(json.dumps({'scope':'29 current official symbols and bounded exact aliases/IDs in local paper titles/abstracts, together with height/dwarf/stunting keywords; separate prior source evidence reviewed','automatic_hit_pmid':'16055680','automatic_hit_gene':'Zm00001eb280090','decision':'NOT_ADMITTED: dwarf keyword is wheat dwarf virus, not maize PH phenotype','rth1_source':'primary Results/database stunting evidence, not inferred from abstract keyword match','conclusion':'1/29 presently verified broad qualitative field-stunting function; 0/29 verified standardized mature PH; not an exhaustive statement of absence of other functional papers'},ensure_ascii=False,indent=2),encoding='utf-8')
rowsA=[r for r in cv if r['gene_id_v5'] in A]
table='\n'.join('|'+ '|'.join(str(r[k]) for k in ['symbol','gene_id_v5','strict_gene_id_v4','common_candidate_space','has_GO_BP','has_InterPro'])+'|' for r in rowsA)
report=f'''# 玉米株高：标签及数据准入审计

本轮状态：**数据资产审计完成；统一成熟株高队列准入 BLOCKED，未启动A2、INM-N或融合评价。** 本轮未计算Recall、未训练模型、未生成新候选排名。2026-11-26；单人来源复核，独立程序校验不等于独立生物学复审。

## 1. 历史到底完成了什么

旧目录 `{H/'height_ranker_v0_1'}` 和 `{H/'height_ranker_v0_2'}` 均已找回。v0.1曾进行公开释放过的历史GWAS/功能案例排序评价；它们不是本轮新的独立测试。未打开实际封存测试标签文件。

v0.2是29个弱GWAS训练种子驱动的相似性排序，并非INM、RAG A2或训练得到的分类器。输入是既有features.parquet中的Domain、Ortholog和Pan特征。输出44303行，38071个有分数，6232个无证据弃权；完整三类覆盖23631、部分覆盖14440。37613为旧规则下novel_scored数量，不是当前准入阳性数。旧manifest明确记为 exploratory_no_new_independent_test。

Domain使用集合Jaccard；Ortholog对水稻/小麦各7项特征变换后计算余弦相似性；Pan结合组集合Jaccard和成员数比值。每类汇总最多5个可比较训练邻居，排除种子自身；再按无标签参考分布做经验中位CDF，并在相同证据覆盖组内平均可用分位数。旧版本不是跨覆盖组可直接比较的全基因组概率。具体代码行证据见 `references/v02_code_line_evidence.csv`。

全部v0.2文件已列入 `audit/historical_asset_inventory.csv`，旧v0.1 manifest逐项输入路径/哈希在 `audit/v01_all_manifest_inputs_inventory.csv`。历史原始GWAS.gz及中间GWAS/文献证据输入均按manifest定位，不重复下载。v0.2输出哈希与历史manifest一致。

## 2. 29个GWAS种子的证据及重复使用

29个旧训练基因：23个来源PMID29754325（低/正常磷田间关联），6个来源PMID27379126（株高/穗位高关联）。源文献为 [低磷GWAS](https://doi.org/10.1007/s00122-018-3108-4) 和 [PH/EH关联定位](https://doi.org/10.3389/fpls.2016.00833)。二者的关联候选不是已验证因果标签。种子ID及来源完整保存在 `tables/historical_train29_audit.csv`。

本轮有1/29得到额外可追溯的宽口径功能支持：rth1。原始研究及[MaizeGDB记录](https://maizegdb.org/gene_center/gene/Zm00001eb051220)支持玉米突变体田间矮小，但伴根毛缺陷、营养及生殖生长异常，缺少统一定量成熟PH端点，不能直接准入标准成熟株高主队列。标准成熟PH功能证据目前核实0/29。cr4已有玉米表皮/糊粉层功能证据，但本轮检查的原始材料未确认定量PH，不能据综述中的矮化描述升级。

29个基因早已参与v0.1/v0.2种子构造、特征相似性和参考排除规则。旧公开功能案例br2/fzt/par1也已审阅和使用；不能重复称为全新独立外部验证。不依据旧排名挑选本轮标签。

## 3. 当前功能证据、严格ID与覆盖

复用4469条修正后历史证据记录，补入10条现有跨性状文献来源/原始材料的定点核查记录，总计4479条证据，严格或唯一可核实v5身份涉及384个不同基因。行数是证据记录数，不是阳性基因数；重复文献与相同基因均保留但不重复计数。非基因的定位记录和研究级资源不能算作基因阳性。

本轮核实宽口径A层6个不同基因：原3个br2、fzt、par1；新增/复用rth1、GI1、ZmMADS1。其中5个可进入严格映射的44303×INM共同空间；par1因旧AGPv4 d031429对应eb034820和eb034830而排除网络共同空间。保留其有依据的原生v5身份，与严格跨版本映射分开标记。PHYC2的d013262也对应两个v5模型，不强行匹配。

|基因|v5|严格v4|INM共同空间|GO-BP|InterPro|
|--|--|--|--|--|--|
{table}

A层覆盖：44303中6/6；INM严格共同空间5/6；BP6/6；InterPro5/6（GI1本地未检出）。原历史3个功能案例中只有2个能严格进入网络。缺失注释不是阴性。

**A层表示干预后的高度相关变化有来源，不表示六者已形成同质的成熟PH标签。** br2涉及PH、穗位和下部节间；fzt含多效性及成熟节间计量；par1具体高度测量端点仍待补充；rth1仅定性田间矮小；GI1明确是花后“支柱根至旗叶”的替代高度；ZmMADS1是开花阶段/不同花期背景下的高度。各表型分列在 `PH_phenotype_scope_audit.csv`。联合抑制GA20ox3/5支持组合株型效应，但不计作两个独立单基因阳性；该原始研究可追溯到[DOI](https://doi.org/10.1111/pbi.13797)。

## 4. GO、Embedding与来源泄漏

使用已有原始Gene–GO关系及BP本体缓存，不根据卡片缩略文字推断GO覆盖。A层中未检出本轮固定字面规则定义的直接PH/株型/节间伸长术语，但包含一般生长、激素或发育注释；“未检出直接术语”不等于无泄漏。现有关系导出缺少EXP/IEA和NOT限定，不能把GO本身当玉米功能实验。

已从原卡片构建源逐基因核对。6个A层中0个检出明确的PH/dwarf/stunting字面描述；2个宽关键词命中实际来自“6–7/7–8 internode”等组织名称，不能算直接功能答案。卡片原文和逐条上下文已保存。旧Embedding可能纳入文献标题、功能注释及其他间接目标知识；未验证逐向量的完整输入回执，因此不能宣称无答案泄漏。相关功能原始论文亦已在本地文献主表出现，之后若使用文献检索需另行审查实际索引收录及段落，不得把文献存在直接当作功能归因。

## 5. QTL与数据边界

旧112个非空reported QTL字段全部为“-”占位符：当前这些本地字段可确认有效QTL区间为0。此结论不表示原论文没有QTL：例如PMID27379126报道PH/EH定位，但本轮未将原文区间补提并映射，也未将区间全部基因升级为因果阳性。苗期低磷来源PMID33016582与成熟田间PH分开；穗位高和节间长度也不默认合并。

## 6. 准入决定及下一步

当前存在5个网络可覆盖的宽口径功能基因，但**没有冻结出一个测量端点、时期一致且来源充分的成熟PH主要评价队列**（不是断言这5个基因都没有株高效应）。因此暂不启动A2、INM-N与50:50融合的正式内部留出比较，也不输出Recall。

最优先补充：玉米单基因突变/编辑、独立转基因或互补的原始研究；必须提取成熟PH的起止解剖标志、测量时期、背景和条件、原始基因模型及统计图表。优先完成已定位的br2/fzt/par1和MADS69/ELF3等本地文献的PH专属端点、独立归因与官方映射审查。GI1替代高度、苗期高度、穗位高、节间指标独立成层，不为扩大样本而合并。随后按预先定义的表型准入规则冻结队列，再判断可运行的留出规模；当前不沿用29个弱GWAS种子作直接功能阳性，不自动承诺100轮稳定评价。

## 文件与校验

主要四文件位于本目录；其他文件为可追溯来源、历史资产哈希、映射冲突与独立校验。`audit/independent_validation.json` 记录独立实现的检查结论。历史文件保持只读；本轮只在本目录写入。未操作网站、服务器、Neo4j、jxcgj，未运行任何旧评分脚本。
'''
(O/'PH_admission_report_zh.md').write_text(report,encoding='utf-8')
print(json.dumps({k:sn[k] for k in ['A_unique_genes','A_in_strict_common_space','A_card_explicit_PH_text','A_card_tissue_keyword_only','old_manifest_all_inputs_found','old_manifest_total_inputs','old_manifest_hash_mismatches','mapping_status_metadata_rows_refined']},ensure_ascii=False))
