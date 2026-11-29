from common import *
import csv as csvmodule,collections
O=M/'fusion_validation_feasibility_v2';T=M/'tassel_branch_number_INM_v1';TR=M/'tassel_branch_number_RAG_v1'
for d in ['code','tables','logs','config']:(O/d).mkdir(parents=True,exist_ok=True)
put(O/'code/fusion_feasibility.py',Path(__file__).read_bytes());put(O/'code/common.py',(M/'research_quality_review_20261126/code/common.py').read_bytes())
legacy=pd.read_csv(R/'corrected_identity_v1/audit/legacy_identity_lookup_used.csv',keep_default_na=False);lm=dict(zip(legacy.input_term,legacy.gene_id_v5));canonical=set((P/'embeddings/maize-gene-emb-768-full/maize_gene_ids.txt').read_text(encoding='utf-8-sig').splitlines())
raw=K/'final_MaizeMine_mapping_20261125_v1/inputs/genes_to_alias_ids.csv';fw=collections.defaultdict(set);rv=collections.defaultdict(set)
with raw.open(encoding='utf-8-sig',newline='') as h:
 for v,_,g,_ in csvmodule.reader(h):fw[g].add(v);rv[v].add(g)
def bridge(path):
 a=collections.defaultdict(set);b=collections.defaultdict(set)
 for line in path.read_text(encoding='utf-8-sig').splitlines():
  g,t=line.split('\t',1)
  for v in t.split(','):
   if v.strip() not in {'','NA','-'}:a[g].add(v.strip());b[v.strip()].add(g)
 return a,b
of,orr=bridge(P/'data/maizegdb/supplementary/xref/B73v4_to_B73v5_official.tsv')
k=pd.read_csv(K/'kernel_evidence_reranking_v2/recovered_run_20261125_v3/audit/seed_feature_links.csv',keep_default_na=False).rename(columns={'gene_id_original':'gene_id_v4','gene_id_b73v5':'gene_id_v5'});k['trait']='kernel';k['label']=1
l=pd.read_csv(T/'inputs/tbn-traingene-57pos+63neg.txt',sep='\t',names=['label','gene_id_v4']);l['gene_id_v5']=l.gene_id_v4.map(lm).fillna('');l['trait']='TBN'
labels=pd.concat([k[['trait','label','gene_id_v4','gene_id_v5']],l],ignore_index=True);unresolved=[]
for row in labels.to_dict('records'):
 g=row['gene_id_v4'];targets=fw[g];back={v:sorted(rv[v]) for v in targets};reason=''
 if row['gene_id_v5']:reason='accepted_existing_global_reciprocal_1to1_and_crosssource_consistent'
 elif not re.fullmatch(r'Zm00001d\d{6}',g):reason='not_AGPv4_gene_ID'
 elif not targets:reason='no_AGPv4_alias_in_user_original_MaizeMine_export'
 elif len(targets)>1:reason='many_to_many' if any(len(rv[v])>1 for v in targets) else 'one_to_many'
 else:
  v=next(iter(targets))
  if len(rv[v])>1:reason='many_to_one'
  elif v not in canonical:reason='v5_target_not_in_canonical44303'
  elif (of[g] and v not in of[g]) or (len(orr[v])==1 and g not in orr[v]):reason='crosssource_conflict_MaizeMine_vs_MaizeGDB'
  else:reason='existing_lookup_does_not_accept_needs_review'
 unresolved.append({**row,'strict_mapping_accepted':bool(row['gene_id_v5']),'mapping_reason':reason,'raw_MaizeMine_v5_targets':'|'.join(sorted(targets)),'raw_forward_target_count':len(targets),'raw_reverse_sources':json.dumps(back,ensure_ascii=False),'MaizeGDB_v5_targets':'|'.join(sorted(of[g])),'mapping_source':str(raw)})
md=pd.DataFrame(unresolved);csv(O/'tables/known_labels_mapping_audit.csv',md);csv(O/'tables/unresolved_known_labels_exact_reasons.csv',md[~md.strict_mapping_accepted]);assert k.gene_id_v5.ne('').sum()==60 and l[l.label.eq(1)].gene_id_v5.ne('').sum()==53 and l[l.label.eq(0)].gene_id_v5.ne('').sum()==59
folds=[]
for trait,path in [('kernel',K/'candidate_ranking_20261125_v1/validation/splits_100.json'),('TBN',T/'validation/splits_100.json')]:
 for s in json.loads(path.read_text(encoding='utf-8')):
  tp=s['test_ids'] if trait=='kernel' else s['test_positive_ids'];tn=[] if trait=='kernel' else s['test_control_ids'];mapped=[g for g in tp if lm.get(g,'')];folds.append({'trait':trait,'repeat':s['repeat'],'original_test_positive':len(tp),'strict_v5_test_positive':len(mapped),'unmapped_test_positive_count':len(tp)-len(mapped),'unmapped_test_positive_ids':'|'.join(g for g in tp if not lm.get(g,'')),'original_test_control':len(tn),'strict_v5_test_control':sum(bool(lm.get(g,'')) for g in tn),'legal_network_v4_denominator':len(tp),'future_conditional_v5_denominator':len(mapped),'fusion_metrics_computed':False})
csv(O/'tables/fold_original_vs_mapped_sample_counts.csv',pd.DataFrame(folds))
patterns={'kernel':re.compile(r'\b(?:kernels?|endosperm|embryos?|aleurone|grains?)\b|\bseed(?:s)?\s+(?:development|maturation|dormancy)',re.I),'TBN':re.compile(r'\btassels?\b|\binflorescences?\b|\bspikelets?\b|\bbranch(?:ing)?[- ]meristems?\b',re.I)}
ids={t:set(labels[(labels.trait==t)&labels.gene_id_v5.ne('')].gene_id_v5) for t in patterns};screens=[];cardpmids=collections.defaultdict(set)
for doc in card_reader():
 g=doc.get('geneId');text=doc.get('text','')
 for trait,known in ids.items():
  if g not in known:continue
  p=patterns[trait];lines=text.splitlines();func=[z for z in lines if z.startswith('Functional evidence')];go=[z for z in lines if z.startswith('Associated GO')];pm=[z for z in lines if z.startswith('PubMed literature')];matches=lambda v:[z for z in v if p.search(z)]
  cardpmids[(trait,g)].update(re.findall(r'PMID:(\d+)',text));screens.append({'trait':trait,'gene_id_v5':g,'card_target_context':bool(matches(lines)),'function_target_context':bool(matches(func)),'GOline_target_context':bool(matches(go)),'PMIDtitle_target_context':bool(matches(pm)),'card_PMID_count':len(cardpmids[(trait,g)]),'matched_lines':'\n'.join(matches(lines)),'source':'existinggraphrag_index.json corresponding unchangedEmbeddingGemma card','screen_scope':'lexical targetcontext risk only, not causal functionjudgment'})
sc=pd.DataFrame(screens);assert len(sc)==172
structured=[]
with (R/'rag_gene_ranking_v2/evidence_text/gene_evidence_documents_all44303.jsonl').open(encoding='utf-8') as h:
 for line in h:
  m=re.match(r'\{"gene_id_v5":\s*"([^"]+)"',line)
  if not m:continue
  g=m.group(1);traits=[t for t,s in ids.items() if g in s]
  if not traits:continue
  d=json.loads(line)
  for trait in traits:
   p=patterns[trait];gg=[z for z in d['GO_evidence'] if p.search(z['name'])];dd=[z for z in d['domain_evidence'] if p.search(z['annotation_name'])];structured.append({'trait':trait,'gene_id_v5':g,'GO_target_name_match':bool(gg),'domain_target_name_match':bool(dd),'GO_target_records':json.dumps(gg,ensure_ascii=False),'domain_target_records':json.dumps(dd,ensure_ascii=False),'GO_descendant_closure_checked':False,'GO_direct_text_only_not_complete_ontology_mask':True})
structured=pd.DataFrame(structured);assert len(structured)==172
screen=sc.merge(structured,on=['trait','gene_id_v5'],validate='one_to_one');csv(O/'tables/known_gene_target_information_screen.csv',screen)
inv=[];paperinfo=[]
for trait in patterns:
 s=screen[screen.trait.eq(trait)];paperspath=R/'corrected_identity_v1/retrieval/paper_retrieval_Top1000.csv' if trait=='kernel' else TR/'retrieval/papers_Top1000.csv';papers=pd.read_csv(paperspath,keep_default_na=False);islabel= papers.title.str.contains('multi-omics integrative network map of maize',case=False,regex=False) if trait=='kernel' else papers.doi.str.contains('s41467-023-41022-1',case=False,regex=False)|papers.pmid.astype(str).eq('37633966');matching=papers[islabel]
 info={'trait':trait,'source_label_compilation_paper_in_retrieved1000':len(matching)>0,'source_paper_matches':matching[['title','doi','pmid']].to_dict('records'),'per_gene_original_label_study_reference_available':False};paperinfo.append(info)
 for channel,col in [('card_text','card_target_context'),('card_function_text','function_target_context'),('card_GO_text','GOline_target_context'),('card_PMID_titles','PMIDtitle_target_context'),('structured_GO','GO_target_name_match'),('InterPro_Pfam','domain_target_name_match')]:
  inv.append({'trait':trait,'channel':channel,'known_label_genes_screened':len(s),'genes_target_text_match':int(s[col].sum()),'leakage_status':'risk_present' if s[col].any() else 'not_found_by_lexical_screen_not_proven_absent','source':str(paperspath) if channel=='paper' else 'existingcardtext or source-richGO/domainJSONL','required_action':'target/source/ontology-aware quarantine or dropchannel; cannot certify by keyworddeletion'})
 inv.extend([{'trait':trait,'channel':'old_EmbeddingGemma_vectors','known_label_genes_screened':len(s),'genes_target_text_match':int(s.card_target_context.sum()),'leakage_status':'unchangedvectorsalreadyencodedcards; removingBM25keywordsdoesnotremoveencodedknowledge','source':str(P/'embeddings/maize-gene-emb-768-full/manifest.json'),'required_action':'excludeoldneuralcomponentfromLevel2 or reencodeauditedsource-maskedtext; no automaticfull44303rebuild'}, {'trait':trait,'channel':'paper_index','known_label_genes_screened':len(s),'genes_target_text_match':None,'leakage_status':'compilation_source_paper_present' if len(matching) else 'compilation_notinretrieved1000; fullindexandoriginalstudiesnotcertified','source':str(paperspath),'required_action':'linkeachlabel to primarypublication; quarantineDOI/PMID andrelatedstudies; snippetsunreviewed'}, {'trait':trait,'channel':'per_fold_INM','known_label_genes_screened':62 if trait=='kernel' else 57,'genes_target_text_match':None,'leakage_status':'trainseedonlyverifiedinprevioussourceaudit andstoredsplit checks','source':str(K/'candidate_ranking_20261125_v1/validation/splits_100.json' if trait=='kernel' else T/'validation/splits_100.json'),'required_action':'reuseexistingfoldscores; do not evaluatefinalnonseedfusionCSV'}])
csv(O/'leakage_source_inventory.csv',pd.DataFrame(inv));js(O/'tables/label_paper_overlap.json',paperinfo)
js(O/'config/target_masking_specification_v1.json',{'status':'proposal_not_certified_or_executed_for_prediction','target_regex':{k:v.pattern for k,v in patterns.items()},'synonyms':{'kernel':['kernel','grain','seeddevelopment','embryo','endosperm','aleurone','seedmaturation','seeddormancy'],'TBN':['tasselbranchnumber','tasselbranching','inflorescencebranching','branchmeristem','spikeletpairmeristem']},'GO':'needversionedOBO/DAG andseedtargetGO descendantclosure; localnodes_go hasnameswithoutnamespace/parentedges; untilavailabledropentireGOchannel ratherthanassertkeywordmaskcomplete','aliases':'usefull officialsymbols/aliases/acceptedlegacyIDs asmetadata; stripgeneIDs/symbols/aliases fromencodedorindexedheldoutcontent toreducepretrainedidentityanswerlookup; no newinferentialaliases','papers':'quarantineall label-primary/compilationDOI/PMID andrelatedduplicateversions, plus targetgeneexperimentalconclusionclauses; titles/abstracts/fulltextsources audited notjustmatchingkeywords','oldvectors':'entireoldcardcomponentexcludedfromLevel2unlessaudited reencoding; no linear subtraction claim','minimum_reencoding':'0ifoldcardchannelremoved; ifretainingneuralretrieval reencode everydocumentwhoseinputisretainedandchanged forbothpositiveandbackground underuniformrules. Reencodingonly62or57positives givesnoncomparablebackground andisnotvalid','smallpilot':'20documents sourceandidentitymask audit only, no predictiveRecall; optionalboundedcommonuniverse fixedbeforelabels withexplicitcoverage, thenallitsdocumentsconsistentencoding','Level3':'testprimarypublicationdate>lockedtrainingnetwork/evidence/indexcutoff, exact source membership andversion proof required; indexbuildtimestamp byitselfnotadequate'})
for trait,file in [('kernel','kernel_validation_feasibility.md'),('TBN','tbn_validation_feasibility.md')]:
 s=screen[screen.trait.eq(trait)];mm=md[md.trait.eq(trait)];fail=mm[~mm.strict_mapping_accepted];fold=pd.DataFrame(folds);fold=fold[fold.trait.eq(trait)]
 text='# '+trait+' 融合严格验证可行性\n\nLevel 1：可复用现有已知知识检索排名，报告映射覆盖与TopK已知基因数量；不称未知功能预测。\n\nLevel 2：当前不可执行。'+str(len(s))+'个已映射标签卡片中，'+str(int(s.card_target_context.sum()))+'个有目标上下文文字、'+str(int(s.GO_target_name_match.sum()))+'个结构化GO目标名称命中、'+str(int(s.domain_target_name_match.sum()))+'个结构域名称命中；这是风险筛查，不证明其余无泄漏。BM25可在新目录屏蔽，但旧向量已编码卡片，不能因此称无泄漏。\n\nLevel 3：当前不可执行。卡片向量2026-08-16创建，GO及表达版本2026-07-19；现有标签来源早于这些快照。网络与阳性发现的逐条时间关系、单基因原始论文清单未齐，不能宣称训练/证据早于测试发现。论文PMID/DOI可追踪，papers_index不带发表日期；master有何字段另记录，年月或构建时间不等于独立性证明。\n\n原始样本数'+str(len(mm))+'、严格映射'+str(int(mm.strict_mapping_accepted.sum()))+'；逐轮原始阳性分母'+str(fold.original_test_positive.iloc[0])+'，v5条件可评估阳性数范围'+str(int(fold.strict_v5_test_positive.min()))+'–'+str(int(fold.strict_v5_test_positive.max()))+'。当前最终非种子候选表合法留出阳性覆盖为0。原v4网络评价没有排除这些映射失败基因。\n\n未映射确切原因：\n\n'+fail[['gene_id_v4','label','mapping_reason','raw_MaizeMine_v5_targets','raw_reverse_sources']].to_csv(index=False)+'\n不能强行匹配，不能删除未映射测试样本后仍沿用原分母。严格映射子集评价需要预先声明条件分母和原始覆盖，原始全标签目标则仍阻塞。\n\n现在可合法完成网络单路既有逐轮评价的复用与描述，不必再次训练；未运行新的融合Recall/AP原型。\n'
 put(O/file,text)
put(O/'validation_protocol_v1.md','# 三层验证协议\n\n1. Level1仅已知知识找回，使用当前完整向量/文献，报告原始、可映射、可检索数和TopK计数，不把静态最终表当留出预测。\n2. Level2先冻结目标定义、全同义词、别名及GO目标后代闭包、证据截止和论文排除清单；审校目标答案来源。原向量必须整体移出方案或对按统一规则改变的全部比较文档重编码。只重编码测试阳性而保留旧背景向量无效。新建目标屏蔽BM25索引也须排除目标结论/间接重述和来源重叠；关键词消失不是无泄漏证明。\n3. 标签只用于训练种子，参数固定，复用原45/17或TBN80/20划分。候选排除训练标签，保留所有留出阳性和对照。原ID空间与严格v5子集分母分别声明，映射失败完整记录，未标注背景不当真阴性。\n4. Level3必须具备逐基因发现日期/独立研究、先于发现的网络与注释/论文快照、基因ID版本以及群体/同源/重复研究依赖说明。不能用2026证据来验证2023发现的时间外预测。\n5. 固定RRF .5/.5,k60及同分平均名次；未来同候选集合比较N/A1/融合的Recall@20/50/100/500/1000和已知阳性AP。重复划分均值/标准差为描述性，不做100独立实验显著性检验。独立外部标签另报。\n6. 本轮方法学闸门未通过，不计算融合Recall。网络单路对照已有合法标签隔离结果，直接复用。\n')
put(O/'minimum_required_data.md','# 最小缺失数据与成本判断\n\n- 补全每个阳性/对照的原始论文、功能证据、发现日期，TBN63对照的阴性定义须核实。建议另建真正未参与开发的独立阳性清单。\n- 提供版本化GO本体DAG/namespace和目标过程后代术语清单；当前只有注释名称，不能声称全后代已屏蔽。\n- 准备逐证据时间/来源账本和目标答案屏蔽审核，特别是卡片GO/功能段及PMID标题。删关键词不能修复旧Embedding。\n- 并非必须立即重建44303向量：最低成本可先完全去掉旧卡片神经分量，研究新建屏蔽文本检索；若保留神经分量，必须对统一比较集合的所有改变文档重编码，不能只处理62/57阳性。先做20文档审计而不报预测指标。\n- 若只允许一项最小成本验证，优先TBN的预注册小规模Level2可行性闸门：作者57列距离及完整复现已具备、标签汇编源论文已识别，网络对照不需重算。先审校重复研究排除与目标屏蔽，再选择第1个原划分，明确原始11与可映射测试数；当前无法通过闸门时停止，不输出融合Recall。选择基于来源与计算可追溯性，不是已有性能。TBN无合适组织表达、4阳性映射失败和逐基因来源缺失仍为实质限制。\n')
summary={'state':'FEASIBILITY_COMPLETE_STRICT_FUSION_BLOCKED','known_label_mapping':md.groupby(['trait','label']).strict_mapping_accepted.agg(['count','sum']).reset_index().to_dict('records'),'unresolved':md[~md.strict_mapping_accepted][['trait','label','gene_id_v4','mapping_reason']].to_dict('records'),'leakage_screen':inv,'partial_embedding_rebuild_ran':False,'fusion_Recall_or_AP_computed':False,'GO_descendant_DAG_available':False,'Levels_now_allowed':['Level1 knownknowledgecoverage','reuseexistingnetwork-only label-isolatedholdoutmetrics'],'Level2_and_Level3':'blocked_pending_source/target/temporalindependence','recommended_low_cost_preflight_trait':'TBN, not yet authorizedasscientificallyvalid strictfusionresults'}
js(O/'feasibility_summary.json',summary);put(O/'task_status.md','# 任务二：可行性研究完成，严格融合评价阻塞\n\n泄漏组件、精确ID失败原因、三层协议与最小输入已记录；没有重建Embedding或重新计算融合。\n')
print(json.dumps(clean(summary),ensure_ascii=False,indent=2),flush=True)
