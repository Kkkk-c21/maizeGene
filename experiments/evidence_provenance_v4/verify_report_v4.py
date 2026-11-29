"""Independently check annotation admission, expected tie hits, input hashes and reporting."""
import csv,json,sys,math,re
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
O=Path(__file__).resolve().parent;V=O.parent/'rag_multitrait_optimization_v2'
sys.path.insert(0,str(V))
from prepare_v2 import read,sha,json_in
from prepare_v4 import save,js
KS=(50,100,500,1000)
KEY=('group','cohort','space','trait','fold','method')
def key(r):return tuple(r[k] for k in KEY)
def equal(a,b):assert math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-12),(a,b)
def main():
 inputs=list(read(O/'input_manifest.csv'))
 # Original V2 graph, original label bank, ontology, vectors and score inputs remain intact.
 v2=list(read(V/'input_manifest.csv'))+list(read(V/'additional_scoring_input_hashes.csv'))
 for r in inputs+v2:assert sha(Path(r['path']))==r['sha256'],r['path']
 rules=set()
 for line in (O/'raw/interpro2go').read_text(encoding='utf-8').splitlines():
  p=re.search(r'InterPro:(IPR\d+).*?(GO:\d{7})',line)
  if p:rules.add(p.groups())
 mapping={r['protein_id']:r for r in read(O/'strict_id_mapping.csv')};annotations=0;admitted=0;tax=Counter();category=Counter();admitted_pairs=set();evidence_by_gene=defaultdict(list);all_mapped=set()
 for r in read(O/'annotation_evidence.csv'):
  annotations+=1;tax[r['Taxon']]+=1;category[r['evidence_category']]+=1
  if r['gene_id_v5']!='NA':all_mapped.add(r['gene_id_v5'])
  if r['E1_admission'].startswith('ADMITTED'):
   assert r['Aspect']=='F' and r['Evidence_Code']=='IEA' and r['Assigned_By']=='InterPro'
   assert r['Reference']=='GO_REF:0000002' and 'NOT' not in r['Qualifier'].split('|') and r['Taxon']=='taxon:4577'
   assert any((x,r['GO_ID']) in rules for x in re.findall(r'IPR\d+',r['With_From']))
   assert mapping[r['DB_Object_ID']]['gene_id_v5']==r['gene_id_v5']
   admitted_pairs.add((r['gene_id_v5'],r['GO_ID']));admitted+=1
   evidence_by_gene[r['gene_id_v5']].append((r['annotation_id'],r['GO_ID'],r['Date'],r['With_From']))
 extra=json_in(O/'admitted_GO_texts.json')
 assert all((g,r['go_id']) in admitted_pairs for g,r in extra.items())
 folds=json_in(V/'frozen_protocol_folds.json')
 trait_test=defaultdict(set)
 for f in folds:trait_test[f['trait']].update(f['test'])
 save('positive_trait_coverage.csv',[dict(trait=t,unique_frozen_test_genes=len(gs),with_official_GO=len(gs&all_mapped),
    with_admitted_GO=len(gs&extra.keys()),coverage_scope='strictly mapped genes present in frozen test lists; original unmapped denominators remain in per-fold metrics')
    for t,gs in sorted(trait_test.items())])
 admission=[]
 for f in folds:
  for g in f['test']:
   for eid,go_id,annotation_date,with_from in evidence_by_gene[g]:
    admission.append(dict(cohort=f['cohort'],trait=f['trait'],fold=f['fold'],gene_id_v5=g,annotation_id=eid,
       source_reference='GO_REF:0000002',evidence_type='IEA_InterPro_sequence_MF',status='ADMITTED_CONDITIONAL',
       GO_ID=go_id,annotation_date=annotation_date,with_from=with_from,selected_for_encoding=extra[g]['go_id']==go_id,
       direct_phenotype_GO='EXCLUDED_BY_MOLECULAR_FUNCTION_SCOPE',test_publication_transfer='NO_GENE_OR_PAPER_TRANSFER_INPUT',
       residual_risk='InterPro rule curation may contain prior knowledge; source-screened developmental evaluation only',temporal_isolation='NA'))
 save('evidence_admission_by_fold.csv',admission)
 metrics=list(read(O/'per_fold_metrics.csv'));index={key(r):r for r in metrics};assert len(index)==len(metrics)
 expected=defaultdict(Counter);pseen=set()
 for r in read(O/'positive_rank_bounds.csv'):
  k=key(r);assert k in index and (k,r['gene_id_v5']) not in pseen;pseen.add((k,r['gene_id_v5']))
  if r['rank_min']=='NA':continue
  lo,hi=int(r['rank_min']),int(r['rank_max']);assert 1<=lo<=hi<=int(index[k]['candidate_scores'])
  for cutoff in KS:expected[k][cutoff]+=max(0,min(cutoff,hi)-lo+1)/(hi-lo+1)
 for k,r in index.items():
  if r['status']!='COMPUTED':continue
  assert int(r['positive_scored'])<=int(r['test_in_space'])<=int(r['test_n'])
  for cutoff in KS:
   equal(float(r[f'Recall@{cutoff}']),expected[k][cutoff]/int(r['test_n']))
   equal(r[f'expected_hits@{cutoff}'],expected[k][cutoff])
  if r['group']=='E5':
   e=index[('E1',)+k[1:]]
   for metric in ('MRR',*(f'Recall@{c}' for c in KS)):assert r[metric]==e[metric]
 samples=json_in(O/'verification_samples.json')
 with np.load(O/'verification_samples.npz',allow_pickle=False) as a:
  for s in samples:
   r=index[key(s)];ids=a[f'{s["index"]}_genes'];z=a[f'{s["index"]}_scores'];h=Counter();rr=0
   for g in s['test']:
    loc=np.flatnonzero(ids==g)
    if not len(loc) or not np.isfinite(z[loc[0]]):continue
    v=z[loc[0]];lo=1+np.count_nonzero(z>v);hi=np.count_nonzero(z>=v)
    for c in KS:h[c]+=max(0,min(c,hi)-lo+1)/(hi-lo+1)
    rr+=sum(1/i for i in range(lo,hi+1))/(hi-lo+1)
   for c in KS:equal(r[f'Recall@{c}'],h[c]/s['original_n'])
   equal(r['MRR'],rr/s['original_n'])
 for r in read(O/'macro_micro_metrics.csv'):
  if r['stratum']!='all' or r['micro_R@50']=='NA':continue
  sel=[x for x in metrics if x['group']==r['group'] and x['cohort']==r['cohort'] and x['space']==r['space'] and x['method']==r['method'] and x['status']=='COMPUTED']
  for c in KS:equal(r[f'micro_R@{c}'],sum(float(x[f'expected_hits@{c}']) for x in sel)/sum(int(x['test_n']) for x in sel))
 verification=dict(status='PASS',input_hash_checks=len(inputs)+len(v2),annotations=annotations,admitted_raw=admitted,
    admitted_gene_count=len(extra),folds=len(folds),raw_score_recomputed=len(samples),metric_unique_keys=len(index),
    positive_records=len(pseen),E5_equals_E1=True,date_isolation='NOT_EVALUABLE',source_scope='traceable electronic molecular function, no full historical knowledge isolation',
    code_sha256={p.name:sha(p) for p in O.glob('*.py')})
 macros=list(read(O/'macro_micro_metrics.csv'));pairs=list(read(O/'paired_fold_comparison.csv'));comp=list(read(O/'annotation_comparison.csv'))[0];lit=json_in(O/'literature_metadata_receipt.json')
 graph_path=O.parents[1]/'data/maizegdb/relationships/edges_gene_go.csv'
 graph_before=sha(graph_path)
 graph_pairs={(r['start_id'],r['end_id']) for r in read(graph_path)}
 official_pairs={(r['gene_id_v5'],r['GO_ID']) for r in read(O/'annotation_evidence.csv') if r['gene_id_v5']!='NA'}
 comp.update(existing_graph_pairs=len(graph_pairs),existing_graph_overlap=len(graph_pairs&official_pairs),
    official_new_vs_existing_graph=len(official_pairs-graph_pairs),existing_graph_sha256=graph_before)
 assert sha(graph_path)==graph_before
 save('annotation_comparison.csv',[comp])
 head={r['group']:r for r in macros if r['group'] in ('E0','E1') and r['cohort']=='v03_source_grouped_exploratory' and r['space']=='frozen_full' and r['stratum']=='all' and r['method']=='S11_INM_RRF'}
 conclusion=(f'本次来源恢复成功，但限定的分子功能GO没有改善预测。相同92折中，S11＋INM微平均R@50从{float(head["E0"]["micro_R@50"]):.2%}变为{float(head["E1"]["micro_R@50"]):.2%}，R@100从{float(head["E0"]["micro_R@100"]):.2%}变为{float(head["E1"]["micro_R@100"]):.2%}。保留E0作为当前对照，不采用本次E1替换默认探索排序。该负结果限于本轮预先限定的MF、单源片段上限和固定均值聚合，不能推断所有BP及文献机制无预测价值。')
 lines=['# V4 证据来源补全与预测结果','',conclusion,'',
 '本轮取得官方玉米完整GAF/GPI，使用可核验的InterPro序列推断分子功能注释完成E1全量评价。E5目前只包含同一批已准入GO，结果与E1逐条相同。E2—E4尚无经过逐基因机制和原始来源核实的新增输入，记为NA。',
 '',
 f'官方GAF {annotations:,} 条，严格映射覆盖 {comp["mapped_genes"]} 个B73 v5基因，现有44,303个基因始终保留在目标空间。{admitted:,} 条注释通过限定来源规则，覆盖 {len(extra):,} 个基因。每基因新增GO源片段上限1条，与V2紧凑来源片段上限一致；按GO ID字典序事先选取，没有按性状结果挑选。',
 '',
 '## 原始字段与映射',
 '',
 '本地MaizeGDB v5原始下载表本身不含逐条Reference、Evidence、With/From、Assigned By、Date或Qualifier。旧GAMER GAF确有相应列，但MG:0000是占位来源，日期存在非法或非标准格式。本轮未修造这些字段。',
 '',
 f'官方新注释与原下载表基因—GO对重叠 {comp["pair_overlap"]} 对，新增 {comp["new_pairs"]} 对。与项目实际GO关系表另行核对，共有{len(graph_pairs)}个历史基因—GO对，重叠{comp["existing_graph_overlap"]}对，新增{comp["official_new_vs_existing_graph"]}对。重叠对获得新的明确来源记录，不代表恢复了历史同一条记录的原始推断链。GPI的显式GR:Zm00001eb转录本交叉引用用于严格归并到父基因；多个蛋白异构体可以归属同一基因，多基因歧义映射保留并排除。未用基因名或相似名称强配。',
 '',
 'Reference、Evidence Code、With/From、Assigned By、Date、Qualifier、Annotation Extension及原始基因/蛋白ID全部保留。IEA保留为电子推断，IBA等推断类型另列，实验代码也未自动升级为目标性状功能阳性。',
 '',
 '## 预先限定的E1证据规则',
 '',
 '仅纳入精确匹配GO_REF:0000002、Assigned By=InterPro、Evidence=IEA、With/From为明确InterPro ID，且可在官方interpro2go文件核对其GO映射的有效分子功能注释。NOT与obsolete注释排除，BP和CC不进入本次E1。分子功能中的靶标特异表型答案不能由BP层级传入。每条推断输入为蛋白序列匹配，未使用测试基因论文或目标标签来构建注释。',
 '',
 '该范围允许检验一类可追溯的间接知识。InterPro规则本身的知识整理历史尚不能完全追溯，因此评价是来源筛查后的开发性比较，不能宣称完全无知识泄漏。注释日期不是实验发表时间，缺少历史注释快照及最早发现日期时，时间隔离结果统一为NA。',
 '',
 '模型、查询、均值聚合、网络、174个冻结划分和RRF k=60、50:50保持V2配置。S11对包含新增GO的真实上下文重新编码，逐片token位置校验后取均值；复用完全一致的旧上下文，不拼接独立片段向量冒充上下文编码。E0按原始评分流程逐折复算后才进入对比。全候选空间与原共同可评分空间分别保存。',
 '',
 '## 扩展142折与融合可比92折结果',
 '',
 '|组|方法|折数|微R@50|微R@100|微R@500|微R@1000|Top50确定命中关系|',
 '|---|---|---:|---:|---:|---:|---:|---:|']
 for r in macros:
  if r['group'] in ('E0','E1') and r['cohort']=='v03_source_grouped_exploratory' and r['space']=='frozen_full' and r['stratum']=='all':
   lines.append('| '+' | '.join([r['group'],r['method'],r['folds'],*(f'{float(r[f"micro_R@{c}"]):.2%}' for c in KS),r['distinct_definite@50']])+' |')
 lines+=['','## 配对稳定性','',
 '|方法|指标|胜|平|负|','|---|---|---:|---:|---:|']
 for method in ('S7','S11','S7_INM_RRF','S11_INM_RRF'):
  for c in (50,100):
   sel=[r for r in pairs if r['group']=='E1' and r['cohort']=='v03_source_grouped_exploratory' and r['space']=='frozen_full' and r['method']==method and r['metric']==f'Recall@{c}']
   cc=Counter(r['outcome'] for r in sel);lines.append(f'|{method}|R@{c}|{cc["win"]}|{cc["tie"]}|{cc["loss"]}|')
 lines+=['','## 增益集中度和具体案例','',
   '|方法|指标|有胜出折的性状数|有下降折的性状数|配对平均差值(百分点)|','|---|---|---:|---:|---:|']
 for method in ('S7','S11','S7_INM_RRF','S11_INM_RRF'):
  for cutoff in (50,100):
   sub=[r for r in pairs if r['group']=='E1' and r['cohort']=='v03_source_grouped_exploratory' and r['space']=='frozen_full' and r['method']==method and r['metric']==f'Recall@{cutoff}']
   wins={r['trait'] for r in sub if r['outcome']=='win'};losses={r['trait'] for r in sub if r['outcome']=='loss'}
   delta=sum(float(r['delta']) for r in sub)/len(sub) if sub else 0
   lines.append(f'|{method}|R@{cutoff}|{len(wins)}|{len(losses)}|{100*delta:+.3f}|')
 hitsets=defaultdict(set)
 for r in read(O/'positive_rank_bounds.csv'):
  if r['group'] in ('E0','E1') and r['cohort']=='v03_source_grouped_exploratory' and r['space']=='frozen_full' and r['method']=='S11_INM_RRF' and r['rank_max']!='NA' and int(r['rank_max'])<=50:
   hitsets[r['group']].add((r['trait'],r['gene_id_v5']))
 gained=hitsets['E1']-hitsets['E0'];lost=hitsets['E0']-hitsets['E1']
 lines+=['',f'S11＋INM的不同Top50确定命中关系由{len(hitsets["E0"])}条变为{len(hitsets["E1"])}条，新增{len(gained)}条，失去{len(lost)}条。']
 for t,g in sorted(gained):
  label=extra[g]['text'] if g in extra else '该基因没有新增GO；排名可能由其他候选分数变化间接改变'
  lines.append(f'- {t}，{g}。新增输入为 {label}')
 lines+=['','宏平均、单阳性/多阳性、历史32折、逐性状覆盖及同分区间期望命中保存在对应CSV。重复划分共享基因和研究来源，未当作独立生物学重复。',
 '',
 '## 文献及其他来源',
 '',
 f'扫描已有 {lit["records"]:,} 篇文献，其中 {lit["with_abstract"]:,} 篇有摘要，{lit["with_doi"]:,} 篇有DOI。与当前注释和卡片相关的 {lit["requested_pmids"]} 个PMID中，匹配 {lit["matched_pmids"]} 个，{lit["matched_with_abstract"]} 个有摘要。已输出PMID—DOI—摘要及逐基因候选关联。完整元数据可以帮助来源隔离，但尚不能把普通提及认定为独立基因机制，E2未自动准入。',
 '',
 '同源功能需要独立物种功能实验及其原始文献，通路成员关系需要逐条推断或实验归属依据。现有Ensembl/KEGG原始获取途径已登记。E3、E4未通过逐条审查，未为凑齐分组重新计算。',
 '',
 '## 校验和限制',
 '',
 f'独立复核PASS。{verification["input_hash_checks"]}项输入哈希前后一致，{len(index)}个指标主键唯一，{len(samples)}个实际评分样本独立复算Recall与MRR。所有阳性排名区间用于重新汇总TopK期望命中，E5与E1一致。',
 '',
 '来源已补全的电子注释与原结构域特征共享序列来源，二者不能当作独立实验支持。结果仅支持当前开发集中的条件性找回比较。若E1没有稳定提升，应优先补充表型匹配的功能标签、可隔离的分子机制和历史版本，而非据此直接更换Embedding模型。',
 '',
 '## 主要来源',
 '',
 '- GO Consortium玉米下载清单 https://geneontology.org/docs/download-go-annotations/downloads/',
 '- 完整GAF https://current.geneontology.org/annotations/gaf/MAIZE-uniprot.gaf.gz',
 '- 完整GPI https://current.geneontology.org/annotations/gpi/MAIZE-uniprot.gpi.gz',
 '- InterPro-GO方法定义 https://geneontology.org/GO_REF/0000002',
 '- 规则文件 https://current.geneontology.org/ontology/external2go/interpro2go',
 '- MaizeGDB原始GAF说明 https://download.maizegdb.org/GeneFunction_and_Expression/Maize-GAMER/B73_RefGen_v4/b.raw_gaf/_raw_gaf_desc.txt',
 '',
 '所有下载原件、响应头、SHA256、下载状态与失败日志保存在raw、logs和data_source_manifest.csv。下载采用HTTP Range断点续传。历史文件、正式网站及其他窗口的实验未修改。']
 (O/'evidence_provenance_report_zh.md').write_text('\n'.join(lines),encoding='utf-8')
 verification['existing_GO_graph_sha256_before_and_after']=graph_before
 js('independent_verification.json',verification)
 print('INDEPENDENT PASS',verification,flush=True)
 for r in macros:
  if r['group'] in ('E0','E1') and r['cohort']=='v03_source_grouped_exploratory' and r['space']=='frozen_full' and r['stratum']=='all':
   print(r['group'],r['method'],r['folds'],*[r[f'micro_R@{c}'] for c in KS],flush=True)
if __name__=='__main__':main()
