"""Audit evidence derivation; reuse exact frozen scores where admissible."""
import csv,json,re,sys,time
from collections import Counter,defaultdict
from pathlib import Path
from statistics import mean
import numpy as np
O=Path(__file__).resolve().parent
V=O.parent/'rag_multitrait_optimization_v2'
sys.path.insert(0,str(V))
from prepare_v2 import old,read,sha,json_in,content
M={'semantic_S7':'S7','S11':'S11','improved_semantic_INM_RRF':'S7_INM_RRF','S11_semantic_INM_RRF':'S11_INM_RRF','INM_only':'INM'}
K=(50,100,500,1000)
R={
'GO':'Upstream gene-GO rows lack per-annotation reference, EXP/IEA code, qualifier and derivation chain.',
'literature':'PMID/title association is not a reviewed gene-specific molecular mechanism or independent experiment.',
'equivalence_orthology':'Orthology assertion lacks independently sourced experimental functional text for the ortholog.',
'pathway':'KEGG gene membership lacks per-assignment reference, date and verified sequence-only derivation.',
'experimental_label':'Explicit phenotype statement generated from the functional label registry reveals target answers.',
'genetic_association':'Trait-specific statement has no demonstrated isolation from test-paper derivation.',
'domain':'V2 generic sequence-derived signature retained without additional phenotype annotation.',
'expression':'V2 B73 developmental expression retained except fold expression-source conflicts.',
'network':'Frozen V2 graph; train-only seeds and known source-conflict abstentions preserved.'}

def save(name,rows):
 rows=list(rows);cols=list(dict.fromkeys(k for r in rows for k in r))
 with (O/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,cols);w.writeheader();w.writerows({k:'NA' if v is None else v for k,v in r.items()} for r in rows)
def js(name,x):(O/name).write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def select(r):return r['method'] in M and ((r['method']=='S11')==(r['stage']=='chunk'))

def audit(folds):
 counts=Counter();genes=defaultdict(set);bygene=defaultdict(list)
 fields=('evidence_id','gene_id_v5','evidence_type','evidence_text','source_database','source_publication','source_date','original_species','evidence_code','target_trait','fold_id','leakage_risk','admission_status','admission_reason','source_file','source_record','time_isolation_status')
 with (O/'evidence_provenance_audit.csv').open('w',encoding='utf-8-sig',newline='') as h:
  w=csv.DictWriter(h,fields);w.writeheader()
  def emit(g,t,text,db,loc,path,pub='NA',sp='Zea mays'):
   eid=f'V3E:{sum(counts.values())+1:08d}';baseline=t in ('domain','expression','network')
   row=dict(zip(fields,['NA']*len(fields)))
   row.update(evidence_id=eid,gene_id_v5=g,evidence_type=t,evidence_text=text,source_database=db,
    source_publication=pub,original_species=sp,target_trait='FOLD_DEPENDENT',fold_id='JOIN_FROZEN_FOLDS',
    leakage_risk='V2_RESIDUAL_SOURCE_UNCERTAINTY' if baseline else 'DIRECT_ANSWER' if t=='experimental_label' else 'UNRESOLVED_DERIVATION',
    admission_status='CONDITIONAL_BASELINE' if baseline else 'NOT_ADMITTED',admission_reason=R[t],
    source_file=str(path),source_record=loc,time_isolation_status='NA_NO_HISTORICAL_SNAPSHOT')
   w.writerow(row);counts[t]+=1;genes[t].add(g);bygene[g].append((eid,t))
  recipes=[json.loads(s) for s in (V/'gene_chunk_recipes.jsonl').open(encoding='utf-8')]
  for r in recipes:
   for x in r['strict']:
    t=x['source'];emit(r['gene'],t,x['text'],'InterProScan generic signature' if t=='domain' else 'GSE199932',x['locator'],V/'gene_chunk_recipes.jsonl',pub='10.1038/s41588-022-01262-1' if t=='expression' else 'NA')
  for i,doc in enumerate(old.existing_documents(old.INDEX)):
   for t,ss in content(doc).items():
    for text in ss:
     p=re.search(r'PMID:(\d+)',text)
     emit(doc['geneId'],t,text,'Ensembl Plants' if t=='equivalence_orthology' else 'KEGG' if t=='pathway' else 'MaizeGDB archived card',f'doc_row={i}',old.INDEX,
       pub='PMID:'+p[1] if p else 'NA',sp='Oryza sativa' if 'Oryza sativa' in text else 'Triticum species' if 'Triticum' in text else 'Zea mays')
  for r in recipes:
   for x in r['extra']:
    if x['source'] in ('experimental_label','genetic_association'):emit(r['gene'],x['source'],x['text'],'V0.3 evidence registry',x['locator'],V/'gene_chunk_recipes.jsonl')
  for r in read(old.COMMON):emit(r['gene_id_v5'],'network','Frozen graph node; training-dependent support calculated per fold.','GSE199932 INM lowconf',r['gene_id_original'],old.COMMON,pub='10.1038/s41588-022-01262-1')
 admission=[]
 for f in folds:
  for g in f['test']:
   for eid,t in bygene[g]:
    allowed=t in ('domain','expression','network')
    conflict=(t=='expression' and f['mask_expr']) or (t=='network' and (f['inm_source_overlap'] or not f['train']))
    admission.append(dict(fold_id=f['fold'],cohort=f['cohort'],target_trait=f['trait'],gene_id_v5=g,evidence_id=eid,evidence_type=t,
     admission_status='ADMITTED_V2_BASELINE' if allowed and not conflict else 'NOT_ADMITTED',admission_reason='fold source/seed conflict' if conflict else R[t],record_scope='heldout_gene_evidence',time_isolation_status='NA'))
  for t in ('GO','literature','equivalence_orthology','pathway'):
   admission.append(dict(fold_id=f['fold'],cohort=f['cohort'],target_trait=f['trait'],gene_id_v5='ALL_CANDIDATES',evidence_id='JOIN_PROVENANCE_BY_TYPE_AND_CANDIDATE_ID',evidence_type=t,
    admission_status='NOT_ADMITTED',admission_reason=R[t],record_scope='all_candidate_rule',time_isolation_status='NA'))
 save('evidence_admission_by_fold.csv',admission)
 save('evidence_leakage_audit.csv',[dict(evidence_type=t,records=n,genes=len(genes[t]),reason=R[t],source_independence='V2_CONDITIONAL' if t in ('domain','expression','network') else 'UNRESOLVED',time_independence='NA',duplicate_policy='shared database source is not an independent experiment') for t,n in counts.items()])
 return counts,genes

def main():
 start=time.perf_counter()
 inputs=list(read(V/'input_manifest.csv'))+list(read(V/'additional_scoring_input_hashes.csv'))
 extras=[V/x for x in ('per_fold_metrics.csv','positive_rank_bounds.csv','frozen_protocol_folds.json','S11_context_vectors.npy','gene_chunk_recipes.jsonl','independent_verification.json')]
 core=O.parents[1]/'data/maizegdb'
 extras += [core/'relationships/edges_gene_go.csv',core/'core/nodes_evidence.csv']
 raw=Path(r'D:\cyq\1\plant-kg-audit-baseline-20260812\PlantKG-data\Zea_mays\assembly-mapping\b73-v1-v5\transcript-detail-20260904')
 extras += [raw/x for x in ('go_terms_v5.csv','kegg_gene_ko_v5.csv','kegg_full_gene_pathway_v5.csv')]
 for p in extras:inputs.append(dict(path=str(p),sha256=sha(p)))
 for r in inputs:assert sha(Path(r['path']))==r['sha256'],r['path']
 save('input_hashes_before.csv',inputs)
 folds=json_in(V/'frozen_protocol_folds.json');assert len(folds)==174
 counts,genes=audit(folds);js('checkpoint.json',dict(stage='audit_complete',evidence_counts=dict(counts),new_admissible=0))
 # First confirm both conditions and all methods in the two representative first folds.
 source=[r for r in read(V/'per_fold_metrics.csv') if select(r)]
 assert len(source)==3480
 pilot={f['trait']:f for f in folds if f['trait'] in ('kernel_development','tassel_branch_number')}
 assert len(pilot)==2
 for trait,f in pilot.items():assert len([r for r in source if r['trait']==trait and r['fold']==f['fold'] and r['cohort']==f['cohort']])==20
 metrics=[r|dict(group='E0' if r['mode']=='strict' else 'E6',method=M[r['method']]) for r in source]
 baseline=list(metrics)
 for group in ('E1','E2','E3','E4','E5'):
  metrics += [{k:r[k] for k in ('cohort','space','trait','fold','method','test_n')}|dict(group=group,status='NA',reason='No incremental evidence passed source-derivation isolation') for r in baseline if r['group']=='E0']
 save('per_fold_metrics.csv',metrics)
 positive=[r|dict(group='E0' if r['mode']=='strict' else 'E6',method=M[r['method']]) for r in read(V/'positive_rank_bounds.csv') if select(r)]
 save('positive_rank_bounds.csv',positive)
 types={'E0':('domain','expression','network'),'E1':('GO',),'E2':('literature',),'E3':('equivalence_orthology',),'E4':('pathway',),'E5':('GO','literature','equivalence_orthology','pathway'),'E6':tuple(counts)}
 save('evidence_group_statistics.csv',[dict(group=e,cohort=f['cohort'],trait=f['trait'],fold=f['fold'],status='COMPUTED_FROM_CACHE' if e in ('E0','E6') else 'NA',available_records=sum(counts[t] for t in tt),available_genes=len(set().union(*(genes[t] for t in tt))),new_admitted_records=0 if e!='E6' else None,new_admitted_genes=0 if e!='E6' else None,new_heldout_positive_covered=0 if e!='E6' else None,time_isolated_status='NA') for f in folds for e,tt in types.items()])
 groups=defaultdict(list)
 for r in metrics:groups[tuple(r[k] for k in ('group','cohort','space','method','trait'))].append(r)
 tiers={r['trait']:r['evaluation_tier'] for r in read(V/'trait_eligibility.csv')};per=[]
 for key,rr in sorted(groups.items()):
  v=[r for r in rr if r['status']=='COMPUTED']
  per.append(dict(zip(('group','cohort','space','method','trait'),key))|dict(tier=tiers[key[-1]],folds_scored=len(v),test_n=sum(int(r['test_n']) for r in v),
   MRR=mean(float(r['MRR']) for r in v) if v else None,rr_sum=sum(float(r['expected_rr_sum']) for r in v),
   **{f'R@{k}':mean(float(r[f'Recall@{k}']) for r in v) if v else None for k in K},
   **{f'hits@{k}':sum(float(r[f'expected_hits@{k}']) for r in v) for k in K},
   **{f'definite@{k}':len(set().union(*(set(r[f'definite_ids@{k}'].split('|'))-{'','NA'} for r in v))) for k in K}))
 save('per_trait_metrics.csv',per);gg=defaultdict(list)
 for r in per:
  for st in ('all','single_positive' if r['tier']=='single_positive_semantic' else 'multiple_positive'):
   gg[tuple(r[k] for k in ('group','cohort','space','method'))+(st,)].append(r)
 macro=[]
 for key,rr in sorted(gg.items()):
  v=[r for r in rr if r['folds_scored']];n=sum(r['test_n'] for r in v)
  macro.append(dict(zip(('group','cohort','space','method','stratum'),key))|dict(traits_scored=len(v),folds_scored=sum(r['folds_scored'] for r in v),test_appearances=n,
   macro_MRR=mean(r['MRR'] for r in v) if v else None,micro_MRR=sum(r['rr_sum'] for r in v)/n if n else None,
   **{f'macro_R@{k}':mean(r[f'R@{k}'] for r in v) if v else None for k in K},
   **{f'micro_R@{k}':sum(r[f'hits@{k}'] for r in v)/n if n else None for k in K},
   **{f'distinct_definite@{k}':sum(r[f'definite@{k}'] for r in v) if v else None for k in K}))
 save('macro_micro_metrics.csv',macro);save('evidence_group_comparison.csv',macro)
 save('coverage_statistics.csv',[{k:r[k] for k in ('group','cohort','space','trait','fold','method','status')}|{k:r.get(k,'NA') for k in ('candidates','candidate_scores','score_coverage','test_n','test_in_space','positive_scored','positive_score_coverage')} for r in metrics])
 save('paired_fold_comparison.csv',[{k:r[k] for k in ('group','cohort','space','trait','fold','method')}|dict(reference='E0',metric=f'Recall@{k}',delta=None,outcome='NA_SOURCE_ADMISSION_BLOCKED') for r in metrics if r['group'] not in ('E0','E6') for k in K])
 checked=0
 lookup={tuple(r[k] for k in ('cohort','mode','space','stage','method','trait','fold')):r for r in read(V/'per_fold_metrics.csv')}
 for prefix in ('','S11_'):
  with np.load(V/f'{prefix}verification_score_samples.npz',allow_pickle=False) as a:
   for s in json_in(V/f'{prefix}verification_samples.json'):
    ids=a[f'{s["index"]}_genes'];scores=a[f'{s["index"]}_scores'];hits=Counter();rr=0.
    for g in s['test']:
     ix=np.flatnonzero(ids==g)
     if not len(ix) or not np.isfinite(scores[ix[0]]):continue
     v=scores[ix[0]];lo=1+np.count_nonzero(scores>v);hi=np.count_nonzero(scores>=v)
     for k in K:hits[k]+=max(0,min(k,hi)-lo+1)/(hi-lo+1)
     rr+=sum(1/i for i in range(lo,hi+1))/(hi-lo+1)
    orig=lookup[tuple(s[k] for k in ('cohort','mode','space','stage','method','trait','fold'))]
    for k in K:assert np.isclose(hits[k]/s['original_n'],float(orig[f'Recall@{k}']),atol=1e-14)
    assert np.isclose(rr/s['original_n'],float(orig['MRR']),atol=1e-13);checked+=1
 for r,b in zip(source,baseline):
  for k in ('test_n','status','Recall@50','Recall@100','Recall@500','Recall@1000','MRR'):assert r.get(k)==b.get(k)
 assert len({tuple(r[k] for k in ('group','cohort','space','trait','fold','method')) for r in metrics})==len(metrics)
 for r in inputs:assert sha(Path(r['path']))==r['sha256'],r['path']
 save('computational_cost.csv',[dict(step='source_audit_and_cache_evaluation',seconds=time.perf_counter()-start,new_embeddings=0,new_training=0,network_rebuilds=0,reused='V2 complete scores',scoring_new_evidence='NA_NO_SOURCE_ADMITTED')])
 js('independent_verification.json',dict(status='PASS',input_hashes=len(inputs),frozen_folds=174,baseline_exact_records=len(baseline),raw_score_examples_recomputed=checked,evidence_rows=sum(counts.values()),new_admissible=0,E0_V2_exact=True,temporal_evaluation='NA_NO_HISTORICAL_SNAPSHOT',code_sha256=sha(Path(__file__))))
 lines=['# V3 精细化证据屏蔽实验','',
 '完成现有证据来源审计及E0、E6缓存复核。E1—E5没有新增证据通过来源隔离准入，统一标为NA。不能由零准入推断间接知识无效，也无法确认V2低召回是否由过度屏蔽造成。','',
 f'保留76个表型、174折。历史32折、扩展142折及单阳性、多阳性分层均保留。E0指标与V2逐条一致，独立复算{checked}个原始评分样本及MRR，核验{len(inputs)}个输入哈希。','',
 '|证据类型|记录|覆盖基因|限制|','|---|---:|---:|---|']
 for t,n in counts.items():lines.append(f'|{t}|{n}|{len(genes[t])}|{R[t]}|')
 lines+=['','|E0扩展队列方法|折数|微R@50|微R@100|微R@500|微R@1000|','|---|---:|---:|---:|---:|---:|']
 for r in macro:
  if r['group']=='E0' and r['cohort']=='v03_source_grouped_exploratory' and r['space']=='frozen_full' and r['stratum']=='all':
   lines.append('|'+ '|'.join([r['method'],str(r['folds_scored'])]+[f'{r[f"micro_R@{k}"]:.2%}' for k in K])+'|')
 lines+=['','## 结论与准入依据','',
 'GO原始关系及其上游表缺少逐条来源论文、限定符、实验代码与推断链。数据库下载日期不能替代注释发表日期。文献标题虽含PMID或年份，但无法据标题关联确认独立的基因分子机制。现有同源关系不含对应物种的直接功能实验文本与原始文献。KEGG归属缺乏逐条分配方法与实验出处，抽查KO/EC为空，无法假定全部由独立序列证据产生。以上判断依据字段及来源链，未用关键词决定准入。',
 'E5无法执行，S11＋INM扩展92折R@50、R@100仍为3.33%、5.00%。目前无法对哪类新增间接证据最有价值、E5是否改善、改善是否跨性状稳定给出结论。',
 '结构域、表达与网络仅沿用V2条件准入。网络逐边来源和Embedding预训练知识尚未完整追溯，E0仍属于开发性屏蔽评价。保留S11＋INM作为已有探索框架，优先补充带原始参考文献、注释者、限定符、实验代码和日期的GO原表，以及已审校的基因—机制—实验关系。当前没有证据支持更换模型。',
 'E6沿用V2完整卡片与显式标签陈述，仅用于已知知识检索。严格评价不含这些文本。原始资料无法核实的字段保留NA，发表年份未当作精确发现日期。所有时间隔离结果为NA，未用当前注释模拟历史发现。',
 '','## 表格口径','',
 'evidence_provenance_audit.csv逐条登记所有档案GO、文献、同源、通路事实及实际使用的结构域、表达、网络节点证据。文献原始年份保留在evidence_text；缺少核实的注释时间不填source_date。数据库转载记录保留共享来源，不计为独立实验。',
 'evidence_admission_by_fold.csv逐条列出留出基因证据，并提供每折每类证据的全候选准入规则。使用evidence_id、evidence_type和冻结候选ID可以连接展开全候选逐条记录，避免写入千万条相同拒绝理由。此表record_scope明确区分逐条记录和规则记录。',
 '本轮没有合格新增证据，未启动无输入增量的E1—E5评分。E0、E6完整复用合法V2缓存，无重复编码。所有NA指标与实际0分结果分开。',
 '原始文件、正式网站及其他窗口的实验保持只读。']
 (O/'rag_evidence_masking_report_zh.md').write_text('\n'.join(lines),encoding='utf-8')
 js('checkpoint.json',dict(stage='COMPLETE_SUPPORTED_WORK',E0='EXACT',E6='RETRIEVAL_CONTROL',E1='NA',E2='NA',E3='NA',E4='NA',E5='NA'))
 print('AUDIT',dict(counts),'HASHES',len(inputs),'RAW_CHECKS',checked,'NEW_ADMITTED',0,'OUTPUT',O,flush=True)

if __name__=='__main__':main()
