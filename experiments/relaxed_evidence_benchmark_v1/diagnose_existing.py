"""Read existing ranks, reference caches and small score snapshots. No model scoring."""
import json,sys,math,re
from pathlib import Path
from collections import Counter,defaultdict
from statistics import mean
import numpy as np
from scipy import sparse
from scipy.stats import rankdata
O=Path(__file__).resolve().parent;V=O.parent/'rag_multitrait_optimization_v2'
sys.path.insert(0,str(O));sys.path.insert(0,str(V))
from run_relaxed import save,js,phrase,norm
from prepare_v2 import old,read,sha,json_in,refs
from fixed_branches import NET
KS=(50,100,500,1000)
FAMILIES={'S7':'S7_INM_RRF','S11_cached_core':'S11_cached_core_INM_RRF'}
def prob(r,k):
 if r['rank_min']=='NA':return 0.
 lo,hi=int(r['rank_min']),int(r['rank_max'])
 return max(0,min(k,hi)-lo+1)/(hi-lo+1)
def interval(r,prefix):
 return {prefix+'_'+k:r[k] for k in ('rank_min','rank_max')}
def definite(r,k):return r['rank_max']!='NA' and int(r['rank_max'])<=k
def nohit(r,k):return r['rank_min']=='NA' or int(r['rank_min'])>k
def rr(z):
 valid=np.isfinite(z);out=np.zeros(len(z));out[valid]=1/(60+rankdata(-z[valid],method='average'));return out
def main():
 paths=[O/n for n in ('per_fold_metrics.csv','positive_rank_bounds.csv','seed_statistics.csv','seed_admission.csv','functional_information_coverage.csv','risk_audit.json','cache/tbn_radius2.npy','cache/tbn_checkpoint.json','cache/verification_samples.npz','cache/verification_samples.json')]
 paths += [V/'gene_chunk_recipes.jsonl',V/'frozen_protocol_folds.json',old.COMMON,NET/'node_order.txt',NET/'full_binary_undirected_no_selfloops.npz']
 hashes={str(p):sha(p) for p in paths}
 metrics=list(read(O/'per_fold_metrics.csv'));mi={(r['group'],r['trait'],r['fold'],r['method']):r for r in metrics if r['space']=='frozen_full'}
 ranks=[r for r in read(O/'positive_rank_bounds.csv') if r['space']=='frozen_full']
 ri={(r['group'],r['trait'],r['fold'],r['gene_id_v5'],r['method']):r for r in ranks};assert len(ri)==len(ranks)
 selected={(r['trait'],r['fold']) for r in metrics if r['space']=='frozen_full'}
 folds=[f for f in json_in(V/'frozen_protocol_folds.json') if f['cohort']=='v03_source_grouped_exploratory' and (f['trait'],f['fold']) in selected]
 assert len(folds)==92
 v3=O.parent/'maize_multitrait_v0_3';fun=list(read(v3/'gene_trait_functional_labels.csv'));labels={(r['trait_id'],r['gene_id_v5']):r for r in fun}
 traits={r['trait_id']:r for r in read(v3/'trait_registry.csv')}
 data={r['gene']:r for r in (json.loads(x) for x in (V/'gene_chunk_recipes.jsonl').open(encoding='utf-8'))}
 cross={r['gene_id_v5']:r['gene_id_original'] for r in read(old.COMMON)}
 node_order=(NET/'node_order.txt').read_text(encoding='utf-8-sig').splitlines();node={g:i for i,g in enumerate(node_order)}
 graph=sparse.load_npz(NET/'full_binary_undirected_no_selfloops.npz').tocsr()
 dist=np.load(O/'cache/tbn_radius2.npy',mmap_mode='r');ti={g:i for i,g in enumerate(json_in(O/'cache/tbn_checkpoint.json')['genes'])}
 pool=defaultdict(list)
 for r in fun:pool[r['trait_id']].append((r['gene_id_v5'],1.,refs(r)))
 for r in read(O/'seed_admission.csv'):
  if r['status']=='ELIGIBLE_AUXILIARY_ONLY':pool[r['target_trait']].append((r['gene_id_v5'],float(r['weight']),refs(r)|({'study:'+r['study']} if r['study'] not in ('','NA') else set())))
 seed_stats={(r['trait'],r['fold']):r for r in read(O/'seed_statistics.csv')}
 diagnostics=[];recovered=0
 for f in folds:
  trait,fold=f['trait'],f['fold'];test=set(f['test']);blocked=set(f.get('source_keys',[]))
  for g in test:
   if (trait,g) in labels:blocked|=refs(labels[trait,g])
  weights={g:1. for g in f['train']}
  for g,w,papers in pool[trait]:
   if g not in test and not(papers&blocked):weights[g]=max(w,weights.get(g,0.))
  assert len(weights)==int(seed_stats[trait,fold]['relaxed_seed_n'])
  weights={g:w for g,w in weights.items() if g in cross};assert len(weights)==int(seed_stats[trait,fold]['relaxed_INM_n']);recovered+=1
  native0={node[cross[g]] for g in f['train'] if g in cross};native1={node[cross[g]] for g in weights}
  for g in sorted(test):
   card=data.get(g);atoms=[x for x in card['strict'] if not(f['mask_expr'] and x['source']=='expression')] if card else []
   extras=[]
   for x in card['extra'] if card else []:
    if x['source'] in ('experimental_label','genetic_association'):continue
    if {'pmid:'+p for p in re.findall(r'PMID:(\d+)',x['text'])}&blocked:continue
    if any(p and p in norm(x['text']) for p in phrase(trait,traits[trait]['trait_name_en'])):continue
    extras.append(x)
   degree=None;dc0=dc1=None;two0=two1=None
   if g in cross:
    target=node[cross[g]];neighbors=set(graph.indices[graph.indptr[target]:graph.indptr[target+1]])
    degree=len(neighbors);dc0=len(neighbors&native0);dc1=len(neighbors&native1)
    if trait=='tassel_branch_number':
     two0=sum(int(dist[ti[s],target]==2) for s in f['train'] if s in ti)
     two1=sum(int(dist[ti[s],target]==2) for s in weights)
   for group in ('M0','M1','M2','M3'):
    expanded=group in ('M1','M3');information=group in ('M2','M3')
    direct=dc1 if expanded else dc0;two=two1 if expanded else two0
    net_zero=None if direct is None else direct==0 and (two==0 if trait=='tassel_branch_number' else True)
    for sem,fusion in FAMILIES.items():
     sr=ri[group,trait,fold,g,sem];nr=ri[group,trait,fold,g,'INM'];fr=ri[group,trait,fold,g,fusion]
     oldsr=ri['M0',trait,fold,g,sem];oldnr=ri['M0',trait,fold,g,'INM']
     feature_n=len(atoms)+(len(extras) if information else 0)
     row=dict(trait=trait,fold=fold,gene_id_v5=g,group=group,semantic_family=sem,
       **interval(sr,'semantic'),**interval(nr,'network'),**interval(fr,'fusion'),
       semantic_scored=sr['rank_min']!='NA',network_scored=nr['rank_min']!='NA',feature_items=feature_n,
       domain_items=sum(x['source']=='domain' for x in atoms),expression_items=sum(x['source']=='expression' for x in atoms),
       added_GO=sum(x['source']=='GO' for x in extras) if information else 0,
       added_literature=sum(x['source']=='literature' for x in extras) if information else 0,
       feature_excerpt=' | '.join(x['text'] for x in (atoms+extras if information else atoms))[:1200],
       INM_coverage=g in cross,network_degree=degree,direct_seed_connections=direct,two_hop_seed_connections=two,
       network_zero_signal=net_zero,network_global_reachability='NA_not_saved_beyond_distance2',
       semantic_raw_score='NA_except_saved_score_samples',target_relevant_information='NA_no_new_biological_adjudication',
       feature_missing=feature_n==0,features_present_but_below500=feature_n>0 and nohit(sr,500),
       positive_network_signal_but_below500=net_zero is False and nohit(nr,500),
       semantic_definitely_degraded=sr['rank_min']!='NA' and oldsr['rank_max']!='NA' and int(sr['rank_min'])>int(oldsr['rank_max']),
       network_definitely_degraded=nr['rank_min']!='NA' and oldnr['rank_max']!='NA' and int(nr['rank_min'])>int(oldnr['rank_max']),
       competitor_ids='NA_without_paired_full_candidate_score_cache')
     for k in KS:
      row[f'semantic_expected_hit@{k}']=prob(sr,k);row[f'network_expected_hit@{k}']=prob(nr,k);row[f'fusion_expected_hit@{k}']=prob(fr,k)
      row[f'single_definite_fusion_missed@{k}']=(definite(sr,k) or definite(nr,k)) and nohit(fr,k)
      row[f'single_expected_hit_lost@{k}']=max(prob(sr,k),prob(nr,k))-prob(fr,k)
     diagnostics.append(row)
 save('failure_gene_diagnosis.csv',diagnostics)
 grouped=defaultdict(list)
 for r in diagnostics:grouped[r['trait'],r['group'],r['semantic_family']].append(r)
 summary=[]
 for k,rrr in sorted(grouped.items()):
  r=dict(zip(('trait','group','semantic_family'),k))|dict(test_appearances=len(rrr),unique_test_genes=len({x['gene_id_v5'] for x in rrr}))
  for reason in ('feature_missing','features_present_but_below500','positive_network_signal_but_below500','semantic_definitely_degraded','network_definitely_degraded'):
   r[reason+'_appearances']=sum(x[reason] for x in rrr);r[reason+'_genes']=len({x['gene_id_v5'] for x in rrr if x[reason]})
  r['no_network_coverage_genes']=len({x['gene_id_v5'] for x in rrr if not x['INM_coverage']})
  r['zero_network_signal_genes']=len({x['gene_id_v5'] for x in rrr if x['network_zero_signal'] is True})
  for c in KS:r[f'single_definite_fusion_missed@{c}_appearances']=sum(x[f'single_definite_fusion_missed@{c}'] for x in rrr)
  summary.append(r)
 save('trait_failure_summary.csv',summary)
 # Audit cached raw M3 scores only; no full candidate scoring is rerun.
 own_meta=json_in(O/'cache/verification_samples.json');own=np.load(O/'cache/verification_samples.npz',allow_pickle=False)
 own_by={(s['trait'],s['fold'],s['space'],s['method']):s for s in own_meta}
 code_checks=[];competitors=[]
 for s in own_meta:
  if s['space']!='frozen_full' or not s['method'].endswith('RRF'):continue
  family=s['method'].replace('_INM_RRF','');sem=own_by[s['trait'],s['fold'],s['space'],family];net=own_by[s['trait'],s['fold'],s['space'],'INM']
  a=own[f'{sem["index"]}_scores'];b=own[f'{net["index"]}_scores'];observed=own[f'{s["index"]}_scores']
  calc=np.where(np.isfinite(a)|np.isfinite(b),.5*rr(a)+.5*rr(b),np.nan)
  assert np.allclose(calc,observed,rtol=0,atol=1e-15,equal_nan=True)
  code_checks.append(dict(trait=s['trait'],fold=s['fold'],method=s['method'],RRF_exact=True,
    semantic_missing=int((~np.isfinite(a)).sum()),network_missing=int((~np.isfinite(b)).sum()),network_zero=int((b==0).sum()),
    semantic_range=f'{np.nanmin(a)}..{np.nanmax(a)}',network_range=f'{np.nanmin(b)}..{np.nanmax(b)}',
    reason='Ranks over finite values, average ties, missing contribution0, zero-network finite tie kept, no missing-branch renormalization'))
 save('scoring_implementation_audit.csv',code_checks)
 for prefix in ('','S11_'):
  with np.load(V/f'{prefix}verification_score_samples.npz',allow_pickle=False) as prior_arrays:
   for s in json_in(V/f'{prefix}verification_samples.json'):
    method={'improved_semantic_INM_RRF':'S7_INM_RRF','S11':'S11_cached_core'}.get(s['method'])
    k=(s['trait'],s['fold'],s['space'],method)
    if s['cohort']!='v03_source_grouped_exploratory' or s['mode']!='strict' or s['space']!='frozen_full' or k not in own_by:continue
    ns=own_by[k];ids=prior_arrays[f'{s["index"]}_genes'];newids=own[f'{ns["index"]}_genes'];assert np.array_equal(ids,newids)
    a=prior_arrays[f'{s["index"]}_scores'];b=own[f'{ns["index"]}_scores']
    for g in ns['test']:
     pos=np.flatnonzero(ids==g)
     if not len(pos) or not(np.isfinite(a[pos[0]]) and np.isfinite(b[pos[0]])):continue
     j=pos[0];crossed=np.flatnonzero(np.isfinite(b)&(b>b[j])&((~np.isfinite(a))|(a<=a[j])))
     order=crossed[np.argsort(-b[crossed],kind='stable')][:5]
     for h in order:
      competitors.append(dict(trait=s['trait'],fold=s['fold'],method=method,test_gene_id=g,competitor_gene_id=str(ids[h]),
       old_test_score=float(a[j]),new_test_score=float(b[j]),old_competitor_score=float(a[h]) if np.isfinite(a[h]) else None,new_competitor_score=float(b[h]),
       old_competitor_rank_min=int(1+np.count_nonzero(a>a[h])) if np.isfinite(a[h]) else None,
       new_competitor_rank_min=int(1+np.count_nonzero(b>b[h])),
       cause='previously_unscored_now_scored' if not np.isfinite(a[h]) else 'overtook_test_gene_in_saved_paired_scores',
       interpretation='Unlabeled competitor, not a confirmed false positive. Up to5 examples, row order inside equal scores is display only.'))
 save('competitor_examples.csv',competitors or [dict(status='NA',reason='No matching paired snapshots')])
 random=[]
 gm=defaultdict(list)
 for r in metrics:
  if r['space']=='frozen_full':gm[r['group'],r['method']].append(r)
 for (group,method),rrr in sorted(gm.items()):
  denom=sum(int(r['test_n']) for r in rrr);entry=dict(group=group,method=method,test_appearances=denom)
  for c in KS:
   exp=sum(int(r['test_in_space'])*min(c/int(r['candidates']),1) for r in rrr)/denom
   obs=sum(float(r[f'expected_hits@{c}']) for r in rrr)/denom
   scored_exp=sum(int(r['positive_scored'])*min(c/int(r['candidate_scores']),1) if int(r['candidate_scores']) else 0 for r in rrr)/denom
   entry.update({f'observed_R@{c}':obs,f'full_random_R@{c}':exp,f'coverage_matched_random_R@{c}':scored_exp,f'enrichment_over_full_random@{c}':obs/exp if exp else None})
  random.append(entry)
 save('random_expectation_comparison.csv',random)
 for p,h in hashes.items():assert sha(Path(p))==h,p
 js('failure_diagnosis_verification.json',dict(status='PASS',folds=92,unique_trait_gene_pairs=len({(r['trait'],r['gene_id_v5']) for r in diagnostics}),reconstructed_seed_cache_folds=recovered,
  rank_records=len(diagnostics),candidate_snapshot_RRF_checks=len(code_checks),competitor_examples=len(competitors),input_hashes_unchanged=len(hashes),
  no_new_embeddings=True,no_new_prediction_scores=True,source_code_sha256=sha(Path(__file__))))
 lines=['# 宽松证据实验失败诊断','',
 '复用92折的全部留出排名、种子缓存与少量原始评分快照。没有重新运行候选评分或模型。具体竞争基因只在已有M0/M3配对全候选快照覆盖的耐寒案例中可核实，其余折记NA。',
 '',
 f'共{len({(r["trait"],r["gene_id_v5"]) for r in diagnostics})}条不同性状—阳性基因关系，180次留出出现。逐基因表主键为性状、折、基因、组和语义分支，不能把不同组及分支重复展开当成独立基因。',
 '',
 '|组|语义分支|特征缺失的不同关系|有特征但语义排在500后|网络无覆盖关系|网络零信号关系|单路确定命中但融合丢失Top50次数|',
 '|---|---|---:|---:|---:|---:|---:|']
 for group in ('M0','M1','M2','M3'):
  for family in FAMILIES:
   ss=[r for r in diagnostics if r['group']==group and r['semantic_family']==family]
   def n(pred):return len({(r['trait'],r['gene_id_v5']) for r in ss if pred(r)})
   lines.append(f'|{group}|{family}|{n(lambda r:r["feature_missing"])}|{n(lambda r:r["features_present_but_below500"])}|{n(lambda r:not r["INM_coverage"])}|{n(lambda r:r["network_zero_signal"] is True)}|{sum(r["single_definite_fusion_missed@50"] for r in ss)}|')
 lines+=['','## 主要解释','',
 '1. 排名表可以确认缺失或有特征但相对排序低。多数折未保存原始余弦分数，不能据排名反推绝对相似度，也不能确认信息本身是否充分揭示目标机制，相关字段为NA。',
 '2. 原始N只使用直接训练种子连接；没有直接连接即零分。TBN还允许两跳支持。二跳缓存中的3表示超过两跳或不可达，不能解释为整个网络不可达。逐基因表区分无网络覆盖、零有效连接和有连接但排名靠后。',
 '3. 新信息使更多候选获得评分，已打分的真实阳性也可能被其他候选超过。配对快照中的具体竞争基因见competitor_examples.csv。其他折缺少M0/M1/M2/M3全候选原分数，无法逐一确认新竞争者，保留NA。未标注竞争者不能视为假阳性。',
 '4. 以同分区间检验单路TopK确定命中、融合后确定落出，可确认融合信号稀释事件。相对最佳单路的期望命中损失另列于逐基因表，属于诊断性比较。',
 f'5. 在已有快照上独立复算{len(code_checks)}项RRF，均与缓存逐元素一致。并列使用平均秩，TopK采用边界并列期望；缺失分支贡献0且未重分配权重，真实网络零分仍参与并列排名。这是原规则，可能影响覆盖不同的基因，尚无计算错误证据。',
 '6. N按权重总和归一化，但同一折共同分母只缩放分数，本身不改变网络排序。SD使用加权距离贡献和。RRF基于名次，没有直接混合余弦和网络原始量纲。',
 '',
 '## 随机期望对照','',
 '|组|方法|R@50|随机R@50|富集倍数|R@500|随机R@500|','|---|---|---:|---:|---:|---:|---:|']
 for r in random:
  if r['method']=='S11_cached_core_INM_RRF':
   lines.append(f'|{r["group"]}|{r["method"]}|{r["observed_R@50"]:.2%}|{r["full_random_R@50"]:.2%}|{r["enrichment_over_full_random@50"]:.2f}|{r["observed_R@500"]:.2%}|{r["full_random_R@500"]:.2%}|')
 lines+=['','按性状、组、语义分支的主要失败因素详见trait_failure_summary.csv。多标签原因可重叠。种子连接恢复仅进行缓存核对和少量阳性邻接查询，没有生成全候选网络分数。评分实现的全量原始数值复核仍缺少其他折的完整候选缓存。',
 '',f'输入哈希{len(hashes)}项前后一致。完整来源与实验独立性没有在本次重新审校，当前结论限于已有开发性排名的技术及描述性诊断。']
 (O/'failure_diagnosis_report_zh.md').write_text('\n'.join(lines),encoding='utf-8')
 print('DIAGNOSIS PASS','gene rows',len(diagnostics),'RRF checks',len(code_checks),'competitors',len(competitors),flush=True)
 print('\\n'.join(lines[6:19]),flush=True)
if __name__=='__main__':main()
