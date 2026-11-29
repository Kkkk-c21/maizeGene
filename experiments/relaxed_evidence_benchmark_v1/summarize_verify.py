"""Lightweight summaries, paired contrasts and independent rank-bound verification."""
import csv,json,sys,math
from pathlib import Path
from collections import defaultdict,Counter
from statistics import mean
import numpy as np
O=Path(__file__).resolve().parent;V=O.parent/'rag_multitrait_optimization_v2'
sys.path.insert(0,str(V))
from prepare_v2 import read,sha,json_in
from run_relaxed import save,js,K
FIELDS=('group','space','trait','fold','method')
def key(r):return tuple(r[k] for k in FIELDS)
def equal(a,b):assert math.isclose(float(a),float(b),abs_tol=1e-11,rel_tol=1e-10),(a,b)
def main():
 rows=list(read(O/'per_fold_metrics.csv'));idx={key(r):r for r in rows};assert len(idx)==len(rows)==3680
 bounds=list(read(O/'positive_rank_bounds.csv'));seen=set();hits=defaultdict(Counter)
 for r in bounds:
  k=key(r);assert (k,r['gene_id_v5']) not in seen;seen.add((k,r['gene_id_v5']))
  if r['rank_min']=='NA':continue
  lo,hi=int(r['rank_min']),int(r['rank_max']);assert 1<=lo<=hi<=int(idx[k]['candidate_scores'])
  for c in K:hits[k][c]+=max(0,min(hi,c)-lo+1)/(hi-lo+1)
 for k,r in idx.items():
  for c in K:equal(r[f'Recall@{c}'],hits[k][c]/int(r['test_n']))
  if r['group']=='M1' and r['method'] in ('S7','S11_cached_core'):
   equal(r['MRR'],idx[('M0',)+k[1:]]['MRR'])
  if r['group']=='M2' and r['method']=='INM':
   b=idx[('M0',)+k[1:]]
   equal(r['MRR'],b['MRR'])
   for c in K:equal(r[f'Recall@{c}'],b[f'Recall@{c}'])
 raw_n=0
 with np.load(O/'cache/verification_samples.npz',allow_pickle=False) as arr:
  for s in json_in(O/'cache/verification_samples.json'):
   z=arr[f'{s["index"]}_scores'];ids=arr[f'{s["index"]}_genes'];h=Counter();rr=0
   for g in s['test']:
    loc=np.flatnonzero(ids==g)
    if not len(loc) or not np.isfinite(z[loc[0]]):continue
    score=z[loc[0]];lo=1+np.count_nonzero(z>score);hi=np.count_nonzero(z>=score)
    for c in K:h[c]+=max(0,min(c,hi)-lo+1)/(hi-lo+1)
    rr+=sum(1/i for i in range(lo,hi+1))/(hi-lo+1)
   for c in K:equal(idx[key(s)][f'Recall@{c}'],h[c]/s['original_n'])
   equal(idx[key(s)]['MRR'],rr/s['original_n']);raw_n+=1
 grouped=defaultdict(list)
 for r in rows:grouped[tuple(r[k] for k in ('group','space','method','trait'))].append(r)
 per=[]
 for k,rr in sorted(grouped.items()):
  per.append(dict(zip(('group','space','method','trait'),k))|dict(folds=len(rr),test_appearances=sum(int(r['test_n']) for r in rr),MRR=mean(float(r['MRR']) for r in rr),
    **{f'Recall@{c}':mean(float(r[f'Recall@{c}']) for r in rr) for c in K},
    **{f'distinct_definite@{c}':len(set().union(*(set(r[f'definite_ids@{c}'].split('|'))-{''} for r in rr))) for c in K}))
 save('per_trait_metrics.csv',per)
 grouped=defaultdict(list)
 for r in rows:grouped[tuple(r[k] for k in ('group','space','method'))].append(r)
 summary=[];pairs=[]
 for k,rr in sorted(grouped.items()):
  traits={r['trait'] for r in rr};n=sum(int(r['test_n']) for r in rr)
  p=[x for x in per if (x['group'],x['space'],x['method'])==k]
  summary.append(dict(zip(('group','space','method'),k))|dict(traits=len(traits),folds=len(rr),test_appearances=n,
    micro_MRR=sum(float(r['expected_rr_sum']) for r in rr)/n,macro_MRR=mean(r['MRR'] for r in p),
    **{f'micro_R@{c}':sum(float(r[f'expected_hits@{c}']) for r in rr)/n for c in K},
    **{f'macro_R@{c}':mean(r[f'Recall@{c}'] for r in p) for c in K},
    **{f'distinct_definite@{c}':sum(r[f'distinct_definite@{c}'] for r in p) for c in K}))
  if k[0]=='M0':continue
  for r in rr:
   b=idx[('M0',r['space'],r['trait'],r['fold'],r['method'])]
   assert r['candidates']==b['candidates'] and r['test_n']==b['test_n']
   for c in K:
    delta=float(r[f'Recall@{c}'])-float(b[f'Recall@{c}'])
    pairs.append({x:r[x] for x in FIELDS}|dict(metric=f'Recall@{c}',delta=delta,outcome='win' if delta>1e-12 else 'loss' if delta< -1e-12 else 'tie'))
 save('model_comparison.csv',summary);save('paired_fold_comparison.csv',pairs)
 checks=list(read(O/'input_hashes.csv'))+list(read(V/'additional_scoring_input_hashes.csv'))
 for r in checks:assert sha(Path(r['path']))==r['sha256']
 verification=dict(status='PASS',folds=92,traits=28,metric_keys=len(idx),positive_rank_records=len(bounds),raw_score_examples=raw_n,unchanged_semantic_seed_only_control=True,unchanged_INM_information_only_control=True,source_and_input_hashes='PASS',input_hash_count=len(checks),new_embeddings=0,code_sha256={p.name:sha(p) for p in O.glob('*.py')})
 js('independent_verification.json',verification)
 lines=['# 宽松证据四组快速比较','',
 '结论：本轮未见Top50或Top100改善。仅放宽种子时两项头部指标持平，较宽TopK总体下降；放宽功能信息或同时放宽两者时，头部找回下降。少数花期端点在Top500/1000有所改善，不能解释为跨性状稳定增益。','',
 '本轮保留28个性状的92个扩展网络可比折，复用原候选空间、测试分母、查询和Gemma向量。M0为原严格条件，M1仅增加参考种子，M2仅放宽功能片段，M3同时放宽两者。',
 '',
 '|组|方法|微R@50|微R@100|微R@500|微R@1000|Top50确定命中关系|MRR|','|---|---|---:|---:|---:|---:|---:|---:|']
 for r in summary:
  if r['space']=='frozen_full' and 'RRF' in r['method']:
   lines.append('| '+' | '.join([r['group'],r['method'],*(f'{r[f"micro_R@{c}"]:.2%}' for c in K),str(r['distinct_definite@50']),f'{r["micro_MRR"]:.5f}'])+' |')
 lines+=['','## 改善集中度','']
 baseline={(r['space'],r['method'],r['trait']):r for r in per if r['group']=='M0'}
 for group in ('M1','M2','M3'):
  for method in ('S7_INM_RRF','S11_cached_core_INM_RRF'):
   sub=[r for r in per if r['group']==group and r['space']=='frozen_full' and r['method']==method]
   ranked=sorted([(r['Recall@50']-baseline[r['space'],r['method'],r['trait']]['Recall@50'],r['trait']) for r in sub],reverse=True)
   wins=[f'{t}（{100*d:+.2f}个百分点）' for d,t in ranked if d>1e-12]
   pp=[p for p in pairs if p['group']==group and p['method']==method and p['space']=='frozen_full' and p['metric']=='Recall@50'];cc=Counter(p['outcome'] for p in pp)
   lines.append(f'- {group}，{method}，Top50为{cc["win"]}胜/{cc["tie"]}平/{cc["loss"]}负。改善性状为 '+('；'.join(wins) if wins else '无')+'。')
 lines+=['','Top500/1000局部改善如下。数值是该性状的逐折平均Recall差值，并非独立验证效应。']
 for group in ('M1','M2','M3'):
  for method in ('S7_INM_RRF','S11_cached_core_INM_RRF'):
   for cutoff in (500,1000):
    gains=[]
    for r in per:
     if r['group']!=group or r['space']!='frozen_full' or r['method']!=method:continue
     b=baseline[r['space'],r['method'],r['trait']]
     delta=r[f'Recall@{cutoff}']-b[f'Recall@{cutoff}']
     if delta>1e-12:gains.append(f'{r["trait"]}（{100*delta:+.2f}个百分点）')
    if gains:lines.append(f'- {group}，{method}，Top{cutoff}。'+'；'.join(gains)+'。')
 seeds=list(read(O/'seed_statistics.csv'));newtraits=sorted({r['trait'] for r in seeds if int(r['relaxed_seed_n'])>int(r['original_seed_n'])})
 lines+=['','## 准入和局限','',
  '新增种子性状为 '+ '、'.join(newtraits)+'。功能、强遗传和普通候选分别固定1.0、0.8和0.4，同一基因取通过当折来源隔离后的最大权重，重复论文和区间不增加权重。测试基因从每一证据层剔除，已知测试论文关联记录剔除。新增辅助种子保持在原冻结候选空间，但自连接和SD的零距离自支持为0。',
  'N改为按种子权重归一化的原度数校正贡献均值，SD改为加权距离1与距离2贡献和。SD采用整数0.2权重单位累计，以保留数学同分，未调整网络边、距离系数或RRF参数。',
  'M2/M3保留现有GO、文献标题、同源和通路片段，删除所有显式功能标签/遗传关联文字，屏蔽可识别测试PMID以及留出基因的明确目标名及近义表型断言。未知来源、跨论文衍生及未完全识别的目标功能代理可能残留。因此结果只属于宽松的开发性找回，不能作为独立预测性能。原始基因库中的标签质量限制继续保留。',
  'S7沿用独立片段均值。S11_cached_core表示复用严格证据的真实Late Chunking上下文核心，并按历史V2 E6的来源槽位规则加入独立缓存片段均值；新增知识没有重新进行上下文编码。因此它是缓存核心混合表示，不能解释成全部新增证据的Late Chunking实验。历史完整卡片向量未参与任何宽松评分。',
  f'独立校验PASS，{raw_n}个原始评分样本重新计算同分Recall和MRR。M1纯语义与M0相同、M2独立INM与M0相同的控制关系通过。全候选和共同可评分空间分别保存在CSV。',
  '为节省计算，本轮仅执行指定优先的92折，没有扩展额外历史划分，没有新编码、训练或权重搜索。暂停的专业模型下载文件及检查点已保留。']
 (O/'relaxed_evidence_report_zh.md').write_text('\n'.join(lines),encoding='utf-8')
 print('VERIFICATION PASS',verification,flush=True)
 for r in summary:
  if r['space']=='frozen_full' and 'RRF' in r['method']:print(r,flush=True)
if __name__=='__main__':main()
