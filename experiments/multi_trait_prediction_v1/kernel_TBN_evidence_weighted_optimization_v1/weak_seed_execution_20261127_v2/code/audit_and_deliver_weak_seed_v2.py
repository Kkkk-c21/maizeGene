import csv,json,hashlib,pickle,shutil,zipfile,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.stats import rankdata
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';S=M/'kernel_TBN_evidence_weighted_optimization_v1';O=S/'weak_seed_execution_20261127_v2';OLD=S/'execution_20261127_v1';G=M/'GO_functional_ranking_full_v1';F=M/'GO_A2_INM_fusion_validation_v1';K=M/'kernel_development_INM_v1'
def rd(p):return list(csv.DictReader(Path(p).open(encoding='utf-8-sig',newline='')))
def cw(p,rs):
 rs=list(rs);keys=list(dict.fromkeys(k for r in rs for k in r))
 with Path(p).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rs)
def js(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str),encoding='utf-8')
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
assert (O/'results/per_round_metrics.csv').exists(),'Wait for new scored groups'
assert not (O/'audit/independent_validation.json').exists(),'Do not overwrite completed validation'
folds=json.loads((G/'config/fixed_splits_with_mapping.json').read_text());b=pickle.load((G/'cache/base.pkl').open('rb'));genes=b['genes'];gidx={g:i for i,g in enumerate(genes)};identity=rd(F/'audit/strict_common_identity.csv');cv=sorted(r['gene_id_v5'] for r in identity);rev={r['gene_id_v5']:r['gene_id_original'] for r in identity};pool=json.loads((OLD/'config/pools.json').read_text());weak=json.loads((O/'config/admitted_weak_seeds.json').read_text());rows=rd(O/'results/per_round_metrics.csv');pos=rd(O/'results/positive_ranks_all_rounds.csv');by={}
for p in pos:by.setdefault((p['trait'],p['repeat'],p['model'],p['route']),[]).append(p)
# Independent metrics from saved interval endpoints, no import of the scoring metric function.
def interval_recall(pp,k):return sum(np.clip((k-int(p['rank_min'])+1)/(int(p['rank_max'])-int(p['rank_min'])+1),0,1) for p in pp)/len(pp)
H=np.r_[0,np.cumsum(1/np.arange(1,50001,dtype=float))];checks=0
for r in rows:
 pp=by[r['trait'],r['repeat'],r['model'],r['route']];assert len(pp)==int(r['mapped_test_denominator']) and len({p['gene_id_v5'] for p in pp})==len(pp);n=int(r['candidate_count']);ks=[20,50,100,500,1000]+[int(np.ceil(n*v)) for v in [.01,.05,.1,.2]]
 for key,k in zip(['R20','R50','R100','R500','R1000','R1pct','R5pct','R10pct','R20pct'],ks):
  expected=interval_recall(pp,k);assert abs(expected-float(r[key]))<1e-12;assert abs(expected*n/min(k,n)-float(r['EF_'+key]))<1e-10;checks+=1
 mr=0.;ap=0.
 for p in pp:
  lo=int(p['rank_min']);hi=int(p['rank_max']);size=hi-lo+1;hh=H[hi]-H[lo-1];mr+=hh/size;before=sum(int(q['rank_max'])<lo for q in pp);q=sum(int(z['rank_min'])==lo for z in pp)
  if size==1:ap+=(before+1)/lo
  else:
   slope=(q-1)/(size-1);ap+=(before+1-slope*lo)*hh/size+slope
 assert abs(mr/len(pp)-float(r['MRR']))<1e-12 and abs(ap/len(pp)-float(r['AP']))<1e-10
assert len(rows)==1500
print('AUDIT_METRICS_PASS',len(rows),flush=True)
seeds=rd(O/'audit/seed_weights_every_fold.csv');flookup={(f['trait'],str(f['repeat'])):f for f in folds}
for r in seeds:
 f=flookup[r['trait'],r['repeat']];assert r['gene_id_v4'] not in f['test_original_ids'] and r['gene_id_v5'] not in f['test_v5'] and float(r['weight'])>0
for f in [f for f in folds if f['trait']=='TBN']:
 rep=f['repeat'];z=np.load(O/f'rankings/TBN_{rep:03d}_complete_common_scores.npz');old=np.load(OLD/f'rankings/TBN_{rep:03d}_complete_common_scores.npz');ci=z['candidate_common_indices'];oc=old['candidate_common_indices'];keep=np.isin(oc,ci);assert np.array_equal(ci,oc[keep]);ids={cv[i] for i in ci};assert set(f['test_v5'])<=ids and not (ids&set(f['train_v5'])) and not (ids&set(weak['TBN']))
 assert np.array_equal(z['M1U_A2'],old['M1U_diagnostic_A2'][keep]) and np.array_equal(z['M1U_INM'],old['M1U_diagnostic_INM'][keep])
 for model in ['M1U','M2U','M3U','M4U']:
  a=z[model+'_A2'];v=z[model+'_INM'];expected=.5/(60+rankdata(-a,method='average'))+.5/(60+rankdata(-v,method='average'));assert np.array_equal(expected,z[model+'_Fusion'])
  for route in ['A2','INM','Fusion']:
   scores=z[model+'_'+route];assert scores.shape==ci.shape and np.isfinite(scores).all()
   pp=by['TBN',str(rep),model,route];local={cv[i]:j for j,i in enumerate(ci)}
   for p in pp:
    val=scores[local[p['gene_id_v5']]];assert int(p['rank_min'])==1+int((scores>val).sum()) and int(p['rank_max'])==int((scores>=val).sum())
print('AUDIT_SCORES_AND_ISOLATION_PASS',100,flush=True)
# New SD columns independently verified using sparse one/two-hop adjacency, without recomputing any historical fold.
A=sparse.load_npz(K/'candidate_ranking_20261125_v1/cache/full_binary_undirected_no_selfloops.npz');nodes=(K/'candidate_ranking_20261125_v1/cache/node_order.txt').read_text().splitlines();ni={g:i for i,g in enumerate(nodes)};dd=np.load(O/'rankings/TBN_four_weak_seed_hops.npy');sd=[]
for j,g in enumerate(weak['TBN']):
 i=ni[rev[g]];one=A[:,i].toarray().ravel()>0;two=np.asarray(A@one.astype(float)).ravel()>0;two[one]=False;two[i]=False;assert np.array_equal(one,dd[j]==1) and np.array_equal(two,dd[j]==2);sd.append(one+.01*two)
SD=np.stack(sd,axis=1);cn=np.array([ni[rev[g]] for g in cv])
for f in [f for f in folds if f['trait']=='TBN']:
 z=np.load(O/f'rankings/TBN_{f["repeat"]:03d}_complete_common_scores.npz');ci=z['candidate_common_indices'];base=z['M1U_INM'];wb=sorted(set(f['train_original_ids'])|{rev[g] for g in pool['TBN'] if g not in f['test_v5']});n=len(wb);ws=SD[cn[ci]].sum(axis=1)
 for model,expected in [('M2U',base+ws),('M3U',base+.2*ws),('M4U',.8/n*base+.2/4*ws)]:assert np.allclose(expected,z[model+'_INM'],atol=1e-13,rtol=1e-13)
print('AUDIT_WEIGHTED_SD_PASS',flush=True)
# Resnik/BMA direct set-intersection checks for new reference columns (not a model evaluation).
meta=pickle.load((G/'cache/BP_metadata.pkl').open('rb'));rc=json.loads((O/'config/semantic_reference_columns.json').read_text());xs=np.load(O/'rankings/BP_extra_reference_BMA.npy');extra=rc['extra'];bma_checks=0
for g in weak['TBN']:
 for h in [g,genes[0],next(r['gene_id_v5'] for r in b['registry'] if r['trait']=='TBN' and r['strict_v5_mapping']=='YES')]:
  aa=meta['terminal'][gidx[g]];bb=meta['terminal'][gidx[h]]
  if aa and bb:
   ss=np.array([[max((meta['IC'][c] for c in meta['ancestors'][a]&meta['ancestors'][v]),default=0.) for v in bb] for a in aa]);expected=.5*(ss.max(axis=0).mean()+ss.max(axis=1).mean())
  else:expected=0.
  assert np.isclose(xs[gidx[h],extra.index(g)],expected,rtol=4e-6,atol=1e-6);bma_checks+=1
print('AUDIT_BMA_PASS',bma_checks,flush=True)
# M0's historical R500 discrepancy: two counterfactual rank-only stages, never re-score or overwrite M0.
def rrf(a,z):return .5/(60+rankdata(-a,method='average'))+.5/(60+rankdata(-z,method='average'))
def expected_hits(scores,ids,test,k=500):
 out={};local={cv[i]:j for j,i in enumerate(ids)}
 for g in test:
  score=scores[local[g]];lo=1+int((scores>score).sum());hi=int((scores>=score).sum());out[g]=float(np.clip((k-lo+1)/(hi-lo+1),0,1))
 return out
attribution=[];changes=[]
for f in folds:
 t=f['trait'];rep=f['repeat'];old=np.load(F/f'per_round/{t}_{rep:03d}_common_scores.npz');new=np.load(OLD/f'rankings/{t}_{rep:03d}_complete_common_scores.npz');oc=old['candidate_common_indices'];nc=new['candidate_common_indices'];keep=np.isin(oc,nc);assert np.array_equal(oc[keep],nc);assert np.array_equal(old['INM'][keep],new['M0_INM']);aa=expected_hits(old['A2_INM'],oc,f['test_v5']);bb=expected_hits(rrf(old['A2'][keep],old['INM'][keep]),nc,f['test_v5']);cc=expected_hits(new['M0_Fusion'],nc,f['test_v5']);den=len(f['test_v5']);a=np.mean(list(aa.values()));v=np.mean(list(bb.values()));c=np.mean(list(cc.values()));ncs=set(nc);removed=[cv[i] for i in oc if i not in ncs];assert set(removed)<=set(pool[t])
 attribution.append(dict(trait=t,repeat=rep,mapped_test_denominator=den,historical_R500=a,candidate_exclusion_only_R500=v,execution_v1_M0_R500=c,candidate_exclusion_delta=v-a,internal_A2_rank_pool_delta=c-v,total_delta=c-a,removed_seed_IDs='|'.join(removed),INM_scores_unchanged=True))
 for g in f['test_v5']:
  if abs(cc[g]-aa[g])>1e-15:changes.append(dict(trait=t,repeat=rep,gene_id_v5=g,historical_expected_hit_R500=aa[g],candidate_exclusion_expected_hit_R500=bb[g],execution_v1_expected_hit_R500=cc[g],delta=cc[g]-aa[g],removed_seeds='|'.join(removed)))
cw(O/'audit/M0_Top500_difference_per_round.csv',attribution);cw(O/'audit/M0_Top500_affected_positive_cases.csv',changes)
atts=[]
for t in ['kernel','TBN']:
 rs=[r for r in attribution if r['trait']==t];r=dict(trait=t,rounds=len(rs),affected_rounds=sum(abs(r['total_delta'])>1e-15 for r in rs))
 for key in ['historical_R500','candidate_exclusion_only_R500','execution_v1_M0_R500','candidate_exclusion_delta','internal_A2_rank_pool_delta','total_delta']:r[key+'_mean']=float(np.mean([x[key] for x in rs]))
 atts.append(r)
cw(O/'audit/M0_Top500_difference_summary.csv',atts)
print('AUDIT_M0_DIFFERENCE_COMPLETE',atts,flush=True)
admissions=rd(O/'results/weak_seed_admission_all560.csv');am={(r['trait'],r['gene_id_v5']):r for r in admissions}
for t in ['kernel','TBN']:
 rr=rd(OLD/'results'/(t+'_complete_gene_registry.csv'))
 for r in rr:
  e=am.get((t,r['gene_id_v5']),{});r['weak_seed_current_admitted']=e.get('admitted','False');r['weak_seed_current_tier']=e.get('evidence_tier','NA');r['weak_seed_current_decision']=e.get('decision','NOT_IN_560_WEAK_CANDIDATES');r['weak_seed_current_source_DOI']=e.get('DOI','NA');r['historical_label_quality_unchanged']=True
 cw(O/'results'/(t+'_complete_gene_evidence_registry.csv'),rr)
summary=rd(O/'results/model_comparison.csv');paired=rd(O/'results/paired_differences_summary.csv')
# Full score-to-summary verification, blocked remains NA.
for r in summary:
 ss=[v for v in rows if v['trait']==r['trait'] and v['model']==r['model'] and v['route']==r['route']]
 for key in ['R20','R50','R100','R500','R1000','MRR','AP']:
  if ss:assert np.isclose(float(r[key+'_mean']),np.mean([float(v[key]) for v in ss]),rtol=1e-12,atol=1e-14)
  else:assert r[key+'_mean']=='NA'
frozen=json.loads((O/'audit/frozen_historical_inputs.json').read_text());assert all(sha(Path(r['path']))==r['sha256'] for r in frozen)
for model in ['M1U','M2U','M3U','M4U']:
 rr=rd(O/f'rankings/TBN_{model}_full_candidate_ranking.csv');assert len(rr)==25224 and len({r['gene_id_v5'] for r in rr})==len(rr);assert not set(r['gene_id_v5'] for r in rr)&(set(weak['TBN'])|set(pool['TBN'])|{r['gene_id_v5'] for r in b['registry'] if r['trait']=='TBN' and r['strict_v5_mapping']=='YES'})
 v=np.array([float(r['fusion_score']) for r in rr]);rank=rankdata(-v,method='average');assert np.all(v[:-1]>=v[1:]);assert np.array_equal(rank,np.array([float(r['fusion_rank']) for r in rr]))
 # Fixed display-order TopK, true average tied rank remains in every row; boundary tie sizes documented.
 for k in [20,50,100,500,1000]:cw(O/f'rankings/TBN_{model}_Top{k}_display.csv',rr[:k])
# Portable figures: actual numeric axes, no broken historical plotting dependencies.
for trait in ['kernel','TBN']:
 svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1420" height="470"><rect width="1420" height="470" fill="white"/>']
 for panel,route in enumerate(['A2','INM','Fusion']):
  x0=65+panel*470;y0=355;w=375;h=260;loc=lambda k:x0+w*(np.log(k)-np.log(20))/(np.log(1000)-np.log(20))
  svg.append(f'<text x="{x0}" y="32" font-size="17">{trait} {route}: conditional Recall-K</text><path d="M{x0},90 V{y0} H{x0+w}" fill="none" stroke="black"/>')
  for y in [0,.25,.5,.75,1]:svg.append(f'<text x="{x0-38}" y="{y0-h*y+4}" font-size="12">{y:.2f}</text><path d="M{x0},{y0-h*y} h{w}" stroke="#ddd"/>')
  for k in [20,50,100,500,1000]:svg.append(f'<text x="{loc(k)-8}" y="380" font-size="12">{k}</text>')
  for j,model in enumerate(['M1U','M2U','M3U','M4U']):
   r=next(x for x in summary if x['trait']==trait and x['model']==model and x['route']==route)
   if r['R20_mean']=='NA':continue
   color=['#4477aa','#ee7733','#228833','#aa3377'][j];points=' '.join(f'{loc(k)},{y0-h*float(r["R"+str(k)+"_mean"])}' for k in [20,50,100,500,1000]);svg.append(f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="2.5"/><text x="{x0+j*95}" y="418" fill="{color}" font-size="13">{model}</text>')
 svg.append('<text x="65" y="455" font-size="13">100 correlated historical splits; current annotations; not independent prediction validation</text></svg>');p=O/f'figures/{trait}_routes_Recall_K.svg';p.write_text(''.join(svg),encoding='utf-8');ET.parse(p)
validation=dict(status='PASS',metric_rows_independently_checked=len(rows),Recall_and_EF_checks=checks,AP_and_legacy_MRR_independently_checked=len(rows),full_candidate_caches_checked=100,candidate_and_test_isolation=True,baseline_components_bitwise_unchanged=True,new_SD_columns_independent_sparse_checks=4,BMA_direct_ancestor_set_checks=bma_checks,all_frozen_historical_files_unchanged=len(frozen),blocked_values_NA=True,scientific_scope='developmental conditional known-positive recovery only; no independent efficacy claim')
js(O/'audit/independent_validation.json',validation)
report=['# 籽粒与TBN弱关联种子加权实验（2026-11-27）','本轮复用execution_20261127_v1全部评分，不重跑M0、M1、M1U。当前注释、旧Embedding和历史标签仍可能包含目标知识；100轮是共享阳性的开发性重复划分，不是独立验证。','## 准入结果','560个不同候选完成资格分流：籽粒334个均属最终粒重、粒长宽、穗行数等端点，不能自动作为籽粒发育种子；本轮M2U—M4U标记BLOCKED，不把未评价写成0。TBN226个中6个恢复原作者Table2明确ID提名，4个具有现有严格v5/v4共同身份，准入低置信B3；另外2个不在当前严格共同空间，不强配。其余220个尚缺可核查的作者基因提名表，保持待核实。','4个合格B3：'+', '.join(weak['TBN'])+'。它们不属于原57个TBN测试阳性，不升级功能证据，不重复计为新增功能阳性。','原始研究：[Wu等，2016](https://doi.org/10.1111/pbi.12519)，[开放原文及Table2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5066742/)。作者候选提名同时有雄穗表达支持；按原文BPP规则入选，未套用通用P<5e-8。每个位点BPP、LD和效应大小仍为NA。Table2打印TP与Atlas同一AGPv2位点TBN记录联结核对，未混入TL。','原文已在本地清洗文献库；本轮新增的是实验内全文与Table2可追溯副本，不是新增唯一论文。补充表PBI-14-1551-s001.xls经访问工具和一次直接请求均失败，停止重试；不重试旧的TBN Supplementary Data11。','## 固定方案及候选空间','TBN每轮46个历史网络训练阳性加8个合格新增功能种子为共同基础54个（历史标签仍为legacy_reference，不重新认定A1），弱层增加4个。M2U等权；M3U基础每基因1、B3每基因0.2；M4U按预设层级总质量归一化，缺失B1/B2层后为基础80%、B3总20%。因此M4U少量B3的每基因权重可能高于基础单基因，这是预设规则的结果，不是优化。','GO-E仍是原未加权超几何/BH-FDR<=0.05且支持>=2；M2U/M3U/M4U使用同一扩充参考集和同一个GO-E画像，不把加权计数代入超几何。权重差只影响GO-S和网络SD。A2内部名次池沿用旧M1U；最终共同评价池统一排除弱训练种子。M1U仅对缓存双路分数做共同池限制和固定RRF有效名次重算，没有重做特征、种子评分或训练。','网络新计算仅4个弱种子的、与标签无关的二跳距离列；57个历史标签及新增功能种子的网络贡献直接复用旧M1U缓存。每轮全部证据层排除留出阳性。','MRR列保持历史“每个阳性倒数排名的均值”口径；另提供标准query层面的MRR_first_relevant，避免混为同一指标。AP、Recall均采用随机打散并列的期望，不按ID改善命中。TopK展示表按分数降序、ID升序固定展示，指标从完整并列组计算，不使用展示顺序。','## 主结果：TBN，Recall单位%','|模型|路线|R20|R50|R100|R500|R1000|Top50不同阳性（确定命中）|','|--|--|--:|--:|--:|--:|--:|--:|']
for r in summary:
 if r['trait']=='TBN':report.append('|'+r['model']+'|'+r['route']+'|'+ '|'.join(f'{100*float(r[k+"_mean"]):.3f}' for k in ['R20','R50','R100','R500','R1000'])+'|'+r['Top50_unique_unambiguous']+'|')
report+=['逐轮均值、标准差、百分比Recall、AP、MRR、随机富集倍数详见results/model_comparison.csv。配对差值为比例，乘100才是百分点。','## 稳定性：Fusion相对对照']
for r in paired:
 if r['route']=='Fusion' and r['metric'] in ['R50','R100','R500'] and (r['control']=='M1U' or r['model']=='M4U'):report.append(f'{r["model"]} - {r["control"]}, {r["metric"]}: 均值{100*float(r["mean_difference"]):+.3f}百分点；胜/平/负={r["wins"]}/{r["ties"]}/{r["losses"]}；中位数{100*float(r["median"]):+.3f}百分点。')
report+=['## M0 Top500细微差异归因','两步只读反事实汇总分别隔离：①删除新增功能参考种子对共同候选RRF名次的影响；②A2内部全基因名次池也删除相同参考种子的影响。INM原始分数逐项相同，测试标签和分母未改变。']
for r in atts:report.append(f'{r["trait"]}: 历史R500={r["historical_R500_mean"]:.9f}，execution_v1 M0={r["execution_v1_M0_R500_mean"]:.9f}，差{100*r["total_delta_mean"]:+.6f}百分点。其中共同候选排除贡献{100*r["candidate_exclusion_delta_mean"]:+.6f}，A2内部名次池贡献{100*r["internal_A2_rank_pool_delta_mean"]:+.6f}百分点；影响{r["affected_rounds"]}轮。')
report+=['每个受影响阳性和轮次在audit/M0_Top500_affected_positive_cases.csv。此差异不是重训收益，不能当作M0性能提高。','## 籽粒阻塞及最少补充','现有334个关联候选的原始8篇论文与DOI均见references/local_source_papers.csv，例如10.1007/s00122-018-3108-4、10.1186/s12864-016-3170-8、10.1534/genetics.116.191106；它们的当前候选行是最终产量/粒型端点。即使补齐LD或效应值也不能解决端点不匹配。需另外提供胚、胚乳或籽粒发育终点的作者候选提名原表；目前没有可确认的具体缺失文件名/DOI，不编造下载链接。标题含kernel development的10.1111/jipb.12421仍须按原始测量及作者提名逐条审查，不能按标题直接准入。','TBN进一步恢复其余候选所需原文件：[PBI-14-1551-s001.xls](https://pmc.ncbi.nlm.nih.gov/articles/instance/11388888/bin/PBI-14-1551-s001.xls)，含Table S4。本轮访问失败已保留，不继续重复下载。已用原文Table2合格子集完成实验，无需等待整表。','## 解释边界','新增种子本身有雄穗表达证据且可能已存在于INM表达层，不能宣称与网络独立。当前GO/Embedding存在答案泄漏，历史标签也非全部高可信功能阳性。删除当轮测试基因只控制种子直接重用，不能消除当前注释知识泄漏。不能按本轮结果调整权重、准入阈值或选取测试集合。','完整候选为每轮NPZ双精度分数+common_gene_identity_order.csv，固定平均并列名次可重建；全种子候选另存，不用于同批阳性Recall。TBN全种子每组25224个共同非参考候选；原始60/53严格映射覆盖限制仍保留，未映射测试不静默删除且分母分别列出。','## 独立校验','全部独立检查通过，详情audit/independent_validation.json。历史246份文件哈希保持不变。科研原文核实与数值校验属于不同层面；校验通过不等于获得独立生物学验证。']
(O/'comprehensive_report_zh.md').write_text('\n\n'.join(report),encoding='utf-8')
(O/'README_结果文件说明.md').write_text('主报告comprehensive_report_zh.md。results/model_comparison.csv含双性状全部单路/融合及阻断状态，TBN实际新跑M2U/M3U/M4U；M1U复用旧评分。results/weak_seed_admission_all560.csv为准入登记，*_complete_gene_evidence_registry.csv保留全部旧登记并追加本轮字段。results/per_round_metrics.csv和positive_ranks_all_rounds.csv为逐轮指标与阳性名次。rankings/TBN_001..100_complete_common_scores.npz保存每个共同候选全部方法分数；common_gene_identity_order.csv给出对应ID。rankings/*full_candidate_ranking.csv及TopK表为全种子探索，不能回算留出Recall。audit/M0_Top500*解释历史细微差异；audit/independent_validation.json为本轮独立核对。\n',encoding='utf-8')
shutil.copyfile(__file__,O/'code/audit_and_deliver_weak_seed_v2.py')
with zipfile.ZipFile(O/'literature_increment_package.zip','x',zipfile.ZIP_DEFLATED) as z:
 for folder in ['references','literature_increment']:
  for p in (O/folder).glob('*'):
   if p.is_file():z.write(p,str(p.relative_to(O)))
js(O/'task_status.json',dict(status='COMPLETED_WITH_KERNEL_WEAK_GROUP_BLOCKED',independent_numeric_validation='PASS',TBN_new_completed=['M2U','M3U','M4U'],TBN_admitted_B3=4,kernel_admitted_B3=0,legacy_scores_rescored=False,strict_independent_prediction_validation=False))
js(O/'audit/delivery_manifest.json',[dict(path=str(p.relative_to(O)),bytes=p.stat().st_size,sha256=sha(p)) for p in O.rglob('*') if p.is_file() and p.name!='delivery_manifest.json'])
print(json.dumps(validation,ensure_ascii=False));print('DELIVERED',O)
