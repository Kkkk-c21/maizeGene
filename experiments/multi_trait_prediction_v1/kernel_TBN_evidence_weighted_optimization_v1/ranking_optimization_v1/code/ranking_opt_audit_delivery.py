import csv,json,hashlib,pickle,shutil,gzip,xml.etree.ElementTree as ET
from pathlib import Path
from collections import defaultdict
import numpy as np,pandas as pd
from scipy.stats import rankdata
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';S=M/'kernel_TBN_evidence_weighted_optimization_v1';O=S/'ranking_optimization_v1';OLD=S/'execution_20261127_v1';G=M/'GO_functional_ranking_full_v1';K=M/'kernel_development_INM_v1/candidate_ranking_20261125_v1'
def rd(p):return list(csv.DictReader(Path(p).open(encoding='utf-8-sig',newline='')))
def cw(p,rs):
 rs=list(rs);keys=list(dict.fromkeys(k for r in rs for k in r))
 with Path(p).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rs)
def js(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str),encoding='utf-8')
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for z in iter(lambda:f.read(4194304),b''):h.update(z)
 return h.hexdigest()
assert (O/'results/method_comparison.csv').exists(),'Wait for completed evaluation'
assert not (O/'audit/independent_validation.json').exists(),'Preserve finished validation'
protocol=json.loads((O/'config/predeclared_protocol.json').read_text());df=pd.read_csv(O/'results/per_round_metrics.csv');pf=pd.read_csv(O/'results/positive_per_round.csv');summary=rd(O/'results/method_comparison.csv');paired=rd(O/'results/paired_changes_summary.csv');bias=rd(O/'results/network_bias_summary.csv');counts=rd(O/'audit/full_candidate_counts.csv');folds=json.loads((G/'config/fixed_splits_with_mapping.json').read_text());b=pickle.load((G/'cache/base.pkl').open('rb'));pool=json.loads((OLD/'config/pools.json').read_text());identity=rd(M/'GO_A2_INM_fusion_validation_v1/audit/strict_common_identity.csv');cv=sorted(r['gene_id_v5'] for r in identity);rev={r['gene_id_v5']:r['gene_id_original'] for r in identity};nodes=(K/'cache/node_order.txt').read_text().splitlines();ni={g:i for i,g in enumerate(nodes)};cn=np.array([ni[rev[g]] for g in cv]);degree=np.load(O/'cache/network_degree.npy');pi=degree/degree.sum();H=np.r_[0,np.cumsum(1/np.arange(1,50001,dtype=float))];groups={(t,int(rep),method):sub for (t,rep,method),sub in pf.groupby(['trait','repeat','method'])};assert len(df)==5000
checks=0
for r in df.to_dict('records'):
 ps=groups[r['trait'],int(r['repeat']),r['method']];lo=ps.rank_min.to_numpy(dtype=int);hi=ps.rank_max.to_numpy(dtype=int);n=int(r['candidate_count']);ks=[20,50,100,500,1000]+[int(np.ceil(n*p)) for p in [.01,.05,.1,.2]];assert len(ps)==r['mapped_test_denominator'] and ps.gene_id_v5.is_unique
 for key,k in zip(['R20','R50','R100','R500','R1000','R1pct','R5pct','R10pct','R20pct'],ks):
  expected=np.clip((k-lo+1)/(hi-lo+1),0,1).mean();assert abs(expected-r[key])<1e-12 and abs(expected*n/min(n,k)-r['EF_'+key])<1e-10;checks+=1
 assert abs(np.mean((H[hi]-H[lo-1])/(hi-lo+1))-r['MRR_legacy_mean_positive'])<1e-12
 ap=0.
 for a,z in zip(lo,hi):
  size=z-a+1;hh=H[z]-H[a-1];before=int((hi<a).sum());q=int((lo==a).sum())
  if size==1:ap+=(before+1)/a
  else:slope=(q-1)/(size-1);ap+=(before+1-slope*a)*hh/size+slope
 assert abs(ap/len(ps)-r['AP'])<1e-10
 # Independent first-hit reciprocal rank by a combinatorial recurrence, distinct from legacy per-positive MRR.
 a=int(lo.min());size=int(hi[lo==a][0]-a+1);q=int((lo==a).sum());prob=q/size;first=0.
 for j in range(1,size-q+2):
  first+=prob/(a+j-1)
  if j<size-q+1:prob*=((size-j-q+1)/(size-j))
 assert abs(first-r['MRR_first_relevant'])<1e-10
print('INDEPENDENT_METRICS_PASS',len(df),flush=True)
for f in folds:
 t=f['trait'];rep=f['repeat'];z=dict(np.load(O/f'cache/{t}_{rep:03d}_all_method_scores.npz'));ci=z.pop('candidate_common_indices');old=dict(np.load(OLD/f'rankings/{t}_{rep:03d}_complete_common_scores.npz'));assert np.array_equal(ci,old['candidate_common_indices']) and len(z)==25;ids={cv[i] for i in ci};test=set(f['test_v5']);ref=set(f['train_v5'])|{g for g in pool[t] if g not in test};assert test<=ids and not ids&ref and not test&ref;assert len(f['test_original_ids'])==(17 if t=='kernel' else 11)
 for name,col in [('M0_A2','M0_A2'),('M0_INM','M0_INM'),('M0_Fusion_RRF','M0_Fusion'),('M1U_A2','M1U_diagnostic_A2'),('M1U_INM','M1U_diagnostic_INM'),('M1U_A2__M1U_INM__RRF','M1U_diagnostic_Fusion')]:assert np.array_equal(z[name],old[col])
 for a,n in protocol['fusion']['pairs']:
  aa=.5/(60+rankdata(-z[a],method='average'));nn=.5/(60+rankdata(-z[n],method='average'));assert np.array_equal(z[a+'__'+n+'__RRF'],aa+nn);assert np.array_equal(z[a+'__'+n+'__MAX'],np.maximum(aa,nn))
 assert np.array_equal(z['M1U_DCPPR'],np.divide(z['M1U_PPR'],pi[cn[ci]],out=np.zeros(len(ci)),where=pi[cn[ci]]>0))
 for method,v in z.items():
  ps=groups[t,rep,method];local={cv[i]:j for j,i in enumerate(ci)};assert len(v)==len(ci) and np.isfinite(v).all()
  for r in ps.to_dict('records'):
   score=v[local[r['gene_id_v5']]];assert int(r['rank_min'])==1+int((v>score).sum()) and int(r['rank_max'])==int((v>=score).sum())
print('INDEPENDENT_SCORE_AND_SEED_PASS',200,flush=True)
for r in summary:
 ss=df[(df.trait==r['trait'])&(df.method==r['method'])];assert len(ss)==100
 for key in ['R20','R50','R100','R500','R1000','AP','MRR_first_relevant']:assert np.isclose(float(r[key+'_mean']),ss[key].mean(),rtol=1e-12,atol=1e-14) and np.isclose(float(r[key+'_SD']),ss[key].std(ddof=1),rtol=1e-12,atol=1e-14)
for t in ['kernel','TBN']:
 ppr=np.load(O/f'cache/{t}_M1U_PPR_all_nodes_100rounds.npy');assert ppr.shape==(30966,100) and np.isfinite(ppr).all() and (ppr>=0).all() and np.allclose(ppr.sum(axis=0),1,atol=1e-9)
 rows=rd(O/f'rankings/{t}_static_retrieval_all44303.csv');assert len(rows)==44303 and len({r['gene_id_v5'] for r in rows})==44303
 refs={r['gene_id_v5'] for r in b['registry'] if r['trait']==t and r['strict_v5_mapping']=='YES'}|set(pool[t]);cset=set(cv)-refs
 for p in (O/f'rankings/{t}_full_seed').glob('*.csv.gz'):
  with gzip.open(p,'rt',encoding='utf-8',newline='') as h:rr=list(csv.DictReader(h))
  assert len(rr)==len(cset) and {r['gene_id_v5'] for r in rr}==cset;v=np.array([float(r['association_score']) for r in rr]);assert (v[:-1]>=v[1:]).all() and np.array_equal(rankdata(-v,method='average'),np.array([float(r['rank_tied']) for r in rr]))
 # Fixed-size TopK are display-only, all boundary ranks kept in full table, metrics never use these rows.
 for method in ['M1U_A2','M1U_INM','M1U_PPR','M1U_DCPPR','Hybrid_GO','M1U_A2__M1U_INM__MAX','Hybrid_GO__M1U_PPR__MAX']:
  with gzip.open(O/f'rankings/{t}_full_seed/{method}.csv.gz','rt',encoding='utf-8',newline='') as f:rr=list(csv.DictReader(f))
  for k in [20,50,100,500,1000]:cw(O/f'rankings/{t}_full_seed/{method}_Top{k}_display.csv',rr[:k])
frozen=json.loads((O/'audit/input_hashes.json').read_text());assert all(sha(Path(r['path']))==r['sha256'] for r in frozen);assert sha(M/'GO_A2_INM_fusion_validation_v1/audit/strict_common_identity.csv')==sha(OLD/'rankings/common_gene_identity_order.csv')
print('INPUTS_AND_FULL_RANKINGS_PASS',len(frozen),flush=True)
# Diagnose strong single-route positives diluted or rescued at Top50 under RRF/MAX.
dilution=[]
for t in ['kernel','TBN']:
 for a,n in protocol['fusion']['pairs']:
  aa=pf[(pf.trait==t)&(pf.method==a)][['repeat','gene_id_v5','rank_max']].rename(columns={'rank_max':'a_max'});nn=pf[(pf.trait==t)&(pf.method==n)][['repeat','gene_id_v5','rank_max']].rename(columns={'rank_max':'n_max'});rr=pf[(pf.trait==t)&(pf.method==a+'__'+n+'__RRF')][['repeat','gene_id_v5','rank_min','rank_max','expected_hit_R50']].rename(columns={'rank_min':'rr_min','rank_max':'rr_max','expected_hit_R50':'rr_hit'});mm=pf[(pf.trait==t)&(pf.method==a+'__'+n+'__MAX')][['repeat','gene_id_v5','rank_min','rank_max','expected_hit_R50']].rename(columns={'rank_min':'max_min','rank_max':'max_max','expected_hit_R50':'max_hit'});dd=aa.merge(nn,on=['repeat','gene_id_v5']).merge(rr,on=['repeat','gene_id_v5']).merge(mm,on=['repeat','gene_id_v5']);strong=dd[(dd.a_max<=50)|(dd.n_max<=50)];rescued=strong[(strong.max_max<=50)&(strong.rr_min>50)];lost=strong[(strong.rr_max<=50)&(strong.max_min>50)];dilution.append(dict(trait=t,RAG_route=a,network_route=n,strong_single_route_test_appearances=len(strong),RRF_expected_Top50_hits=float(strong.rr_hit.sum()),MAX_expected_Top50_hits=float(strong.max_hit.sum()),MAX_rescued_appearances=len(rescued),MAX_rescued_distinct_genes=int(rescued.gene_id_v5.nunique()),MAX_lost_appearances=len(lost),MAX_lost_distinct_genes=int(lost.gene_id_v5.nunique()),definition='strong=unambiguouslyTop50_in_either_single_route; counts are correlated test appearances'))
cw(O/'results/single_route_dilution_diagnosis.csv',dilution)
# Mechanism family curves, actual logarithmic K and numerical percentage axes.
short={'M1U_A2':'A2','M1U_INM':'N/SD','M1U_PPR':'PPR','M1U_DCPPR':'Degree-corrected PPR','M0_A2':'M0 A2','M0_INM':'M0 N/SD','M0_Fusion_RRF':'M0 RRF','Mechanism_Embedding':'Mechanism embedding','BM25_Card':'BM25 card','Hybrid_Retrieval':'Hybrid retrieval','Hybrid_GO':'Hybrid + GO','A0':'A0','Degree':'Degree baseline'}
colors=['#4477aa','#ee6677','#228833','#ccbb44','#66ccee','#aa3377','#555555']
def curve_panel(svg,trait,methods,x0,y0,w,h,title,percent=False):
 svg.append(f'<text x="{x0}" y="{y0-h-28}" font-size="16">{title}</text><path d="M{x0},{y0-h} V{y0} H{x0+w}" stroke="black" fill="none"/>');xx=[1,5,10,20] if percent else [20,50,100,500,1000];keys=['R1pct','R5pct','R10pct','R20pct'] if percent else ['R20','R50','R100','R500','R1000'];loc=lambda k:x0+w*((k-1)/19 if percent else (np.log(k)-np.log(20))/(np.log(1000)-np.log(20)))
 for z in [0,.25,.5,.75,1]:svg.append(f'<text x="{x0-40}" y="{y0-h*z+4}" font-size="11">{z:.2f}</text><path d="M{x0},{y0-h*z} h{w}" stroke="#ddd"/>')
 for k in xx:svg.append(f'<text x="{loc(k)-8}" y="{y0+20}" font-size="11">{k}</text>')
 for j,method in enumerate(methods):
  r=next(r for r in summary if r['trait']==trait and r['method']==method);points=' '.join(f'{loc(x)},{y0-h*float(r[k+"_mean"])}' for x,k in zip(xx,keys));c=colors[j%len(colors)];name=short.get(method,method.split('__')[-1]);svg.append(f'<polyline points="{points}" fill="none" stroke="{c}" stroke-width="2.3"/><text x="{x0+(j%2)*230}" y="{y0+49+(j//2)*17}" fill="{c}" font-size="11">{name}</text>')
for t in ['kernel','TBN']:
 for family,methods in [('network',['M0_INM','M1U_INM','M1U_PPR','M1U_DCPPR','Degree']),('retrieval',['A0','M0_A2','M1U_A2','Mechanism_Embedding','BM25_Card','Hybrid_Retrieval','Hybrid_GO'])]:
  svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1180" height="540"><rect width="1180" height="540" fill="white"/>'];curve_panel(svg,t,methods,65,365,470,260,t+' '+family+' conditional Recall-K');curve_panel(svg,t,methods,650,365,470,260,'Conditional Recall at top %',True);svg.append('</svg>');p=O/f'figures/{t}_{family}_Recall_K.svg';p.write_text(''.join(svg),encoding='utf-8');ET.parse(p)
 svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1740" height="1000"><rect width="1740" height="1000" fill="white"/>']
 for j,(a,n) in enumerate(protocol['fusion']['pairs']):curve_panel(svg,t,[a,n,a+'__'+n+'__RRF',a+'__'+n+'__MAX'],65+(j%3)*570,345+(j//3)*460,440,240,short[a]+' + '+short[n])
 svg.append('</svg>');p=O/f'figures/{t}_fusion_RRF_MAX_Recall_K.svg';p.write_text(''.join(svg),encoding='utf-8');ET.parse(p)
validation=dict(status='PASS',metric_rows=len(df),independent_Recall_EF_checks=checks,independent_AP_and_both_MRR_checks=len(df),full_score_caches=200,methods_per_trait=25,baseline_metric_checks=len(rd(O/'audit/baseline_metric_reuse_checks.csv')),all_test_reference_isolation=True,identical_candidates_per_fold=True,all_historical_inputs_SHA256_unchanged=len(frozen),strict_mapping_identity_snapshot_equal=True,query_gene_name_targeting=False,current_corpus_target_knowledge_leakage_NOT_removed=True,independent_unknown_function_validation=False)
js(O/'audit/independent_validation.json',validation)
report=['# 籽粒与TBN排序算法综合优化','## 范围与结果解释','本轮仅改变排序方法，M1U种子集合及其等权规则不变，不加入上轮4个B3弱种子。原M0/M1U网络、A2和融合评分直接复用，100轮历史划分未改变。全部结果为当前注释下的开发性条件留出已知阳性找回，不是独立未知功能预测性能。','## 预先固定的方法','PPR沿用alpha=.85、重启=.15、列L1阈值1e-9、最多200次，二值无向lowconf图，不把原多组学权重直接当概率。三个孤立点保留；种子均非孤立点，传播质量不会到达它们。籽粒旧100轮PPR缓存直接复用，仅计算3个新增功能种子的聚合响应；TBN计算57个单种子响应和8个新增种子聚合响应后按线性组合恢复100轮，不反复传播同一网络。每轮个性化向量中测试质量为0。','度数校正为PPR/π，π=d/Σd；孤立候选记0且保留缺连接限制。这是固定的度数比值校正，不冒称完整实现DADA。','机制查询按用户指定的广义胚/胚乳、细胞增殖分化、营养转运及分生组织、分枝起始、确定性、激素机制，在评价前固定。仅编码8条查询，沿用EmbeddingGemma-300m原查询方式，既有44303基因和71767文献向量未重建。多机制分数为四条查询余弦的等权均值。','生物学机制来源：[玉米胚乳分化原始研究](https://doi.org/10.1038/s41467-023-44369-7)；[玉米雄穗分枝转录与代谢原始研究](https://doi.org/10.1186/s12870-025-06607-6)。仅使用广义过程，不将论文基因名或留出阳性描述放入查询。既有文献FAISS各查询Top100另存literature/，不转化为功能验证，也不额外加分。','BM25使用与原卡片向量对应的原始卡片文本，k1=1.2、b=.75、固定词表，查询词频取二值；没有生成新的全库Embedding。混合检索为Embedding与BM25的固定等权RRF。Hybrid_GO再将混合检索与M1U GO-Function等权RRF。缺失/零GO或BM25贡献为0并保留标志，不填造表达值。','GO-Function只恢复旧A2中已存在的排名成分：A2=.5/(60+rA0)+.5*rr(G)，故rr(G)=2*A2-1/(60+rA0)。恢复半整数并列名次后核对A2重建误差，不重跑已完成GO画像。恢复值是GO排名贡献，不伪称原始Resnik相似度或富集P值。','网络融合比较固定RRF=.5/(60+rRAG)+.5/(60+rNET)与MAX=max(.5/(60+rRAG),.5/(60+rNET))。两者都使用同一候选集合中的平均并列排名，不比较不同原始分数，也不根据当前结果优化权重。','## 所有方法结果（均值，Recall单位%）','|性状|方法|R20|R50|R100|R500|R1000|Top50不同阳性|','|--|--|--:|--:|--:|--:|--:|--:|']
for r in summary:report.append('|'+r['trait']+'|'+r['method']+'|'+'|'.join(f'{100*float(r[k+"_mean"]):.3f}' for k in ['R20','R50','R100','R500','R1000'])+'|'+r['Top50_unique_unambiguous']+'|')
report+=['完整均值±SD、百分比Recall、AP、MRR、随机富集倍数见results/method_comparison.csv；逐轮相关差值见paired_changes*。MRR_legacy_mean_positive沿用历史逐阳性倒数排名均值，同时另报标准first-relevant MRR，二者不混用。','## 核心配对比较']
focus=[('M1U_PPR','M1U_INM'),('M1U_DCPPR','M1U_PPR'),('Mechanism_Embedding','A0'),('Hybrid_Retrieval','Mechanism_Embedding'),('Hybrid_GO','M1U_A2'),('M1U_A2__M1U_INM__MAX','M1U_A2__M1U_INM__RRF'),('Hybrid_GO__M1U_PPR__MAX','Hybrid_GO__M1U_PPR__RRF')]
for t in ['kernel','TBN']:
 report.append('### '+t)
 for a,n in focus:
  for metric in ['R50','R100','R500']:
   r=next(x for x in paired if x['trait']==t and x['method']==a and x['control']==n and x['metric']==metric);report.append(f'{a} 相对 {n}，{metric}：{100*float(r["mean_delta"]):+.3f}个百分点，胜/平/负={r["wins"]}/{r["ties"]}/{r["losses"]}。')
 report.append('网络度数偏倚（分数与度数Spearman，按100轮均值）：')
 for method in ['M1U_INM','M1U_PPR','M1U_DCPPR','Degree']:
  r=next(r for r in bias if r['trait']==t and r['method']==method);report.append(f'{method}: ρ={float(r["score_log_degree_rank_Spearman_mean"]):.3f}；Top50期望平均度数={float(r["expected_Top50_mean_degree_mean"]):.1f}，共同背景平均={float(r["background_mean_degree_mean"]):.1f}。')
report+=['## 是否减少单路强证据稀释','单路头部定义为任一单路确定进入Top50，按相同测试基因逐轮对照。下表计数为相关的测试出现次数，不是独立生物学重复。','|性状|RAG|网络|单路强测试出现|RRF期望命中|MAX期望命中|MAX挽救出现/不同基因|MAX失去出现/不同基因|','|--|--|--|--:|--:|--:|--:|--:|']
for r in dilution:report.append(f'|{r["trait"]}|{r["RAG_route"]}|{r["network_route"]}|{r["strong_single_route_test_appearances"]}|{r["RRF_expected_Top50_hits"]:.3f}|{r["MAX_expected_Top50_hits"]:.3f}|{r["MAX_rescued_appearances"]}/{r["MAX_rescued_distinct_genes"]}|{r["MAX_lost_appearances"]}/{r["MAX_lost_distinct_genes"]}|')
report+=['MAX保护的是最强一路的相对排名，会弱化“两路共同高分”的奖励；若挽救同时伴随失去，不能只选挽救案例宣称融合普遍改善。各单路仍独立保留。','## 候选、标签及泄漏边界','每轮候选严格复用execution_20261127_v1的candidate_common_indices，训练种子和新增功能参考共同排除，所有严格映射测试均保留。原始17/11与实际映射后的分母、未映射ID逐轮列出，不静默按44303全基因结果替代共同空间。','GO、卡片和文献标题使用当前注释，可能已包含留出阳性的目标答案；多机制查询没有使用测试基因特定知识来构建，但静态语料本身仍存在知识泄漏。未发现直接目标GO组不等于无泄漏。直接目标GO、无BP和无直接种子连边分层见GO_and_connection_strata.csv；无样本组为NA，不能解释为0。','本轮没有新的独立验证集，100轮共享同批阳性。配对差值仅描述开发性变化，不对100轮作独立生物实验显著性推断；没有按当前结果继续调查询、证据等级权重或融合权重。','## 全种子探索排名']
for r in counts:report.append(f'{r["trait"]}: {r["candidates"]}个共同非参考候选，排除{r["excluded_known_reference"]}个映射后全种子，保存{r["methods"]}种完整排名；静态检索另保留44303基因。完整表使用平均并列名次，字典序仅用于展示。')
report+=['## 执行与校验','首次评价的偏倚诊断在布尔列表批量索引时报TypeError，未改变任何评分。仅将该布尔列表等值转换为数组修复一次；首轮已保存评分缓存复用，原失败日志和重试日志保留。无依赖安装、无历史文件修改。','独立校验通过：5000条指标、45000项Recall及随机富集校验、AP及两种MRR、200份全候选评分、历史基线逐值一致及全部输入哈希保持。独立校验不等同独立生物验证。']
(O/'ranking_optimization_report_zh.md').write_text('\n\n'.join(report),encoding='utf-8')
(O/'README_结果文件说明.md').write_text('主报告ranking_optimization_report_zh.md。results/method_comparison.csv为两性状25种方法的全部指标；paired_changes*为逐轮配对变化，positive_per_round.csv为逐阳性真实并列名次，positive_rank_changes.csv为相对原M1U融合的变化，network_bias*为网络偏倚，single_route_dilution_diagnosis.csv解释MAX挽救/损失。cache/*all_method_scores.npz保存逐轮完整候选分数，ID索引按GO_A2_INM_fusion_validation_v1/audit/strict_common_identity.csv的v5升序。rankings/*_full_seed/*.csv.gz为25种全种子完整候选排名，严禁反算同批阳性Recall；static_retrieval_all44303.csv为全基因检索。figures/为Recall-K与百分比曲线，默认不替换任何线上模型。\n',encoding='utf-8')
for name in ['ranking_opt_prepare.log','ranking_opt_network.log','ranking_opt_evaluate.log','ranking_opt_evaluate_retry1.log']:
 p=Path(__file__).parent/name
 if p.exists():shutil.copyfile(p,O/'logs'/name)
shutil.copyfile(__file__,O/'code/ranking_opt_audit_delivery.py');js(O/'task_status.json',dict(status='COMPLETE_AUDITED',traits=['kernel','TBN'],methods_per_trait=25,rounds_per_trait=100,historical_scores_reused=True,independent_numeric_validation='PASS',independent_biological_validation=False,weight_query_tuning=False))
js(O/'audit/delivery_manifest.json',[dict(path=str(p.relative_to(O)),bytes=p.stat().st_size,sha256=sha(p)) for p in O.rglob('*') if p.is_file() and p.name!='delivery_manifest.json']);print('DELIVERY_COMPLETE',json.dumps(validation,ensure_ascii=False),flush=True)
