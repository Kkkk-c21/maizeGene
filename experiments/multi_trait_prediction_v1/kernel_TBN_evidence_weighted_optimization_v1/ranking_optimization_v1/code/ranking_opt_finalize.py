import csv,json,hashlib,shutil,difflib,sys
from pathlib import Path
import numpy as np,pandas as pd,scipy
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'kernel_TBN_evidence_weighted_optimization_v1/ranking_optimization_v1';K=M/'kernel_development_INM_v1/candidate_ranking_20261125_v1'
def rd(p):return list(csv.DictReader(Path(p).open(encoding='utf-8-sig',newline='')))
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def js(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
v=json.loads((O/'audit/independent_validation.json').read_text());assert v['status']=='PASS'
historical={r['relative_path']:r['sha256'] for r in rd(K/'file_manifest.csv')};node=K/'cache/node_order.txt';assert sha(node)==historical['cache/node_order.txt'];js(O/'audit/network_node_order_integrity.json',dict(status='PASS',node_order=str(node),sha256=sha(node),historical_manifest=str(K/'file_manifest.csv'),matches_preexisting_historical_manifest=True))
identity=rd(M/'GO_A2_INM_fusion_validation_v1/audit/strict_common_identity.csv');identity.sort(key=lambda r:r['gene_id_v5'])
with (O/'cache/common_gene_identity_order.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['common_index']+list(identity[0]));w.writeheader();w.writerows(dict(common_index=i,**r) for i,r in enumerate(identity))
rows=rd(O/'results/method_comparison.csv');paired=rd(O/'results/paired_changes_summary.csv');freq=rd(O/'results/distinct_positive_hit_frequencies.csv')
get=lambda t,m:next(r for r in rows if r['trait']==t and r['method']==m)
lines=['\n## 五项核心结论及方法保留建议','以下建议仅为后续开发与案例审查保留方法，不按本轮结果重新调整参数或宣称独立预测提升。','### 1. PPR是否优于原网络方法？']
for t in ['kernel','TBN']:
 a=get(t,'M1U_INM');pp=get(t,'M1U_PPR');dc=get(t,'M1U_DCPPR');lines.append(f'{t}：原N/SD、PPR、度数校正PPR的R50分别为{100*float(a["R50_mean"]):.3f}%、{100*float(pp["R50_mean"]):.3f}%、{100*float(dc["R50_mean"]):.3f}%；R500分别为{100*float(a["R500_mean"]):.3f}%、{100*float(pp["R500_mean"]):.3f}%、{100*float(dc["R500_mean"]):.3f}%。普通PPR没有稳定超越原方法，TBN度数校正的收益限于较宽K，不能据此声称Top50改善。')
lines+=['PPR与度数的Spearman约0.95；除以度数占比后约-0.22，头部从高度节点偏好转为低度节点偏好。减少正向度数相关不等于提高生物学正确性，未再更改校正指数。','### 2. 多机制与混合检索是否改善头部？']
for t in ['kernel','TBN']:
 a=get(t,'A0');em=get(t,'Mechanism_Embedding');hy=get(t,'Hybrid_Retrieval');a2=get(t,'M1U_A2');go=get(t,'Hybrid_GO');lines.append(f'{t}：A0、多机制Embedding、混合检索的R50分别为{100*float(a["R50_mean"]):.3f}%、{100*float(em["R50_mean"]):.3f}%、{100*float(hy["R50_mean"]):.3f}%；混合相对本轮多机制单Embedding为{100*(float(hy["R50_mean"])-float(em["R50_mean"])):+.3f}个百分点。原A2为{100*float(a2["R50_mean"]):.3f}%，Hybrid_GO为{100*float(go["R50_mean"]):.3f}%。')
lines+=['籽粒多机制查询改善相对A0的头部，混合检索进一步提高；但TBN多机制Embedding低于原A0，混合仅回到原A0水平，仍低于原A2。不能把所有性状或所有K概括为共同改善。','### 3. GO加入与目标答案的关系']
for t in ['kernel','TBN']:
 for method in ['M1U_A2','Mechanism_Embedding','Hybrid_Retrieval','Hybrid_GO']:
  sub=[r for r in freq if r['trait']==t and r['method']==method and int(r['Top50_unambiguous_rounds'])>0];direct=sum(r['direct_target_GO']=='True' for r in sub);nondirect=sum(r['direct_target_GO']=='False' for r in sub);lines.append(f'{t} {method} Top50不同阳性：直接目标GO组{direct}个，未发现直接目标GO组{nondirect}个。')
lines+=['籽粒多机制Embedding的4个Top50不同阳性均属于未发现直接目标GO组，说明其变化不只来自当前直接目标GO标记；但卡片可能已有基因功能结论或PMID标题，不能据此排除答案泄漏。Hybrid_GO又增加直接目标GO基因比重，较宽K收益与GO条件知识有关。TBN当前直接目标GO标记组没有评价样本，相关组指标为NA，不可宣称无GO泄漏。','### 4. MAX是否减少稀释？','在原A2+N/SD组合中，MAX相对RRF：籽粒挽救1个测试出现、失去5个；TBN挽救2个、失去3个（仅计任一单路确定Top50的测试出现）。有个案挽救，但平均R50未提高，其他预定组合也没有普遍优势。MAX作为机制诊断保留，不整体取代RRF。','### 5. 两性状分别保留什么？','籽粒：网络继续保留原INM-N参考；头部检索保留本轮Hybrid_Retrieval，较宽候选探索保留Hybrid_GO；原A2和固定RRF作为历史对照继续保留。新融合常增加Top500找回却降低Top50，不能只按较宽K宣布整体更优。','TBN：原A2继续作为头部检索参考，原SD继续保留网络对照；Hybrid_GO与度数校正PPR保留为较宽K的开发性补充。普通PPR、多机制Embedding和MAX未给出整体替换依据。未从这些相关重复划分中选取所谓最优融合权重。','### 文件与规模补充','cache/common_gene_identity_order.csv为逐轮NPZ公共索引的独立交付副本。籽粒全种子探索排除63个映射参考，余25226个候选；TBN排除61个映射参考，余25228个候选。本轮使用M1U，未加入上轮4个B3，因此TBN与该弱证据实验的最终候选数不同，不能混用评价协议。']
with (O/'ranking_optimization_report_zh.md').open('a',encoding='utf-8') as f:f.write('\n\n'.join(lines))
source=Path(__file__).parent/'ranking_opt_evaluate.py';after=source.read_text(encoding='utf-8');before=after.replace("b['targetflags']={t:np.asarray(v,dtype=bool) for t,v in b['targetflags'].items()};",'');(O/'code/compatibility_fix.diff').write_text(''.join(difflib.unified_diff(before.splitlines(True),after.splitlines(True),fromfile='new_experiment_evaluator_before_type_fix.py',tofile='new_experiment_evaluator_after_type_fix.py')),encoding='utf-8')
js(O/'config/runtime_environment.json',dict(python=sys.version,executable=sys.executable,numpy=np.__version__,scipy=scipy.__version__,pandas=pd.__version__,CPU_threads=4,dependencies_installed_or_upgraded=False,code_version='ranking_optimization_v1_fixed_protocol_20261127'))
readme=O/'README_结果文件说明.md';readme.write_text(readme.read_text(encoding='utf-8')+'\n逐轮NPZ索引的交付副本为cache/common_gene_identity_order.csv；全部排名使用真实平均并列，TopK_display仅为固定数量展示。代码版本及依赖见config/runtime_environment.json，唯一类型修复见code/compatibility_fix.diff。\n',encoding='utf-8')
shutil.copyfile(__file__,O/'code/ranking_opt_finalize.py')
manifest=[dict(path=str(p.relative_to(O)),bytes=p.stat().st_size,sha256=sha(p)) for p in O.rglob('*') if p.is_file() and p.name!='delivery_manifest.json'];js(O/'audit/delivery_manifest.json',manifest);assert all(sha(O/r['path'])==r['sha256'] for r in manifest)
print('FINAL_DELIVERY_HASH_CHECK_PASS',len(manifest));print('FULL_RANKINGS',25226,25228,'STATIC_GENES',44303,'METHODS',25)
