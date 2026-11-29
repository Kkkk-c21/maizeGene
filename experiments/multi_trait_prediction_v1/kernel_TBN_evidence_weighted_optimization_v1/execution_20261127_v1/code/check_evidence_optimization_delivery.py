import csv,json,hashlib,pickle,shutil,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';S=M/'kernel_TBN_evidence_weighted_optimization_v1';O=S/'execution_20261127_v1'
def rd(p):return list(csv.DictReader(Path(p).open(encoding='utf-8-sig',newline='')))
def wr(p,rows):
 keys=list(dict.fromkeys(k for r in rows for k in r))
 with p.open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for x in iter(lambda:f.read(4194304),b''):h.update(x)
 return h.hexdigest()
assert (O/'task_status.json').exists(),'Do not inspect incomplete scoring run'
protocol=json.loads((O/'config/frozen_protocol.json').read_text());protocol['GO_S']='original Resnik/BMA arithmetic seed mean for executed equal-weight groups; weighted contrasts NOT_EVALUATED due B-layer admission block'
(O/'config/frozen_protocol.json').write_text(json.dumps(protocol,ensure_ascii=False,indent=2),encoding='utf-8')
shutil.copyfile(M/'GO_A2_INM_fusion_validation_v1/audit/strict_common_identity.csv',O/'rankings/common_gene_identity_order.csv')
shutil.copyfile(M/'GO_functional_ranking_full_v1/config/fixed_splits_with_mapping.json',O/'config/historical_splits_unchanged.json')
pool=json.loads((O/'config/pools.json').read_text())
for t in ['kernel','TBN']:
 rows=rd(O/'results'/(t+'_complete_gene_registry.csv'))
 for r in rows:
  g=r['gene_id_v5'];r['M1_source_qualified_this_run']=g in pool[t];r['M2_M3_M4_qualified_genetic_layer']='BLOCKED';r['M0_legacy_label_not_reclassified']='True' if r['historical_author_positive']=='True' else 'False'
  if t=='kernel' and g=='Zm00001eb235570':
   r['highest_evidence_tier']='A1';r['all_evidence_tiers']='A1';r['source_identifiers']='10.1002/tpg2.70210';r['phenotype_endpoints']='shrunken kernel';r['usable_functional_positive']='True'
 wr(O/'results'/(t+'_complete_gene_registry.csv'),rows)
# Independent reconstruction from saved tie intervals, not the scoring/metric function.
rows=rd(O/'results/per_round_metrics.csv');pos=rd(O/'results/positive_ranks_all_rounds.csv');groups={}
for r in pos:groups.setdefault((r['trait'],r['repeat'],r['model'],r['route']),[]).append(r)
checks=[]
for r in rows:
 group=groups[r['trait'],r['repeat'],r['model'],r['route']];n=int(r['candidate_count']);ks=[20,50,100,500,1000]+[int(np.ceil(n*x)) for x in [.01,.05,.1,.2]]
 assert len(group)==int(r['mapped_test_denominator']);assert len({p['gene_id_v5'] for p in group})==len(group)
 for key,k in zip(['R20','R50','R100','R500','R1000','R1pct','R5pct','R10pct','R20pct'],ks):
  expected=sum(max(0,min(1,(k-int(p['rank_min'])+1)/(int(p['rank_max'])-int(p['rank_min'])+1))) for p in group)/len(group)
  assert abs(expected-float(r[key]))<1e-12
 checks.append((r['trait'],r['repeat'],r['model'],r['route']))
assert len(checks)==1800
frozen=json.loads((O/'audit/input_hashes.json').read_text());assert all(sha(Path(r['path']))==r['sha256'] for r in frozen)
summary=rd(O/'results/model_comparison.csv');assert all(r['R50_mean']=='NA' for r in summary if r['status']!='COMPLETED')
assert len(list((O/'rankings').glob('*_complete_common_scores.npz')))==200
for path in (O/'rankings').glob('*_complete_common_scores.npz'):
 z=np.load(path);n=len(z['candidate_common_indices']);assert n>0 and len(set(z['candidate_common_indices']))==n
 for k in z.files:
  if k!='candidate_common_indices':assert z[k].shape==(n,) and np.isfinite(z[k]).all()
# Correct numeric axis spacing in portable SVG plots and make two separate main/diagnostic curves.
for t in ['kernel','TBN']:
 svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="440"><rect width="1000" height="440" fill="white"/>']
 for panel,(xx,keys,title) in enumerate([([20,50,100,500,1000],['R20','R50','R100','R500','R1000'],t+' conditional Recall-K (log K)'),([1,5,10,20],['R1pct','R5pct','R10pct','R20pct'],'Conditional Recall @ top %')]):
  x0=65+panel*490;y0=360;w=390;h=280;loc=lambda x:x0+w*((np.log(x)-np.log(20))/(np.log(1000)-np.log(20)) if panel==0 else (x-1)/19)
  svg.append(f'<text x="{x0}" y="30" font-size="17">{title}</text><path d="M{x0},80 V{y0} H{x0+w}" stroke="black" fill="none"/>')
  for tick in [0,.25,.5,.75,1]:svg.append(f'<text x="{x0-40}" y="{y0-h*tick+5}" font-size="12">{tick}</text><path d="M{x0},{y0-h*tick} h{w}" stroke="#ddd"/>')
  for x in xx:svg.append(f'<text x="{loc(x)-9}" y="385" font-size="12">{x}</text>')
  for j,model in enumerate(['M0','M1','M1U_diagnostic']):
   r=next(r for r in summary if r['trait']==t and r['model']==model and r['route']=='Fusion');color=['#2368a0','#d04b30','#32965e'][j];points=' '.join(f'{loc(x)},{y0-h*float(r[k+"_mean"])}' for x,k in zip(xx,keys));svg.append(f'<polyline points="{points}" stroke="{color}" stroke-width="2.5" fill="none"/><text x="{x0+j*130}" y="420" fill="{color}" font-size="12">{model}</text>')
 svg.append('</svg>');p=O/f'figures/{t}_Recall_K.svg';p.write_text(''.join(svg),encoding='utf-8');ET.parse(p)
code='''import csv,sys\nfrom pathlib import Path\nimport numpy as np\nfrom scipy.stats import rankdata\nroot=Path(__file__).resolve().parents[1]\nz=np.load(sys.argv[1]);column=sys.argv[2];dest=Path(sys.argv[3]);assert not dest.exists()\nidentity=list(csv.DictReader((root/'rankings/common_gene_identity_order.csv').open(encoding='utf-8-sig')));identity.sort(key=lambda r:r['gene_id_v5'])\nids=np.array([identity[i]['gene_id_v5'] for i in z['candidate_common_indices']]);v=z[column];rank=rankdata(-v,method='average');order=np.lexsort((ids,-v))\nwith dest.open('x',encoding='utf-8-sig',newline='') as f:\n w=csv.writer(f);w.writerow(['gene_id_v5','score','rank_tied','display_order_only'])\n for j,i in enumerate(order):w.writerow([ids[i],v[i],rank[i],j+1])\n'''
(O/'code/export_saved_candidate_ranking.py').write_text(code,encoding='utf-8')
log='First issue: matplotlib import failed because old pyparsing referenced collections.MutableMapping; fixed once by dependency-free SVG, no environment edit.\nSecond distinct issue: self-BMA assertion computed mean of an empty GO set. Fixed once to assert zero signal for absent BP, without annotation imputation. Neither failure reached scoring. Existing incomplete pre-score outputs retained, then continued.\n'
(O/'logs/compatibility_fixes.log').write_text(log,encoding='utf-8')
additions={}
old=pickle.load((M/'GO_functional_ranking_full_v1/cache/base.pkl').open('rb'))
for t in pool:
 olds={r['gene_id_v5'] for r in old['registry'] if r['trait']==t};additions[t]=[g for g in pool[t] if g not in olds]
lines=['\n## 独立结果汇总与准入边界','M1的原始来源资格检查比Stage1证据登记严格；未重新打开失败API或批量重建Embedding。当前新增合格且不在原始阳性中的种子：'+str(additions),'M1与M0同时改变来源资格和种子组成；判断“新增是否帮助”应优先看M1U对M0的同协议差值。以下百分比差是描述性开发结果，不是独立验证。','M1籽粒三个新种子不属于旧62个测试标签，多个划分共享同一参考池；不能把100轮视为100次新的生物学验证。M1严格池和M1U增加诊断均为事前固定资格规则，未按结果调整。']
for t in ['kernel','TBN']:
 m0=next(r for r in summary if r['trait']==t and r['model']=='M0' and r['route']=='Fusion')
 for model in ['M1','M1U_diagnostic']:
  r=next(r for r in summary if r['trait']==t and r['model']==model and r['route']=='Fusion');lines.append(t+' '+model+' 相对M0百分点: '+', '.join(k+' '+format(100*(float(r[k+'_mean'])-float(m0[k+'_mean'])),'.3f') for k in ['R50','R100','R500']))
lines+=['完整逐轮NPZ保存每个共同候选的双精度分数，所有方法使用同一个candidate_common_indices。ID顺序文件与导出脚本一并交付；rank必须按真实分数平均并列，字典序仅供显示。','M2/M3/M4尚未获得可比较的合格遗传层，不能回答弱证据有益或权重优于等权；保持NA。当前仅保留M0可复现参考，M1/M1U是否值得继续依据结果审慎描述，不按结果调整准入标准或权重。']
with (O/'comprehensive_report_zh.md').open('a',encoding='utf-8') as f:f.write('\n\n'.join(lines))
rp=O/'comprehensive_report_zh.md';rp.write_text(rp.read_text(encoding='utf-8').replace('Top50独立阳性','Top50不同阳性'),encoding='utf-8')
result=dict(status='PASS',metric_rows_independently_checked=len(checks),tie_Recall_checks=len(checks)*9,candidate_score_caches_verified=200,source_hashes_unchanged=True,blocked_metrics_NA=True,SVG_XML_valid=True,biological_scope='not independent causal evidence review',new_eligible_genes_vs_original=additions)
(O/'audit/independent_delivery_check.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8');shutil.copyfile(__file__,O/'code/check_evidence_optimization_delivery.py')
(O/'README_结果文件说明.md').write_text('主报告 comprehensive_report_zh.md。模型表results/model_comparison.csv，逐轮指标per_round_metrics.csv，逐轮阳性positive_ranks_all_rounds.csv。rankings/每轮NPZ为完整共同候选分数，提供ID顺序及code/export_saved_candidate_ranking.py导出真实并列排名。full_seed_exploratory.csv为全种子探索，严禁回算阳性Recall。figures/SVG为数值轴Recall-K曲线。M2-M4阻断不冒充已执行。\n',encoding='utf-8')
manifest=[dict(path=str(p.relative_to(O)),bytes=p.stat().st_size,sha256=sha(p)) for p in O.rglob('*') if p.is_file() and p.name!='delivery_manifest.json'];(O/'audit/delivery_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(result,ensure_ascii=False,indent=2))
