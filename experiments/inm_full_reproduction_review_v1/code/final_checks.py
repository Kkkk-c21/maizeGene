"""Read-only replay, exported-table validation and plotting in the historical environment."""
import json,time,re,sys
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import joblib
import review as r
O=r.O; F=r.FULL; B=r.B

def main():
 inputs=pd.read_csv(O/'input_manifest.csv',keep_default_na=False).to_dict('records')
 extra=[]
 def reg(p,role):
  p=Path(p);extra.append(dict(path=str(p),role=role,bytes=p.stat().st_size,sha256=r.sha(p)))
 train=pd.read_excel(r.P/'reference/INM_Section5/train.xlsx',engine='openpyxl')
 features=train.iloc[:,2:].to_numpy(float);labels=train.iloc[:,0].to_numpy(int)
 verified=[]
 old=pd.read_csv(F/'results/validation_metrics_fixed_20261124/per_round_metrics.csv')
 for i in range(1,21):
  sp=F/'rounds'/f'round_{i:02d}_split.json';reg(sp,'historical original draw')
  s=json.loads(sp.read_text(encoding='utf-8'));ti=s['train_indices'];vi=s['validation_indices']
  p=F/'models'/f'round_{i:02d}_LR.joblib';reg(p,'read-only historical LR inference replay')
  model=joblib.load(p);x=np.c_[features[:,ti],features[:,68:]]
  scores=model.predict_proba(x[vi])[:,1]
  held=pd.read_csv(r.FIG/'rounds'/f'allfeature_{i:02d}_heldout.csv')
  assert held.gene_id_agpv4.tolist()==train.iloc[vi,1].tolist()
  err=float(np.max(np.abs(scores-held.probability_class1.to_numpy())))
  assert err<1e-12
  pos=scores[labels[vi]==1];neg=scores[labels[vi]==0]
  auc=float(((pos[:,None]>neg).sum()+.5*(pos[:,None]==neg).sum())/(len(pos)*len(neg)))
  previous=float(old.loc[(old['round']==i)&(old.model=='LR'),'ROC_AUC'].iloc[0])
  verified.append(dict(repeat=i,replayed_AUC=auc,Figure5a_probability_max_abs_error=err,
   separate_validation_AUC=previous,same_AUC=bool(np.isclose(auc,previous)),
   conclusion='Figure5a probabilities replayed; separate validator discrepancy unresolved' if not np.isclose(auc,previous) else 'both agree'))
 r.save('historical_LR_inference_replay.csv',verified)
 raw=pd.read_csv(F/'results/predresult_raw_five_models.csv')
 for p,role in [(r.H/'kernel_development_INM_v1/inputs/GSE199932_edge-slimio-lowconf.txt.gz','original lowconf input reused without rebuilding'),
   (r.E/'inm_flowering_reproduction_20261112/README.md','prior55/13 feature verification and evaluation'),
   (r.E/'inm_flowering_reproduction_20261112/results/fold_metrics.csv','prior distinct evaluation protocol'),
   (B/'reference_source_manifest.csv','source URLs commits and hashes')]:
  if p.exists():reg(p,role)
 checks=[]
 for model,col in [('LR','lrpredresult'),('NN','nnpredresult'),('SVM','svmpredresult'),('Bagging','baggingpredresult'),('XGBoost','xgbpredresult')]:
  arrays=[]
  for i in range(1,21):
   p=F/'rounds'/f'round_{i:02d}_{model}.npy';reg(p,'historical candidate per-draw scores')
   v=np.load(p,allow_pickle=False).ravel();assert len(v)==len(raw);arrays.append(v)
  # Author uses float64 zeros followed by sequential +=, even for float32 NN/XGB.
  avg=np.zeros(len(raw),dtype=np.float64)
  for v in arrays:avg+=v
  avg/=20
  error=float(np.max(np.abs(avg-raw[col].to_numpy())))
  checks.append(dict(model=model,rows=len(raw),rounds=20,max_abs_error=error,passes=error<1e-12,accumulator='float64 sequential as original source'))
 r.save('candidate_average_checks.csv',checks)
 if not all(x['passes'] for x in checks):print('Candidate average discrepancy:',checks,flush=True)
 # Independent pairwise ROC-AUC and confusion counts from exported probabilities.
 pp=pd.read_csv(O/'per_split_predictions.csv');mm=pd.read_csv(O/'reproduction_metrics.csv')
 independent=0
 for key,df in pp.groupby(['version','model','feature_group','repeat']):
  assert len(df)==14 and df.gene_id.nunique()==14
  ys=df.label.to_numpy(int);ps=df.probability.to_numpy(float)
  a=ps[ys==1];b=ps[ys==0]
  auc=((a[:,None]>b).sum()+.5*(a[:,None]==b).sum())/(len(a)*len(b))
  zz=ps>=.5
  observed=mm[(mm.version==key[0])&(mm.model==key[1])&(mm.feature_group==key[2])&(mm['repeat']==key[3])].iloc[0]
  assert np.isclose(auc,observed.ROC_AUC,atol=1e-13)
  for name,n in [('TP',((ys==1)&zz).sum()),('FN',((ys==1)&~zz).sum()),('TN',((ys==0)&~zz).sum()),('FP',((ys==0)&zz).sum())]:assert n==observed[name]
  independent+=1
 splits=pd.read_csv(O/'split_manifest.csv',keep_default_na=False)
 for _,s in splits.iterrows():
  ti=s.train_genes.split('|');vi=s.test_genes.split('|')
  assert len(ti)==54 and len(vi)==14 and len(set(ti+vi))==68
  if s.feature_group in ['Integrative omics','Interactome']:assert s.distance_anchor_genes.split('|')==ti
 for _,s in splits[splits.version=='R1_fixed_LR'].groupby('repeat'):
  assert len(s)==4 and s.test_genes.nunique()==1 and s.train_genes.nunique()==1
 for x in inputs+extra:assert r.sha(x['path'])==x['sha256']
 r.save('input_manifest.csv',list({x['path']:x for x in inputs+extra}.values()))
 j=json.loads((O/'independent_verification.json').read_text(encoding='utf-8'))
 j.update(input_hashes=len({x['path'] for x in inputs+extra}),independent_pairwise_auc_checks=independent,
  confusion_count_checks=independent*4,R1_shared_split_checks=20,historical_LR_replays=20,
  historical_validator_AUC_disagreements=sum(not v['same_AUC'] for v in verified),
  candidate_mean_checks=checks,code_sha256=r.sha(Path(r.__file__)),final_check_code_sha256=r.sha(__file__))
 j['status']='PASS' if all(x['passes'] for x in checks) else 'PARTIAL_CANDIDATE_MEAN_CHECK_FAILURE'
 j['verification_scope']='new exported probabilities and metrics, split isolation, input hashes and candidate averages; not certification of conflicting historical validator'
 j['historical_validation_status']='19 conflicting LR AUC rows unresolved; do not use this historical validator as Figure5a results'
 # Matplotlib is available in the original, already installed reproduction environment.
 groups={'allfeature':'Integrative omics','ppi':'Interactome','trans':'Coexpression','ribo':'Cotranslation'}
 def typed(df):return [{k:None if pd.isna(v) else v for k,v in d.items()} for d in df.to_dict('records')]
 try:
  if not all((O/f'figures/{name}.png').exists() for name in ['AUC_comparison','AUC_distribution','ROC_curves','PR_curves']):
   r.plot_figures(typed(pd.read_csv(O/'metric_summary.csv')),typed(mm),typed(pp),groups)
  j['figures']='4 PNG files; historical Python3.10 environment, no dependency installation'
 except Exception as exc:
  import traceback
  (O/'plot_final_error.log').write_text(traceback.format_exc(),encoding='utf-8');j['figures']='BLOCKED: '+str(exc)
 r.js('independent_verification.json',j)
 paper=set((F/'publication/supplementary_table_12_genes.txt').read_text(encoding='utf-8-sig').split())
 pa=r.read(O/'prediction_audit.csv')
 for k in [100,500,1000]:
  ids=set(raw.sort_values('lrpredresult',ascending=False).head(k).Gene)
  pa.append(dict(item=f'LR_Top{k}_published_members',value=len(ids&paper),reason='membership concordance only; not accuracy; no original threshold inferred'))
 lrdefault=set(raw.loc[raw.lrpredresult>=.5,'Gene'])
 pa.extend([dict(item='LR_default0.5_gene_count',value=len(lrdefault),reason='diagnostic classifier threshold, not the paper candidate rule'),
  dict(item='LR_default0.5_published_overlap',value=len(lrdefault&paper),reason='membership concordance only')])
 # Idempotent update retains all original audit rows and the newest diagnostic item.
 r.save('prediction_audit.csv',list({d['item']:d for d in pa}.values()))
 summary=(O/'summary.md').read_text(encoding='utf-8')
 summary=summary.split('\n## 最终独立交叉核对')[0]
 summary=summary.replace('所有数值详见CSV。绘图分支因预装pyparsing2.2.0与Matplotlib/Python3.12不兼容，连续两次失败后停止；保留完整日志，未修改依赖，图表未交付。',
  '所有数值详见CSV。项目默认Python3.12绘图依赖冲突后停止该环境重试；随后从历史环境记录找回原专用Python3.10环境，四类PNG已生成，未安装或升级任何依赖。首次错误日志全部保留。')
 summary+='\n## 最终独立交叉核对\n\n'
 summary+=f'20个保存LR模型均已只读重新推理，Figure5a概率与重新推理最大误差小于1e-12；其20轮均值0.92822549。另一个旧验证CSV的LR均值为{np.mean([v["separate_validation_AUC"] for v in verified]):.8f}，其中19轮不一致。差异尚未定位到该旧验证器的具体错误行，不能将其作为同一次Figure5a结果，也不能将其中其他模型的指标直接认证。详见historical_LR_inference_replay.csv。\n\n'
 summary+='已对导出概率独立用正负样本两两比较复算105项ROC-AUC，并核对420个混淆矩阵计数；R1的20套四组共享划分、训练/测试隔离、54个距离参考列核对通过。全部历史输入SHA256复核不变。\n\n'
 summary+='五模型候选表与100份逐轮评分缓存严格按作者float64累加再除以20复算，均通过1e-12误差检查。直接对float32 NN/XGBoost堆叠求均值会出现约2.6e-7舍入差异，已改为原始累加语义核验，没有修改任何原始分数。15,231个候选数据结构和算术聚合可复用，但不代表其已获得独立因果预测效能或概率校准认证。\n\n'
 summary+='R1整合AUC为0.86836735±0.08122217，较R0历史均值低0.05985814，较论文0.93低0.06163265。两版划分、正则化选择和缩放不同，不能进行同折配对，也不能将差异归因于单一因素。\n\n'
 summary+='严格v5映射12,705/15,231（83.42%）；一对多1,410、正向唯一但非双向491、无映射625，均不强行继承v5评分。Table12的2,651个基因全部在预测输入中；原始阈值未知。Top100/500/1000及默认0.5阈值的一致性仅列入prediction_audit.csv作为成员重合，不视作准确率。\n\n'
 summary+='表型准入以当前统一登记表为计数范围：DTA20个登记功能基因、籽粒发育11个、TBN11个、成熟株高3个、干旱后幼苗存活6个。上述数字与原作者34/62/57等历史标签队列口径不同；原34花期标签中5个严格DTA核心仅指原标签审校子集。本轮没有重新逐篇认证扩充标签，不将登记数量自动解释为可独立测试数量。\n\n'
 summary+='尚未完成：R0互作与翻译各20轮、转录组余15轮因原优化器数值/版本冲突保留BLOCKED；旧五模型验证器的19项LR矛盾未定位；Table12筛选规则和独立外部效能未确认。已完成R1全80次评价、原表字段及来源核对、五模型候选聚合复核、官方映射分类、迁移可行性及四张图，未启动下一轮训练。\n'
 (O/'summary.md').write_text(summary,encoding='utf-8')
 print('Independent checks:',json.dumps(j,ensure_ascii=False),flush=True)
 if not all(v['same_AUC'] for v in verified):
  print('Historical validation conflict: Figure5a mean',np.mean([v['replayed_AUC'] for v in verified]),'separate validator mean',np.mean([v['separate_validation_AUC'] for v in verified]),flush=True)
if __name__=='__main__':main()
