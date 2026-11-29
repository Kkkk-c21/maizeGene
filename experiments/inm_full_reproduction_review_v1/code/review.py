"""Audit historical Section5 artifacts and run only the fixed, strict LR baseline."""
import csv,json,re,sys,gzip,platform,warnings,time
from pathlib import Path
from hashlib import sha256
from collections import Counter
import numpy as np
import pandas as pd
# Reuse the previously downloaded pure-Python XLS reader, without installation.
sys.path.append(r'C:\Users\21186\Documents\Codex\2026-11-22\excel-github-https-github-com-hanlinqian\work\python_deps')
import sklearn
from sklearn.model_selection import StratifiedShuffleSplit
from sklearn.pipeline import make_pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score,average_precision_score,confusion_matrix,accuracy_score,precision_score,recall_score,f1_score,roc_curve,precision_recall_curve
PLOTS_AVAILABLE=False  # Two environment failures preserved; no dependency changes.
P=Path(r'D:\cyq\maizeGene');E=P/'experiments';H=E/'multi_trait_prediction_v1';B=H/'flowering_reproduction'
O=Path(__file__).resolve().parent.parent;FIG=B/'figure_reproduction_v1';FULL=B/'full_prediction_20261123'
SEED=20261129
def sha(p):
 h=sha256()
 with Path(p).open('rb') as f:
  for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
 return h.hexdigest()
def js(n,x):(O/n).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str,allow_nan=False),encoding='utf-8')
def save(n,rr):
 rr=list(rr);cols=list(dict.fromkeys(k for r in rr for k in r))
 with (O/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,cols);w.writeheader();w.writerows({k:'NA' if v is None else v for k,v in r.items()} for r in rr)
def read(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def metrics(y,p):
 z=(p>=.5).astype(int);tn,fp,fn,tp=confusion_matrix(y,z,labels=[0,1]).ravel()
 return dict(ROC_AUC=roc_auc_score(y,p) if len(set(y))==2 else None,Average_Precision=average_precision_score(y,p),
  F1=f1_score(y,z,zero_division=0),Precision=precision_score(y,z,zero_division=0),Recall=recall_score(y,z,zero_division=0),
  Accuracy=accuracy_score(y,z),Specificity=tn/(tn+fp) if tn+fp else None,TP=int(tp),FP=int(fp),TN=int(tn),FN=int(fn))
def main():
 start=time.perf_counter();inputs={};audit=[]
 def register(p,role):
  p=Path(p);exists=p.exists()
  if exists and p.is_file():inputs[str(p)]=dict(path=str(p),role=role,bytes=p.stat().st_size,sha256=sha(p))
  audit.append(dict(path=str(p),role=role,exists=exists,status='FOUND' if exists else 'NOT_FOUND'))
  return exists
 for p in [P/'reference/INM_Section5',E/'inm_flowering_reproduction_20261112',H/'kernel_development_INM_v1/reproduction_20261125_v1']:register(p,'requested historical directory')
 for name in ('INM_Section5_check.txt','INM_Section5_check.json','Trainning_results_for_sd_feature.py'):
  matches=list(P.rglob(name))
  for p in matches or [P/name]:register(p,'requested exact filename')
 for p in (B/'original_code').glob('*.py'):register(p,'author source snapshot')
 trainp=P/'reference/INM_Section5/train.xlsx';testp=P/'reference/INM_Section5/test.xls'
 for p in (trainp,testp,B/'inputs/traingene-34pos+34neg.txt',FULL/'provenance/execution_changes.json',FULL/'provenance/full_prediction_independent_review.json',FIG/'stage_check_20261124/validation_summary.md'):register(p,'original data or provenance')
 print('Reading original Excel inputs (XLSX train, OLE/BIFF XLS test)',flush=True)
 a=pd.read_excel(trainp,engine='openpyxl');b=pd.read_excel(testp,engine='xlrd')
 def idcol(df):return next(c for c in df if c!='label' and not re.fullmatch('Zm00001d\\d+',str(c)) and df[c].astype(str).str.match(r'^Zm00001d\d+$').all())
 ga,gb=idcol(a),idcol(b);genes=a[ga].astype(str).to_numpy();y=a['label'].astype(int).to_numpy()
 types={c:('distance' if re.fullmatch('Zm00001d\\d+',str(c)) else 'topology' if c in ('eccentricity','closeness','degree','eigen_centrality') else 'transcriptome' if str(c).startswith('trans-') else 'translatome' if str(c).startswith('ribo-') else 'UNKNOWN') for c in a if c not in ('label',ga)}
 assert Counter(types.values())==Counter(distance=68,topology=4,transcriptome=31,translatome=21)
 features=list(types);assert list(b.drop(columns=gb).columns)==features
 assert len(a)==68 and len(b)==15231 and Counter(y)=={0:34,1:34} and not set(genes)&set(b[gb])
 assert len(set(genes))==68 and set(c for c,t in types.items() if t=='distance')==set(genes)
 sources={'distance':'Interactome; Section0/data/edge-proteome-highconf.txt; Section1/code/NetInfo.r',
  'topology':'Interactome; Section1/data/nodeinfo-proteome-highconf.txt',
  'transcriptome':'Section0/data/slim-transcriptome.tpm; TPM original scale',
  'translatome':'Section0/data/translatome.tpm; TPM original scale'}
 fm=[dict(feature=c,type=t,source=sources[t],train_missing=int(a[c].isna().sum()),candidate_missing=int(b[c].isna().sum()),
  historical_prediction_used='54 chosen anchor columns per round' if t=='distance' else 'every round',
  R1_used='outer-train gene anchors only' if t=='distance' else 'every round') for c,t in types.items()]
 save('feature_manifest.csv',fm)
 # Compare topological and expression values directly to author source tables.
 sourcechecks=[]
 for t,path in [('topology',B/'reference_sources/nodeinfo-proteome-highconf.txt'),('transcriptome',B/'reference_sources/slim-transcriptome.tpm'),('translatome',B/'reference_sources/translatome.tpm')]:
  register(path,'author feature-generation input');df=pd.read_csv(path,sep='\t',index_col=0)
  for c in [c for c in features if types[c]==t]:
   raw=c if t=='topology' else c.split('-',1)[1].replace('_',' ')
   col=next(z for z in df if z.replace('_',' ')==raw.replace('_',' '))
   sourcechecks.append(dict(feature=c,source=str(path),all68_values_match=bool(np.allclose(a[c].to_numpy(float),df.loc[genes,col].to_numpy(float),rtol=1e-6,atol=1e-8))))
 assert all(r['all68_values_match'] for r in sourcechecks)
 save('feature_source_checks.csv',sourcechecks)
 print('Feature source verification passed; reusing R0 probabilities',flush=True)
 saved=[];pred=[];splits=[];groups={'allfeature':'Integrative omics','ppi':'Interactome','trans':'Coexpression','ribo':'Cotranslation'}
 metric_names=list(metrics(np.array([0,1]),np.array([.1,.9])))
 # Reuse only observed public-label probabilities, preserving original feature-specific partitions.
 for group,name in groups.items():
  for repeat in range(1,21):
   path=FIG/'rounds'/f'{group}_{repeat:02d}_heldout.csv';split=path.with_name(f'{group}_{repeat:02d}_split.json')
   meta=dict(version='R0_compatible_history',model='LR',feature_group=name,repeat=repeat)
   if not path.exists():
    saved.append(meta|dict(status='BLOCKED',reason='Original grid numerical/version conflict documented; no solver/parameter change authorized as exact R0',**{k:None for k in metric_names}));continue
   register(path,'R0 observed heldout probabilities');register(split,'R0 observed partition')
   rr=read(path);s=json.loads(split.read_text(encoding='utf-8'));ti=s['train_indices'];vi=s['test_indices']
   probabilities=np.array([float(r['probability_class1']) for r in rr]);truth=np.array([int(r['original_public_training_label']) for r in rr])
   assert [r['gene_id_agpv4'] for r in rr]==genes[vi].tolist() and np.array_equal(truth,y[vi])
   saved.append(meta|dict(status='COMPUTED_REUSED',reason=s['source'],n_train=len(ti),n_test=len(vi),n_features=110 if group=='allfeature' else 31 if group=='trans' else 58 if group=='ppi' else 21,**metrics(truth,probabilities)))
   for r,p in zip(rr,probabilities):pred.append(meta|dict(gene_id=r['gene_id_agpv4'],label=int(r['original_public_training_label']),probability=float(p)))
   splits.append(meta|dict(train_genes='|'.join(genes[ti]),test_genes='|'.join(genes[vi]),distance_anchor_genes='|'.join(genes[s.get('distance_anchor_indices',[])]) if group in ('allfeature','ppi') else '',split_source=str(split),paired_across_feature_groups=False))
 # Lightweight strictly inductive outer feature construction and train-only preprocessing.
 for repeat,(ti,vi) in enumerate(StratifiedShuffleSplit(n_splits=20,train_size=54,random_state=SEED).split(a,y),1):
  print('R1 paired split',repeat,flush=True)
  anchors=genes[ti].tolist()
  for group,name in groups.items():
   cols=([*anchors,*[c for c in features if types[c]!='distance']] if group=='allfeature' else [*anchors,*[c for c in features if types[c]=='topology']] if group=='ppi' else [c for c in features if types[c]==('transcriptome' if group=='trans' else 'translatome')])
   assert not set(genes[vi])&set(cols)
   model=make_pipeline(SimpleImputer(strategy='median'),StandardScaler(),LogisticRegression(C=1,solver='liblinear',penalty='l2',max_iter=10000,random_state=SEED))
   model.fit(a.loc[ti,cols].to_numpy(float),y[ti]);p=model.predict_proba(a.loc[vi,cols].to_numpy(float))[:,1]
   meta=dict(version='R1_fixed_LR',model='LR',feature_group=name,repeat=repeat)
   saved.append(meta|dict(status='COMPUTED_NEW',reason='Fixed C=1 liblinear L2; no inner CV; train-only median and scale',n_train=54,n_test=14,n_features=len(cols),**metrics(y[vi],p)))
   pred.extend(meta|dict(gene_id=genes[j],label=int(y[j]),probability=float(v)) for j,v in zip(vi,p))
   splits.append(meta|dict(train_genes='|'.join(genes[ti]),test_genes='|'.join(genes[vi]),distance_anchor_genes='|'.join(anchors) if group in ('allfeature','ppi') else '',split_source=f'StratifiedShuffleSplit seed={SEED}',paired_across_feature_groups=True))
 save('reproduction_metrics.csv',saved);save('per_split_predictions.csv',pred);save('split_manifest.csv',splits)
 summary=[]
 for version in ('R0_compatible_history','R1_fixed_LR'):
  for name in groups.values():
   rr=[r for r in saved if r['version']==version and r['feature_group']==name and r['status'].startswith('COMPUTED')]
   for k in metric_names:
    vals=[r[k] for r in rr if r[k] is not None]
    summary.append(dict(version=version,feature_group=name,metric=k,n=len(vals),mean=float(np.mean(vals)) if vals else None,sample_SD=float(np.std(vals,ddof=1)) if len(vals)>1 else None,population_SD=float(np.std(vals)) if vals else None))
 save('metric_summary.csv',summary)
 # Complete five-model candidate score table, mapping and published candidate membership.
 raw=FULL/'results/predresult_raw_five_models.csv';register(raw,'five-model original candidate predictions')
 ptable=pd.read_csv(raw);assert len(ptable)==15231
 audits=[dict(item='candidate_rows',value=len(ptable)),dict(item='duplicate_candidate_IDs',value=int(ptable.Gene.duplicated().sum())),
  dict(item='same_candidate_ID_order',value=ptable.Gene.tolist()==b[gb].tolist()),dict(item='original_feature_count',value=124),
  dict(item='per_draw_feature_count',value=110),dict(item='candidate_training_overlap',value=len(set(ptable.Gene)&set(genes)))]
 for c in ptable.columns.difference(['Gene']):
  x=pd.to_numeric(ptable[c],errors='coerce');audits.append(dict(item=c,rows=len(x),missing=int(x.isna().sum()),out_of_probability_range=int(((x<0)|(x>1)).sum()),min=float(x.min()),max=float(x.max()),meaning='mean of20 class1 predict_proba/sigmoid scores, not causal probability'))
 mapping=B/'original_candidate_v4_v5_mapping.csv';register(mapping,'historical strict v4-v5 mapping');mr=read(mapping)
 for status,count in Counter(r['mapping_status'] for r in mr).items():audits.append(dict(item='mapping:'+status,value=count))
 paper=FULL/'publication/supplementary_table_12_genes.txt';register(paper,'published2651 candidates')
 pg=set(paper.read_text(encoding='utf-8-sig').split());pg={g for g in pg if re.fullmatch('Zm00001d\\d+',g)}
 overlap=pg&set(ptable.Gene)
 paper_scores=ptable.set_index('Gene').loc[sorted(overlap),'lrpredresult']
 audits.extend([dict(item='published_candidate_unique',value=len(pg)),dict(item='published_candidates_in_15231',value=len(overlap)),
  dict(item='published_candidates_LR_mean_score',value=float(paper_scores.mean())),
  dict(item='author_2651_threshold',value='NA',reason='not specified by candidate export script; no artificial Top2651 reproduction'),
  dict(item='published_rank_correlation',value='NA',reason='gene membership list has no verified reference ordering')])
 save('prediction_audit.csv',audits)
 # Existing five-model validation metrics remain a separate protocol.
 histmetrics=FULL/'results/validation_metrics_fixed_20261124/per_round_metrics.csv';register(histmetrics,'separate historical five-model validation metrics')
 hm=read(histmetrics)
 for model in sorted({r['model'] for r in hm}):
  rr=[r for r in hm if r['model']==model];audit.append(dict(path=str(histmetrics),role='historical five-model',exists=True,status='SEPARATE_VALIDATION_PROTOCOL',model=model,rounds=len(rr),AUC_mean=float(np.mean([float(r['ROC_AUC']) for r in rr])),reason='P-script/validator inputs and checkpoints must be distinguished from Figure5a F-script; NN uses validation for epoch selection'))
 # Existing network recall experiment, preserved as a methodologically distinct endpoint.
 kernel=H/'kernel_development_INM_v1/reproduction_20261125_v1/evaluation_summary.csv';register(kernel,'Section4 1000 repeats')
 for r in read(kernel):audit.append(dict(path=str(kernel),role='Section4',exists=True,status='REUSED',analysis=r['analysis'],rounds=r['n'],value=r['mean'],reason='Prior all62 extracted neighborhood; evaluation filtering leakage risk; different from full-network later ranking'))
 # Trait-specific direct functional registry and actual numerical feature coverage.
 library=E/'maize_multitrait_v0_3/gene_trait_functional_labels.csv';register(library,'direct functional registry')
 covp=E/'maize_trait_kg_v0_2/multiomics_ranking_v1/gene_multiomics_features/gene_index_coverage.csv';register(covp,'actual feature coverage')
 coverage={r['gene_id_v5']:r for r in read(covp)}
 common=H/'GO_A2_INM_fusion_validation_v1/audit/strict_common_identity.csv';register(common,'strict INM-node mapping')
 cm=read(common);v4v5={r['gene_id_original']:r['gene_id_v5'] for r in cm}
 high=FULL/'inputs/GSE199932_edge-slimio-highconf.txt.gz';register(high,'INM highconf distinct from interactome')
 highnodes=set()
 with gzip.open(high,'rt',encoding='utf-8') as f:
  next(f)
  for line in f:
   ss=line.split();highnodes.update(ss[:2])
 highv5={v4v5[g] for g in highnodes if g in v4v5}
 labels=read(library);traitrows=[]
 for trait in sorted({r['trait_id'] for r in labels}):
  rr=[r for r in labels if r['trait_id']==trait];gs={r['gene_id_v5'] for r in rr};n=len(gs)
  papers=set().union(*({s.lower() for s in re.findall(r'10\.\d+/[^;|\s]+',r['doi'])} for r in rr))
  traitrows.append(dict(trait=trait,registry_direct_function_genes=n,strict_v5_genes=len(gs&coverage.keys()),registered_DOIs=len(papers),
   INM_lowconf=sum(coverage.get(g,{}).get('inm_available')=='True' for g in gs),INM_highconf=len(gs&highv5),
   transcriptome=sum(coverage.get(g,{}).get('transcriptome_usable')=='True' for g in gs),translatome=sum(coverage.get(g,{}).get('translatome_usable')=='True' for g in gs),
   coverage_matrix_scope='existing26 transcriptome/16 translatome; separate from original31/21 matrix',
   approved_global_training=sum(r['approved_training_global']=='True' for r in rr),approved_independent_evaluation=sum(r['approved_independent_evaluation']=='True' for r in rr),
   reliable_negative_n=0,supervised_route='NO_CONFIRMED_NEGATIVE_POOL; PU design would be exploratory',network_route='seed-driven exploratory' if n>=2 else 'single seed case only'))
 save('trait_feasibility.csv',traitrows)
 save('historical_results_audit.csv',audit);save('input_manifest.csv',inputs.values())
 js('environment.json',dict(python=sys.version,platform=platform.platform(),sklearn=sklearn.__version__,numpy=np.__version__,pandas=pd.__version__,seed=SEED,estimator='fixed L2 LogisticRegression C1 liblinear max_iter10000',AP_definition='sklearn.average_precision_score step-weighted precision-recall integral',threshold=.5))
 # Optional plot branch is disabled after two dependency failures.
 if PLOTS_AVAILABLE:plot_figures(summary,saved,pred,groups)
 # Independent recalculation is mandatory even when plotting is unavailable.
 for row in saved:
  if not row['status'].startswith('COMPUTED'):continue
  pp=[r for r in pred if all(r[k]==row[k] for k in ('version','model','feature_group','repeat'))]
  mm=metrics(np.array([r['label'] for r in pp]),np.array([r['probability'] for r in pp]))
  for k in metric_names:
   if mm[k] is not None:assert np.isclose(mm[k],row[k],atol=1e-13)
 for r in inputs.values():assert sha(r['path'])==r['sha256']
 finish_report(start,inputs,types,saved,summary,ptable,pg,overlap)

def plot_figures(summary,saved,pred,groups):
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 colors=['#007f86','#c06725'];fig,ax=plt.subplots(figsize=(9,4))
 for j,version in enumerate(('R0_compatible_history','R1_fixed_LR')):
  means=[];std=[]
  for name in groups.values():
   r=next(x for x in summary if x['version']==version and x['feature_group']==name and x['metric']=='ROC_AUC')
   means.append(np.nan if r['mean'] is None else r['mean']);std.append(0 if r['sample_SD'] is None else r['sample_SD'])
  ax.bar(np.arange(4)+(j-.5)*.36,means,.36,yerr=std,label=version,color=colors[j],capsize=3)
 ax.set_xticks(np.arange(4),groups.values());ax.set_ylim(0,1.05);ax.set_ylabel('ROC AUC, mean ± sample SD');ax.legend(fontsize=8);ax.set_title('R0 partial, unmatched splits; R1 paired fixed LR');fig.tight_layout();fig.savefig(O/'figures/AUC_comparison.png',dpi=180);plt.close(fig)
 fig,ax=plt.subplots(figsize=(9,4))
 for j,name in enumerate(groups.values()):
  for z,ver in enumerate(('R0_compatible_history','R1_fixed_LR')):
   yy=[r['ROC_AUC'] for r in saved if r['version']==ver and r['feature_group']==name and r['status'].startswith('COMPUTED')]
   if yy:ax.scatter(np.full(len(yy),j+(z-.5)*.14),yy,s=15,alpha=.5,color=colors[z],label=ver if j==0 else None)
 ax.set_xticks(np.arange(4),groups.values());ax.set_ylabel('Each observed split ROC AUC');ax.set_ylim(0,1.05);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(O/'figures/AUC_distribution.png',dpi=180);plt.close(fig)
 for curve in ('ROC','PR'):
  fig,axs=plt.subplots(1,2,figsize=(10,4))
  for ax,ver in zip(axs,('R0_compatible_history','R1_fixed_LR')):
   for name in groups.values():
    selected=[r for r in pred if r['version']==ver and r['feature_group']==name]
    if not selected:continue
    grids=np.linspace(0,1,101);curves=[]
    for repeat in sorted({r['repeat'] for r in selected}):
     pp=[r for r in selected if r['repeat']==repeat];yy=[r['label'] for r in pp];zz=[r['probability'] for r in pp]
     if curve=='ROC':
      x,z,_=roc_curve(yy,zz);curves.append(np.interp(grids,x,z))
     else:
      z,x,_=precision_recall_curve(yy,zz);curves.append(np.interp(grids,x[::-1],z[::-1]))
    ax.plot(grids,np.mean(curves,axis=0),label=f'{name} n={len(curves)}')
   ax.set_title(ver,fontsize=9);ax.set_xlabel('FPR' if curve=='ROC' else 'Recall');ax.set_ylabel('TPR' if curve=='ROC' else 'Precision');ax.legend(fontsize=7)
  fig.tight_layout();fig.savefig(O/f'figures/{curve}_curves.png',dpi=180);plt.close(fig)
def finish_report(start,inputs,types,saved,summary,ptable,pg,overlap):
 groups={'allfeature':'Integrative omics','ppi':'Interactome','trans':'Coexpression','ribo':'Cotranslation'}
 js('independent_verification.json',dict(status='PASS',input_hashes=len(inputs),features=Counter(types.values()),train_candidates_overlap=0,R0_observed=sum(r['version']=='R0_compatible_history' and r['status'].startswith('COMPUTED') for r in saved),R1_splits=20,R1_evaluations=80,test_labels='public train workbook only; no sealed test labels',code_sha256=sha(__file__),runtime_seconds=time.perf_counter()-start))
 lines=['# INM Section5 复现审查','',
  '## 已完成内容','',
  '原作者数据68×126，含label与基因ID，124列特征确认为68距离、4拓扑、31转录组、21翻译组。预测表15,231行，列序完全一致，训练预测基因无重叠。272个拓扑及3,536个表达值与作者源表逐值核对通过。距离生成和原论文明确指向proteome-highconf互作网络，不能用slimio整合网络替代。旧20261112记录已有4,624个距离逐值核对，本轮未重复重建。',
  '',
  '## R0与R1','',
  '|版本|特征|有效轮数|ROC-AUC均值|样本SD|AP均值|F1均值|','|---|---|---:|---:|---:|---:|---:|']
 for ver in ('R0_compatible_history','R1_fixed_LR'):
  for name in groups.values():
   d={r['metric']:r for r in summary if r['version']==ver and r['feature_group']==name}
   fmt=lambda z:'NA' if z is None else f'{z:.5f}'
   lines.append(f'|{ver}|{name}|{d["ROC_AUC"]["n"]}|{fmt(d["ROC_AUC"]["mean"])}|{fmt(d["ROC_AUC"]["sample_SD"])}|{fmt(d["Average_Precision"]["mean"])}|{fmt(d["F1"]["mean"])}|')
 lines+=['',
  'R0整合20轮及表达5轮来自真实已保存留出概率。其余55项为BLOCKED，不能冒称四组各20轮完整复现。论文0.93±0.09与兼容环境整合组0.92823±0.07003相比，均值接近，SD不同。原作者报道scikit-learn0.21.2与公开代码KNNImputer引入版本冲突，且31表达组原第6轮曾陷入Newton-CG非有限优化。未重启已失败网格，也没有把改solver或新增缩放称为原样R0。',
  'R1为预先固定参数的L2 LR，C=1、liblinear、max_iter10000；20次分层54/14划分，四组共享划分。每轮按基因名选择54个训练距离参考列，整合110列、互作58列。中位填补和标准化只fit训练集，无内层搜索、无测试选参、无最佳轮次选择。R0与R1的随机划分、算法选择及缩放均不同，均值差不能解释为单一泄漏修正效应。',
  '未把作者34个对照认定为全基因组真实功能阴性。分类AUC、AP和F1仅描述该选定平衡样本的内部分类。',
  '',
  '## 历史预测与标签','',
  f'五模型原始预测表完整{len(ptable)}行，分别按20轮同类模型概率求均值，无跨模型集成。每轮使用54锚点＋4拓扑＋31转录＋21翻译＝110列；全种子124列只存在另一个特征重要性导出块。标签0/1为作者对照/正例，分数不是生物学因果概率。NN使用14行验证选择epoch，不能把该验证性能当独立测试。',
  f'Table12已找到，{len(pg)}个唯一基因，其中{len(overlap)}个落在原预测表。可作成员与分数分布描述；候选筛选阈值和原参考排序未确认，不以人为Top2651宣称复现。v4-v5映射类别和数量见prediction_audit.csv。',
  '此前五模型验证CSV与Figure5a缓存评价属于不同历史运行/评价数据流，其结果分别登记，不选择更高结果冒称同一次复现。',
  '',
  '## Section4与迁移','',
  'Section4历史1000轮及原始/修正版都存在。修正45/17邻居恢复率约52.95%±9.71%，均匀背景约24.23%，置换P=1/1001。原始显著性脚本索引错误导致P=0，不能复用该P。45/17曾使用全部62种子预提取邻域，存在测试种子参与筛选风险。后续严格评价须使用完整原始网络按当折训练种子取邻居，不重复既有1000轮。',
  'trait_feasibility.csv保留全部现有具体表型，统计官方严格映射、独立DOI计数和实际特征覆盖。功能阳性并不等于具有监督分类条件，目前未发现可跨性状复用的可信阴性库。花期原34正例含同源推断，后续人工审校仅14个A层、5个DTA核心，不能混同。籽粒与TBN种子数量相对足够做网络驱动探索；株高、耐旱等须按具体表型和来源准入。推荐先复用原始网络种子驱动候选发现；以本次R1 LR为小样本分类基线，暂不扩展五模型训练。',
  '',
  '## 后续冻结评价协议','',
  '分别记录原始阳性分母、严格映射分母、候选覆盖及有效评分。训练种子从评价候选排除，测试基因保留，论文/重复实验/同源家族分组隔离。报告直接邻居Recall、候选规模、Top1/5/10/20/30%以及Top50/100/500/1000，保留边界并列期望与确定命中。',
  '随机基线须同候选规模、同测试分母；另用匹配节点度数的随机种子，固定随机种子和抽样名单。独立实验验证或跨研究隔离与当前知识找回分开。只有可获得可信负样本时才报告分类AUC/F1，未标注关系保持未知。不得事后改变测试集、候选池或阈值。',
  '',
  '所有数值详见CSV。绘图分支因预装pyparsing2.2.0与Matplotlib/Python3.12不兼容，连续两次失败后停止；保留完整日志，未修改依赖，图表未交付。原始文件及历史结果未改，输入SHA256复核通过。环境、固定参数和随机种子见environment.json。']
 (O/'summary.md').write_text('\n'.join(lines),encoding='utf-8')
 print('COMPLETE',json.dumps({'R1_evaluations':80,'R0_observed':25,'input_hashes':len(inputs),'seconds':time.perf_counter()-start}),flush=True)
 print(pd.DataFrame([r for r in summary if r['metric']=='ROC_AUC']).to_string(index=False),flush=True)
if __name__=='__main__':
 if '--finish-only' in sys.argv:
  def typed(name):
   df=pd.read_csv(O/name);return [{k:None if pd.isna(v) else v for k,v in row.items()} for row in df.to_dict('records')]
  ii={r['path']:r for r in typed('input_manifest.csv')}
  typ={r['feature']:r['type'] for r in typed('feature_manifest.csv')}
  ss=typed('reproduction_metrics.csv');su=typed('metric_summary.csv')
  pt=pd.read_csv(FULL/'results/predresult_raw_five_models.csv')
  pg=set((FULL/'publication/supplementary_table_12_genes.txt').read_text(encoding='utf-8-sig').split())
  v=json.loads((O/'independent_verification.json').read_text(encoding='utf-8'))
  finish_report(time.perf_counter()-v['runtime_seconds'],ii,typ,ss,su,pt,pg,pg&set(pt.Gene))
 else:main()
