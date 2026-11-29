from pathlib import Path
import os,sys,json,ast,hashlib,time,pickle,copy,difflib,platform
os.environ.setdefault('OMP_NUM_THREADS','1')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('MKL_NUM_THREADS','1')
os.environ.setdefault('TF_NUM_INTRAOP_THREADS','2')
os.environ.setdefault('TF_NUM_INTEROP_THREADS','1')
os.environ.setdefault('CUDA_VISIBLE_DEVICES','-1')
import numpy as np,pandas as pd,sklearn,joblib,tensorflow as tf
from sklearn import linear_model
from sklearn.impute import KNNImputer
from sklearn.model_selection import GridSearchCV,train_test_split as actual_split
from sklearn.metrics import roc_auc_score
import importlib.metadata

W=Path(__file__).resolve().parent
ROOT=Path(r'D:\cyq\maizeGene')
OUT=ROOT/'experiments/multi_trait_prediction_v1/flowering_reproduction/figure_reproduction_v1'
PRIOR=OUT.parent/'full_prediction_20261123'
SOURCE=W/'github_audit/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code'
def save(path,content):
    path.parent.mkdir(parents=True,exist_ok=True)
    content=content.encode('utf-8') if isinstance(content,str) else content
    if path.exists():
        if path.read_bytes()!=content:raise RuntimeError('Refuse overwrite '+str(path))
    else:
        with path.open('xb') as f:f.write(content)
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
for folder in ['reproduction_code/original','logs','inputs','models','rounds','audit','references']:(OUT/folder).mkdir(parents=True,exist_ok=True)
if (OUT/'logs/figure5a_events.jsonl').exists():raise RuntimeError('Existing run found; inspect first, do not retrain/overwrite')
save(OUT/'reproduction_code/run_figure5a_lr_reproduction.py',Path(__file__).read_bytes())
for name in ['Training_results_for_different_features.py','Draw_picture.py','predresult.py']:
    save(OUT/'reproduction_code/original'/name,(SOURCE/name).read_bytes())
trainpath=ROOT/'reference/INM_Section5/train.xlsx'
assert sha(trainpath)=='82db4a703c0c25bd2901d510dd25928771c7216c133bee9aaad65297ae0f34bf'
save(OUT/'inputs/train.xlsx',trainpath.read_bytes())
data=np.array(pd.read_excel(trainpath));assert data.shape==(68,126)
assert np.bincount(data[:,0].astype(int)).tolist()==[34,34]
assert np.isfinite(data[:,2:].astype(float)).all()
source=(SOURCE/'Training_results_for_different_features.py').read_text(encoding='utf-8')
tree=ast.parse(source)
cls=next(n for n in tree.body if isinstance(n,ast.ClassDef) and n.name=='machinelearning')
init=next(n for n in cls.body if isinstance(n,ast.FunctionDef) and n.name=='__init__')
train=next(n for n in cls.body if isinstance(n,ast.FunctionDef) and n.name=='train')
loop=next(n for n in train.body if isinstance(n,ast.For))
init_nodes=[n for n in init.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Attribute) and t.attr in {'lr','lr_param'} for t in n.targets)]
assert len(init_nodes)==2
selected=[n for n in loop.body if n.end_lineno<=168]
assert selected[0].lineno==112 and selected[-1].end_lineno==168
grid=next(n for n in loop.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='lr_gs' for t in n.targets))
grid=copy.deepcopy(grid)
for kw in grid.value.keywords:
    if kw.arg=='n_jobs':kw.value=ast.Constant(value=2)
fit=next(n for n in loop.body if isinstance(n,ast.Expr) and isinstance(n.value,ast.Call) and isinstance(n.value.func,ast.Attribute) and isinstance(n.value.func.value,ast.Name) and n.value.func.value.id=='lr_gs' and n.value.func.attr=='fit')
def assignment(name):return next(n for n in loop.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id==name for t in n.targets))
best=assignment('Blr');onehot=assignment('test_y_prob');auc=assignment('lrauc')
def compile_nodes(nodes):return compile(ast.fix_missing_locations(ast.Module(body=nodes,type_ignores=[])),'<author_F_AST_extraction>','exec')
prep_code=compile_nodes(selected);grid_code=compile_nodes([grid,fit,best,onehot,auc])
fragments='\n\n'.join(ast.unparse(n) for n in [*init_nodes,*selected,grid,fit,best,onehot,auc])+'\n'
save(OUT/'reproduction_code/author_lr_extracted_fragments.py',fragments)
save(OUT/'reproduction_code/author_lr_extraction.diff',''.join(difflib.unified_diff(source.splitlines(True),fragments.splitlines(True),fromfile='original/Training_results_for_different_features.py',tofile='author_lr_extracted_fragments.py')))
env={**globals()}
class Holder:pass
self=Holder();env['self']=self
exec(compile_nodes(init_nodes),env)
START=time.time();rows=[];heldout=[];CURRENT={}
def event(**kwargs):
    row={'elapsed_seconds':time.time()-START,**kwargs}
    with (OUT/'logs/figure5a_events.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(row,default=str)+'\n')
    print(json.dumps(row,default=str),flush=True)
def audited_split(x,y,**kwargs):
    # Adding a parallel row-index array does not change ShuffleSplit RNG or data split.
    tx,vx,ty,vy,ti,vi=actual_split(x,y,np.arange(len(y)),**kwargs)
    assert np.array_equal(tx,x[ti]) and np.array_equal(vx,x[vi])
    assert np.array_equal(ty,y[ti]) and np.array_equal(vy,y[vi])
    CURRENT.update(train_indices=ti.tolist(),validation_indices=vi.tolist())
    return tx,vx,ty,vy
env['train_test_split']=audited_split
labels=data[:,0].astype(int);gene=data[:,1].astype(str);features=data[:,2:].astype(float)
names={'allfeature':'Integrative omics','trans':'Co-expression','ribo':'Co-translation','ppi':'Interactome'}
def record(name,i,model,matrix_train,matrix_val,ti,vi,score,origin,path,best_params):
    probs=model.predict_proba(matrix_val)
    auc2=roc_auc_score(tf.one_hot(labels[vi],depth=2),probs)
    assert abs(auc2-score)<1e-14
    binary_auc=roc_auc_score(labels[vi],probs[:,1])
    assert len(ti)==54 and len(vi)==14 and not set(ti)&set(vi)
    assert list(model.classes_)==[0,1] and np.isfinite(probs).all()
    split={'feature_group':name,'repeat':i,'train_indices':list(map(int,ti)),'test_indices':list(map(int,vi)),'train_gene_ids':gene[ti].tolist(),'test_gene_ids':gene[vi].tolist(),'distance_anchor_indices':list(map(int,ti)) if name in ['allfeature','ppi'] else [],'source':origin,'source_model_path':str(path),'source_model_sha256':sha(path)}
    save(OUT/'rounds'/f'{name}_{i:02d}_split.json',json.dumps(split,indent=2))
    row={'feature_group':names[name],'author_feature_code':name,'repeat':i,'test_roc_auc':float(score),'binary_class1_roc_auc':float(binary_auc),'author_macro_minus_binary_auc':float(score-binary_auc),'n_train':54,'n_test':14,'n_features':matrix_train.shape[1],'n_positive_train':int(labels[ti].sum()),'n_positive_test':int(labels[vi].sum()),'source':origin,'model_path':str(path),'model_sha256':sha(path),'best_params':json.dumps(best_params,sort_keys=True),'test_gene_ids':'|'.join(gene[vi]),'test_indices':'|'.join(map(str,vi))}
    rows.append(row)
    heldout.extend({'feature_group':names[name],'repeat':i,'gene_id_agpv4':gene[k],'original_public_training_label':int(labels[k]),'probability_class1':float(p),'is_sealed_label':False} for k,p in zip(vi,probs[:,1]))
    save(OUT/'rounds'/f'{name}_{i:02d}_heldout.csv',pd.DataFrame(heldout[-14:]).to_csv(index=False,float_format='%.17g'))
    event(feature=name,repeat=i,test_auc=float(score),action=origin)

# Reuse only the audited allfeature LR branch. Never use candidate test.xls scores as test AUC.
prior_receipt=json.loads((PRIOR/'logs/run_receipt_attempt_02.json').read_text(encoding='utf-8'))
assert prior_receipt['state']=='completed' and prior_receipt['exit_code']==0
assert sha(PRIOR/'inputs/train.xlsx')==sha(trainpath)
reuse_audit=json.loads((W/'figure5a_reuse_metadata_checks.json').read_text(encoding='utf-8'))
assert reuse_audit['rounds_checked']==20 and all(r['F_allfeature_P_matrix_equal'] and r['best_params_matches_saved_grid'] for r in reuse_audit['rows'])
save(OUT/'audit/integrative_reuse_checks.json',json.dumps(reuse_audit,indent=2,ensure_ascii=False))
for i in range(1,21):
    split=json.loads((PRIOR/'rounds'/f'round_{i:02d}_split.json').read_text(encoding='utf-8'))
    ti=np.array(split['train_indices']);vi=np.array(split['validation_indices'])
    assert list(ti)==split['distance_anchor_indices'] and set(np.r_[ti,vi])==set(range(68))
    matrix=np.concatenate([features[:,ti],features[:,68:]],axis=1)
    tx=KNNImputer().fit_transform(matrix[ti]);vx=KNNImputer().fit_transform(matrix[vi])
    assert np.array_equal(tx,matrix[ti]) and np.array_equal(vx,matrix[vi]) and tx.shape==(54,110)
    path=PRIOR/'models'/f'round_{i:02d}_LR.joblib';model=joblib.load(path)
    assert sha(path)==reuse_audit['rows'][i-1]['model_sha256']
    assert isinstance(model,linear_model.LogisticRegressionCV) and model.n_features_in_==110
    params=model.get_params()
    assert params['max_iter']==10000 and params['random_state']==0 and params['solver'] in self.lr_param['solver']
    value=roc_auc_score(tf.one_hot(labels[vi],depth=2),model.predict_proba(vx))
    record('allfeature',i,model,tx,vx,ti,vi,value,'reused_audited_P_allfeature_LR_no_refit',path,{k:params[k] for k in self.lr_param})

with (OUT/'audit/numpy_initial_rng_for_three_new_groups.pkl').open('xb') as f:pickle.dump(np.random.get_state(),f)
for name in ['trans','ribo','ppi']:
    for i in range(20):
        CURRENT.clear()
        scope={**env,'data':data,'name':name,'i':i,'Truesample':np.zeros(20),'Falsesample':np.zeros(20)}
        exec(prep_code,scope)
        if name=='ppi':ti=np.asarray(scope['randomcol']);vi=np.asarray(scope['valindex'])
        else:ti=np.array(CURRENT['train_indices']);vi=np.array(CURRENT['validation_indices'])
        assert scope['train_x'].shape==(54,{'trans':31,'ribo':21,'ppi':58}[name])
        event(feature=name,repeat=i+1,action='fit_start')
        exec(grid_code,scope)
        path=OUT/'models'/f'{name}_{i+1:02d}_LR.joblib'
        if path.exists():raise RuntimeError('Refuse model overwrite '+str(path))
        joblib.dump(scope['Blr'],path)
        save(OUT/'rounds'/f'{name}_{i+1:02d}_grid.csv',pd.DataFrame(scope['lr_gs'].cv_results_).to_csv(index=False))
        record(name,i+1,scope['Blr'],scope['train_x'],scope['test_x'],ti,vi,scope['lrauc'],'new_fit_exact_F_LR_branch',path,scope['lr_gs'].best_params_)

result=pd.DataFrame(rows);assert len(result)==80 and all(result.groupby('feature_group').size()==20)
save(OUT/'Figure5a_AUC_20repeats.csv',result.to_csv(index=False,float_format='%.17g'))
save(OUT/'rounds/Figure5a_all_heldout_scores.csv',pd.DataFrame(heldout).to_csv(index=False,float_format='%.17g'))
summary=[];reference={'Integrative omics':(.93,.09),'Co-expression':(.84,.11),'Co-translation':(.88,.10),'Interactome':(.67,.12)}
for name in names.values():
    vals=result.loc[result.feature_group==name,'test_roc_auc'].to_numpy()
    mean=float(vals.mean());sd0=float(vals.std(ddof=0));sd1=float(vals.std(ddof=1));rm,rs=reference[name]
    summary.append({'feature_group':name,'repeats':len(vals),'mean_auc':mean,'sd_ddof0':sd0,'sd_ddof1':sd1,'paper_mean':rm,'paper_sd':rs,'difference_mean':mean-rm,'difference_sd_ddof0':sd0-rs,'difference_sd_ddof1':sd1-rs})
save(OUT/'Figure5a_AUC_summary.csv',pd.DataFrame(summary).to_csv(index=False,float_format='%.17g'))
receipt={'state':'completed','new_LR_fits':60,'reused_LR_models':20,'other_models_trained':False,'feature_branch_source_lines':[112,168],'LR_source_lines':{'constructor':[n.lineno for n in init_nodes],'grid':[grid.lineno,grid.end_lineno],'fit':fit.lineno,'best_estimator':best.lineno,'one_hot':onehot.lineno,'AUC':auc.lineno},'source_commit':'4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb','source_sha256':sha(SOURCE/'Training_results_for_different_features.py'),'train_sha256':sha(trainpath),'python':sys.version,'packages':{d.metadata['Name']:d.version for d in importlib.metadata.distributions()},'random_seed_added':False,'original_outer_random_state':None,'per_feature_splits_paired':False,'resource_only_change':'GridSearchCV n_jobs=-1 ->2; thread limits','LR_only_extraction_requested_by_user':True,'SD_note':'F exports individual20 AUC and does not define Figure5a plotting SD; Draw_picture.py uses np.std ddof0 for a different ROC plot. Both ddof0 and ddof1 reported.','sealed_test_labels_read':False,'elapsed_seconds':time.time()-START}
save(OUT/'audit/figure5a_run_receipt.json',json.dumps(receipt,indent=2,ensure_ascii=False))
print(json.dumps({'summary':summary,'elapsed_seconds':time.time()-START},indent=2),flush=True)
