from pathlib import Path
import json,hashlib,pickle,csv,sys,platform,ast
import numpy as np,pandas as pd,scipy,sklearn,joblib
from scipy.optimize import linprog
from sklearn.model_selection import train_test_split,StratifiedKFold

W=Path(__file__).resolve().parent
OUT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\flowering_reproduction\figure_reproduction_v1')
A=OUT/'stage_check_20261124';A.mkdir(exist_ok=True)
def put(p,data):
    p.parent.mkdir(parents=True,exist_ok=True)
    raw=data.encode('utf-8') if isinstance(data,str) else data
    if p.exists():
        if p.read_bytes()!=raw:raise RuntimeError('Refuse overwrite '+str(p))
    else:
        with p.open('xb') as f:f.write(raw)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
put(A/'audit_paused_figure5a.py',Path(__file__).read_bytes())
p=OUT/'inputs/train.xlsx';before=sha(p)
assert before=='82db4a703c0c25bd2901d510dd25928771c7216c133bee9aaad65297ae0f34bf'
data=pd.read_excel(p);numeric=data.iloc[:,2:].to_numpy(dtype=float);labels=data.iloc[:,0].to_numpy(dtype=int);genes=data.iloc[:,1].to_numpy(dtype=str)
assert data.shape==(68,126) and np.bincount(labels).tolist()==[34,34]
expr=numeric[:,72:103];names=list(data.columns[74:105]);assert expr.shape==(68,31) and all(x.startswith('trans-') for x in names)
state_path=OUT/'audit/numpy_initial_rng_for_three_new_groups.pkl'
with state_path.open('rb') as f:initial=pickle.load(f)
rng=np.random.RandomState();rng.set_state(initial)
replayed=[]
for i in range(1,7):
    ti,vi=train_test_split(np.arange(68),train_size=.8,random_state=rng)
    if i<=5:
        saved=json.loads((OUT/'rounds'/f'trans_{i:02d}_split.json').read_text(encoding='utf-8'))
        assert ti.tolist()==saved['train_indices'] and vi.tolist()==saved['test_indices']
    replayed.append((ti,vi))
ti,vi=replayed[-1]
failed={'feature_group':'Co-expression','author_feature_code':'trans','repeat':6,'status':'PAUSED_BY_USER_DURING_NONFINITE_NEWTON_CG_CANDIDATE','auc':None,'input_genome_ID_system':'AGPv4','n_features':31,'n_train':54,'n_test':14,'train_indices':ti.tolist(),'test_indices':vi.tolist(),'train_gene_ids':genes[ti].tolist(),'test_gene_ids':genes[vi].tolist(),'n_positive_train':int(labels[ti].sum()),'n_positive_test':int(labels[vi].sum()),'reconstruction':'Replay saved NumPy initial state through same train_size=.8 ShuffleSplit; preceding five train/test row-index sequences match saved actual splits exactly. No random seed invented.','replay_initial_state_sha256':sha(state_path),'data_and_partitions_not_changed':True}
put(A/'failed_trans_repeat06_partition.json',json.dumps(failed,indent=2))
put(A/'failed_trans_repeat06_input.csv',pd.DataFrame(expr,index=genes,columns=names).assign(original_public_label=labels,partition=np.where(np.isin(np.arange(68),ti),'train','test')).rename_axis('gene_id_agpv4').reset_index().to_csv(index=False,float_format='%.17g'))

def matrix_stats(x):
    finite=np.isfinite(x);std=x.std(axis=0);nonzero=std[std>0]
    s=np.linalg.svd(x,compute_uv=False)
    return {'shape':list(x.shape),'NaN_cells':int(np.isnan(x).sum()),'positive_Inf_cells':int(np.isposinf(x).sum()),'negative_Inf_cells':int(np.isneginf(x).sum()),'min':float(x.min()),'max':float(x.max()),'max_absolute':float(np.abs(x).max()),'median':float(np.median(x)),'p95':float(np.quantile(x,.95)),'p99':float(np.quantile(x,.99)),'minimum_positive':float(x[x>0].min()) if (x>0).any() else None,'zero_cells':int((x==0).sum()),'constant_columns':int((std==0).sum()),'min_nonzero_column_sd':float(nonzero.min()) if len(nonzero) else None,'max_column_sd':float(std.max()),'max_to_min_nonzero_column_sd_ratio':float(nonzero.max()/nonzero.min()) if len(nonzero) else None,'numeric_rank':int(np.linalg.matrix_rank(x)),'singular_value_condition_number':float(s[0]/s[-1]) if s[-1]>0 else None}
stats={'all_original_124_features':matrix_stats(numeric),'coexpression_all68':matrix_stats(expr),'failed_outer_train54':matrix_stats(expr[ti]),'failed_outer_test14':matrix_stats(expr[vi]),'feature_names':names,'dtype':str(expr.dtype),'gene_ID_column_excluded':True,'topology_distance_columns_excluded_from_failing_group':True,'source_feature_slice_verified':'F x=data[:,1:]; x[:,len(y)+5:len(y)+36] = original workbook columns74:105 (zero-based)', 'imputation_effect':'No NaN present; prior audited source KNNImputer path changed0cells; no new preprocessing or imputer fit performed in this stage.'}
put(A/'input_numeric_audit.json',json.dumps(stats,indent=2))
rows=[]
for scope,ix in [('all68',np.arange(68)),('failed_train54',ti),('failed_test14',vi)]:
    for j,col in enumerate(names):
        x=expr[ix,j]
        rows.append({'scope':scope,'feature':col,'n':len(x),'min':float(x.min()),'max':float(x.max()),'mean':float(x.mean()),'sd_ddof0':float(x.std()),'median':float(np.median(x)),'p95':float(np.quantile(x,.95)),'p99':float(np.quantile(x,.99)),'zero_count':int((x==0).sum()),'NaN_count':int(np.isnan(x).sum()),'Inf_count':int(np.isinf(x).sum())})
put(A/'coexpression_feature_numeric_ranges.csv',pd.DataFrame(rows).to_csv(index=False,float_format='%.17g'))

# Linear feasibility is a diagnostic, never a prediction-model fit.
# Positive diagonal coordinate changes do not change existence of a strict separating hyperplane.
# The transformed matrix/certificate is used only inside this feasibility audit and never by LR.
lp=[]
def separation_check(ix,scope,intercept):
    x=expr[ix];y=labels[ix]*2-1
    scale=np.maximum(np.abs(x).max(axis=0),1.0)
    z=x/scale
    design=np.column_stack([z,np.ones(len(ix))]) if intercept else z
    result=linprog(np.zeros(design.shape[1]),A_ub=-y[:,None]*design,b_ub=-np.ones(len(ix)),bounds=[(None,None)]*design.shape[1],method='highs')
    row={'scope':scope,'n_samples':len(ix),'n_features':31,'intercept':intercept,'LP_status':int(result.status),'LP_success':bool(result.success),'LP_message':result.message,'strict_separation_certificate_verified':False,'minimum_signed_margin_scaled_coordinates':None,'minimum_signed_margin_original_coordinates':None,'diagnostic_only_not_classifier_training':True}
    if result.success:
        w=result.x[:-1]/scale if intercept else result.x/scale
        b=float(result.x[-1]) if intercept else 0.
        margins=y*(x@w+b);normmargins=y*(design@result.x)
        row.update(minimum_signed_margin_scaled_coordinates=float(normmargins.min()),minimum_signed_margin_original_coordinates=float(margins.min()),strict_separation_certificate_verified=bool(margins.min()>.99))
        assert row['strict_separation_certificate_verified'],row
    lp.append(row)
for ix,scope in [(np.arange(68),'all_original68'),(ti,'failed_outer_train54')]:
    for intercept in [True,False]:separation_check(ix,scope,intercept)
outer=StratifiedKFold(5,shuffle=False)
for o,(ot,ov) in enumerate(outer.split(expr[ti],labels[ti]),1):
    outer_train=ti[ot]
    for inn,(it,iv) in enumerate(StratifiedKFold(5,shuffle=False).split(expr[outer_train],labels[outer_train]),1):
        for intercept in [True,False]:separation_check(outer_train[it],f'actual_sklearn1.1.3_outer{o}_inner{inn}',intercept)
put(A/'strict_separation_feasibility.csv',pd.DataFrame(lp).to_csv(index=False,float_format='%.17g'))
sep={'diagnostic':'LP feasibility of y_i*(X_i*w+b)>=1. This checks existence of a strictly separating hyperplane, not logistic fitting.','coordinate_scaling':'Positive diagonal scaling only inside LP for numerical conditioning; certificate independently verified on unchanged original TPM matrix. No LR input/algorithm altered.','rows':lp,'interpretation':'Strict separation can contribute to ill-conditioning/large logits, but finite-C L2-regularized LogisticRegressionCV is not unregularized MLE; separation alone does not prove the cause of NaN. LP infeasibility here does not rule out quasi-separation.','prediction_model_trained':False}
put(A/'strict_separation_feasibility.json',json.dumps(sep,indent=2))

# Reconstruct the interrupted run's completed AUC rows from saved held-out scores, never invent missing rows.
events=[json.loads(x) for x in (OUT/'logs/figure5a_events.jsonl').read_text(encoding='utf-8').splitlines()]
done=[x for x in events if 'test_auc' in x];assert len(done)==25
auc_rows=[]
for e in done:
    group=e['feature'];rep=e['repeat']
    scores=pd.read_csv(OUT/'rounds'/f'{group}_{rep:02d}_heldout.csv',float_precision='round_trip')
    split=json.loads((OUT/'rounds'/f'{group}_{rep:02d}_split.json').read_text(encoding='utf-8'))
    assert len(scores)==14 and list(scores.gene_id_agpv4)==split['test_gene_ids']
    auc_rows.append({'feature_group':group,'repeat':rep,'test_ROC_AUC':e['test_auc'],'status':'COMPLETED_observed_not_strict_original_environment','n_train':54,'n_test':14,'source':e['action']})
auc_rows.append({'feature_group':'trans','repeat':6,'test_ROC_AUC':None,'status':'PAUSED_nonfinite_Newton_CG_no_AUC_available','n_train':54,'n_test':14,'source':'unchanged_author_LR_branch_attempt'})
put(A/'completed_AUCs_and_paused_attempt.csv',pd.DataFrame(auc_rows).to_csv(index=False,float_format='%.17g'))
source_path=OUT/'reproduction_code/original/Training_results_for_different_features.py'
source=source_path.read_text(encoding='utf-8');tree=ast.parse(source)
ctor=next(n for n in tree.body if isinstance(n,ast.ClassDef))
init=next(n for n in ctor.body if isinstance(n,ast.FunctionDef) and n.name=='__init__')
grid=next(n for n in init.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Attribute) and t.attr=='lr_param' for t in n.targets))
params={'estimator':'LogisticRegressionCV()','param_grid':ast.literal_eval(grid.value),'outer_GridSearchCV':{'cv':5,'scoring':'roc_auc','refit':True,'source_n_jobs':-1,'execution_n_jobs':2},'actual_1.1.3_implicit_inner_cv':5,'actual_1.1.3_inner_scoring_default':'accuracy','current_source_feature_loop':'No scaler, log transform, winsorization or clipping called; raw TPM slice converted to float64, KNNImputer only.','source_path':str(source_path),'source_sha256':sha(source_path),'constructor_line':30,'parameter_grid_lines':[34,40],'preprocess_lines':[112,168],'grid_lines':[370,374],'fit_line':392,'AUC_line':402}
put(A/'original_LR_parameters.json',json.dumps(params,indent=2))
assert sha(p)==before
summary={'date_local':'2026-11-24','fit_paused_at_user_request':True,'new_prediction_model_fits_during_stage_check':0,'input_hash_unchanged':True,'train_sha256':before,'feature_group_failed':'Co-expression (trans31 TPM)','repeat_failed_or_paused':6,'NaN_location':'Internal Newton-CG optimization state, not verified input cells; first NaN-producing operation remains unconfirmed.','completed_AUCs':25,'completed_groups':{'Integrative_compatible_environment_LR':20,'Coexpression_compatible_environment_LR':5,'Cotranslation':0,'Interactome':0},'nan_input_cells':int(np.isnan(numeric).sum()),'inf_input_cells':int(np.isinf(numeric).sum()),'failed_partition_replay_verified_on_preceding_rounds':5,'separation_outer_train':[{k:r[k] for k in ['intercept','strict_separation_certificate_verified','LP_status','minimum_signed_margin_original_coordinates']} for r in lp if r['scope']=='failed_outer_train54'],'inner_CV_training_cases_tested':sum(r['scope'].startswith('actual_') for r in lp),'inner_CV_separable_cases':sum(r['scope'].startswith('actual_') and r['strict_separation_certificate_verified'] for r in lp),'LP_not_classifier_fit':True,'no_scaler_added_to_LR':True,'runtime':{'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'sklearn':sklearn.__version__},'strict_original_environment_reproduction_achieved':False}
put(A/'stage_check_summary.json',json.dumps(summary,indent=2))
print(json.dumps({'summary':summary,'input_numeric':stats['failed_outer_train54']},indent=2),flush=True)
