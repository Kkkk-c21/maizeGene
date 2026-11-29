"""Inference-only verification of an existing historical migration model; never fits."""
from pathlib import Path
import hashlib,json,platform,csv
import joblib,numpy as np,pandas as pd,sklearn
W=Path(__file__).resolve().parent/'flowering_audit_20261123';W.mkdir(exist_ok=True)
H=Path(r'D:\cyq\maizeGene\experiments\gene_trait_v1\inm_flowering_transfer_v0_1')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
checks=[]
for line in (H/'SHA256SUMS.txt').read_text(encoding='utf-8-sig').splitlines():
    expected,name=line.split('  ',1)
    if any(x in name.lower() for x in ['sealed','final_test','test_labels']):continue
    actual=sha(H/name);checks.append({'file':str(H/name),'expected_sha256':expected,'actual_sha256':actual,'match':actual==expected})
assert all(c['match'] for c in checks)
bundle=joblib.load(H/'trained_model.joblib')
fit=bundle['fit'];x=pd.read_parquet(H/'b73v5_transfer_features.parquet')
expected_names=np.asarray(fit['names'])[fit['kept']].tolist()
assert x.columns.tolist()==expected_names
eligible=np.isfinite(x.to_numpy()).any(axis=1)
score=np.full(len(x),np.nan)
values=fit['scaler'].transform(fit['imputer'].transform(x.to_numpy()[eligible]))
score[eligible]=fit['estimator'].predict_proba(values)[:,1]
old=pd.read_csv(H/'flowering_predictions.csv')
assert x.index.astype(str).tolist()==old.gene_id.tolist()
orig=old.prediction_score.to_numpy()
assert np.array_equal(np.isfinite(score),np.isfinite(orig))
error=float(np.max(np.abs(score[eligible]-orig[eligible])))
assert np.allclose(score[eligible],orig[eligible],rtol=1e-12,atol=1e-12)
out=pd.DataFrame({'gene_id':x.index,'recomputed_historical_transfer_score':score,'original_historical_transfer_score':orig,'score_difference':score-orig,'status':np.where(eligible,'historical_migration_inference_rechecked','abstained_no_observed_features')})
out.to_csv(W/'historical_transfer_score_recheck.csv',index=False,encoding='utf-8-sig')
meta={'scope':'inference-only recheck of saved INM_transfer_v0.1_exploratory; not original GitHub model and not new training',
 'history_root':str(H),'model_sha256':sha(H/'trained_model.joblib'),'historical_files_sha256_checks':checks,
 'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'sklearn':sklearn.__version__,
 'rows':len(x),'columns':len(x.columns),'scored':int(eligible.sum()),'abstained':int((~eligible).sum()),'duplicate_gene_ids':int(x.index.duplicated().sum()),
 'finite_score_max_absolute_error':error,'same_finite_mask':True,'matches_within_1e_minus_12':True,
 'model_type':type(fit['estimator']).__name__,'estimator_params':fit['estimator'].get_params(),
 'imputer_params':fit['imputer'].get_params(),'scaler_params':fit['scaler'].get_params(),'training_gene_count_stored':fit['train_gene_count'],
 'variant':bundle['variant'],'interpretation':bundle['interpretation'],'source_group':bundle['source_group'],
 'historical_status_counts':old.prediction_status.value_counts().to_dict(),'training_performed':False,'sealed_labels_opened':False}
(W/'historical_transfer_recheck.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2,default=str),encoding='utf-8')
print(json.dumps({k:v for k,v in meta.items() if k not in ['historical_files_sha256_checks','imputer_params','scaler_params','estimator_params']},ensure_ascii=True,indent=2),flush=True)
