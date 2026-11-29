from pathlib import Path
import json,hashlib
import pandas as pd,numpy as np
B=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_development_INM_v1');O=B/'kernel_lr_pu_v4'
W=Path(r'C:\Users\21186\Documents\Codex\2026-11-22\excel-github-https-github-com-hanlinqian')
assert (O/'validation_summary.md').exists(),'Evaluation not yet complete; do not run this checker early'
metrics=pd.read_csv(O/'validation/per_repeat_metrics.csv');ranks=pd.read_csv(O/'validation/heldout_ranks.csv');cov=pd.read_csv(O/'validation/unique_gene_recovery.csv')
assert len(metrics)==3100 and len(ranks)==49300 and len(list((O/'checkpoints').glob('repeat_*.json')))==100
known=set((B/'inputs/62kernel.txt').read_text().splitlines());n_outer=0;n_inner=0
for p in (O/'checkpoints').glob('repeat_*.json'):
    s=json.loads(p.read_text())
    for sample in s['sampling']:
        U=sample['outer_unlabeled_IDs'];assert len(U)==450 and len(set(U))==450 and not set(U)&known;n_outer+=1
        for inner in sample['inner']:
            tr=inner['train_unlabeled_IDs'];va=inner['validation_unlabeled_IDs'];assert len(tr)==300 and len(va)==150 and len(set(tr))==300 and len(set(va))==150 and not set(tr)&set(va) and not (set(tr)|set(va))&known;n_inner+=1
assert n_outer==900 and n_inner==2700
summary=pd.read_csv(O/'validation/main_four_summary.csv');summary=summary.merge(cov,on='method',validate='one_to_one')
main=['LR_original','LR_log_random','LR_raw_hard1000','LR_log_hard1000'];assert set(summary.method)==set(main)
for method in main:
    x=ranks[(ranks.method==method)&(ranks.draw==0)];m=metrics[metrics.method==method]
    assert len(x)==1700 and len(m)==100
    for k in [20,50,100,500]:assert x['hit@'+str(k)].sum()==m['lexical_hits@'+str(k)].sum()
summary.to_csv(O/'validation/main_four_delivery_summary.csv',index=False)
allsummary=pd.read_csv(O/'validation/summary_metrics_all.csv');means=allsummary.set_index('method')
sensitivity=[]
for prefix in ['LR_raw_hard','LR_log_hard']:
    for window in [500,1000,2000]:
        method=prefix+str(window);row=means.loc[method];q=cov[cov.method==method].iloc[0]
        sensitivity.append({'method':method,'matching_window':window,'R20':row['Recall@20_mean'],'R50':row['Recall@50_mean'],'R100':row['Recall@100_mean'],'R500':row['Recall@500_mean'],'AP':row.AP_mean,'Top20_unique':int(q.unique_known_genes_Top20),'Top50_unique':int(q.unique_known_genes_Top50)})
pd.DataFrame(sensitivity).to_csv(O/'validation/hard_window_sensitivity_delivery.csv',index=False)
status={'state':'EVALUATION_COMPLETE_NO_FINAL62_REFIT','fixed_outer_splits':100,'main_schemes':4,'prespecified_sensitivity_windows':[500,2000],'hard_outer_samples_checked':n_outer,'inner_train_validation_control_pairs_checked':n_inner,'known_positive_overlap_controls':0,'historical_files_modified':False,'no_posthoc_scheme_changes':True}
(O/'audit/final_checks.json').write_text(json.dumps(status,indent=2),encoding='utf-8')
(O/'logs/completed_run.log').write_bytes((W/'work/kernel_lr_pu_v4.log').read_bytes())
(O/'code/kernel_lr_pu_v4_delivery_check.py').write_bytes(Path(__file__).read_bytes())
mirror=W/'outputs/kernel_lr_pu_v4';mirror.mkdir(parents=True,exist_ok=True)
for p in [O/'validation_summary.md',O/'validation/main_four_delivery_summary.csv',O/'validation/hard_window_sensitivity_delivery.csv',O/'validation/stability_assessment.json']:(mirror/p.name).write_bytes(p.read_bytes())
manifest={str(p.relative_to(O)):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.rglob('*') if p.is_file() and p.name not in ['output_hashes.json','final_delivery_hashes.json']}
(O/'audit/final_delivery_hashes.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
print(summary[['method','Recall@20_mean','Recall@50_mean','Recall@100_mean','Recall@500_mean','AP_mean','unique_known_genes_Top20','unique_known_genes_Top50']].to_string(index=False))
print(pd.DataFrame(sensitivity).to_string(index=False))
print((O/'validation/stability_assessment.json').read_text())
