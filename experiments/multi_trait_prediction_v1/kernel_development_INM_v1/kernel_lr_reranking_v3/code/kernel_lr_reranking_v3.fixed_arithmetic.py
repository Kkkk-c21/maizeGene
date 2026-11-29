from pathlib import Path
import os,json,sys,hashlib,warnings,time,platform
os.environ['OMP_NUM_THREADS']='1'
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import numpy as np,pandas as pd,scipy,sklearn,joblib
from scipy import sparse
from scipy.stats import rankdata
from sklearn.pipeline import Pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from sklearn.exceptions import ConvergenceWarning
warnings.filterwarnings('error',category=ConvergenceWarning)

PROJECT=Path(r'D:\cyq\maizeGene')
B=PROJECT/'experiments/multi_trait_prediction_v1/kernel_development_INM_v1'
V1=B/'candidate_ranking_20261125_v1'
V2=B/'kernel_evidence_reranking_v2/recovered_run_20261125_v3'
O=B/'kernel_lr_reranking_v3'
for d in ['audit','code','cache','validation','tables','models','logs','checkpoints']:(O/d).mkdir(parents=True,exist_ok=True)
def put(p,s):
    b=s.encode('utf-8') if isinstance(s,str) else s
    if p.exists():
        if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
    else:
        with p.open('xb') as f:f.write(b)
def js(p,v):put(p,json.dumps(v,indent=2,allow_nan=False))
def save(p,v):put(p,v.to_csv(index=False,float_format='%.17g'))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(4*1024*1024),b''):h.update(chunk)
    return h.hexdigest()
put(O/'code/kernel_lr_reranking_v3.fixed_arithmetic.py',Path(__file__).read_bytes())
SEED=20261125;CGRID=[.01,.1,1.];NDRAW=3;KVALUES=[20,50,100,500,1000]
protocol={
 'labels':{'positive':'62 provided known kernel genes;45 outer-train /17 heldout','reliable_negatives_available':False,'unlabeled':'Original30904 nonseed network nodes. No claim of true negative status','PU_design':'Case-control/bagged supervised PU contrast, not unbiased PU-risk estimation.450U/45P,3 independent draws per outer split; all62 excluded from every U sample. class_weight=balanced; no biological prevalence assumed'},
 'reuse':'Existing binary full-network CSR/node order, v2 expression scores and strict candidate/seed mappings, exact100 v1 splits. Existing annotation identifiers reconstructed deterministically from v2 sources because v2 did not persist its binary functional matrix. No new datasets/network construction/downloads',
 'feature_names':['network_degree_normalized_neighbor','expression_relative_grain_logFPKM','functional_MFCC_Domain_cosine'],
 'leakage_controls':['Outer test17 never used for feature seed profiles, IDF, imputation, scaling, C selection or U training','N/F profiles rebuilt using current training seeds only; functional IDF fit to those training seeds only','Training-positive self contribution removed from functional centroid; training N seed denominator reduced by1 (selfloops already0). IDF uses only training rows','Every inner3-fold validation with15 positive/150U rederives seed profiles from30 inner-training positive IDs; inner positives absent from their features','Median imputation and StandardScaler fit only current model training rows; no missingness indicators or direct target annotations','Three fixed feature columns; no BP/descriptions/GWAS or trait text'],
 'LR':{'penalty':'l2','solver':'liblinear','fit_intercept':True,'intercept_scaling':1,'class_weight':'balanced','C_grid':CGRID,'max_iter':1000,'tol':1e-6,'random_state':SEED,'selection':'Mean inner3-fold PU validation AP; ties choose smallerC; no outer labels consulted','sample_ratio_U_to_P':10,'n_independent_draws':NDRAW,'ensemble_score':'Arithmetic mean of3 decision_function logits. PU contrast association score, not calibrated biological probability'},
 'evaluation':{'outer_repeats':100,'train_positive':45,'test_positive':17,'universe':'All30966 network nodes except45 training seeds (30921), heldout17 retained; other known genes are all accounted for by45/17','metrics':['Recall@'+str(k) for k in KVALUES]+['AP'],'ties':'Expected Recall across exact boundary ties; grouped tie-aware AP; integer lexical hits also saved','baseline_N_NF':'v2 percentile-N and mean(N-percentile,F-percentile), with missingF neutral.5; verify old metric agreement','random':'Exact v1 random RNG reconstruction, extended to20/50','degree_control':'Raw degree and within floor(4log2degree) bins shuffled NF and LR scores; no labels in shuffle'},
 'adoption_rule_predeclared':{'compare':'LR ensemble vsNF','requires':['mean R500 gain>=.02','paired R500 wins>=60%','meanAP>=NF','meanR1000>=NF-.005','meanR20>=NF-.005 and meanR50>=NF-.005','all3 U draw models have meanR500>NF and meanAP>=NF','ensemble R500/AP exceed degree-matched LR null'],'if_fail':'Retain v2 NF; final LR output exploratory'},
 'limitations':['Unlabeled controls may contain real positives, annotation/seed curation bias remains','Repeated splits overlap, internal comparison not independent external validation','Expression sample independence from INM unconfirmed: all LR results are exploratory; no deployment','Parameter search is nested PU contrast selection, not biological probability calibration']}
js(O/'audit/predeclared_protocol.json',protocol)
input_paths=[V1/'cache/full_binary_undirected_no_selfloops.npz',V1/'cache/node_order.txt',V1/'validation/splits_100.json',V2/'audit/evidence_coverage_all_nodes.csv',V2/'audit/seed_feature_links.csv',V2/'tables/kernel_candidates_all_evidence_reranking_v2.csv',V2/'validation/per_repeat_metrics.csv',PROJECT/'data/maizegdb/relationships/edges_gene_domain.csv',PROJECT/'data/maizegdb/relationships/edges_gene_go.csv',PROJECT/'data/maizegdb/supplementary/go/B73_v5_GO.out',B/'inputs/62kernel.txt']
hashes={str(p):sha(p) for p in input_paths};js(O/'audit/input_hashes.json',hashes)
names=np.array((V1/'cache/node_order.txt').read_text().splitlines());n=len(names);idx={g:i for i,g in enumerate(names)}
known=(B/'inputs/62kernel.txt').read_text().splitlines();ki=np.array([idx[g] for g in known])
splits=json.loads((V1/'validation/splits_100.json').read_text());assert len(splits)==100
A=sparse.load_npz(V1/'cache/full_binary_undirected_no_selfloops.npz');assert A.shape==(n,n) and A.diagonal().sum()==0
degree=A.sum(axis=1).A1;ir=np.zeros(n);ir[degree>0]=1/np.sqrt(degree[degree>0])
cov=pd.read_csv(V2/'audit/evidence_coverage_all_nodes.csv',keep_default_na=True).set_index('gene_id_original').reindex(names)
E=cov.expression_score.to_numpy(float);assert np.isfinite(E).sum()==17140
vindex={v:i for i,v in enumerate(cov.gene_id_b73v5.fillna('')) if v}
fcache=O/'cache/v2_binary_functional_identifiers.npz'
if fcache.exists():X=sparse.load_npz(fcache)
else:
    dom=pd.read_csv(PROJECT/'data/maizegdb/relationships/edges_gene_domain.csv',usecols=['start_id','end_id']).drop_duplicates()
    go=pd.read_csv(PROJECT/'data/maizegdb/relationships/edges_gene_go.csv',usecols=['start_id','end_id']).drop_duplicates()
    rg=pd.read_csv(PROJECT/'data/maizegdb/supplementary/go/B73_v5_GO.out',sep='\t',usecols=['qpid','ontology','goid'],dtype=str)
    rg=rg[rg.ontology.isin(['MF','CC'])].copy();rg['start_id']=rg.qpid.str.replace(r'_P\d+$','',regex=True);rg['end_id']='GO:'+rg.goid.str.zfill(7)
    safe=go.merge(rg[['start_id','end_id']].drop_duplicates(),on=['start_id','end_id'],validate='one_to_one')
    pairs=pd.concat([dom.assign(feature='DOMAIN:'+dom.end_id),safe.assign(feature='GO_MFCC:'+safe.end_id)])
    pairs=pairs[pairs.start_id.isin(vindex)].drop_duplicates(['start_id','feature']);terms=sorted(pairs.feature.unique());ti={t:i for i,t in enumerate(terms)}
    X=sparse.csr_matrix((np.ones(len(pairs)),(pairs.start_id.map(vindex),pairs.feature.map(ti))),shape=(n,len(terms)))
    sparse.save_npz(fcache,X);put(O/'cache/functional_vocabulary.txt','\n'.join(terms)+'\n')
assert X.shape==(30966,7008) and np.array_equal(np.diff(X.indptr)>0,cov.function_available.to_numpy(bool))
fcover=np.diff(X.indptr)>0;pool=np.flatnonzero(~np.isin(np.arange(n),ki));assert len(pool)==30904
bins=np.full(n,-1,int);bins[degree>0]=np.floor(4*np.log2(degree[degree>0])).astype(int)

def features(P):
    """Return candidate features and separate leave-self-out training-positive rows."""
    P=np.array(P,dtype=int);m=len(P)
    N=ir*np.asarray(A[:,P].dot(ir[P])).ravel()/m
    freq=np.asarray((X[P]>0).sum(axis=0)).ravel();idf=np.log((1+m)/(1+freq))+1
    W=X.multiply(idf).tocsr();norm=np.sqrt(W.multiply(W).sum(axis=1)).A1;inv=np.zeros(n);inv[fcover]=1/norm[fcover]
    Q=sparse.diags(inv).dot(W).tocsr();S=Q[P].sum(axis=0).A1;sn=np.linalg.norm(S);dots=Q.dot(S)
    F=np.full(n,np.nan)
    if sn>0:F[fcover]=Q.dot(S/sn)[fcover]
    z=np.column_stack([N,E,F]);train=z[P].copy();train[:,0]*=m/(m-1)
    avail=fcover[P];loo_sq=sn*sn-2*dots[P[avail]]+1
    assert (loo_sq>0).all()
    train[avail,2]=np.maximum(dots[P[avail]]-1,0)/np.sqrt(loo_sq)
    return z,train
def percent(a):
    m=np.isfinite(a);r=np.full(len(a),.5)
    if m.any():r[m]=rankdata(a[m])/(int(m.sum())+1)
    return r
def baseline(z,ids):
    N=percent(z[ids,0]);return N,(N+percent(z[ids,2]))/2
def evaluate(score,ids,test):
    assert np.isfinite(score).all();y=np.isin(ids,test).astype(int);assert y.sum()==17
    order=np.lexsort((names[ids],-score));s=score[order];yy=y[order];cum=yy.cumsum()
    ends=np.r_[np.flatnonzero(s[1:]!=s[:-1]),len(s)-1];hits=np.diff(np.r_[0,cum[ends]])
    result={'AP':float(np.sum(hits/17*cum[ends]/(ends+1)))}
    for k in KVALUES:
        cut=s[k-1];lo=np.searchsorted(-s,-cut,'left');hi=np.searchsorted(-s,-cut,'right');above=int(cum[lo-1]) if lo else 0
        expected=float(above+(k-lo)*(cum[hi-1]-above)/(hi-lo))
        result['Recall@'+str(k)]=expected/17;result['expected_hits@'+str(k)]=expected;result['lexical_hits@'+str(k)]=int(cum[k-1])
    return result
def pipe(C):
    return Pipeline([('imputer',SimpleImputer(strategy='median')),('scaler',StandardScaler()),('lr',LogisticRegression(C=C,penalty='l2',solver='liblinear',class_weight='balanced',max_iter=1000,tol=1e-6,random_state=SEED))])
def fit_model(P,U,z,lo,C):
    assert not set(P)&set(U) and not set(ki)&set(U)
    train=np.vstack([lo,z[U]]);y=np.r_[np.ones(len(P),int),np.zeros(len(U),int)]
    mdl=pipe(C);mdl.fit(train,y);return mdl
def prepare_inner(P,repeat):
    folds=np.array_split(np.random.default_rng(np.random.SeedSequence([SEED,repeat,700])).permutation(P),3);out=[]
    for j,validationP in enumerate(folds):
        trainP=np.array([i for i in P if i not in set(validationP)],int);z,lo=features(trainP)
        out.append((trainP,validationP,z,lo))
    return out
def tune_fit(P,repeat,z,lo,inner):
    models=[];pred=[];details=[];cv=[];samples=[]
    for draw in range(NDRAW):
        rng=np.random.default_rng(np.random.SeedSequence([SEED,repeat,draw,800]));U=rng.choice(pool,size=10*len(P),replace=False)
        assert not set(U)&set(ki);samples.append({'draw':draw+1,'unlabeled_ids':names[U].tolist()})
        uf=np.array_split(rng.permutation(U),3);cmeans=[]
        for C in CGRID:
            aps=[]
            for j,(ip,vp,iz,ilo) in enumerate(inner):
                iu=np.concatenate([uf[k] for k in range(3) if k!=j]);vu=uf[j]
                mdl=fit_model(ip,iu,iz,ilo,C);testrows=np.r_[vp,vu]
                yy=np.r_[np.ones(len(vp)),np.zeros(len(vu))];ap=float(average_precision_score(yy,mdl.decision_function(iz[testrows])))
                aps.append(ap);cv.append({'repeat':repeat,'draw':draw+1,'C':C,'inner_fold':j+1,'PU_AP':ap})
            cmeans.append(float(np.mean(aps)))
        best=int(np.flatnonzero(np.array(cmeans)>=max(cmeans)-1e-12)[0]);C=CGRID[best]
        mdl=fit_model(P,U,z,lo,C);p=mdl.decision_function(z);assert np.isfinite(p).all()
        models.append(mdl);pred.append(p)
        details.append({'repeat':repeat,'draw':draw+1,'C':C,'inner_PU_AP':cmeans[best],'imputer_medians':mdl['imputer'].statistics_.tolist(),'scaler_mean':mdl['scaler'].mean_.tolist(),'scaler_scale':mdl['scaler'].scale_.tolist(),'standardized_coef':mdl['lr'].coef_[0].tolist(),'intercept':float(mdl['lr'].intercept_[0]),'n_positive':len(P),'n_unlabeled':len(U)})
    return np.column_stack(pred),models,details,cv,samples

prior=pd.read_csv(V2/'validation/per_repeat_metrics.csv')
print('Reused v2 evidence;3 input features; PU controls only, no reliable negatives',flush=True)
allmetrics=[];allcv=[];alldetails=[]
for split in splits:
    rep=split['repeat'];checkpoint=O/'checkpoints'/f'repeat_{rep:03d}.json'
    if checkpoint.exists():
        record=json.loads(checkpoint.read_text());allmetrics.extend(record['metrics']);allcv.extend(record['CV']);alldetails.extend(record['models']);continue
    started=time.time();P=np.array(split['train_indices']);test=np.array(split['test_indices']);assert not set(P)&set(test)
    assert len(P)==45 and len(test)==17 and set(P)|set(test)==set(ki)
    ids=np.flatnonzero(~np.isin(np.arange(n),P));z,lo=features(P);N,NF=baseline(z,ids)
    for m,s in [('N',N),('NF',NF)]:
        check=evaluate(s,ids,test);old=prior[(prior.repeat==rep)&(prior.method==m)].iloc[0]
        for key in ['Recall@100','Recall@500','Recall@1000','AP']:assert abs(check[key]-old[key])<1e-12,(rep,m,key)
    inner=prepare_inner(P,rep);pred,models,details,cv,samples=tune_fit(P,rep,z,lo,inner)
    score={'N':N,'NF':NF,'LR_PU':pred[ids].mean(axis=1),'Random':np.random.default_rng(np.random.SeedSequence([SEED,rep-1,99])).random(len(ids)),'Degree':degree[ids]}
    for j in range(NDRAW):score['LR_PU_draw'+str(j+1)]=pred[ids,j]
    for k,m in enumerate(['NF','LR_PU']):
        null=score[m].copy();rng=np.random.default_rng(np.random.SeedSequence([SEED,rep,900+k]))
        for group in np.unique(bins[ids]):
            loc=np.flatnonzero(bins[ids]==group);null[loc]=rng.permutation(null[loc])
        score['Degree_matched_'+m]=null
    rows=[{'repeat':rep,'method':m,'test_count':17,'candidate_count':len(ids),**evaluate(s,ids,test)} for m,s in score.items()]
    np.savez_compressed(O/'cache'/f'outer_LR_scores_{rep:03d}.npz',node_indices=ids,decision_scores=pred[ids])
    js(O/'checkpoints'/f'PU_samples_{rep:03d}.json',samples)
    record={'metrics':rows,'CV':cv,'models':details,'seconds':time.time()-started,'v2_baseline_agreement':True,'heldout_label_feature_mass':0}
    js(checkpoint,record);allmetrics.extend(rows);allcv.extend(cv);alldetails.extend(details)
    if rep%10==0:print('Completed',rep,'/100; last seconds',round(time.time()-started,2),flush=True)
metrics=pd.DataFrame(allmetrics);assert len(metrics)==1000
save(O/'validation/per_repeat_metrics.csv',metrics);save(O/'validation/inner_C_selection_metrics.csv',pd.DataFrame(allcv));js(O/'validation/model_parameters_by_repeat.json',alldetails)
keys=['Recall@'+str(k) for k in KVALUES]+['AP','expected_hits@20','expected_hits@50','lexical_hits@20','lexical_hits@50']
summary=metrics.groupby('method')[keys].agg(['mean','std']);summary.columns=['_'.join(x) for x in summary.columns];summary=summary.reset_index();save(O/'validation/summary_metrics.csv',summary)
means=metrics.groupby('method')[keys].mean();piv=metrics.pivot(index='repeat',columns='method',values='Recall@500');delta=piv.LR_PU-piv.NF
tests={'R500_gain_ge_.02':bool(delta.mean()>=.02),'paired_R500_win_ge_.60':bool((delta>1e-12).mean()>=.6),'AP_noninferior':bool(means.loc['LR_PU','AP']>=means.loc['NF','AP']),'R1000_noninferior':bool(means.loc['LR_PU','Recall@1000']>=means.loc['NF','Recall@1000']-.005),'R20_R50_noninferior':bool(all(means.loc['LR_PU','Recall@'+str(k)]>=means.loc['NF','Recall@'+str(k)]-.005 for k in [20,50])),'all_draws_mean_R500_AP_noninferior':bool(all(means.loc['LR_PU_draw'+str(j),'Recall@500']>means.loc['NF','Recall@500'] and means.loc['LR_PU_draw'+str(j),'AP']>=means.loc['NF','AP'] for j in [1,2,3])),'exceeds_degree_matched_null':bool(means.loc['LR_PU','Recall@500']>means.loc['Degree_matched_LR_PU','Recall@500'] and means.loc['LR_PU','AP']>means.loc['Degree_matched_LR_PU','AP'])}
selected='LR_PU' if all(tests.values()) else 'NF'
selection={'selected_method':selected,'LR_stably_better_than_NF':all(tests.values()),'tests':tests,'mean_R500_gain':float(delta.mean()),'paired_R500_win_fraction':float((delta>1e-12).mean()),'LR_exploratory_PU_not_biological_probability':True,'expression_independence_unconfirmed':True,'outer_validation_completed_before_final_fit':True}
js(O/'validation/method_selection.json',selection)
sensitivity=[]
for s in splits:
    rep=s['repeat'];rows=metrics[(metrics.repeat==rep)&metrics.method.str.match('LR_PU_draw[123]$')]
    sensitivity.append({'repeat':rep,**{'draw_SD_'+key:float(rows[key].std()) for key in ['Recall@20','Recall@50','Recall@500','AP']}})
save(O/'validation/PU_background_sensitivity.csv',pd.DataFrame(sensitivity))
print('All outer evaluation complete; selected',selected,'; starting final62-positive fits',flush=True)

# Only now build the final all62-seed LR profiles and three PU models.
tab=pd.read_csv(V2/'tables/kernel_candidates_all_evidence_reranking_v2.csv',float_precision='round_trip',keep_default_na=False)
ids=np.array([idx[g] for g in tab.gene_id_original]);z,lo=features(ki)
assert np.allclose(z[ids,0],tab.network_score.to_numpy(float),atol=1e-15)
assert np.allclose(z[ids,2],pd.to_numeric(tab.function_score,errors='coerce'),equal_nan=True,atol=1e-12)
inner=prepare_inner(ki,1001);pred,models,details,cv,samples=tune_fit(ki,1001,z,lo,inner)
for j,mdl in enumerate(models):joblib.dump(mdl,O/'models'/f'final_PU_draw{j+1}.joblib')
js(O/'models/final_model_parameters.json',details);js(O/'models/final_U_samples.json',samples);save(O/'models/final_inner_C_selection.csv',pd.DataFrame(cv))
out=tab[['gene_id_original','gene_id_b73v5','mapping_status','mapping_source','original_rank','network_score','expression_score','function_score','expression_available','function_available','rank_NF','score_NF','network_source','expression_source','function_source','is_known_seed']].copy()
out['rank_v2_NF']=out.rank_NF;out['LR_PU_score']=pred[ids].mean(axis=1);out['LR_PU_draw_score_SD']=pred[ids].std(axis=1,ddof=1)
for j in range(NDRAW):out['LR_PU_draw'+str(j+1)+'_score']=pred[ids,j]
order=np.lexsort((out.gene_id_original.to_numpy(),-out.LR_PU_score.to_numpy()));ranks=np.empty(len(out),int);ranks[order]=np.arange(1,len(out)+1);out['rank_LR_PU']=ranks
out['selected_method']=selected;out['final_rank']=out.rank_LR_PU if selected=='LR_PU' else out.rank_v2_NF
out['selected_score']=out.LR_PU_score if selected=='LR_PU' else out.score_NF
out['LR_score_definition']='mean3PU_L2LR_decision_logits_not_biological_probability';out['LR_evidence_status']='exploratory_expression_independence_unconfirmed';out['label_design']='known_positive_vs_sampled_unlabeled_not_true_negatives'
out=out.sort_values('final_rank');assert len(out)==30904 and out.gene_id_original.is_unique and not out.is_known_seed.any()
save(O/'tables/kernel_candidates_all_lr_v3.csv',out)
accepted=out[out.gene_id_b73v5.ne('')].copy();assert len(accepted)==25229 and accepted.gene_id_b73v5.is_unique
accepted['rank_within_v5_subset']=np.arange(1,len(accepted)+1);save(O/'tables/MaizeGene_kernel_candidates_v5_lr_v3.csv',accepted)
for K in [20,50,100,500,1000]:
    save(O/'tables'/f'kernel_Top{K}_selected_all_original.csv',out.head(K));save(O/'tables'/f'MaizeGene_kernel_Top{K}_selected_v5.csv',accepted.head(K))
save(O/'tables/kernel_candidates_unmapped_v3.csv',out[out.gene_id_b73v5.eq('')])
js(O/'audit/environment.json',{'python':sys.version,'executable':sys.executable,'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'sklearn':sklearn.__version__,'CPU_only':True,'thread_limit':1})
assert all(sha(Path(p))==h for p,h in hashes.items())
report='''# Kernel L2-logistic PU reranking v3

No reliable biological negative labels are available in the supplied62-seed/v2 evidence. All other network nodes are UNLABELED, never called genuine negatives. Each outer split uses45 known positives and450 sampled U with balanced LR loss.17 tests and all62 known IDs are excluded from U;3 independent draws assess sensitivity. Imbalanced U may contain true kernel genes. No class prior, SCAR/SAR assumption or biological posterior is estimated.

Only3 input features reused from v2 (N,E,F). Expression raw per-node values/missingness are reused directly. The unweighted full graph/node order and100 splits are unchanged; no network propagation/model rerun. V2 did not persist its binary functional matrix, so the exact same Domain+GO-MF/CC identifier projection was restored from existing local annotation files and cached here. No BP, descriptions, target annotations, GWAS or new data used. Profiles and functional IDF are fitted to current training positive IDs only. Training-positive functional self-similarity is removed analytically; selfloops are already0. LR uses median imputation and standard scaling fitted inside each training partition.3-fold C selection uses only outer training45P/450U, with new30-P profiles in each inner fold. Inner validation PU AP guides C, not heldout17 or final-network ranks.3 draws' decision logits are averaged, not probabilities of biological function.

N/NF match prior v2 at R100/500/1000/AP to1e-12 in all100 folds. New R20/R50 and grouped-AP evaluated on the exact same full30921-node test universe. Expected Recall handles boundary ties; lexical integer counts separately saved. Degree-matched controls shuffle scores within fixed degree bins without labels.100 split repetitions overlap and are not100 independent external studies. Expression source independence from INM remains unverified; LR is exploratory even if internal selection passes. Annotation/seed ascertainment and incomplete labels remain limitations.

Selection:
'''+json.dumps(selection,indent=2)+'\n\nMetrics (mean/SD; Recall fractions):\n```\n'+summary.to_csv(index=False)+'\n```\n\nPU sensitivity (mean splitwise SD over3draws):\n'+pd.DataFrame(sensitivity).drop(columns='repeat').mean().to_json(indent=2)+'''

All outer evaluation completed before final62-positive profiles/fits. Final C still uses inner CV of62P/620U per draw, not outer test performance. All30904 nonseed candidates retained;25229 previously audited strict v5 mappings reused unchanged. Tables include N original rank, NF rank, LR rank, selected rank, individual draw scores and sources. TopK all-original and mapped-subset universes are separate. Score ties broken by originalID ascending with fixedK. No website/server/Neo4j/jxcgj/v1/v2 modifications. All inputs rehashed unchanged at completion.
'''
put(O/'validation_summary.md',report)
js(O/'audit/delivery_status.json',{'state':'COMPLETE','outer_splits':100,'n_candidates':len(out),'v5_candidates':len(accepted),'selected_method':selected,'known_seeds_in_output':0,'new_feature_count':3,'LR_is_PU_exploratory':True})
js(O/'audit/output_hashes.json',{str(p.relative_to(O)):sha(p) for p in O.rglob('*') if p.is_file() and p.name!='output_hashes.json' and 'logs' not in p.parts})
print(summary[['method']+[k+'_mean' for k in ['Recall@20','Recall@50','Recall@100','Recall@500','Recall@1000','AP','expected_hits@20','expected_hits@50']]].to_string(index=False),flush=True)
print(json.dumps(selection),flush=True);print('COMPLETE',O,flush=True)
