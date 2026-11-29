from pathlib import Path
import os,json,sys,hashlib,ast,warnings,time
os.environ['OMP_NUM_THREADS']='1'
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import numpy as np,pandas as pd,scipy,sklearn
from scipy import sparse
from sklearn.pipeline import Pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from sklearn.exceptions import ConvergenceWarning
warnings.filterwarnings('error',category=ConvergenceWarning)

B=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_development_INM_v1')
V1=B/'candidate_ranking_20261125_v1';V2=B/'kernel_evidence_reranking_v2/recovered_run_20261125_v3';V3=B/'kernel_lr_reranking_v3';O=B/'kernel_lr_pu_v4'
for d in ['audit','code','validation','checkpoints','scores','logs']:(O/d).mkdir(parents=True,exist_ok=True)
def put(p,s):
    b=s.encode('utf-8') if isinstance(s,str) else s
    if p.exists():
        if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
    else:
        with p.open('xb') as f:f.write(b)
def clean(x):
    if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple,np.ndarray)):return [clean(v) for v in x]
    if isinstance(x,np.generic):x=x.item()
    if isinstance(x,float) and not np.isfinite(x):return None
    return x
def js(p,x):put(p,json.dumps(clean(x),indent=2,allow_nan=False))
def csv(p,x):put(p,x.to_csv(index=False,float_format='%.17g'))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(4*1024*1024),b''):h.update(chunk)
    return h.hexdigest()
put(O/'code/kernel_lr_pu_v4.py',Path(__file__).read_bytes())
SEED=20261125;CGRID=[.01,.1,1.];KVALUES=[20,50,100,500,1000]
SCHEMES=[('LR_log_random',True,0),('LR_raw_hard1000',False,1000),('LR_log_hard1000',True,1000),('LR_raw_hard500',False,500),('LR_log_hard500',True,500),('LR_raw_hard2000',False,2000),('LR_log_hard2000',True,2000)]
MAIN=['LR_original','LR_log_random','LR_raw_hard1000','LR_log_hard1000']
protocol={
 'status':'Prespecified exploratory head-ranking study; no adaptation after any outer results',
 'main_four':MAIN,'reference':'Exact cached v3 LR score ensemble and N/NF recorded validation; same10045/17 splits',
 'evidence':'Exactly3v3 inputs. Cached full binary network and cached functional identifier projection; v2 expression score/missingness reused. No datasets downloaded/rebuilt. No final62-gene refit or website table generated in this head-ranking study',
 'PU':'45P/450U,3draws; all62 known positive IDs excluded from U. No verified true negatives; matching may increase hidden-positive contamination. No contamination fraction claimed. Wider matching windows and independent draws assess sensitivity, not prove purity',
 'log_transform':'N -> log1p(N/s); s=median strictly positive leave-self-out N scores among current training positives, fallback1 if no positives. Fit s separately in each inner30P and outer45P; never use heldout features/distribution to set s. E/F unchanged',
 'hard_sampling':{'distance':'Euclidean in [log1p(N/s),log1p(node_degree)], each dimension centered/scaled using current training positives only (zeroSD->1). Training-positive N is leave-self-out; pool N profile uses only current train seeds. No E/F or labels used for matching','main_nearest_pool':1000,'sensitivity_nearest_pools':[500,2000],'sampling':'For each training positive randomly choose10distinct U from nearestK pool; no replacement globally within draw. Candidate distances ordered by distance then originalID. All62 excluded globally. Shared U samples across compressed/raw variants and shared seeds across windows','inner':'Features/prototype/IDF fit30innerP only; sample300trainU (10perP) then150valU (5per same30P), disjoint. Inner15P never used as sampling targets. K distance ranking determined from30P only','outer':'450U sampled using45P only. Exclude17outertests from alltrain/profile/U/tuning roles. Existing graph is transductive, no target labels on test nodes'},
 'sensitivity':'Window500/2000 only fixed robustness comparisons, never alternative selection targets.3draws per window for raw/compressed hard variants. No posthoc selection of pool size',
 'LR':{'solver':'liblinear','penalty':'l2','C_grid':CGRID,'inner_folds':3,'C_selection':'mean3fold PU AP, ties smallerC','class_weight':'balanced','tol':1e-6,'max_iter':1000,'same_as_v3':True,'imputation_scaling':'Median and StandardScaler fit current training rows after optional log transformation, inner and outer separately','features':3,'ensemble':'mean3decision logits, not biological probability'},
 'validation':'Recall@20/50/100 primary; also500/AP. Expected-tie recall plus lexical counts, heldout ranks, unique recovered knownIDs. N/NF/v3LR paired same splits.100splits overlap and were used in prior research; this is exploration not independent confirmatory validation',
 'adoption_gate_fixed':{'against':'NF','requires':['meanR50 gain>=.01','R50wins>=60/100','R20noninferior','R100 and AP>=NF','Top50unique known gene coverage>=NF','all3draw meanR50>=NF','hard1000 gains must remain positiveR50 under both500and2000windows'],'otherwise':'RetainNF. No final production-model selection or deployment'},
 'limitations':['Expression source independence fromINM unverified; allLRresults exploratory','Matching controls are unlabeled, possible real positives. Do not filter by functional similarity or treat absent expression asnegative','No causal claim from internal recall; no biological probability calibration']}
js(O/'audit/predeclared_protocol.json',protocol)
source_path=V3/'code/kernel_lr_reranking_v3.fixed_arithmetic.py';source=source_path.read_text()
# Reuse only these pure function definitions; never execute v3's training program.
tree=ast.parse(source);functions=[node for node in tree.body if isinstance(node,ast.FunctionDef) and node.name in ['features','evaluate','pipe']]
assert len(functions)==3
exec(compile(ast.Module(body=functions,type_ignores=[]),str(source_path),'exec'),globals())
names=np.array((V1/'cache/node_order.txt').read_text().splitlines());n=len(names);idx={g:i for i,g in enumerate(names)}
known=(B/'inputs/62kernel.txt').read_text().splitlines();ki=np.array([idx[g] for g in known]);pool=np.flatnonzero(~np.isin(np.arange(n),ki))
assert len(pool)==30904
A=sparse.load_npz(V1/'cache/full_binary_undirected_no_selfloops.npz');degree=A.sum(axis=1).A1;ir=np.zeros(n);ir[degree>0]=1/np.sqrt(degree[degree>0])
X=sparse.load_npz(V3/'cache/v2_binary_functional_identifiers.npz');fcover=np.diff(X.indptr)>0
cov=pd.read_csv(V2/'audit/evidence_coverage_all_nodes.csv').set_index('gene_id_original').reindex(names);E=cov.expression_score.to_numpy(float)
splits=json.loads((V1/'validation/splits_100.json').read_text());old=pd.read_csv(V3/'validation/per_repeat_metrics.csv')
paths=[source_path,V1/'validation/splits_100.json',V1/'cache/full_binary_undirected_no_selfloops.npz',V3/'cache/v2_binary_functional_identifiers.npz',V2/'audit/evidence_coverage_all_nodes.csv',V3/'validation/per_repeat_metrics.csv',V3/'tables/kernel_candidates_all_lr_v3.csv',V2/'tables/kernel_candidates_all_evidence_reranking_v2.csv']
hashes={str(p):sha(p) for p in paths};js(O/'audit/input_hashes.json',hashes)

def positive_scale(lo):
    p=lo[:,0];p=p[p>0];return float(np.median(p)) if len(p) else 1.
def transform(a,log,scale):
    if not log:return a
    b=a.copy();b[:,0]=np.log1p(b[:,0]/scale);return b
def matching_order(P,z,lo):
    scale=positive_scale(lo)
    p=np.column_stack([np.log1p(lo[:,0]/scale),np.log1p(degree[P])])
    u=np.column_stack([np.log1p(z[pool,0]/scale),np.log1p(degree[pool])])
    sd=p.std(axis=0);sd[sd==0]=1.;p=p/sd;u=u/sd
    orders=[]
    for point in p:
        dist=np.sum((u-point)**2,axis=1)
        # The pool excludes allknown62; test nodes never enter distance selection.
        order=np.lexsort((names[pool],dist))[:2000];orders.append(pool[order])
    return np.array(orders)
def matched_sample(order,window,draw,repeat,inner_index):
    rng=np.random.default_rng(np.random.SeedSequence([SEED,repeat,draw,1100+inner_index]))
    used=set();train=[];val=[]
    for j in rng.permutation(len(order)):
        choices=np.array([i for i in order[j,:window] if i not in used],int)
        assert len(choices)>=10
        chosen=rng.choice(choices,10,replace=False);used.update(chosen);train.extend(chosen.tolist())
    if inner_index>0:
        # Inner validation U is drawn from the SAME training-positive context,
        # never by matching the15validation positives.
        for j in rng.permutation(len(order)):
            choices=np.array([i for i in order[j,:window] if i not in used],int);assert len(choices)>=5
            chosen=rng.choice(choices,5,replace=False);used.update(chosen);val.extend(chosen.tolist())
    assert len(train)==len(set(train)) and not set(train)&set(ki) and not set(train)&set(val)
    return np.array(train,int),np.array(val,int)
def fit(P,U,z,lo,log,C):
    assert not set(P)&set(U) and not set(ki)&set(U)
    scale=positive_scale(lo);a=np.vstack([transform(lo,log,scale),transform(z[U],log,scale)])
    y=np.r_[np.ones(len(P),int),np.zeros(len(U),int)]
    model=pipe(C);model.fit(a,y);return model,scale
def rank_rows(score,ids,T,repeat,method,draw=0):
    order=np.lexsort((names[ids],-score));r=np.empty(len(ids),int);r[order]=np.arange(1,len(ids)+1)
    loc=np.searchsorted(ids,T);assert np.array_equal(ids[loc],T)
    return [{'repeat':repeat,'method':method,'draw':draw,'gene_id_original':names[t],'rank':int(r[q]),**{'hit@'+str(k):bool(r[q]<=k) for k in KVALUES}} for t,q in zip(T,loc)]

allmetrics=[];allranks=[];allcv=[];allmodels=[];allcontrols=[];allsampling=[]
for split in splits:
    repeat=split['repeat'];cp=O/'checkpoints'/f'repeat_{repeat:03d}.json'
    if cp.exists():
        x=json.loads(cp.read_text());allmetrics.extend(x['metrics']);allranks.extend(x['ranks']);allcv.extend(x['CV']);allmodels.extend(x['models']);allcontrols.extend(x['control_summary']);allsampling.extend(x['sampling']);continue
    start=time.time();P=np.array(split['train_indices']);T=np.array(split['test_indices']);assert len(P)==45 and len(T)==17 and not set(P)&set(T)
    ids=np.flatnonzero(~np.isin(np.arange(n),P));z,lo=features(P);outerorder=matching_order(P,z,lo)
    pf=np.array_split(np.random.default_rng(np.random.SeedSequence([SEED,repeat,700])).permutation(P),3)
    inner=[]
    for j,vp in enumerate(pf):
        ip=np.array([i for i in P if i not in set(vp)],int);iz,ilo=features(ip)
        inner.append((ip,vp,iz,ilo,matching_order(ip,iz,ilo)))
    saved=json.loads((V3/'checkpoints'/f'PU_samples_{repeat:03d}.json').read_text())
    random_draws=[];hard_draws={w:[] for w in [500,1000,2000]}
    samples=[];control=[]
    for draw in range(3):
        rng=np.random.default_rng(np.random.SeedSequence([SEED,repeat,draw,800]));check=rng.choice(pool,450,replace=False)
        U=np.array([idx[g] for g in saved[draw]['unlabeled_ids']]);assert np.array_equal(U,check)
        uf=np.array_split(rng.permutation(U),3)
        random_draws.append((U,[(np.concatenate([uf[k] for k in range(3) if k!=j]),uf[j]) for j in range(3)]))
        for window in [500,1000,2000]:
            ou,_=matched_sample(outerorder,window,draw,repeat,0)
            ins=[matched_sample(it[4],window,draw,repeat,j+1) for j,it in enumerate(inner)]
            hard_draws[window].append((ou,ins))
            samples.append({'repeat':repeat,'window':window,'draw':draw+1,'outer_unlabeled_IDs':names[ou].tolist(),'inner':[{ 'train_unlabeled_IDs':names[u].tolist(),'validation_unlabeled_IDs':names[v].tolist()} for u,v in ins]})
            control.append({'repeat':repeat,'window':window,'draw':draw+1,'N_mean':float(z[ou,0].mean()),'N_median':float(np.median(z[ou,0])),'degree_median':float(np.median(degree[ou])),'F_mean':float(np.nanmean(z[ou,2])),'expression_coverage':float(np.isfinite(z[ou,1]).mean()),'unique_U':len(set(ou)),'hidden_positive_contamination':'unknown_not_measured'})
    rows=[];ranks=[];cv=[];model_details=[];ensembles=[]
    with np.load(V3/'cache'/f'outer_LR_scores_{repeat:03d}.npz') as oldz:
        assert np.array_equal(ids,oldz['node_indices']);original=oldz['decision_scores'].mean(axis=1)
    for m in ['N','NF','LR_PU']:
        rr=old[(old.repeat==repeat)&old.method.eq(m)].iloc[0].to_dict();rr['method']='LR_original' if m=='LR_PU' else m;rows.append(rr)
    ranks.extend(rank_rows(original,ids,T,repeat,'LR_original'))
    for method,log,window in SCHEMES:
        predictions=[]
        for draw in range(3):
            U,innerUs=random_draws[draw] if window==0 else hard_draws[window][draw]
            means=[]
            for C in CGRID:
                aps=[]
                for j,(ip,vp,iz,ilo,_) in enumerate(inner):
                    iu,vu=innerUs[j];assert len(iu)==300 and len(vu)==150
                    mdl,scale=fit(ip,iu,iz,ilo,log,C);q=np.r_[vp,vu];yy=np.r_[np.ones(len(vp)),np.zeros(len(vu))]
                    ap=float(average_precision_score(yy,mdl.decision_function(transform(iz[q],log,scale))))
                    aps.append(ap);cv.append({'repeat':repeat,'method':method,'draw':draw+1,'C':C,'inner_fold':j+1,'PU_AP':ap})
                means.append(float(np.mean(aps)))
            best=int(np.flatnonzero(np.array(means)>=max(means)-1e-12)[0]);C=CGRID[best]
            mdl,scale=fit(P,U,z,lo,log,C);score=mdl.decision_function(transform(z[ids],log,scale));assert np.isfinite(score).all();predictions.append(score)
            rows.append({'repeat':repeat,'method':method+'_draw'+str(draw+1),'test_count':17,'candidate_count':len(ids),**evaluate(score,ids,T)})
            ranks.extend(rank_rows(score,ids,T,repeat,method,draw+1))
            model_details.append({'repeat':repeat,'method':method,'draw':draw+1,'C':C,'log':log,'log_scale_fit_on_training_positive_only':scale,'inner_PU_AP':means[best],'median':mdl['imputer'].statistics_.tolist(),'scaler_mean':mdl['scaler'].mean_.tolist(),'scaler_scale':mdl['scaler'].scale_.tolist(),'coefs':mdl['lr'].coef_[0].tolist(),'intercept':float(mdl['lr'].intercept_[0])})
        pred=np.column_stack(predictions).mean(axis=1);ensembles.append(pred)
        rows.append({'repeat':repeat,'method':method,'test_count':17,'candidate_count':len(ids),**evaluate(pred,ids,T)})
        ranks.extend(rank_rows(pred,ids,T,repeat,method))
    np.savez_compressed(O/'scores'/f'repeat_{repeat:03d}.npz',node_indices=ids,ensemble_scores=np.column_stack(ensembles),methods=np.array([m for m,_,_ in SCHEMES]))
    record={'metrics':rows,'ranks':ranks,'CV':cv,'models':model_details,'control_summary':control,'sampling':samples,'seconds':time.time()-start}
    js(cp,record);allmetrics.extend(rows);allranks.extend(ranks);allcv.extend(cv);allmodels.extend(model_details);allcontrols.extend(control);allsampling.extend(samples)
    if repeat%10==0:print('Completed',repeat,'/100; seconds per last split',round(time.time()-start,2),flush=True)
metrics=pd.DataFrame(allmetrics);ranks=pd.DataFrame(allranks);assert len(metrics)==3100
csv(O/'validation/per_repeat_metrics.csv',metrics);csv(O/'validation/heldout_ranks.csv',ranks);csv(O/'validation/inner_C_selection.csv',pd.DataFrame(allcv));js(O/'validation/stored_model_parameters.json',allmodels);csv(O/'validation/control_summary.csv',pd.DataFrame(allcontrols));js(O/'validation/hard_U_IDs.json',allsampling)
keys=['Recall@20','Recall@50','Recall@100','Recall@500','AP'];summary=metrics.groupby('method')[keys].agg(['mean','std']);summary.columns=['_'.join(c) for c in summary.columns];summary=summary.reset_index();csv(O/'validation/summary_metrics_all.csv',summary)
main=summary[summary.method.isin(MAIN)].set_index('method').loc[MAIN].reset_index();csv(O/'validation/main_four_summary.csv',main)
coverage=[]
for method,x in ranks[ranks.draw==0].groupby('method'):
    coverage.append({'method':method,**{'unique_known_genes_Top'+str(k):x.loc[x['hit@'+str(k)],'gene_id_original'].nunique() for k in [20,50,100]},**{'actual_hits_Top'+str(k):int(x['hit@'+str(k)].sum()) for k in KVALUES}})
# N/NF recovered IDs are already available from the prior no-training audit.
prior_ranks=pd.read_csv(V3/'topk_low_recall_audit_20261125_v1/tables/heldout_gene_ranks_and_evidence_5100.csv')
for method in ['N','NF']:
    q=prior_ranks[prior_ranks.method==method];coverage.append({'method':method,**{'unique_known_genes_Top'+str(k):q.loc[q['hit@'+str(k)],'gene_id_original'].nunique() for k in [20,50,100]},**{'actual_hits_Top'+str(k):int(q['hit@'+str(k)].sum()) for k in KVALUES}})
coverage=pd.DataFrame(coverage);csv(O/'validation/unique_gene_recovery.csv',coverage)
means=metrics.groupby('method')[keys].mean();pairs=[]
for method in MAIN[1:]:
    for ref in ['N','NF','LR_original']:
        for key in keys:
            p=metrics.pivot(index='repeat',columns='method',values=key);delta=p[method]-p[ref]
            pairs.append({'method':method,'reference':ref,'metric':key,'mean_difference':delta.mean(),'wins':int((delta>1e-12).sum()),'ties':int((np.abs(delta)<=1e-12).sum()),'losses':int((delta< -1e-12).sum())})
csv(O/'validation/paired_comparisons.csv',pd.DataFrame(pairs))
gates=[]
for method in MAIN[1:]:
    p=metrics.pivot(index='repeat',columns='method',values='Recall@50');delta=p[method]-p.NF
    draw_ok=all(means.loc[method+'_draw'+str(j),'Recall@50']>=means.loc['NF','Recall@50'] for j in [1,2,3])
    window_ok=True
    if 'hard' in method:window_ok=all(means.loc[method.replace('1000',str(w)),'Recall@50']>means.loc['NF','Recall@50'] for w in [500,2000])
    tests={'R50gain_ge_.01':bool(delta.mean()>=.01),'R50wins_ge60':bool((delta>1e-12).sum()>=60),'R20_noninferior':bool(means.loc[method,'Recall@20']>=means.loc['NF','Recall@20']),'R100_AP_noninferior':bool(means.loc[method,'Recall@100']>=means.loc['NF','Recall@100'] and means.loc[method,'AP']>=means.loc['NF','AP']),'Top50_unique_coverage_noninferior':bool(coverage.set_index('method').loc[method,'unique_known_genes_Top50']>=coverage.set_index('method').loc['NF','unique_known_genes_Top50']),'all3draw_R50_noninferior':draw_ok,'both_fixed_sensitivity_windows_gain':window_ok}
    gates.append({'method':method,'stable_internal_improvement_gate_pass':all(tests.values()),'tests':tests,'paired_R50_wins':int((delta>1e-12).sum()),'mean_R50_gain':delta.mean()})
selection={'exploratory_only':True,'not_independent_confirmatory_validation':True,'schemes_frozen_before_validation':True,'gates':gates,'any_reliable_internal_gain':any(g['stable_internal_improvement_gate_pass'] for g in gates),'current_preferred_method':'NF' if not any(g['stable_internal_improvement_gate_pass'] for g in gates) else 'NF_pending_independent_validation_of_exploratory_gain','no_final62_refit_or_deployment':True}
js(O/'validation/stability_assessment.json',selection)
js(O/'audit/environment.json',{'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'sklearn':sklearn.__version__,'CPU_only':True})
assert all(sha(Path(p))==v for p,v in hashes.items())
report='# L2-LR PU v4: fixed head-ranking exploration\n\nProtocol saved before validation: audit/predeclared_protocol.json. All100original splits reused. Original LR/N/NF reference metrics cached; no baseline retraining, downloads, graph or raw evidence rebuilding. Three-feature definitions identical to v3. Inner seed profiles and functional IDF use30Ponly; outer45Ponly; self contribution excluded. Hard matching distances/scale never use15inner or17outer heldout positives. LogNscale uses training-positive values only. Imputation, standard scaling and C selection are training-only. Allcontrols are unlabeled, not true negatives.\n\nMain4 mean/SD:\n```\n'+main.to_csv(index=False)+'\n```\nUnique recovered known IDs:\n```\n'+coverage.to_csv(index=False)+'\n```\nStability gates:\n```json\n'+json.dumps(clean(selection),indent=2)+'\n```\n\nWindows500/2000 and3draws are prespecified sensitivity checks only; no best-window selection. Matched U may enrich genuine positives; Fsimilarity/coverage shifts saved as descriptive indicators, not estimated contamination rates. No unknown genes are declared negative and no U removed using target-function annotation. AllLRscores mean3decision logits, never biological probabilities. Recall/AP are known-gene retrieval against unlabeledbackground. Repeated100splits overlap and were examined in previous versions; no independent significance claims. Sourceexpression independence fromINM remains unconfirmed. Complete pairedN/NF/v3LR comparisons and allvariant metrics saved; no final full-network refit or production table in this evaluation-only run. Historical inputs hashed unchanged.\n'
put(O/'validation_summary.md',report);js(O/'audit/output_hashes.json',{str(p.relative_to(O)):sha(p) for p in O.rglob('*') if p.is_file() and p.name!='output_hashes.json' and 'logs' not in p.parts})
print(main.to_string(index=False),flush=True);print(coverage[coverage.method.isin(MAIN)].to_string(index=False),flush=True);print(json.dumps(clean(selection)),flush=True);print('COMPLETE',O,flush=True)
