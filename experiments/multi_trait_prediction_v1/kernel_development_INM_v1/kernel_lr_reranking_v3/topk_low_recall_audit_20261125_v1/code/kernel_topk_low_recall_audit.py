from pathlib import Path
import os,json,hashlib,sys
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd
from scipy import sparse
from scipy.stats import rankdata

B=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_development_INM_v1')
V1=B/'candidate_ranking_20261125_v1';V2=B/'kernel_evidence_reranking_v2/recovered_run_20261125_v3';V3=B/'kernel_lr_reranking_v3'
O=V3/'topk_low_recall_audit_20261125_v1'
for d in ['code','tables','logs']:(O/d).mkdir(parents=True,exist_ok=True)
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
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
put(O/'code/kernel_topk_low_recall_audit.py',Path(__file__).read_bytes())
protected=[V3/'tables/kernel_candidates_all_lr_v3.csv',V3/'tables/MaizeGene_kernel_candidates_v5_lr_v3.csv',V3/'validation/per_repeat_metrics.csv',V2/'tables/kernel_candidates_all_evidence_reranking_v2.csv',V3/'models/final_PU_draw1.joblib',V3/'models/final_PU_draw2.joblib',V3/'models/final_PU_draw3.joblib']
before={str(p):sha(p) for p in protected}
names=np.array((V1/'cache/node_order.txt').read_text().splitlines());ix={g:i for i,g in enumerate(names)};n=len(names)
known=(B/'inputs/62kernel.txt').read_text().splitlines();ki=np.array([ix[g] for g in known])
splits=json.loads((V1/'validation/splits_100.json').read_text());metrics=pd.read_csv(V3/'validation/per_repeat_metrics.csv')
cov=pd.read_csv(V2/'audit/evidence_coverage_all_nodes.csv').set_index('gene_id_original').reindex(names)
E=cov.expression_score.to_numpy();fcover=cov.function_available.to_numpy(bool)
A=sparse.load_npz(V1/'cache/full_binary_undirected_no_selfloops.npz');X=sparse.load_npz(V3/'cache/v2_binary_functional_identifiers.npz')
degree=A.sum(axis=1).A1;ir=np.zeros(n);ir[degree>0]=1/np.sqrt(degree[degree>0])
K=[20,50,100,500,1000]

def reconstruct(P):
    # Restore saved-method scores with the identical fixed formula; no fitting LR,
    # tuning, resampling, or new model/feature definition.
    N=ir*A[:,P].dot(ir[P])/len(P)
    freq=(X[P]>0).sum(axis=0).A1;idf=np.log((1+len(P))/(1+freq))+1
    W=X.multiply(idf).tocsr();norm=np.sqrt(W.multiply(W).sum(axis=1)).A1
    inv=np.zeros(n);inv[fcover]=1/norm[fcover];Q=sparse.diags(inv).dot(W).tocsr()
    centroid=Q[P].sum(axis=0).A1;F=np.full(n,np.nan);F[fcover]=Q.dot(centroid/np.linalg.norm(centroid))[fcover]
    return N,F
def pct(x):
    m=np.isfinite(x);r=np.full(len(x),.5);r[m]=rankdata(x[m])/(m.sum()+1);return r
def order_info(score,ids,tests):
    order=np.lexsort((names[ids],-score));ss=score[order];ranks=np.empty(len(ids),int);ranks[order]=np.arange(1,len(ids)+1)
    loc=np.searchsorted(ids,tests);assert np.array_equal(ids[loc],tests)
    lo=np.searchsorted(-ss,-score[loc],'left')+1;hi=np.searchsorted(-ss,-score[loc],'right');size=hi-lo+1
    hits={k:np.clip((k-lo+1)/size,0,1) for k in K}
    return order,ranks,loc,lo,hi,size,hits
rows=[];headrows=[];gaprows=[];overlaps=[];accounting=[];coefrows=[];boundaries=[]
for s in splits:
    rep=s['repeat'];P=np.array(s['train_indices']);T=np.array(s['test_indices'])
    with np.load(V3/'cache'/f'outer_LR_scores_{rep:03d}.npz') as z:
        ids=z['node_indices'];draws=z['decision_scores']
    assert np.array_equal(ids,np.flatnonzero(~np.isin(np.arange(n),P)))
    N,F=reconstruct(P);conn=A[:,P].sum(axis=1).A1.astype(int)
    pn= pct(N[ids]);pf=pct(F[ids]);lr=draws.mean(axis=1)
    scores={'N':pn,'NF':(pn+pf)/2,'LR_PU':lr}
    feat=np.column_stack([N[ids],E[ids],F[ids]])
    model_info=json.loads((V3/'checkpoints'/f'repeat_{rep:03d}.json').read_text())['models']
    contribution=np.zeros((len(ids),3));intercept=0
    for j,model in enumerate(model_info):
        med=np.array(model['imputer_medians']);mean=np.array(model['scaler_mean']);scale=np.array(model['scaler_scale']);coef=np.array(model['standardized_coef'])
        c=(np.where(np.isfinite(feat),feat,med)-mean)/scale*coef
        np.testing.assert_allclose(c.sum(axis=1)+model['intercept'],draws[:,j],atol=1e-10,rtol=1e-10)
        contribution+=c/3;intercept+=model['intercept']/3
        coefrows.append({'repeat':rep,'draw':j+1,'C':model['C'],**dict(zip(['N_coef','E_coef','F_coef'],coef))})
    top50={}
    for method,score in scores.items():
        order,ranks,loc,lo,hi,ties,hits=order_info(score,ids,T)
        old=metrics[(metrics.repeat==rep)&metrics.method.eq(method)].iloc[0]
        for k in K:
            assert abs(hits[k].mean()-old['Recall@'+str(k)])<1e-12,(rep,method,k)
            assert int((ranks[loc]<=k).sum())==int(old['lexical_hits@'+str(k)])
            cut=score[order[k-1]];boundaries.append({'repeat':rep,'method':method,'K':k,'boundary_tie_size':int(np.sum(score==cut)),'heldout_tied_across_boundary':int(((lo<=k)&(hi>k)).sum())})
        top50[method]=set(ids[order[:50]])
        for j,t in enumerate(T):
            r={'repeat':rep,'method':method,'gene_id_original':names[t],'actual_rank':int(ranks[loc[j]]),'rank_first_tied':int(lo[j]),'rank_last_tied':int(hi[j]),'tied_group_size':int(ties[j]),'score':score[loc[j]],'network_degree':degree[t],'training_seed_neighbors':conn[t],'network_score':N[t],'function_available':bool(fcover[t]),'function_score':F[t],'functional_feature_count':int(cov.functional_feature_count.iloc[t]),'expression_available':bool(np.isfinite(E[t])),'expression_score':E[t]}
            for k in K:r['hit@'+str(k)]=bool(ranks[loc[j]]<=k);r['expected_hit@'+str(k)]=float(hits[k][j])
            rows.append(r)
        head=ids[order[:50]]
        headrows.append({'repeat':rep,'method':method,'degree_median':np.median(degree[head]),'degree_mean':degree[head].mean(),'training_seed_neighbors_median':np.median(conn[head]),'N_raw_median':np.median(N[head]),'N_raw_mean':N[head].mean(),'N_raw_max':N[head].max(),'F_raw_median':np.nanmedian(F[head]),'expression_coverage':np.isfinite(E[head]).mean(),'function_coverage':fcover[head].mean(),'LR_N_contribution_mean':contribution[order[:50],0].mean(),'LR_E_contribution_mean':contribution[order[:50],1].mean(),'LR_F_contribution_mean':contribution[order[:50],2].mean()})
        missloc=loc[ranks[loc]>50];cutloc=order[49]
        if method=='LR_PU':
            gaps=contribution[cutloc]-contribution[missloc]
            for q,gap in zip(missloc,gaps):gaprows.append({'repeat':rep,'gene_id_original':names[ids[q]],'rank':int(ranks[q]),'score_gap_to_Top50_boundary':float(lr[cutloc]-lr[q]),'gap_N':gap[0],'gap_E':gap[1],'gap_F':gap[2]})
    overlaps.append({'repeat':rep,'N_NF_Top50_overlap':len(top50['N']&top50['NF']),'N_LR_Top50_overlap':len(top50['N']&top50['LR_PU']),'NF_LR_Top50_overlap':len(top50['NF']&top50['LR_PU'])})
    drawR=[]
    for j in range(3):
        info=order_info(draws[:,j],ids,T);rec=info[-1][500].mean();drawR.append(float(rec))
        recorded=metrics[(metrics.repeat==rep)&metrics.method.eq('LR_PU_draw'+str(j+1))].iloc[0]['Recall@500'];assert abs(rec-recorded)<1e-12
    ensemble=metrics[(metrics.repeat==rep)&metrics.method.eq('LR_PU')].iloc[0]['Recall@500']
    accounting.append({'repeat':rep,'ensemble_R500':ensemble,'mean_three_draw_R500':np.mean(drawR),'difference':ensemble-np.mean(drawR),'draw1_R500':drawR[0],'draw2_R500':drawR[1],'draw3_R500':drawR[2]})
    if rep%25==0:print('Audited',rep,'/100; no model fitting',flush=True)

d=pd.DataFrame(rows);assert len(d)==5100
csv(O/'tables/heldout_gene_ranks_and_evidence_5100.csv',d)
csv(O/'tables/LR_ensemble_vs_draw_accounting.csv',pd.DataFrame(accounting));csv(O/'tables/Top50_evidence_by_repeat.csv',pd.DataFrame(headrows));csv(O/'tables/LR_Top50_score_gap_decomposition.csv',pd.DataFrame(gaprows));csv(O/'tables/Top50_method_overlaps.csv',pd.DataFrame(overlaps));csv(O/'tables/TopK_boundary_ties.csv',pd.DataFrame(boundaries))
gene=[]
for (method,g),x in d.groupby(['method','gene_id_original']):
    gene.append({'method':method,'gene_id_original':g,'times_heldout':len(x),'rank_min':int(x.actual_rank.min()),'rank_median':x.actual_rank.median(),'rank_max':int(x.actual_rank.max()),'degree':x.network_degree.iloc[0],'fraction_zero_training_seed_neighbors':x.training_seed_neighbors.eq(0).mean(),'fraction_F_missing':(~x.function_available).mean(),'fraction_no_positive_function_similarity':(x.function_score.fillna(0)<=0).mean(),'expression_available':bool(x.expression_available.iloc[0]),**{'hits@'+str(k):int(x['hit@'+str(k)].sum()) for k in K}})
g=pd.DataFrame(gene);csv(O/'tables/per_gene_recovery_186.csv',g)
hits50=d[d['hit@50']].groupby(['method','gene_id_original']).size().rename('Top50_hits').reset_index();csv(O/'tables/Top50_recovered_known_genes.csv',hits50)
rank_summary=[];evidence_summary=[];failure_groups=[];tie_summary=[]
for method,x in d.groupby('method'):
    hist=pd.cut(x.actual_rank,bins=[0,20,50,100,500,1000,5000,30921],labels=['1-20','21-50','51-100','101-500','501-1000','1001-5000','5001-30921']).value_counts(sort=False)
    hg=hits50[hits50.method==method].sort_values('Top50_hits',ascending=False);den=int(hg.Top50_hits.sum())
    rank_summary.append({'method':method,'heldout_appearances':len(x),'unique_known_genes':x.gene_id_original.nunique(),'median_rank':x.actual_rank.median(),'rank25':x.actual_rank.quantile(.25),'rank75':x.actual_rank.quantile(.75),'unique_Top50_recovered_genes':len(hg),'Top1_gene_share_Top50_hits':hg.Top50_hits.iloc[0]/den if den else np.nan,'Top3_genes_share_Top50_hits':hg.Top50_hits.head(3).sum()/den if den else np.nan,**{'cumulative_Top'+str(k):int(x['hit@'+str(k)].sum()) for k in K},**{'rank_bin_'+str(k):int(v) for k,v in hist.items()}})
    for label,mask in [('recovered_Top50',x['hit@50']),('missed_Top50',~x['hit@50']),('missed_Top1000',~x['hit@1000'])]:
        q=x[mask]
        evidence_summary.append({'method':method,'scope':label,'appearances':len(q),'unique_genes':q.gene_id_original.nunique(),'degree_median':q.network_degree.median(),'degree_q25':q.network_degree.quantile(.25),'degree_q75':q.network_degree.quantile(.75),'training_neighbor_median':q.training_seed_neighbors.median(),'zero_training_neighbors':int(q.training_seed_neighbors.eq(0).sum()),'function_missing':int((~q.function_available).sum()),'no_positive_F_similarity':int(q.function_score.fillna(0).le(0).sum()),'expression_missing':int((~q.expression_available).sum()),'N_positive':int(q.network_score.gt(0).sum()),'F_positive':int(q.function_score.gt(0).sum()),'score_tie_gt1':int(q.tied_group_size.gt(1).sum()),'score_tie_ge100':int(q.tied_group_size.ge(100).sum())})
    miss=x[~x['hit@50']].copy();Npresent=miss.training_seed_neighbors.gt(0);Fpresent=miss.function_score.fillna(0).gt(0);Epresent=miss.expression_available
    groups=np.select([Npresent,~Npresent&Fpresent,~Npresent&~Fpresent&Epresent],['direct_seed_neighbor_present','no_direct_neighbor_but_function_similarity','no_NF_similarity_but_expression_observed'],default='no_NF_similarity_and_expression_missing')
    for category in np.unique(groups):failure_groups.append({'method':method,'category':category,'missed_Top50_appearances':int(np.sum(groups==category)),'unique_genes':miss.loc[groups==category,'gene_id_original'].nunique()})
    tb=pd.DataFrame(boundaries);tb=tb[tb.method==method]
    tie_summary.append({'method':method,'heldout_in_nontrivial_ties':int(x.tied_group_size.gt(1).sum()),'heldout_tied_across_Top20':int(((x.rank_first_tied<=20)&(x.rank_last_tied>20)).sum()),'heldout_tied_across_Top50':int(((x.rank_first_tied<=50)&(x.rank_last_tied>50)).sum()),'expected_Top20_hits':float(x['expected_hit@20'].sum()),'lexical_Top20_hits':int(x['hit@20'].sum()),'expected_Top50_hits':float(x['expected_hit@50'].sum()),'lexical_Top50_hits':int(x['hit@50'].sum())})
rs=pd.DataFrame(rank_summary);es=pd.DataFrame(evidence_summary);fg=pd.DataFrame(failure_groups);ts=pd.DataFrame(tie_summary)
for name,t in [('rank_distribution_summary.csv',rs),('missed_vs_recovered_evidence.csv',es),('missed_Top50_evidence_categories.csv',fg),('tie_impact_summary.csv',ts)]:csv(O/'tables'/name,t)
base=d[d.method=='N'];conn62=A[ki][:,ki].sum(axis=1).A1;fgram=X[ki].dot(X[ki].T);fgram.setdiag(0);shared=np.asarray((fgram>0).sum(axis=1)).ravel()
gene_support=pd.DataFrame({'gene_id_original':names[ki],'network_degree':degree[ki],'direct_other_known_seed_neighbors':conn62,'other_known_seeds_sharing_function_IDs':shared,'function_available':fcover[ki],'expression_available':np.isfinite(E[ki])})
csv(O/'tables/known62_full_seed_evidence.csv',gene_support)
co=pd.DataFrame(coefrows);csv(O/'tables/LR_stored_coefficient_summary.csv',co[['N_coef','E_coef','F_coef']].agg(['mean','median','min','max']).reset_index().rename(columns={'index':'statistic'}))
head=pd.DataFrame(headrows);gap=pd.DataFrame(gaprows);acc=pd.DataFrame(accounting)
overview={
 'no_training_or_new_sampling':True,'existing_prediction_files_unchanged':True,'n_splits':100,'unique_heldout_genes':62,'heldout_appearances_per_method':1700,
 'accounting':{'ensemble_mean_R500':acc.ensemble_R500.mean(),'individual_draw_means':acc[['draw1_R500','draw2_R500','draw3_R500']].mean().to_dict(),'pooled_mean_three_draws_R500':acc.mean_three_draw_R500.mean(),'ensemble_minus_mean_draws':acc.difference.mean(),'all_cached_scores_reproduce_recorded_R500':True,'explanation':'Rank(mean of3decision score vectors) differs from mean Recall of3separately ranked models; not a denominator mismatch'},
 'rank_distribution':rs.to_dict('records'),'Top50_known_genes':hits50.to_dict('records'),'evidence_groups':fg.to_dict('records'),'ties':ts.to_dict('records'),
 'all_test_appearances_evidence':{'no_direct_training_seed_edge':int(base.training_seed_neighbors.eq(0).sum()),'with_direct_training_seed_edge':int(base.training_seed_neighbors.gt(0).sum()),'function_missing':int((~base.function_available).sum()),'no_positive_function_similarity':int(base.function_score.fillna(0).le(0).sum()),'expression_missing':int((~base.expression_available).sum())},
 'known62_support':{'zero_connections_to_other61':int((conn62==0).sum()),'no_shared_function_IDs_with_other61':int((shared==0).sum()),'function_unavailable':int((~fcover[ki]).sum()),'expression_unavailable':int((~np.isfinite(E[ki])).sum())},
 'Top50_head_evidence_means':head.groupby('method').mean(numeric_only=True).drop(columns='repeat').to_dict('index'),
 'LR_score_gap_to_Top50_boundary_mean':gap[['score_gap_to_Top50_boundary','gap_N','gap_E','gap_F']].mean().to_dict(),
 'Top50_method_overlap_means':pd.DataFrame(overlaps).drop(columns='repeat').mean().to_dict(),
 'stored_coefficients_mean':co[['N_coef','E_coef','F_coef']].mean().to_dict(),
 'limitations':['All1700 counts are repeated heldout appearances of62genes, not1700independent genes','No direct seed edge is absence of evidence for this one-hop feature, NOT absence of any network/path or biological association','Unlabeled TopK may contain true kernel genes; low known-gene recall is not false-positive rate or precision','Contribution gap is descriptive of fixed models, not a causal attribution or proof that reweighting will improve heldout performance','Only identity/order reconstruction, no LogisticRegression.fit, model parameter/C/threshold changes or new U sampling']}
js(O/'audit_summary.json',overview)
assert all(sha(Path(p))==v for p,v in before.items())
js(O/'protected_input_hashes.json',before)
put(O/'analysis_summary.md','# Top20/50 low recall audit\n\nNo model fitting, parameter selection, new draws, or prediction-table changes. Exact cached LR score vectors and stored model preprocessing/coefficients were used. N/NF score order restored using existing cached matrices and recorded splits; all recorded Recall values match.\n\n```json\n'+json.dumps(clean(overview),indent=2)+'\n```\n')
print(json.dumps(clean(overview),indent=2),flush=True)
print('COMPLETE',O,flush=True)
