from pathlib import Path
import os,json,hashlib,ast,sys,time
os.environ['OMP_NUM_THREADS']='1'
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import numpy as np,pandas as pd,scipy
from scipy import sparse

B=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_development_INM_v1')
V1=B/'candidate_ranking_20261125_v1';V3=B/'kernel_lr_reranking_v3';O=B/'kernel_twohop_RA_v5'
SRC=Path(r'C:\Users\21186\Documents\Codex\2026-11-22\excel-github-https-github-com-hanlinqian\work\github_audit\4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb\Section5\code\similarity.pl')
for d in ['audit','code','references','validation','scores','logs']:(O/d).mkdir(parents=True,exist_ok=True)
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
put(O/'code/kernel_twohop_RA_v5.py',Path(__file__).read_bytes());put(O/'references/INM_similarity.original.pl',SRC.read_bytes())
KVALUES=[20,50,100,500,1000]
protocol={
 'algorithm_frozen_before_validation':True,'RA_formula':'RA(v,S)=(1/|S|)sum_s sum_w A[v,w]*A[w,s]/degree(w) = A D^-1 A q; q[s]=1/45 for training seeds only',
 'graph':'Reuse cached complete original slimio-lowconf universe30966nodes, binary undirected,2634selfloops removed,3isolates retained; original network datasets not downloaded/rebuilt',
 'weighting':'Only inverse COMMON NEIGHBOR degree. No raw TotalWeight-sum, no source/candidate degree adjustment, no damping, no one-hop mixture or learned weights',
 'no_dense_A_squared':'Two sparse matrix-vector products per repeat, never construct full A*D^-1*A',
 'baseline':'N and NF and original v3 LR-PU exact saved100-fold results. v4variants not used for baseline selection',
 'holdout':'Exact existing10045/17splits. Seed vector supports only45train IDs, tests have0seedmass. Full graph retains unlabeled test nodes as endpoints/intermediates, standard transductive evaluation; their labels never define scoring or parameters',
 'scoring_rule':'No tunable parameters. Aggregating pairwise RA by training-seed mean is specified here; INM Perl itself outputs pairwise features rather than an aggregate classifier score. Missing common-neighbor support scores0, not biological negative',
 'author_code':'Existing source commit4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb similarity.pl common() adds1/degree(common_neighbor), ignores raw edge weights. Perl represents no common neighbors asNA; this fixed numeric aggregate uses0. Training seeds excluded from candidate evaluation so self-RA never evaluated',
 'metrics':['Recall@20','Recall@50','Recall@100','Recall@500','AP'],'ties':'Expected Recall over exact boundary ties, grouped tie-aware AP; actual gene recoveries and ranks use score desc then originalID asc. FixedK',
 'subgroup25':'Only post-scoring analysis of25known genes with0direct edges to other61known genes; membership never changes seed construction, scoring or weights. Both per-fold subgroup macroRecall and pooled appearance recalls reported',
 'comparison':'Per-split paired RA-minus-NF mean/SD and wins/ties/losses, no naive independent-splits significance test',
 'stop':'Evaluate fixed algorithm once. If meanR20 andR50 do not both exceed NF, report no joint early-retrieval improvement and stop. Never automatic tuning, six-submodule model, final62fit, mapping, website/server/Neo4j operations',
 'exploratory':'Same62curated positive genes and100splits reused throughv1-v4. Internal exploratory validation, not independent confirmation; background unlabeled, not real negatives',
 'literature_notes':{'DADA':'Degree-aware statistical adjustment framework, not the two-hopRA algorithm. Exact title is published in BioData Mining2011(4:19), DOI10.1186/1756-0381-4-19; user shorthandBioinformatics corrected in references only','PLOS2019':'Validation/degree-bias context, not empirical support for this maize algorithm; DOI10.1371/journal.pcbi.1007276'}}
js(O/'audit/predeclared_protocol.json',protocol)
references=[{'title':'INM Section5 similarity.pl','url':'https://github.com/hanlinqian/IntegrativeNetworkMap/blob/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5/code/similarity.pl','local_sha256':sha(SRC),'use':'Exact pairwise common-neighbor inverse-degree RA formula, no new network dataset'}, {'title':'DADA: Degree-Aware Algorithms for Network-Based Disease Gene Prioritization','doi':'10.1186/1756-0381-4-19','url':'https://pubmed.ncbi.nlm.nih.gov/21699738/','journal':'BioData Mining','year':2011,'use':'Degree-bias context only; fullDADA not implemented'}, {'title':'Benchmarking network propagation methods for disease gene identification','doi':'10.1371/journal.pcbi.1007276','url':'https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1007276','year':2019,'use':'Early retrieval and validation bias context only'}]
js(O/'references/sources.json',references)
names=np.array((V1/'cache/node_order.txt').read_text().splitlines());n=len(names);ix={g:i for i,g in enumerate(names)}
known=(B/'inputs/62kernel.txt').read_text().splitlines();ki=np.array([ix[g] for g in known])
splits=json.loads((V1/'validation/splits_100.json').read_text());A=sparse.load_npz(V1/'cache/full_binary_undirected_no_selfloops.npz')
assert A.shape==(30966,30966) and (A-A.T).nnz==0 and np.all(A.data==1) and not A.diagonal().any()
degree=A.sum(axis=1).A1;inv=np.zeros(n);inv[degree>0]=1/degree[degree>0]
baseline=pd.read_csv(V3/'validation/per_repeat_metrics.csv');baseline=baseline[baseline.method.isin(['N','NF','LR_PU'])].copy();assert len(baseline)==300
prior_rank=V3/'topk_low_recall_audit_20261125_v1/tables/heldout_gene_ranks_and_evidence_5100.csv';prior=pd.read_csv(prior_rank)
assert len(prior)==5100
paths=[V1/'cache/full_binary_undirected_no_selfloops.npz',V1/'cache/node_order.txt',V1/'validation/splits_100.json',V3/'validation/per_repeat_metrics.csv',prior_rank,B/'inputs/62kernel.txt',SRC]
hashes={str(p):sha(p) for p in paths};js(O/'audit/input_hashes.json',hashes)
# Reuse the exact previously audited tie-aware retrieval evaluator, not v3 training.
tree=ast.parse((V3/'code/kernel_lr_reranking_v3.fixed_arithmetic.py').read_text());definition=[t for t in tree.body if isinstance(t,ast.FunctionDef) and t.name=='evaluate'];assert len(definition)==1
exec(compile(ast.Module(body=definition,type_ignores=[]),'v3_evaluate_reused','exec'),globals())
direct62=A[ki][:,ki].sum(axis=1).A1;subgroup=set(names[ki[direct62==0]]);assert len(subgroup)==25
put(O/'audit/no_direct_seed_edge_25.txt','\n'.join(sorted(subgroup))+'\n')
checks=[]
# Pair-level sparse-vs-explicit neighbor intersection checks independent of labels.
for a,b in [(0,1),(int(ki[0]),int(ki[1])),(int(ki[10]),int(ki[20]))]:
    aa=A.indices[A.indptr[a]:A.indptr[a+1]];bb=A.indices[A.indptr[b]:A.indptr[b+1]];common=np.intersect1d(aa,bb)
    expected=inv[common].sum();q=np.zeros(n);q[b]=1;actual=float(A.dot(inv*A.dot(q))[a])
    assert np.isclose(actual,expected,rtol=1e-12,atol=1e-14)
    checks.append({'node_a':names[a],'node_b':names[b],'shared_neighbor_count':len(common),'explicit_RA':expected,'sparse_RA':actual})
js(O/'audit/operator_checks.json',checks)
metrics=[];rankrows=[];checkpoints=[];all_scores=np.empty((n,100))
for split in splits:
    rep=split['repeat'];P=np.array(split['train_indices']);T=np.array(split['test_indices'])
    assert len(P)==45 and len(T)==17 and set(P)|set(T)==set(ki) and not set(P)&set(T)
    q=np.zeros(n);q[P]=1/45;assert q[T].sum()==0 and np.count_nonzero(q)==45
    first=A.dot(q);weighted=inv*first;score=A.dot(weighted)
    assert np.isfinite(score).all() and (score>=0).all();all_scores[:,rep-1]=score
    ids=np.flatnonzero(~np.isin(np.arange(n),P));s=score[ids]
    m={'repeat':rep,'method':'RA_twohop','test_count':17,'candidate_count':len(ids),**evaluate(s,ids,T)};metrics.append(m)
    order=np.lexsort((names[ids],-s));sortedscore=s[order];ranks=np.empty(len(ids),int);ranks[order]=np.arange(1,len(ids)+1)
    loc=np.searchsorted(ids,T);assert np.array_equal(ids[loc],T)
    lo=np.searchsorted(-sortedscore,-s[loc],'left')+1;hi=np.searchsorted(-sortedscore,-s[loc],'right');ties=hi-lo+1
    conn=A[:,P].sum(axis=1).A1
    for j,t in enumerate(T):
        row={'repeat':rep,'method':'RA_twohop','gene_id_original':names[t],'actual_rank':int(ranks[loc[j]]),'score':score[t],'rank_first_tied':int(lo[j]),'rank_last_tied':int(hi[j]),'tied_group_size':int(ties[j]),'network_degree':degree[t],'training_seed_neighbors':int(conn[t]),'no_direct_edge_to_other61':names[t] in subgroup,'has_positive_RA_evidence':bool(score[t]>0)}
        for k in KVALUES:row['hit@'+str(k)]=bool(ranks[loc[j]]<=k);row['expected_hit@'+str(k)]=float(np.clip((k-lo[j]+1)/ties[j],0,1))
        rankrows.append(row)
    checkpoints.append({'repeat':rep,'training_seed_count':45,'heldout_seed_mass':0,'candidate_count':len(ids),'nonzero_RA_candidates':int((s>0).sum()),'zero_RA_candidates':int((s==0).sum()),'nonzero_RA_heldout':int((score[T]>0).sum())})
    if rep%25==0:print('Evaluated',rep,'/100 fixedRA; no tuning',flush=True)
np.savez_compressed(O/'scores/RA_all100_fixed_splits.npz',scores=all_scores,node_order=names)
ra_metrics=pd.DataFrame(metrics);metrics=pd.concat([baseline,ra_metrics],ignore_index=True);csv(O/'validation/per_repeat_metrics.csv',metrics)
rr=pd.DataFrame(rankrows);csv(O/'validation/RA_heldout_ranks_1700.csv',rr);js(O/'audit/split_execution_checks.json',checkpoints)
keys=['Recall@20','Recall@50','Recall@100','Recall@500','AP']
summary=metrics.groupby('method')[keys].agg(['mean','std']);summary.columns=['_'.join(x) for x in summary.columns];summary=summary.reset_index();csv(O/'validation/summary_mean_SD.csv',summary)
prior=prior[['repeat','method','gene_id_original','actual_rank','rank_first_tied','rank_last_tied','tied_group_size']+['hit@'+str(k) for k in KVALUES]+['expected_hit@'+str(k) for k in KVALUES]].copy()
prior['no_direct_edge_to_other61']=prior.gene_id_original.isin(subgroup)
joined=pd.concat([prior,rr],ignore_index=True)
coverage=[]
for method,x in joined.groupby('method'):
    coverage.append({'method':method,**{'unique_known_Top'+str(k):x.loc[x['hit@'+str(k)],'gene_id_original'].nunique() for k in [20,50,100,500]},**{'actual_hits_Top'+str(k):int(x['hit@'+str(k)].sum()) for k in [20,50,100,500]}})
coverage=pd.DataFrame(coverage);csv(O/'validation/unique_known_gene_recovery.csv',coverage)
paired=[];paired_summary=[]
for key in keys:
    p=metrics.pivot(index='repeat',columns='method',values=key);diff=p.RA_twohop-p.NF
    paired.extend([{'repeat':int(i),'metric':key,'RA':p.loc[i,'RA_twohop'],'NF':p.loc[i,'NF'],'difference':float(v)} for i,v in diff.items()])
    paired_summary.append({'metric':key,'mean_RA_minus_NF':diff.mean(),'SD_paired_difference':diff.std(),'wins':int((diff>1e-12).sum()),'ties':int((np.abs(diff)<=1e-12).sum()),'losses':int((diff< -1e-12).sum())})
csv(O/'validation/RA_minus_NF_paired_differences.csv',pd.DataFrame(paired));csv(O/'validation/RA_minus_NF_paired_summary.csv',pd.DataFrame(paired_summary))
g25=joined[joined.no_direct_edge_to_other61].copy();csv(O/'validation/no_direct_25_all_methods_heldout_ranks.csv',g25)
group_summary=[];group_fold=[];group_gene=[]
for method,x in g25.groupby('method'):
    for rep,y in x.groupby('repeat'):
        group_fold.append({'method':method,'repeat':rep,'subgroup_test_denominator':len(y),**{'Recall@'+str(k):float(y['expected_hit@'+str(k)].mean()) for k in [20,50,100,500]}})
    for gene,y in x.groupby('gene_id_original'):
        group_gene.append({'method':method,'gene_id_original':gene,'times_heldout':len(y),'median_rank':y.actual_rank.median(),'best_rank':int(y.actual_rank.min()),**{'actual_hits_Top'+str(k):int(y['hit@'+str(k)].sum()) for k in [20,50,100,500]}})
    group_summary.append({'method':method,'unique_subgroup_genes':x.gene_id_original.nunique(),'heldout_appearances':len(x),'median_rank':x.actual_rank.median(),**{'actual_hits_Top'+str(k):int(x['hit@'+str(k)].sum()) for k in [20,50,100,500]},**{'unique_known_Top'+str(k):x.loc[x['hit@'+str(k)],'gene_id_original'].nunique() for k in [20,50,100,500]},**{'pooled_Recall@'+str(k):x['expected_hit@'+str(k)].mean() for k in [20,50,100,500]}})
gf=pd.DataFrame(group_fold);gs=pd.DataFrame(group_summary)
for key in ['Recall@20','Recall@50','Recall@100','Recall@500']:
    stats=gf.groupby('method')[key].agg(['mean','std']);gs=gs.merge(stats.rename(columns={'mean':'macro_'+key+'_mean','std':'macro_'+key+'_SD'}),left_on='method',right_index=True,validate='one_to_one')
csv(O/'validation/no_direct_25_summary.csv',gs);csv(O/'validation/no_direct_25_fold_metrics.csv',gf);csv(O/'validation/no_direct_25_per_gene.csv',pd.DataFrame(group_gene))
means=metrics.groupby('method')[keys].mean();early=bool(means.loc['RA_twohop','Recall@20']>means.loc['NF','Recall@20'] and means.loc['RA_twohop','Recall@50']>means.loc['NF','Recall@50'])
ra25=rr[rr.no_direct_edge_to_other61]
state={'state':'FIXED_RA_EVALUATION_COMPLETED_NO_AUTOTUNING','early_both_R20_R50_exceed_NF':early,'next_action':'Report exploratory results only; no six-submodules or automatic parameter changes','current_default':'NF_pending_any_independent_validation','RA_Top50_unique_known':int(coverage.set_index('method').loc['RA_twohop','unique_known_Top50']),'subgroup25_heldout_appearances':len(ra25),'subgroup25_positive_RA_appearances':int(ra25.has_positive_RA_evidence.sum()),'subgroup25_positive_RA_unique_genes':ra25.loc[ra25.has_positive_RA_evidence,'gene_id_original'].nunique(),'reused62_repeated_splits_exploratory':True,'final62_ranking_generated':False}
js(O/'validation/conclusion.json',state)
assert all(sha(Path(p))==h for p,h in hashes.items())
js(O/'audit/environment.json',{'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'CPU_only':True})
report='''# Fixed two-hop resource allocation v5

Formula fixed before evaluation: RA=A D^-1 A q, q=uniform mass over45train seeds. The inverse degree is on the common intermediate neighbor only. No fitted parameters, source/candidate normalization, mixture, or hyperparameter search. Complete existing binary lowconf network/no-selfloops cache reused; no new network or download. Two sparse matrix-vector multiplies per split; never materialize denseA². Pair-level formula checks are saved. Original INM Perl pairwise RA reference preserved with hash; numerical aggregation differs only in using0instead ofNA for no shared neighbor and taking mean45RA pair scores. Current cached node degree belongs to the same processed graph. Heldout seed mass0 every split. Unlabeled heldout nodes remain in the full graph, no target labels used. All45train genes excluded from30921-node candidate evaluation.

References: INM similarity.pl source is recorded in references/sources.json. DADA is BioData Mining2011, DOI10.1186/1756-0381-4-19 (not Bioinformatics); fullDADA statistical adjustments are NOT implemented here. PLOS2019 DOI10.1371/journal.pcbi.1007276 supports attention to validation/degree bias; no claim that its numbers transfer to maize. User requested no additional algorithm variants.

Mean andsampleSD over100exact saved45/17splits; Recall fractions andgrouped tie-awareAP:
```
'''+summary.to_csv(index=False)+'''```
Unique recovered known genes (fixedID tie rule):
```
'''+coverage.to_csv(index=False)+'''```
PairedRA-minusNF differences (mean andsampleSD, not independent-fold confidence intervals):
```
'''+pd.DataFrame(paired_summary).to_csv(index=False)+'''```
The25genes with no edge to other61known genes are post-scoring subgroup only, never used to set weights or scoring. Counts below are repeated heldout appearances, NOT independent genes. Macro subgroup Recall has per-fold denominator equal to subgroup genes actually heldout; pooled Recall uses total subgroup appearances. Both are saved to avoid denominator confusion. No direct edge is not absence of all network/path evidence.
```
'''+gs.to_csv(index=False)+'''```
Conclusion:
```json
'''+json.dumps(clean(state),indent=2)+'''\n```
This reuses62curated positive genes and100splits already studied inv1-v4, so all comparisons are exploratory, not external validation or biological accuracy. Background is unlabeled. NF/LR references are saved historical metrics, not retrained. Expected tie-awareRecall andlexical counts may differ; all actual ranks and tie intervals saved. No historical files changed (input hashes unchanged). No original data/code modifications, no website/server/Neo4j/jxcgj/flowering operations. No final62candidate generation or mapping, no automatic follow-up tuning or six-module modeling.
'''
put(O/'validation_summary.md',report)
js(O/'audit/output_hashes.json',{str(p.relative_to(O)):sha(p) for p in O.rglob('*') if p.is_file() and p.name!='output_hashes.json' and 'logs' not in p.parts})
print(summary.to_string(index=False),flush=True);print(coverage.to_string(index=False),flush=True);print(gs.to_string(index=False),flush=True);print(pd.DataFrame(paired_summary).to_string(index=False),flush=True);print(json.dumps(clean(state)),flush=True);print('COMPLETE',O,flush=True)
