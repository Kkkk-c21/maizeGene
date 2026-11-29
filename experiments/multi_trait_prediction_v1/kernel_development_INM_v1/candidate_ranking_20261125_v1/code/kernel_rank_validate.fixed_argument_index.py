from pathlib import Path
from array import array
import os,json,hashlib,time,sys,re
os.environ['OMP_NUM_THREADS']='1'
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import numpy as np,pandas as pd
from scipy import sparse

ROOT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_development_INM_v1')
PRE=ROOT/'reproduction_20261125_v1'
OUT=ROOT/'candidate_ranking_20261125_v1'
for d in ['audit','cache','scores','validation','results','code','logs']:(OUT/d).mkdir(parents=True,exist_ok=True)
def put(p,s):
    b=s.encode('utf-8') if isinstance(s,str) else s
    if p.exists():
        if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
    else:
        with p.open('xb') as f:f.write(b)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
put(OUT/'code/kernel_rank_validate.fixed_argument_index.py',Path(__file__).read_bytes())
config={'n_repeats':100,'seed':20261125,'train':45,'test':17,'network':'unchanged original complete slimio-lowconf node universe','graph_processing':'binary, undirected, no self-loops; all original nodes retained including isolates/nonAGPv4 IDs','raw_total_weights_used':False,'direct_score':'sum_s A[v,s] /45','normalized_score':'sum_s A[v,s]/sqrt(degree[v]*degree[s]) /45','PPR':{'alpha':.85,'restart':.15,'L1_tolerance':1e-9,'max_iterations':200,'batch_columns':10,'transition':'P=D^-1 A; use P^T in propagation; dangling mass returns to training personalization'},'degree_matched_baseline':'Within floor(4*log2(degree)) bins, randomly permute each method score vector; preserves score multiset in every degree bin, without labels. Degree ratio within a positive bin is less than2^.25.','evaluation_universe':'All original30966 nodes except45 training seeds, never a62-seed neighborhood;17 heldout genes remain ordinary candidates','AP_definition':'Standard grouped/tie-aware average precision for retrieval of17 heldout genes against an unlabeled background; not biological precision or external accuracy','selection_before_evaluation':{'primary':'mean expected-tie Recall@500','simple_choice':'normalized only if meanR500 improves over direct by>=0.005, otherwise direct','PPR_requires_all':['meanR500 gain>=0.02 over chosen simple','wins in>=60/100 paired splits on R500','meanAP>=chosen simple','meanR1000>=chosen simple-0.005'],'reasonable_for_mapping':['chosen meanR500 exceeds random by>=0.02','chosen meanAP>random','chosen meanR500>its degree-matched null','chosen R500 wins vs its degree-matched null in>=60/100','chosen meanR500>raw-degree ranking baseline']},'no_parameter_tuning_on_test':True}
put(OUT/'audit/analysis_config_predeclared.json',json.dumps(config,indent=2))
old=(PRE/'corrected_code/45+17test.corrected.pl').read_text()
assert 'my ($seedfile,$network' in old and "open my $N,'<',$network" in old
execution=json.loads((PRE/'audit/perl_execution_receipt.json').read_text())
assert execution['tasks']['corrected_holdout_1000']['command'][3].endswith('/inputs/edge-slimio-lowconf.txt')
leak={'prior_validation_used_62_seed_extracted_subnetwork':False,'prior_complete_network_input_verified_from_executed_command':execution['tasks']['corrected_holdout_1000']['command'][3],'prior_precomputed_all62_seed_neighbors':True,'prior_metric_used_test_neighbors_for_candidate_screening':False,'reason':'Prior code cached edges for62 known genes, but tested only whether a heldout gene is adjacent to one of45 training IDs. No all62-derived subnetwork was used. Its cache is not used by new propagation.','prior_result_was_rank_free_direct_neighbor_recovery_not_candidate_ranking':True,'new_graph_label_independent':True,'new_test_gene_ids_used_only_for_evaluation':True,'original_graph_is_transductive':'Heldout nodes and unlabeled edges remain present, as normal full-network prediction; their trait labels/seed mass are withheld.'}
put(OUT/'audit/validation_leakage_audit.json',json.dumps(leak,indent=2))
names=np.array((PRE/'inputs/background_nodes.txt').read_text().splitlines());N=len(names);assert N==30966
node_index={g:i for i,g in enumerate(names)}
known=(ROOT/'inputs/62kernel.txt').read_text().splitlines();known_idx=np.array([node_index[g] for g in known]);assert len(set(known_idx))==62
adjpath=OUT/'cache/full_binary_undirected_no_selfloops.npz'
if adjpath.exists():
    A=sparse.load_npz(adjpath);print('reused cached whole-network sparse matrix',flush=True)
else:
    source=ROOT/'inputs/edge-slimio-lowconf.txt';index_bytes={g.encode():i for g,i in node_index.items()};u=array('i');v=array('i');loops=0;h=hashlib.sha256();count=0
    with source.open('rb') as f:
        header=f.readline();h.update(header)
        for line in f:
            h.update(line);bits=line.split(b'\t',2);a=index_bytes[bits[0]];b=index_bytes[bits[1]];count+=1
            if a==b:loops+=1;continue
            u.append(a);v.append(b)
    oldaudit=json.loads((PRE/'audit/network_schema_counts.json').read_text());download=json.loads((PRE/'audit/lowconf_download_receipt.json').read_text())
    assert count==oldaudit['edge_records'] and loops==2634 and h.hexdigest()==download['uncompressed_sha256']
    uu=np.frombuffer(u,dtype=np.int32);vv=np.frombuffer(v,dtype=np.int32)
    rr=np.concatenate([uu,vv]);cc=np.concatenate([vv,uu]);A=sparse.csr_matrix((np.ones(len(rr)),(rr,cc)),shape=(N,N))
    assert A.nnz==2*(3157473-2634) and np.all(A.data==1) and (A-A.T).nnz==0
    sparse.save_npz(adjpath,A)
    put(OUT/'cache/node_order.txt','\n'.join(names)+'\n')
    del u,v,uu,vv,rr,cc
degree=np.asarray(A.sum(axis=1)).ravel();invroot=np.zeros(N);invroot[degree>0]=1/np.sqrt(degree[degree>0]);dangling=degree==0
PT=A.copy();PT.data/=degree[PT.indices]
assert np.allclose(np.asarray(PT.sum(axis=0)).ravel()[~dangling],1,atol=1e-12)
put(OUT/'audit/graph_for_ranking.json',json.dumps({'source_network_nodes':N,'source_edge_records':3157473,'self_loops_removed':2634,'retained_undirected_edges':A.nnz//2,'CSR_nonzero_entries':A.nnz,'isolated_nodes_retained':int(dangling.sum()),'edge_definition':'binary unweighted; symmetric adjacency; duplicate undirected edges previously audited0','raw_weights':'finite positive multiomics sums0.0100000068592017..1.89318300525845, not calibrated probabilities; deliberately not used as probabilities','PPR_column_transition_mass_check_pass':True,'graph_chosen_without_seed_or_test_labels':True},indent=2))
splits_path=OUT/'validation/splits_100.json'
if splits_path.exists():splits=json.loads(splits_path.read_text())
else:
    rng=np.random.default_rng(config['seed']);splits=[]
    for i in range(100):
        perm=rng.permutation(known_idx);splits.append({'repeat':i+1,'train_indices':perm[:45].tolist(),'test_indices':perm[45:].tolist(),'train_ids':names[perm[:45]].tolist(),'test_ids':names[perm[45:]].tolist()})
    put(splits_path,json.dumps(splits,indent=2))
for s in splits:
    assert len(s['train_indices'])==45 and len(s['test_indices'])==17 and not set(s['train_indices'])&set(s['test_indices'])
    assert set(s['train_indices'])|set(s['test_indices'])==set(known_idx)

def ppr(S):
    X=S.copy()
    for it in range(1,201):
        new=.85*PT.dot(X)+.15*S
        if dangling.any():new+=.85*S*X[dangling].sum(axis=0)
        delta=np.abs(new-X).sum(axis=0);X=new
        if delta.max()<1e-9:
            assert np.isfinite(X).all() and (X>=0).all() and np.allclose(X.sum(axis=0),1,atol=1e-9)
            return X,{'iterations':it,'max_L1_delta':float(delta.max())}
    raise RuntimeError('PPR did not converge at fixed200 iterations; paused, no alpha/tolerance change')

for start in range(0,100,10):
    file=OUT/'scores'/f'ppr_batch_{start//10:02d}.npz'
    if file.exists():print(f'reuse PPR batch{start//10}',flush=True);continue
    S=np.zeros((N,10))
    for j in range(10):S[splits[start+j]['train_indices'],j]=1/45
    for j in range(10):assert not S[splits[start+j]['test_indices'],j].any()
    t=time.time();X,diag=ppr(S);np.savez_compressed(file,scores=X)
    put(OUT/'logs'/f'ppr_batch_{start//10:02d}.json',json.dumps({**diag,'repeats':[start+1,start+10],'seconds':time.time()-t,'heldout_personalization_mass':0},indent=2))
    print(f'PPR repeats{start+1}-{start+10} complete in{time.time()-t:.1f}s',flush=True)

def evaluate(scores,ids,test):
    assert np.isfinite(scores).all()
    labels=np.isin(ids,test).astype(int);assert labels.sum()==17
    order=np.lexsort((names[ids],-scores));ss=scores[order];yy=labels[order];cum=yy.cumsum()
    ends=np.r_[np.flatnonzero(ss[1:]!=ss[:-1]),len(ss)-1]
    group_hits=np.diff(np.r_[0,cum[ends]])
    result={'AP':float(np.sum((group_hits/17)*(cum[ends]/(ends+1))))}
    for K in [100,500,1000]:
        cut=ss[K-1];start=int(np.searchsorted(-ss,-cut,side='left'));end=int(np.searchsorted(-ss,-cut,side='right'))
        above=int(cum[start-1]) if start else 0;tiehits=int(cum[end-1])-above
        result[f'Recall@{K}']=float((above+(K-start)*tiehits/(end-start))/17)
        result[f'Recall_lexical@{K}']=float(cum[K-1]/17)
        result[f'boundary_ties@{K}']=end-start
    return result

valfile=OUT/'validation/per_repeat_metrics.csv'
if valfile.exists():metrics=pd.read_csv(valfile)
else:
    rows=[]
    bins=np.full(N,-1,dtype=int);bins[degree>0]=np.floor(4*np.log2(degree[degree>0])).astype(int)
    for i,s in enumerate(splits):
        train=np.array(s['train_indices']);test=np.array(s['test_indices']);ids=np.flatnonzero(~np.isin(np.arange(N),train))
        direct=np.asarray(A[:,train].sum(axis=1)).ravel()/45
        norm=invroot*np.asarray(A[:,train].dot(invroot[train])).ravel()/45
        with np.load(OUT/'scores'/f'ppr_batch_{i//10:02d}.npz') as f:prop=f['scores'][:,i%10]
        all_scores={'Direct_neighbor':direct[ids],'Degree_normalized_neighbor':norm[ids],'PPR':prop[ids],'Random_ranking':np.random.default_rng(np.random.SeedSequence([20261125,i,99])).random(len(ids)),'Degree_ranking':degree[ids]}
        for m_idx,m in enumerate(['Direct_neighbor','Degree_normalized_neighbor','PPR']):
            null=all_scores[m].copy();rng=np.random.default_rng(np.random.SeedSequence([20261125,i,100+m_idx]))
            for b in np.unique(bins[ids]):
                loc=np.flatnonzero(bins[ids]==b);null[loc]=rng.permutation(null[loc])
            all_scores['Degree_matched_'+m]=null
        for method,scores in all_scores.items():rows.append({'repeat':i+1,'method':method,'candidate_count':len(ids),'test_count':17,**evaluate(scores,ids,test)})
    metrics=pd.DataFrame(rows);put(valfile,metrics.to_csv(index=False,float_format='%.17g'))
assert len(metrics)==800
summary=metrics.groupby('method',sort=False)[['Recall@100','Recall@500','Recall@1000','AP']].agg(['mean','std'])
summary.columns=['_'.join(c) for c in summary.columns];summary=summary.reset_index();put(OUT/'validation/summary_metrics.csv',summary.to_csv(index=False,float_format='%.17g'))
means=metrics.groupby('method')[['Recall@100','Recall@500','Recall@1000','AP']].mean()
simple='Degree_normalized_neighbor' if means.loc['Degree_normalized_neighbor','Recall@500']>=means.loc['Direct_neighbor','Recall@500']+.005 else 'Direct_neighbor'
pivot=metrics.pivot(index='repeat',columns='method',values='Recall@500')
diff=pivot.PPR-pivot[simple]
ppr_tests={'mean_R500_gain_at_least_.02':bool(diff.mean()>=.02),'paired_R500_win_fraction_at_least_.60':bool((diff>1e-12).mean()>=.60),'mean_AP_noninferior':bool(means.loc['PPR','AP']>=means.loc[simple,'AP']),'mean_R1000_noninferior':bool(means.loc['PPR','Recall@1000']>=means.loc[simple,'Recall@1000']-.005)}
chosen='PPR' if all(ppr_tests.values()) else simple
matched='Degree_matched_'+chosen
reasonable_tests={'R500_exceeds_random_by_.02':bool(means.loc[chosen,'Recall@500']>=means.loc['Random_ranking','Recall@500']+.02),'AP_exceeds_random':bool(means.loc[chosen,'AP']>means.loc['Random_ranking','AP']),'R500_exceeds_degree_matched':bool(means.loc[chosen,'Recall@500']>means.loc[matched,'Recall@500']),'degree_matched_win_fraction_at_least_.60':bool((pivot[chosen]>pivot[matched]+1e-12).mean()>=.60),'R500_exceeds_raw_degree':bool(means.loc[chosen,'Recall@500']>means.loc['Degree_ranking','Recall@500'])}
selection={'chosen_method':chosen,'chosen_simple_reference':simple,'PPR_stability_tests':ppr_tests,'PPR_vs_simple_mean_R500_difference':float(diff.mean()),'PPR_vs_simple_R500_win_fraction':float((diff>1e-12).mean()),'reasonable_for_mapping':all(reasonable_tests.values()),'reasonable_tests':reasonable_tests,'selection_rule_predeclared':True,'repeated_splits_not_independent_external_validation':True,'no_PPR_forcing':True}
put(OUT/'validation/method_selection.json',json.dumps(selection,indent=2))
put(OUT/'validation/PPR_paired_comparison.csv',pd.DataFrame({'repeat':pivot.index,'PPR_R500':pivot.PPR,'simple_R500':pivot[simple],'difference':diff}).to_csv(index=False))

finalfile=OUT/'results/kernel_scores_all_network_nodes.csv'
if not finalfile.exists():
    if chosen=='Direct_neighbor':score=np.asarray(A[:,known_idx].sum(axis=1)).ravel()/62
    elif chosen=='Degree_normalized_neighbor':score=invroot*np.asarray(A[:,known_idx].dot(invroot[known_idx])).ravel()/62
    else:
        S=np.zeros((N,1));S[known_idx,0]=1/62;X,diag=ppr(S);score=X[:,0];put(OUT/'logs/final_all62_PPR.json',json.dumps(diag,indent=2))
    frame=pd.DataFrame({'gene_id_original':names,'gene_id_system':['AGPv4' if re.fullmatch(r'Zm00001d\d{6}',g) else 'other_original_network_ID' for g in names],'association_score':score,'method':chosen,'is_known_seed':np.isin(np.arange(N),known_idx),'degree_no_selfloops':degree.astype(int),'score_type':'network_association_score_not_biological_probability','source_network':'GSE199932_slimio_lowconf_binary_undirected_no_selfloops','validation_status':'internal_holdout_support' if selection['reasonable_for_mapping'] else 'exploratory_not_demonstrated_beyond_baselines'})
    frame=frame.sort_values(['association_score','gene_id_original'],ascending=[False,True],kind='mergesort').reset_index(drop=True);frame['network_rank_all_nodes']=np.arange(1,N+1)
    candidates=frame[~frame.is_known_seed].copy();candidates['candidate_rank']=np.arange(1,len(candidates)+1)
    frame=frame.merge(candidates[['gene_id_original','candidate_rank']],on='gene_id_original',how='left',validate='one_to_one')
    put(finalfile,frame.to_csv(index=False,float_format='%.17g'))
    put(OUT/'results/kernel_candidates_all.csv',candidates.to_csv(index=False,float_format='%.17g'))
    put(OUT/'results/kernel_candidates_AGPv4.csv',candidates[candidates.gene_id_system=='AGPv4'].to_csv(index=False,float_format='%.17g'))
    for k in [100,500,1000]:put(OUT/'results'/f'kernel_candidates_Top{k}.csv',candidates.head(k).to_csv(index=False,float_format='%.17g'))
state={'state':'RANKING_VALIDATION_COMPLETED_MAPPING_PENDING_CONDITIONAL','source_node_count':N,'known_seeds':62,'all_candidates_excluding_seeds':N-62,'AGPv4_candidates':int((pd.read_csv(OUT/'results/kernel_candidates_all.csv').gene_id_system=='AGPv4').sum()),'selected_method':chosen,'reasonable_for_mapping':selection['reasonable_for_mapping'],'no_historical_outputs_modified':True}
put(OUT/'audit/ranking_stage_status.json',json.dumps(state,indent=2))
print(summary.to_string(index=False),flush=True);print(json.dumps(selection,indent=2),flush=True);print(json.dumps(state,indent=2),flush=True)
