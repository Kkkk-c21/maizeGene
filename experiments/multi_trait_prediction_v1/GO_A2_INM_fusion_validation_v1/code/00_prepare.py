from common import *
from collections import Counter
import scipy,time
assert json.loads((G/'audit/final_independent_validation.json').read_text())['status']=='PASS'
oldhash=json.loads((G/'audit/output_hashes.json').read_text());reg=rd(I/'positive_evidence_registry.csv');base=load(G/'cache/base.pkl');genes=base['genes'];gidx={g:i for i,g in enumerate(genes)};bp=load(G/'cache/BP_metadata.pkl');nodefile=K/'candidate_ranking_20261125_v1/cache/node_order.txt';nodes=nodefile.read_text(encoding='utf-8-sig').splitlines();node_set=set(nodes);nidx={g:i for i,g in enumerate(nodes)};Apath=K/'candidate_ranking_20261125_v1/cache/full_binary_undirected_no_selfloops.npz'
mapfile=K/'final_MaizeMine_mapping_20261125_v1/tables/kernel_all_candidates_MaizeMine_final.csv';mapsource=K/'final_MaizeMine_mapping_20261125_v1/inputs/genes_to_alias_ids.csv';lookfile=P/'experiments/rag_gene_ranking_v1/corrected_identity_v1/audit/legacy_identity_lookup_used.csv';maprows=rd(mapfile);mp={x['gene_id_original']:x['gene_id_b73v5'] for x in maprows if x['mapping_success']=='True'}
for r in reg:
 if r['strict_v5_mapping']=='YES':
  if r['original_gene_id'] in mp:assert mp[r['original_gene_id']]==r['gene_id_v5']
  mp[r['original_gene_id']]=r['gene_id_v5']
mp={g:v for g,v in mp.items() if g in node_set and v in gidx};assert len(set(mp.values()))==len(mp)
lookup={r['input_term']:r['gene_id_v5'] for r in rd(lookfile) if r['input_term'].startswith('Zm00001d')};assert all(lookup.get(g)==v for g,v in mp.items())
common_v5=sorted(mp.values());inverse={v:g for g,v in mp.items()};common_v4=[inverse[v] for v in common_v5];ci={g:i for i,g in enumerate(common_v5)};common_nodes=np.array([nidx[g] for g in common_v4]);common_GO=np.array([gidx[g] for g in common_v5]);assert len(mp)==25289
for r in reg:
 if r['strict_v5_mapping']=='YES':assert r['gene_id_v5'] in ci
folds=json.loads((G/'config/fixed_splits_with_mapping.json').read_text());assert len(folds)==200
# Original split ID lists must be identical; no use of full-seed final predictions for validation.
ksplits=json.loads((K/'candidate_ranking_20261125_v1/validation/splits_100.json').read_text());tsplits=json.loads((T/'validation/splits_100.json').read_text());source={('kernel',r['repeat']):r for r in ksplits};source.update({('TBN',r['repeat']):r for r in tsplits})
for f in folds:
 o=source[f['trait'],f['repeat']];assert f['train_original_ids']==(o['train_ids'] if f['trait']=='kernel' else o['train_positive_ids']);assert f['test_original_ids']==(o['test_ids'] if f['trait']=='kernel' else o['test_positive_ids']);assert all(g in ci for g in f['test_v5']);assert set(f['train_original_ids']).isdisjoint(f['test_original_ids'])
paths=[G/'audit/final_independent_validation.json',G/'audit/output_hashes.json',G/'config/fixed_protocol.json',G/'config/fixed_splits_with_mapping.json',G/'cache/base.pkl',G/'cache/BP_metadata.pkl',G/'code/common.py',G/'rag_a2_kernel_all44303.csv',G/'rag_a2_tbn_all44303.csv',I/'positive_evidence_registry.csv',mapfile,mapsource,lookfile,nodefile,Apath,K/'candidate_ranking_20261125_v1/validation/splits_100.json',T/'validation/splits_100.json',T/'inputs/sd-slimiolow-57tbnposgenes.txt',T/'inputs/tbn-traingene-57pos+63neg.txt',T/'results/TBN_all30966_network_and_LR.csv',T/'validation/test_positive_ranks.csv',P/'experiments/rag_gene_ranking_v1/rag_gene_ranking_v2/results/A0_A1_all44303.csv',M/'tassel_branch_number_RAG_v1/results/TBN_RAG_A0_A1_all44303.csv',M/'kernel_rag_inm_fusion_v1/results/fusion_main_A50_N50_k60_zero_tied_all25229.csv',M/'tassel_branch_number_RAG_INM_fusion_v1/results/TBN_RAG_INM_fusion_all_common.csv']
for f in folds:
 p=G/f"per_round/{f['trait']}_{f['repeat']:03d}_all44303.csv.gz";assert sha(p)==oldhash[str(p.relative_to(G))];paths.append(p)
cw(O/'audit/input_hashes_before.csv',[{'path':str(p),'bytes':p.stat().st_size,'sha256':sha(p)} for p in paths]);cw(O/'audit/strict_common_identity.csv',[{'gene_id_original':v4,'gene_id_v5':v5,'strict_mapping_status':'strict_reciprocal_one_to_one_cross_source_consistent','mapping_source':str(mapsource),'is_kernel_positive':any(r['trait']=='kernel' and r['original_gene_id']==v4 for r in reg),'is_TBN_positive':any(r['trait']=='TBN' and r['original_gene_id']==v4 for r in reg)} for v4,v5 in zip(common_v4,common_v5)])
# Reconstruct only inexpensive neighbor/SD aggregates from existing graph/distance cache.
A=sparse.load_npz(Apath);assert A.shape==(30966,30966) and not A.diagonal().any();degree=np.asarray(A.sum(axis=1)).ravel();invroot=np.zeros(30966);invroot[degree>0]=1/np.sqrt(degree[degree>0]);nscore=np.zeros((30966,100));
for j,f in enumerate([x for x in folds if x['trait']=='kernel']):
 idx=np.array([nidx[g] for g in f['train_original_ids']]);assert len(idx)==45 and not(set(idx)&{nidx[g] for g in f['test_original_ids']});nscore[:,j]=invroot*np.asarray(A[:,idx]@invroot[idx]).ravel()/45
np.save(O/'cache/kernel_N_all_nodes_100rounds.npy',nscore,allow_pickle=False)
with (T/'inputs/sd-slimiolow-57tbnposgenes.txt').open(encoding='utf-8-sig',newline='') as h:
 reader=csv.reader(h,delimiter='\t');header=next(reader);matrixrows=list(reader)
tnodes=[r[0] for r in matrixrows];D=np.array([r[1:] for r in matrixrows],dtype=np.int32);tcols=header[1:];tidx={g:i for i,g in enumerate(tnodes)};tc={g:j for j,g in enumerate(tcols)};assert D.shape==(30966,57) and set(tnodes)==node_set
sd=np.zeros((30966,100));
for j,f in enumerate([x for x in folds if x['trait']=='TBN']):
 cols=[tc[g] for g in f['train_original_ids']];assert len(cols)==46 and not(set(f['train_original_ids'])&set(f['test_original_ids']));d=D[:,cols];sd[:,j]=(d==1).sum(axis=1)+.01*(d==2).sum(axis=1)
np.save(O/'cache/TBN_SD_all_nodes_100rounds.npy',sd,allow_pickle=False)
# Cross-check all available stored author-SD test scores, without importing historical evaluation denominators.
previous=[x for x in rd(T/'validation/test_positive_ranks.csv') if x['method']=='SD_author'];sd_err=max(abs(sd[tidx[x['gene_id_v4']],int(x['repeat'])-1]-float(x['score'])) for x in previous);assert sd_err<1e-12
# Verify new all-seed aggregates against existing final original-score tables, then REUSE those tables in final stage.
known_kernel=[r['original_gene_id'] for r in reg if r['trait']=='kernel'];ki=np.array([nidx[g] for g in known_kernel]);kn=invroot*np.asarray(A[:,ki]@invroot[ki]).ravel()/62;kernel_error=max(abs(kn[nidx[r['gene_id_original']]]-float(r['association_score'])) for r in maprows);assert kernel_error<1e-12
allSD=(D==1).sum(axis=1)+.01*(D==2).sum(axis=1);tfinal=rd(T/'results/TBN_all30966_network_and_LR.csv');t_error=max(abs(allSD[tidx[r['gene_id_v4']]]-float(r['original_network_score'])) for r in tfinal);assert t_error<1e-12
# Existing final kernels include only nonseeds; missing known-seed values are new trivial all62 aggregates for marked rows only.
np.save(O/'cache/kernel_N_all_seed_reference.npy',kn,allow_pickle=False)
source_audit={'kernel_existing_cache':'whole-network binary no-selfloopCSR; prior score folder contains PPR, not requestedN; v2 script reconstructedN rather than persisting fullfoldN','TBN_existing_cache':'author30966x57 label-independentdistance table; final57seedSD not usedforholdout','kernel_N_formula':'1/45 sum_train A[v,s]/sqrt(deg(v)deg(s)); original all45v4 seeds including unmappedv5 trainseeds','TBN_SD_formula':'sum_46train [I(d=1)+.01I(d=2)]; original46v4 seeds; no label-specific reweighting','network_rebuilds':0,'prior_SD_test_scores_verified':len(previous),'prior_SD_test_score_max_abs_error':sd_err,'all62_N_existing_nonseed_max_abs_error':kernel_error,'all57_SD_existing_final_max_abs_error':t_error}
js(O/'audit/network_seed_and_cache_audit.json',source_audit)
protocol={'version':'GO_A2_INM_fusion_validation_v1_fixed','k':60,'weights':[.5,.5],'fusion_formula':'.5/(60+average_tied_rank_A2)+.5/(60+average_tied_rank_INM)','zero_network_policy':'one shared true average rank; receives same networkRRFterm perfixedformula, no ID-based differences','old_fusion_comparison':'A1+INM rule recomputed with exactsamefold/candidates; historical staticallseedtables never usedforRecall','candidate_universe':'strictlymapped original30966 intersect44303; allcommon25289 minus mapped TRAINpositive only; weakcontrols retained','train_network_seeds':'all original45kernel or46TBN, including unmaptrainv4; no test seed','primary_denominator':'mappedheldoutv5 that are all present in common; original17/11 and unmappedNA reported separately','tie_metrics':'reuse priorGO exact expectedboundaryRecall, expected randomwithin-tieAP, unambiguousTop50unique primary','direct_GO_and_BP_strata':'reuse frozen GO flags; no new ontology orfeature construction','paired_statistics':'descriptive empirical distributions, no independentround pvalues','final':'reuse allseedA2+existingfinalN/SD, markedseedrows; notforRecall','no_tuning':True,'scope':'current_annotation_conditional_heldout_known_positive_recovery_not_leakfree_prediction'}
js(O/'config/fixed_protocol.json',protocol);dump(O/'cache/base.pkl',{'common_v5':common_v5,'common_v4':common_v4,'common_node_indices':common_nodes,'common_GO_indices':common_GO,'common_TBN_indices':np.array([tidx[g] for g in common_v4]),'registry':reg,'GO_base':{'targetflags':base['targetflags'],'genes':genes},'BP_available_common':bp['present'][common_GO],'folds':folds,'node_order':nodes,'TBN_node_order':tnodes})
js(O/'audit/environment.json',{'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'CPU_only':True,'threads':4});print('PREPARATION_COMPLETE common',len(mp),'SDscores_verified',len(previous),'kernel_N_final_maxerr',kernel_error,flush=True)
