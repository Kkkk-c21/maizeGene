import os
os.environ['OPENBLAS_NUM_THREADS']='4';os.environ['OMP_NUM_THREADS']='4'
from common import *
from scipy.stats import hypergeom,spearmanr
assert json.loads((O/'audit/evaluation_completed.json').read_text())['status']=='COMPLETE'
base=load(O/'cache/base.pkl');genes=base['genes'];gidx={g:i for i,g in enumerate(genes)};refs=base['refids'];ridx={g:j for j,g in enumerate(refs)};meta=load(O/'cache/BP_metadata.pkl');prop=sparse.load_npz(O/'cache/BP_propagated.npz');direct=sparse.load_npz(O/'cache/BP_terminal.npz');eligible=np.flatnonzero(meta['eligible']);E=prop[:,eligible].tocsr();ng=np.asarray(E.sum(axis=1)).ravel();freq=meta['freq'][eligible];ic=meta['IC'][eligible];sim=np.load(O/'cache/BP_gene_to_reference_BMA.npy',mmap_mode='r');termS=np.load(O/'cache/BP_needed_term_Resnik.npy',mmap_mode='r');sindex=load(O/'cache/BP_semantic_index.pkl');rc=sindex['reference_term_columns'];diag=[];bias=[];head=[];status={}
def bh(p):
 order=np.argsort(p);q=np.empty(len(p));q[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]);return q
def enrich(train):
 rows=[gidx[g] for g in train if meta['present'][gidx[g]]];k=np.asarray(E[rows].sum(axis=0)).ravel();p=hypergeom.sf(k-1,meta['N_background'],freq,len(rows));q=bh(p);selected=(q<=.05)&(k>=2);w=np.where(selected,-np.log10(np.maximum(q,1e-300))*ic,0.);norm=np.linalg.norm(w);z=np.asarray(E@w).ravel()/np.sqrt(np.maximum(ng,1))/norm if norm else np.zeros(len(genes));return z,w,k,p,q
for trait,short,path in [('kernel','kernel',P/'experiments/rag_gene_ranking_v1/rag_gene_ranking_v2/results/A0_A1_all44303.csv'),('TBN','tbn',M/'tassel_branch_number_RAG_v1/results/TBN_RAG_A0_A1_all44303.csv')]:
 rows={r['gene_id_v5']:r for r in rd(path)};train=sorted(r['gene_id_v5'] for r in base['registry'] if r['trait']==trait and r['strict_v5_mapping']=='YES');known=set(train);usable=[g for g in train if meta['present'][gidx[g]]];cols=[ridx[g] for g in usable]
 e,w,support,p,q=enrich(train);s=np.asarray(sim[:,cols].mean(axis=1),dtype=float) if cols else np.zeros(len(genes));a0=np.array([float(rows[g]['A0_score' if trait=='kernel' else 'card_similarity']) for g in genes]);a1=np.array([float(rows[g]['A1_score']) for g in genes]);function=.5*rr(e)+.5*rr(s);a2=.5/(60+avg_rank(a0))+.5*rr(function);a1diag=.5/(60+avg_rank(a1))+.5*rr(function);rankE=avg_rank(e);rankS=avg_rank(s);rankF=avg_rank(function);rankA2=avg_rank(a2);rankA0=avg_rank(a0);rankA1=avg_rank(a1)
 selected=np.flatnonzero(w>0);selected_global={eligible[j]:j for j in selected};best=np.argmax(sim[:,cols],axis=1) if cols else np.zeros(len(genes),int)
 profile=[{'GO_ID':meta['terms'][eligible[j]],'name':meta['names'][eligible[j]],'weight':float(w[j]),'q':float(q[j]),'training_support':int(support[j]),'global_background_genes':int(freq[j])} for j in selected];js(O/f'final_candidates/{short}_all_seed_GO_E_profile.json',profile)
 epath=O/f'go_e_full_ranking_{short}.csv';spath=O/f'go_s_full_ranking_{short}.csv';apath=O/f'rag_a2_{short}_all44303.csv'
 ef=epath.open('x',encoding='utf-8',newline='');sf=spath.open('x',encoding='utf-8',newline='');af=apath.open('x',encoding='utf-8',newline='');ew=sw=aw=None
 order=np.lexsort((np.array(genes),-a2));display=np.empty(len(genes),int);display[order]=np.arange(1,len(genes)+1)
 for i in order:
  g=genes[i];missing=not bool(meta['present'][i]);termids=prop.indices[prop.indptr[i]:prop.indptr[i+1]];matches=[selected_global[j] for j in termids if j in selected_global];matches=sorted(matches,key=lambda j:(-w[j],meta['terms'][eligible[j]]));es=[{'GO_ID':meta['terms'][eligible[j]],'name':meta['names'][eligible[j]],'q':float(q[j]),'weight':float(w[j]),'training_support':int(support[j])} for j in matches[:5]]
  evidence={'closest_reference_gene':'NA','candidate_GO_ID':'NA','reference_GO_ID':'NA','MICA_GO_ID':'NA','MICA_name':'NA','MICA_IC':'NA'}
  if not missing and s[i]>0 and cols:
   seed=usable[best[i]];b=meta['terminal'][gidx[seed]];a=meta['terminal'][i];pair=termS[np.ix_(a,[rc[x] for x in b])];ai,bi=np.unravel_index(int(np.argmax(pair)),pair.shape);ta=a[ai];tb=b[bi];common=meta['ancestors'][ta]&meta['ancestors'][tb];mica=min(common,key=lambda t:(-meta['IC'][t],meta['terms'][t]));evidence={'closest_reference_gene':seed,'candidate_GO_ID':meta['terms'][ta],'reference_GO_ID':meta['terms'][tb],'MICA_GO_ID':meta['terms'][mica],'MICA_name':meta['names'][mica],'MICA_IC':float(meta['IC'][mica])}
  flags='NO_BP_GO;GO_channel_RRF_contribution0' if missing else ('BP_GO_present_no_selected_profile_match' if e[i]==0 else 'BP_GO_profile_match')
  er={'gene_id_v5':g,'GO_E_score':'NA' if missing else float(e[i]),'GO_E_rank_tied':float(rankE[i]),'GO_missing':missing,'known_positive_seed':g in known,'most_specific_BP_terms':len(meta['terminal'][i]),'eligible_propagated_BP_terms':int(ng[i]),'selected_profile_terms_matched':len(matches),'top_GO_E_matches':json.dumps(es,ensure_ascii=False),'scoring_scope':'ALL_AVAILABLE_MAPPED_POSITIVES_FINAL_EXPLORATION_NOT_EVALUATION'}
  sr={'gene_id_v5':g,'GO_S_score':'NA' if missing else float(s[i]),'GO_S_rank_tied':float(rankS[i]),'GO_missing':missing,'known_positive_seed':g in known,**evidence,'scoring_scope':'ALL_AVAILABLE_MAPPED_POSITIVES_FINAL_EXPLORATION_NOT_EVALUATION'}
  ar={'gene_id_v5':g,'A0_score':float(a0[i]),'A0_original_rank':rows[g]['A0_rank'],'A0_rank_tied':float(rankA0[i]),'A1_score':float(a1[i]),'A1_original_rank':rows[g]['A1_rank'],'A1_rank_tied':float(rankA1[i]),'GO_E_score':'NA' if missing else float(e[i]),'GO_E_rank_tied':float(rankE[i]),'GO_S_score':'NA' if missing else float(s[i]),'GO_S_rank_tied':float(rankS[i]),'GO_function_score':float(function[i]),'GO_function_rank_tied':float(rankF[i]),'A2_score':float(a2[i]),'A2_rank_tied':float(rankA2[i]),'display_order_only':int(display[i]),'A1_GO_diagnostic_score':float(a1diag[i]),'known_positive_seed':g in known,'BP_GO_missing':missing,'direct_target_GO':bool(base['targetflags'][trait][i]),'most_specific_BP_terms':len(meta['terminal'][i]),'evidence_coverage_flags':flags,'GO_E_evidence':json.dumps(es,ensure_ascii=False),'GO_S_evidence':json.dumps(evidence,ensure_ascii=False),'GO_annotation_source':str(P/'data/maizegdb/relationships/edges_gene_go.csv'),'GO_evidence_code':'NA_UPSTREAM_NOT_PROVIDED','annotation_release':'source-reported20260719 v5','ontology_release':'2026-07-26','model_version':'fixed_GO_functional_ranking_full_v1','candidate_interpretation':'exploratory_current_annotation_functional_association_not_probability_or_independent_validation'}
  if ew is None:
   ew=csv.DictWriter(ef,fieldnames=list(er));ew.writeheader();sw=csv.DictWriter(sf,fieldnames=list(sr));sw.writeheader();aw=csv.DictWriter(af,fieldnames=list(ar));aw.writeheader()
  ew.writerow(er);sw.writerow(sr);aw.writerow(ar)
  diag.append({'trait':trait,'gene_id_v5':g,'known_positive_seed':g in known,'BP_GO_missing':missing,'direct_target_GO':bool(base['targetflags'][trait][i]),'terminal_BP_GO_count':len(meta['terminal'][i]),'propagated_BP_GO_count':int(prop.indptr[i+1]-prop.indptr[i]),'eligible_BP_GO_count':int(ng[i]),'GO_E_selected_matches':len(matches),'GO_E_score':'NA' if missing else float(e[i]),'GO_S_score':'NA' if missing else float(s[i]),'A2_score':float(a2[i]),'GO_E_top_terms':';'.join(x['GO_ID'] for x in es) or 'NA',**evidence})
 ef.close();sf.close();af.close()
 # Each standalone GO file is serialized in its own score order; ties keep identical numeric ranks.
 for rankpath,scorekey in [(epath,'GO_E_score'),(spath,'GO_S_score')]:
  records=rd(rankpath);records.sort(key=lambda x:(-float(x[scorekey]) if x[scorekey]!='NA' else 0.,x['gene_id_v5']))
  with rankpath.open('w',encoding='utf-8',newline='') as h:
   writer=csv.DictWriter(h,fieldnames=list(records[0]));writer.writeheader();writer.writerows(records)
 full=rd(apath);novel=[r for r in full if r['known_positive_seed']=='False'];nscore=np.array([float(r['A2_score']) for r in novel]);nrank=avg_rank(nscore)
 for j,r in enumerate(novel):r['candidate_rank_tied']=float(nrank[j]);r['candidate_display_order_only']=j+1
 for k in [20,50,100,500,1000]:
  top=novel[:k];bound=nscore[k-1];group=int((nscore==bound).sum());lo=int((nscore>bound).sum())+1;hi=lo+group-1
  for r in top:r['TopK_boundary_tie_crosses_cutoff']=bool(lo<=k<hi);r['TopK_boundary_tie_group_size']=group
  cw(O/f'final_candidates/{short}_A2_Top{k}_novel.csv',top)
  head.append({'trait':trait,'K':k,'topK_excludes_all_mapped_known_seeds':True,'GO_missing_count':sum(r['BP_GO_missing']=='True' for r in top),'direct_target_GO_count':sum(r['direct_target_GO']=='True' for r in top),'terminal_GO_count_mean':float(np.mean([int(r['most_specific_BP_terms']) for r in top])),'boundary_tie_group_size':group,'boundary_tie_crosses_cutoff':lo<=k<hi})
 ann=meta['gene_annotation_count'];mask=meta['present']
 for name,z in [('A0',a0),('A1',a1),('GO-E',e),('GO-S',s),('GO-Function',function),('A2',a2)]:
  v=spearmanr(ann[mask],z[mask]).statistic;bias.append({'trait':trait,'method':name,'population':'BP_annotated_all44303_background_only','n':int(mask.sum()),'Spearman_score_vs_terminal_GO_count':'NA' if not np.isfinite(v) else float(v),'interpretation':'association diagnostic; not causal proof of annotation bias removal; no pvalue'})
 status[trait]={'all_genes':len(genes),'all_mapped_positive_seeds':len(train),'BP_annotated_seeds':len(usable),'final_novel_candidates':len(novel),'enriched_terms':len(selected),'final_output':str(apath),'new_independent_function_validation':False}
 print('FINAL_ALL_SEED_COMPLETE',trait,len(genes),'novel',len(novel),'selected',len(selected),flush=True)
cw(O/'go_evidence_diagnostics.csv',diag);cw(O/'audit/final_annotation_count_bias.csv',bias);cw(O/'audit/final_novel_TopK_composition.csv',head);js(O/'audit/final_rankings_completed.json',{'status':'COMPLETE','traits':status,'full_seed_tables_not_used_for_Recall':True})
