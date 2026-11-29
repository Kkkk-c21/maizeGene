"""Author-distribution reconstruction, fresh fixed holdouts and curated-seed controls."""
from common import *
import pandas as pd
import re
from scipy.stats import ttest_ind
from sklearn.model_selection import ShuffleSplit

def auc(a,b):
 b=np.sort(b);return float(np.mean((np.searchsorted(b,a,'left')+.5*(np.searchsorted(b,a,'right')-np.searchsorted(b,a,'left')))/len(b)))
def D1(engine):
 labels=native_labels();rr=read(track(OLD/'original_score_verification.csv','verified full author scores'));by={r['original_gene_id']:r for r in rr}
 q=np.array([round(float(by[g]['score'])*100) for g in engine.nodes],dtype=np.int32)
 pos=[g for g,y in labels.items() if y==1];neg=[g for g,y in labels.items() if y==0];bkg=[g for g in engine.nodes if g not in labels]
 rows=[];groups={}
 for mode in ['all_original_scores','positive_score_filter_reconstruction']:
  for name,genes in [('positive',pos),('weak_control',neg),('unlabelled_background',bkg)]:
   vals=np.array([q[engine.index[g]]/100 for g in genes]);vals=vals[vals>0] if mode.startswith('positive_score') else vals;groups[mode,name]=vals
   rows.append(dict(record_type='distribution',cohort=mode,group=name,n=len(vals),mean=float(vals.mean()),median=float(np.median(vals)),SD=float(vals.std(ddof=1)),minimum=float(vals.min()),maximum=float(vals.max()),interpretation='all57 references used; descriptive not holdout'))
  for other in ['weak_control','unlabelled_background']:
   a=groups[mode,'positive'];b=groups[mode,other];test=ttest_ind(a,b,equal_var=True);pooled=np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/(len(a)+len(b)-2));ar=auc(a,b)
   rows.append(dict(record_type='effect',cohort=mode,comparison='positive_vs_'+other,n_positive=len(a),n_comparator=len(b),ROC_AUC=ar,Cliffs_delta=2*ar-1,Cohens_d=float((a.mean()-b.mean())/pooled),t_statistic=float(test.statistic),two_sided_Student_p=float(test.pvalue),statistical_scope='group-level descriptive; background/control not established true negatives'))
 count={k:len(groups['positive_score_filter_reconstruction',k]) for k in ['positive','weak_control','unlabelled_background']};assert count==dict(positive=52,weak_control=62,unlabelled_background=26044)
 rows.append(dict(record_type='admission_audit',status='COUNTS_EXACTLY_RECONSTRUCTED_RULE_NOT_EXPLICITLY_PUBLISHED',rule='same uniform Score>0 filter, no gene-wise deletion',positive_n=52,weak_control_n=62,background_n=26044,source_data_limitation='SourceData26 sheets do not include Figure2c; exact plotted per-ID values/filter command not supplied'))
 m,rank=metrics(engine.nodes,q,pos,rank_zero=True)
 rows.extend(dict(record_type='positive_genome_rank',cohort='all57_seed_descriptive',**r) for r in rank);rows.append(dict(record_type='descriptive_retrieval',cohort='all57_seed_descriptive',**m))
 table=pd.read_excel(track(O/'sources/41467_2023_41022_MOESM14_ESM.xlsx','author Data11'),header=1);table=table[table['Label'].isin([0,1])]
 assert len(table)==120
 for label in [1,0]:rows.append(dict(record_type='ML_admission',label=label,all_records=int((table.Label==label).sum()),ML_yes=int(((table.Label==label)&table['Available for Machine Learning or not'].eq('yes')).sum()),explanation='explicit Data11 flag explains32 positive55 controls for ML, not arbitrary label disagreement'))
 save('original_fig2c_reproduction.csv',rows)
 results=[];splits=[]
 for repeat,(tr,te) in enumerate(ShuffleSplit(n_splits=20,test_size=.2,random_state=20261129).split(pos),1):
  seeds=[pos[i] for i in tr];test=[pos[i] for i in te];assert len(seeds)==45 and len(test)==12 and set(seeds).isdisjoint(test)
  s=engine.score(seeds);ids=np.array([g for g in engine.nodes if g not in seeds]);score=s['q'][[engine.index[g] for g in ids]];r,_=metrics(ids,score,test)
  results.append(dict(analysis='new_diagnostic_45train12test',repeat=repeat,random_seed=20261129,reference_count=len(seeds),test_count=len(test),**r));splits.append(dict(repeat=repeat,train=seeds,test=test))
 save('original_sd_holdout_metrics.csv',results);js('cache/author_holdout_splits20.json',splits)
 js('cache/D1_state.json',{'status':'COMPLETE_WITH_FIGURE_SOURCE_LIMITATION','filtered_counts':count,'holdout_repeats':20,'holdout_seed_count':45,'holdout_test_count':12,'mean_holdout':{k:float(np.mean([r[k] for r in results])) for k in results[0] if k.startswith('Recall@')},'source_data_sheets':pd.ExcelFile(O/'sources/41467_2023_41022_MOESM26_ESM.xlsx').sheet_names})
 print('D1_DONE',count,flush=True)

def D2(engine):
 author=pd.read_excel(track(O/'sources/41467_2023_41022_MOESM14_ESM.xlsx','author Data11'),header=1);author=author[author.Label.eq(1)]
 current=[r for r in read(track(V/'gene_trait_functional_labels.csv','current strict functional labels')) if r['trait_id']=='tassel_branch_number']
 evidence=read(track(STAGE/'TBN_gene_evidence_expansion.csv','prior adjudicated endpoints'))
 ev={}
 for r in evidence:
  g=r['strict_network_v4']
  if g.startswith('Zm00001d'):ev[g]=r
 cur={engine.reverse[r['gene_id_v5']]:r for r in current if r['gene_id_v5'] in engine.reverse}
 author_ids=set(author['Gene ID V4']);rows=[];qualified=[]
 for _,row in author.iterrows():
  g=row['Gene ID V4'];e=ev.get(g,{});c=cur.get(g);exact=e.get('evidence_tier')=='A1' and e.get('endpoint_scope')=='TARGET' and bool(e.get('maize_functional_intervention'))
  if exact and g in engine.mapping:qualified.append(g)
  status='DIRECT_TARGET_PRIOR_ADJUDICATION' if exact else 'BROADER_PHENOTYPE_NOT_EQUIVALENT' if e.get('evidence_tier')=='A2' else 'PENDING_EXPERIMENT_AND_ENDPOINT_VERIFICATION'
  rows.append(dict(gene_id_v4=g,gene_id_v5=engine.mapping.get(g),author_positive=True,in_current_functional_library=c is not None,current_phenotype=c['phenotype_examples'] if c else None,author_annotation=row['Functional annotation'],author_reference=row['Reference'],ML_available=row['Available for Machine Learning or not'],evidence_class=status,experiment=e.get('maize_functional_intervention'),adjudicated_DOI=e.get('doi'),adjudication_source=e.get('source_locator'),network_covered=g in engine.index,author_reference_qualification=exact and g in engine.mapping,not_admitted_reason=None if c else 'No exact endpoint/direct-maize-intervention adjudication in current strict registry, or strict mapping unresolved; author positive label alone not upgraded'))
 for g,c in cur.items():
  if g not in author_ids:rows.append(dict(gene_id_v4=g,gene_id_v5=c['gene_id_v5'],author_positive=False,in_current_functional_library=True,current_phenotype=c['phenotype_examples'],adjudicated_DOI=c['doi'],network_covered=g in engine.index,evidence_class='CURRENT_FUNCTIONAL_LABEL_NOT_AUTHOR57',not_admitted_reason='current independent record, not in author reference57'))
 save('tbn_seed_comparison.csv',rows)
 folds,_=old_folds();f=sorted([f for f in folds if f['trait']=='tassel_branch_number' and f['cohort']=='v03_source_grouped_exploratory'],key=lambda f:f['fold'])[0]
 tests=f['test'];blocked=set(tests);test_dois={x.split(':',1)[1].lower() for x in f.get('source_keys',[]) if x.startswith('doi:')}
 for r in current:
  if r['gene_id_v5'] in blocked:test_dois.update(re.findall(r'10\.\d+/[^;|\s]+',r['doi'].lower()))
 def allowed(g):
  if g not in engine.mapping or engine.mapping[g] in blocked:return False
  refs=(cur.get(g,{}).get('doi','')+'|'+ev.get(g,{}).get('doi','')).lower();return not any(d in refs for d in test_dois)
 A=sorted(g for g in cur if g in engine.index and allowed(g));B=sorted(g for g in qualified if g in engine.index and allowed(g));C=sorted(set(A)|set(B))
 registry=read(track(V/'gene_registry.csv','full v5 universe'));excluded=set(f['train'])|{engine.mapping[g] for g in C};ids=np.array([r['gene_id_v5'] for r in registry if r['gene_id_v5'] not in excluded]);assert blocked<=set(ids)
 rng=np.random.default_rng(20261129);out=[]
 def run(group,seeds,rep,kind,requested):
  if not seeds:return {'record_type':kind,'group':group,'repeat':rep,'requested_n':requested,'available_n':len(C),'status':'NA_NO_QUALIFIED_SEED'}
  s=engine.score(seeds);q,_,_,_=engine.project(s,ids);m,_=metrics(ids,q,tests,den=f['original_n'])
  return dict(record_type=kind,group=group,repeat=rep,requested_n=requested,actual_n=len(seeds),status='COMPUTED',test_fold=f['fold'],test_genes=tests,reference_genes=seeds,**m)
 for name,pool in [('A_current_strict',A),('B_author_endpoint_qualified',B),('C_verified_union',C)]:out.append(run(name,pool,0,'pool_comparison',len(pool)))
 for n in [1,3,5,10,20,30,40]:
  if n>len(C):out.append(dict(record_type='seed_count',group='C_verified_union',requested_n=n,available_n=len(C),repeats=0,status='NA_INSUFFICIENT_QUALIFIED_POOL'));continue
  for rep in range(1,101):out.append(run('C_verified_union',sorted(rng.choice(C,n,replace=False).tolist()),rep,'seed_count',n))
 n=min(len(A),len(B))
 if n:
  for name,pool in [('A_current_strict',A),('B_author_endpoint_qualified',B)]:
   for rep in range(1,101):out.append(run(name,sorted(rng.choice(pool,n,replace=False).tolist()),rep,'matched_count_composition',n))
 else:out.append(dict(record_type='matched_count_composition',status='NA_NO_MATCHED_NONEMPTY_POOL'))
 save('seed_count_sensitivity.csv',out);js('cache/D2_state.json',{'status':'COMPLETE_WITH_LIMITED_QUALIFIED_POOL','author_positive57':len(author),'current_strict_records':len(current),'author_in_current':sum(g in cur for g in author_ids),'author_qualified_before_test_exclusion':len(qualified),'fixed_test_fold':f,'blocked_test_DOIs':sorted(test_dois),'A':A,'B':B,'C':C,'candidate_count':len(ids),'seed_count_requested':[1,3,5,10,20,30,40],'random_seed':20261129,'note':'Qualified author pool is not all57. No unreviewed author label silently promoted.'})
 print('D2_DONE pools',len(A),len(B),len(C),flush=True)
