"""Evaluate cached scores under different scopes and decompose ID-transfer effects."""
from common import *
import pandas as pd
import re

def D5(engine):
 before=len(engine.cache);folds,valid=old_folds();registry=read(track(V/'gene_registry.csv','full44303 universe'));genes=np.array([r['gene_id_v5'] for r in registry]);rows=[]
 prior={(r['cohort'],r['trait'],r['fold']):r for r in read(OLD/'per_fold_metrics.csv') if r['status']=='COMPUTED' and r['space']=='full_v5'}
 for f in folds:
  key=(f['cohort'],f['trait'],f['fold'])
  if key not in valid:continue
  s=fold_score(f);ids=genes[~np.isin(genes,f['train'])];q,_,_,idx=engine.project(s,ids)
  for scope,mask in [('A_full_v5',np.ones(len(ids),bool)),('B_strict_native_network',idx>=0),('C_positive_score',q>0)]:
   m,rank=metrics(ids[mask],q[mask],f['test'],f['original_n'])
   if scope=='A_full_v5':
    for k in [50,100,500,1000]:assert np.isclose(m['Recall@'+str(k)],float(prior[key]['Recall@'+str(k)]),atol=1e-13)
   rows.append(dict(record_type='frozen_scope',cohort=f['cohort'],trait=f['trait'],fold=f['fold'],scope=scope,score_recomputed=False,**m))
 # True published QTL cases: same seven original causal genes in every scope,
 # never centered windows. Original57-seed SDg reused without DEG/variant bonuses.
 coordpath=O/'sources/agpv4_gene_coordinates.csv'
 if coordpath.exists():
  annotation=read(track(coordpath,'paper-matching AGPv4.36 GFF gene coordinates'));coords={r['gene_id_v4']:r for r in annotation};annot_ids=np.array(sorted(coords))
  labelset=set(g for g,y in native_labels().items() if y==1);score_rows=read(track(OLD/'original_score_verification.csv','original57-seed cached scores'));lookup={r['original_gene_id']:round(float(r['score'])*100) for r in score_rows}
  qt=pd.read_excel(track(O/'sources/41467_2023_41022_MOESM4_ESM.xlsx','real12 QTL positions'),header=1);qt={r['Trait']:r for _,r in qt.iterrows()};interval_col=next(c for c in next(iter(qt.values())).index if 'QTL interval' in c and 'V4' in c)
  cases=[('qTBN3-1','Zm00001d042795'),('qTBN4-1','Zm00001d052219'),('qTBN4-2','Zm00001d052598'),('qTBN7-1','Zm00001d020804'),('qTBN8-2','Zm00001d012295'),('qTBN8-3','Zm00001d012452'),('qTBN10-2','Zm00001d025939')]
  assert all(g not in labelset for _,g in cases)
  for case,gene in cases:
   row=qt[case];chrom=str(int(row['Chr']));a,b=map(int,re.findall(r'\d+',str(row[interval_col])));region=[g for g,c in coords.items() if c['chromosome']==chrom and int(c['start'])<=b and int(c['end'])>=a]
   for scope,chosen in [('A_AGPv4_annotation',annot_ids),('B_annotated_native_network',[g for g in annot_ids if g in engine.index]),('C_annotated_positive_score',[g for g in annot_ids if lookup.get(g,-1)>0]),('D_real_published_QTL',region)]:
    ids=np.array([g for g in chosen if g not in labelset]);q=np.array([lookup.get(g,-1) for g in ids]);m,rank=metrics(ids,q,[gene])
    rows.append(dict(record_type='published_QTL_fixed7',trait='tassel_branch_number',case=case,test_gene=gene,scope=scope,assembly='AGPv4 Ensembl36',chromosome=chrom,interval_start=a,interval_end=b,test_inside_published_interval=gene in region,source='SupplementaryData1 exactV4 interval; matching Ensembl36 annotation',reference_count=57,score_type='cached SDg only; no DEG/variant SDw',rank_min=rank[0]['rank_min'],rank_max=rank[0]['rank_max'],rank_percentile_min=rank[0]['rank_percentile_min'],rank_percentile_max=rank[0]['rank_percentile_max'],**m))
 else:rows.append(dict(record_type='published_QTL_fixed7',scope='D_real_published_QTL',status='BLOCKED_NO_MATCHED_AGPV4_ANNOTATION'))
 assert len(engine.cache)==before,'D5 must not recompute distances'
 save('candidate_space_comparison.csv',rows)
 grouped=defaultdict(dict)
 for r in rows:
  if r['record_type']=='frozen_scope':grouped[r['cohort'],r['trait'],r['fold']][r['scope']]=r
 exact=sum(all(np.isclose(v['A_full_v5']['Recall@'+str(k)],v['B_strict_native_network']['Recall@'+str(k)]) and np.isclose(v['A_full_v5']['Recall@'+str(k)],v['C_positive_score']['Recall@'+str(k)]) for k in [50,100,500,1000]) for v in grouped.values())
 js('cache/D5_state.json',{'status':'COMPLETE','frozen_folds':len(grouped),'fixedK_identical_A_B_C_folds':exact,'real_QTL_cases':7 if coordpath.exists() else 0,'distance_recomputations':0,'no_synthetic_windows':True,'note':'A/B/C zero and uncovered genes already unranked; fixedK cannot improve by deleting only unranked genes. Percent budgets change.'})
 print('D5_DONE',len(rows),'fixedK equal',exact,flush=True)

def D6(engine):
 labels=native_labels();author=[g for g,y in labels.items() if y==1];oldmapping=read(track(MN.parent/'maizenetome_v5_transfer/network_node_v5_mapping.csv','prior per-node strict mapping audit'));audit={r['node_id_source']:r for r in oldmapping if r['layer']=='Slim_Integrative_Omics_Low_confidence'}
 rows=[]
 for g in author:
  m=audit.get(g,{})
  rows.append(dict(record_type='author_positive_mapping',gene_id_v4=g,gene_id_v5=engine.mapping.get(g),strict_mapped=g in engine.mapping,in_native_network=g in engine.index,cardinality=m.get('mapping_cardinality'),mapping_status=m.get('mapping_status'),note='unmapped gene retained in original57 denominator'))
 splits=load(track(O/'cache/author_holdout_splits20.json','frozen new diagnostic20 splits'));v5full=np.array([r['gene_id_v5'] for r in read(track(V/'gene_registry.csv','fullv5 universe'))])
 for split in splits:
  train=split['train'];test=split['test'];matched_train=[g for g in train if g in engine.mapping];matched_test=[g for g in test if g in engine.mapping]
  original=engine.score(train);matched=engine.score(matched_train);native_ids=np.array([g for g in engine.nodes if g not in train])
  q,_,_,_=engine.project(original,native_ids,'v4');m,_=metrics(native_ids,q,test);rows.append(dict(record_type='seed_loss_control',repeat=split['repeat'],condition='original45_seeds',original_train_n=len(train),effective_train_n=len(train),original_test_n=len(test),**m))
  q,_,_,_=engine.project(matched,native_ids,'v4');m,_=metrics(native_ids,q,test);rows.append(dict(record_type='seed_loss_control',repeat=split['repeat'],condition='strictly_mappable_seed_subset_same_candidate_and_all12_tests',original_train_n=len(train),effective_train_n=len(matched_train),lost_reference_ids=sorted(set(train)-set(matched_train)),original_test_n=len(test),**m))
  if not matched_test:
   rows.append(dict(record_type='matched_version_control',repeat=split['repeat'],status='NA_NO_MAPPABLE_TEST',original_test_n=len(test)));continue
  native=np.array([g for g in engine.nodes if g not in matched_train]);mapped=np.array([g for g in native if g in engine.mapping]);full=v5full[~np.isin(v5full,[engine.mapping[g] for g in matched_train])]
  for condition,ids,namespace,tests in [('V4_full_native_background',native,'v4',matched_test),('V5_strict_network_background',np.array([engine.mapping[g] for g in mapped]),'v5',[engine.mapping[g] for g in matched_test]),('V5_full44303_background',full,'v5',[engine.mapping[g] for g in matched_test])]:
   q,_,_,_=engine.project(matched,ids,namespace);m,rank=metrics(ids,q,tests)
   rows.append(dict(record_type='matched_version_control',repeat=split['repeat'],condition=condition,effective_train_n=len(matched_train),original_test_n=len(test),matched_test_n=len(matched_test),lost_test_ids=sorted(set(test)-set(matched_test)),matched_test_coverage=len(matched_test)/len(test),native_candidate_count=len(native),strict_network_candidate_count=len(mapped),candidate_background_loss=len(native)-len(mapped),same_retained_gene_scores=True,full_original_test_Recall500=m['Recall@500']*len(matched_test)/len(test),mean_test_rank_min=float(np.mean([r['rank_min'] for r in rank if r['rank_min'] is not None])) if any(r['rank_min'] is not None for r in rank) else None,**m))
 save('version_mapping_impact.csv',rows);js('cache/D6_state.json',{'status':'COMPLETE','author_positive_total':57,'strict_mapped_author_positive':sum(g in engine.mapping for g in author),'mapping_categories':dict(__import__('collections').Counter(audit.get(g,{}).get('mapping_cardinality','NA') for g in author)),'native_nodes':len(engine.nodes),'strict_mapped_native_nodes':sum(g in engine.mapping for g in engine.nodes),'split_controls':20,'seed_loss_and_background_loss_separated':True,'unmapped_tests_explicit':True,'scoring_graph_never_pruned_to_v5':True})
 print('D6_DONE',flush=True)
