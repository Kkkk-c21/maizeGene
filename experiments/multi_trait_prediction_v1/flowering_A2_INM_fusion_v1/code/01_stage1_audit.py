from pathlib import Path
import sys,csv,json,pickle,hashlib,collections,itertools,re
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'flowering_A2_INM_fusion_v1';R=P/'experiments/gene_trait_v1/flowering_readiness_v0_1';H=P/'experiments/gene_trait_v1/inm_flowering_transfer_v0_1';B=M/'flowering_reproduction';Q=B/'full_prediction_20261123/publication';G=M/'GO_functional_ranking_full_v1';K=M/'kernel_development_INM_v1';L=P/'experiments/rag_gene_ranking_v1/corrected_identity_v1/audit/legacy_identity_lookup_used.csv';bridge=P/'data/maizegdb/supplementary/xref/B73v4_to_B73v5_official.tsv';rawmine=K/'final_MaizeMine_mapping_20261125_v1/inputs/genes_to_alias_ids.csv'
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def pk(p):
 with Path(p).open('rb') as f:return pickle.load(f)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(2097152),b''):h.update(b)
 return h.hexdigest()
def put(p,s):
 p=Path(p);b=s.encode('utf-8') if isinstance(s,str) else s
 if p.exists():
  if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
 else:p.write_bytes(b)
def js(p,x):put(p,json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False))
def cw(p,rows):
 from io import StringIO
 rows=list(rows);s=StringIO(newline='');w=csv.DictWriter(s,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows);put(p,s.getvalue())
inputs=[B/'inputs/traingene-34pos+34neg.txt',B/'inputs/train.xlsx',Q/'41588_2022_1262_MOESM3_ESM.xlsx',Q/'table11_original_training_label_match.csv',Q/'publisher_article_text.txt',R/'inm_roster.txt',R/'flowering_seed_review.csv',R/'flowering_id_mapping.csv',R/'paper_review.json',R/'flowering_trait_definition.csv',R/'flowering_model_readiness.md',H/'label_mapping.csv',H/'splits.csv',H/'audit_v2/audit_report.md',L,bridge,rawmine,K/'final_MaizeMine_mapping_20261125_v1/tables/kernel_all_candidates_MaizeMine_final.csv',K/'candidate_ranking_20261125_v1/cache/node_order.txt',K/'candidate_ranking_20261125_v1/cache/full_binary_undirected_no_selfloops.npz',G/'cache/base.pkl',G/'cache/BP_metadata.pkl',G/'config/fixed_protocol.json',G/'audit/final_independent_validation.json',M/'GO_A2_INM_fusion_validation_v1/config/fixed_protocol.json']
cw(O/'audit/input_hashes_before.csv',[{'path':str(p),'bytes':p.stat().st_size,'sha256':sha(p)} for p in inputs]);roster={}
for line in inputs[0].read_text(encoding='utf-8-sig').splitlines():
 if line.strip():a,label=line.split();assert a not in roster;roster[a]=label
assert collections.Counter(roster.values())=={'1':34,'0':34}
# Read original author supplemental Table11, and training workbook; never sealed test labels.
from openpyxl import load_workbook
wb=load_workbook(inputs[2],read_only=True,data_only=True);it=wb['Supplementary Table 11'].iter_rows(values_only=True)
for z in it:
 if 'ID' in z and 'Type' in z:headers=list(z);break
author=[]
for z in it:
 a=dict(zip(headers,z));g=a.get('ID')
 if isinstance(g,str) and g.startswith('Zm00001d'):author.append({str(k):('NA' if v is None else str(v)) for k,v in a.items() if k})
wb.close();assert len(author)==68;byid={a['ID']:a for a in author};assert {g:('1' if x['Type']=='Positive' else '0') for g,x in byid.items()}==roster
wb=load_workbook(inputs[1],read_only=True,data_only=True);it=wb[wb.sheetnames[0]].iter_rows(values_only=True);headers=list(next(it));gene_col=headers.index('00gene');label_col=headers.index('label');ex={str(row[gene_col]):str(int(row[label_col])) for row in it if row[gene_col] is not None};wb.close();assert ex==roster
cw(O/'stage1/author_Table11_verified.csv',author)
base=pk(G/'cache/base.pkl');bp=pk(G/'cache/BP_metadata.pkl');genes=set(base['genes']);gx={g:i for i,g in enumerate(base['genes'])};nodes=set((K/'candidate_ranking_20261125_v1/cache/node_order.txt').read_text(encoding='utf-8-sig').splitlines());prior={x['input_term']:x['gene_id_v5'] for x in rd(L) if re.fullmatch(r'Zm00001d\d{6}',x['input_term'])};reverse=collections.defaultdict(set)
for a,b in prior.items():reverse[b].add(a)
forward=collections.defaultdict(set);back=collections.defaultdict(set)
with bridge.open(encoding='utf-8-sig') as f:
 for line in f:
  z=line.strip().split('\t')
  if len(z)!=2:continue
  for v in z[1].split(','):
   if v.startswith('Zm00001eb'):forward[z[0]].add(v);back[v].add(z[0])
rawv4=collections.defaultdict(set);rawv5=collections.defaultdict(set)
with rawmine.open(encoding='utf-8-sig',newline='') as f:
 for z in csv.reader(f):
  if len(z)<4:continue
  if re.fullmatch(r'Zm00001d\d{6}',z[2]):rawv4[z[2]].add(z[0]);rawv5[z[0]].add(z[2])
primary=rd(R/'flowering_seed_review.csv');train_review={x['original_gene_id']:x for x in primary if x['source']=='INM training'};assert len(train_review)==68
broad=[r for r in primary if r['evidence_class']=='strict_functional_positive'];assert len(broad)==10;historical=rd(H/'label_mapping.csv');old31=[r for r in historical if r['label']=='1' and r['admitted_for_historical_classification']=='True'];assert len(old31)==31
# Explicit source hierarchy: retain prior MaizeMine strict choices; only absence permits independently bidirectional-unique official fallback.
def identity(g):
 if g.startswith('Zm00001eb'):
  if g not in genes:return ('NA','EXCLUDED_UNKNOWN_NATIVE_V5','NA','NA')
  origins=sorted(reverse[g]);v4=origins[0] if len(origins)==1 else 'NA';return(g,'NATIVE_V5_ID_VERIFIED',v4,'B73v5core+existingstrictreverse')
 if g in prior:return(prior[g],'EXISTING_MAIZEMINE_STRICT_1TO1',g,str(L))
 candidates=forward[g]
 if not rawv4[g] and len(candidates)==1:
  v=next(iter(candidates))
  if back[v]=={g} and not(reverse[v]-{g}) and not(rawv5[v]-{g}) and v in genes:return(v,'OFFICIAL_MAIZEGDB_RECIPROCAL_1TO1_ABSENT_RAW_MAIZEMINE',g,str(bridge))
 return('NA','EXCLUDED_NO_UNAMBIGUOUS_ACCEPTED_ID',g,'primaryMaizeMine+officialcrossreference')
func={r['original_gene_id']:r for r in broad};rows=[]
def add(cohort,g,origin,oldv5='NA',label='1',review=None):
 v5,status,nid,source=identity(g);review=review or train_review.get(g,{});a=byid.get(g,{});actual_broad=func.get(g,{});valid=v5!='NA';rows.append({'cohort':cohort,'original_gene_id':g,'current_strict_gene_id_v5':v5,'mapping_status':status,'mapping_source':source,'previous_historical_v5':oldv5 or 'NA','original_author_label':label,'symbol':actual_broad.get('symbol') or a.get('Gene symbol') or review.get('symbol') or 'NA','source_file':str(origin),'author_Table11_reference':a.get('reference','NA'),'author_Table11_description':a.get('Description','NA'),'modern_primary_PMID':actual_broad.get('original_pmid') or 'NA','modern_primary_DOI':actual_broad.get('original_doi') or 'NA','modern_primary_URL':actual_broad.get('original_source') or 'NA','prior_local_function_review_class':review.get('evidence_class','NA'),'broad_maize_function_supported_by_prior_review':'YES' if actual_broad else ('NOT_ESTABLISHED_NOT_NEGATIVE' if label=='1' else 'NO_TRUE_NEGATIVE_VALIDATION'),'actual_reported_endpoint':actual_broad.get('endpoint') or review.get('endpoint') or 'NA','intervention_and_context':actual_broad.get('primary_experiment_and_context') or 'NA','strict_DTA50_DAP_prior_flag':actual_broad.get('strict_dta50_dap','NA'),'in_44303_current_v5':valid and v5 in genes,'INM_original_node_id':nid,'in_complete_INM_lowconf_by_original_or_verified_reverse':nid in nodes if nid!='NA' else False,'strict_v5_and_network_covered':valid and nid in nodes,'BP_available_current_strict_v5':bool(bp['present'][gx[v5]]) if valid else 'NA','most_specific_BP_term_count':int(bp['gene_annotation_count'][gx[v5]]) if valid else 'NA','uniform_FT_timing_cohort_admitted':'NO_NOT_LOCKED','scientific_scope':'provenance_and_coverage_only_no_model_evaluation'})
for g,label in roster.items():add('AUTHOR_POS34' if label=='1' else 'AUTHOR_CONTROL34',g,inputs[0],label=label)
for r in old31:add('HISTORICAL_USED_POS31',r['original_gene_id'],H/'label_mapping.csv',r['gene_id'])
for r in broad:add('BROAD_FUNCTION10',r['original_gene_id'],R/'flowering_seed_review.csv',r['b73_v5_gene_id'],review=r)
assert len(rows)==109;cw(O/'stage1_label_registry.csv',rows)
# The31 are exactly the old admitted34 subset and all were historically heldout, not an external cohort.
oldposv5={r['gene_id'] for r in old31};held=set()
for s in rd(H/'splits.csv'):held.update(set(s['heldout'].split('|'))&oldposv5)
assert held==oldposv5 and {r['original_gene_id'] for r in old31}<={g for g,v in roster.items() if v=='1'}
cohorts=['AUTHOR_POS34','HISTORICAL_USED_POS31','BROAD_FUNCTION10'];overlap=[]
for a,b in itertools.combinations(cohorts,2):
 ar=[r for r in rows if r['cohort']==a];br=[r for r in rows if r['cohort']==b];common_orig={r['original_gene_id'] for r in ar}&{r['original_gene_id'] for r in br};av={r['current_strict_gene_id_v5'] for r in ar if r['current_strict_gene_id_v5']!='NA'};bv={r['current_strict_gene_id_v5'] for r in br if r['current_strict_gene_id_v5']!='NA'};overlap.append({'cohort_A':a,'cohort_B':b,'original_ID_intersection_count':len(common_orig),'current_strict_v5_intersection_count':len(av&bv),'original_ID_intersection':';'.join(sorted(common_orig)),'independent_sets':'NO; repeated/overlapping knownlabels'})
cw(O/'stage1_cohort_overlap.csv',overlap)
coverage=[]
for cohort in ['AUTHOR_POS34','AUTHOR_CONTROL34']+cohorts[1:]:
 a=[r for r in rows if r['cohort']==cohort];coverage.append({'cohort':cohort,'source_records':len(a),'prior_primary_MaizeMine_accepted_or_native':sum(r['mapping_status'] in ['EXISTING_MAIZEMINE_STRICT_1TO1','NATIVE_V5_ID_VERIFIED'] for r in a),'new_verified_official_only_fallback':sum(r['mapping_status'].startswith('OFFICIAL_MAIZEGDB') for r in a),'current_strict_v5_accepted':sum(r['current_strict_gene_id_v5']!='NA' for r in a),'current_strict_v5_unique':len({r['current_strict_gene_id_v5'] for r in a if r['current_strict_gene_id_v5']!='NA'}),'in44303':sum(r['in_44303_current_v5'] for r in a),'original_or_reverse_node_in_network':sum(r['in_complete_INM_lowconf_by_original_or_verified_reverse'] for r in a),'strict_v5_and_INM':sum(r['strict_v5_and_network_covered'] for r in a),'strict_v5_BP_annotated':sum(r['BP_available_current_strict_v5'] is True for r in a),'uniform_endpoint_evaluation_admitted':0,'graph_definition':'existing30966 lowconfbinary fullINM as prior2trait experiments; not a replacementclaim for historicalSection5highconf'})
cw(O/'stage1_coverage_summary.csv',coverage)
changes=[]
for r in historical:
 v5,status,nid,source=identity(r['original_gene_id']);old=r['gene_id'] or 'NA'
 if old!=v5:changes.append({'original_gene_id':r['original_gene_id'],'author_label':r['label'],'old_v5':old,'old_mapping_status':r['mapping_status'],'current_v5':v5,'current_mapping_status':status,'source':source})
cw(O/'stage1/mapping_changes_from_legacy.csv',changes)
fallback=[r for r in rows if r['mapping_status'].startswith('OFFICIAL_MAIZEGDB')];unique_fb={r['original_gene_id']:r for r in fallback};assert set(unique_fb)=={'Zm00001d000176'}
cw(O/'stage1/official_fallback_identity_evidence.csv',[{'original_gene_id':g,'gene_id_v5':r['current_strict_gene_id_v5'],'MaizeGDB_forward_targets':';'.join(sorted(forward[g])),'MaizeGDB_reverse_sources':';'.join(sorted(back[r['current_strict_gene_id_v5']])),'MaizeMine_raw_forward_sources':';'.join(sorted(rawv4[g])) or 'NONE','MaizeMine_raw_reverse_sources':';'.join(sorted(rawv5[r['current_strict_gene_id_v5']])) or 'NONE','source_path':str(bridge),'source_SHA256':sha(bridge),'adjudication':'strictbidirectionalofficialfallback_onlyinnewdirectory; no oldmappingmodified'} for g,r in unique_fb.items()])
# Preserve endpoint differences; no label union to create artificial sample size.
endpoint_status={'Zm00001d000176':'DTA_AND_DTS_REPORTED_SPLIT_EVENTS_REQUIRED','Zm00001d045735':'DTA_EXPLICIT_DAY_REFERENCE_AND_EVENT_THRESHOLD_TO_REGISTER','Zm00001d010752':'LEAF_NUMBER_TRANSITION_PROXY_NOT_TIMING','Zm00001d050649':'THERMAL_TIME_GDU_NOT_CALENDAR_DTA','Zm00001eb418700':'DTA_FROM_TRANSPLANTATION_AND_DTT_FOLLOWUP_DISTINCT','Zm00001d008826':'ANTHESIS_AND_SILKING_OBSERVED_REFERENCE_TIME_UNRESOLVED','Zm00001d047632':'DAYS_FROM_SOWING_BUT_FLOWERING_EVENT_THRESHOLD_UNRESOLVED','Zm00001d011876':'FLOWERING_LONGDAY_EVENT_AND_UNIT_NOT_IN_CURRENT_RECORD','Zm00001d013465':'OVEREXPRESSION_FLOWERING_EVENT_AND_UNIT_NOT_IN_CURRENT_RECORD','Zm00001d048474':'MIXED_FLOWERING_TRANSITION_MEASURES_REQUIRES_ORIGINAL_DATA'}
phenotypes=[]
for r in [x for x in rows if x['cohort']=='BROAD_FUNCTION10']:phenotypes.append({k:r[k] for k in ['original_gene_id','current_strict_gene_id_v5','symbol','modern_primary_PMID','modern_primary_DOI','modern_primary_URL','actual_reported_endpoint','intervention_and_context','strict_DTA50_DAP_prior_flag']}|{'endpoint_adjudication':endpoint_status[r['original_gene_id']],'admitted_as_uniform_timing_positive':False,'review_scope':'reuse priorlocal primaryreview; currentendpointnormalization not established; no false functionalnegative'})
cw(O/'stage1_phenotype_scope_audit.csv',phenotypes)
# Keep indirect/homology/morphology author labels separate from demonstrated timing effects.
classify={'Zm00001d003477':'Arabidopsis/FTreview, no currentmaize targetintervention','Zm00001d016915':'Arabidopsisreview, no currentmaize targetintervention','Zm00001d031662':'Arabidopsis CONSTANS-LIKE5 intervention notsame maizelocus','Zm00001d013259':'ZMM4 paper cannotupgrade ZMM15; reviewedZMM15 assay no earlierflowering','Zm00001d023420':'PEBPexpressioncompendium; reviewedZCN3 assay notpositive timing; nottrue negative','Zm00001d033680':'Dwarf8 polymorphism association; notcausal maizetimingvalidation','Zm00001d026231':'zfl1/zfl2 jointmorphology anddevelopment, standalone timing unresolved','Zm00001d028216':'floret/meristem development nottiming endpoint','Zm00001d048083':'floret/meristem development nottiming endpoint','Zm00001d028905':'context-specific paralog interaction; isolated timing notestablished'}
authq=[]
for a in author:
 if a['Type']!='Positive':continue
 g=a['ID'];rev=func.get(g);authq.append({'original_gene_id':g,'author_symbol':a['Gene symbol'],'author_reference':a.get('reference','NA'),'author_description':a.get('Description','NA'),'prior_review_broad_function':'YES' if rev else 'NOT_ESTABLISHED','modern_primary_PMID':rev.get('original_pmid','NA') if rev else 'NA','modern_primary_DOI':rev.get('original_doi','NA') if rev else 'NA','classification_note':'priorreview supports broad maizefunction; endpoint must be separated' if rev else classify.get(g,'citedtitle/description insufficient to certify single-gene maize flowering timing; keep unresolved'),'admitted_as_uniform_positive':False})
cw(O/'stage1/author34_evidence_adjudication.csv',authq)
network_resources=[{'resource':'completeINM_forproposedN','path':str(K/'candidate_ranking_20261125_v1/cache/full_binary_undirected_no_selfloops.npz'),'status':'AVAILABLE_NOT_REBUILT','definition':'same30966 lowconf fullgraph as kernel/TBN; old nodeorder usedforcoverage only','not_claimed':'not equivalentto historicalSection5 fiveclassifier features'}, {'resource':'historicalSection5trainingmatrix','path':str(B/'inputs/train.xlsx'),'status':'REUSED_LABEL_CROSSCHECK_ONLY','definition':'68 IDs/labels matchauthorroster andTable11','not_claimed':'notfiveclassifier rerun or newN output'}, {'resource':'originalfive_model_delivery','path':str(B/'full_prediction_20261123/results'),'status':'EXISTING_NOT_REEXECUTED','definition':'previousLR/SVM/NN/Bagging/XGBoost and auxiliaryoutputs separateversion','not_claimed':'notthisexperimentA2orN or100round evaluation'}];cw(O/'stage1_network_resource_audit.csv',network_resources)
gate={'stage1_audit':'COMPLETE','evaluation_gate':'BLOCKED','reason_codes':['AUTHOR34_MIXES_MAIZE_FUNCTION_HOMOLOGY_ASSOCIATION_AND_MORPHOLOGY','HISTORICAL31_IS_REUSED_SUBSET_NOT_EXTERNAL_COHORT','BROAD10_HAS_MULTIPLE_NONINTERCHANGEABLE_ENDPOINTS','ORIGINAL_ENDPOINT_METHOD_RECHECK_UNRESOLVED_AFTER_BOUNDED_FAILED_FETCHES','UNIFORM_PHENOTYPE_AND_ADMISSION_NOT_LOCKED'],'all_raw_author_labels':68,'historical_reused_positive_records':31,'broad_prior_function_positive_records':10,'broad_unique_strict_v5_after_official_fallback':10,'explicit_DTA_source_entries_not_yet_harmonized':2,'DTA50_not_imposed_as_current_user_requirement':True,'no_false_claim_other_maize_flowering_positives_absent':True,'uniform_cohort_admitted':0,'new_folds_generated':0,'models_trained':0,'A2_N_or_fusion_scores_generated':0,'new_recall_values_generated':0,'all_sealed_test_labels_unopened':True,'mappingfallback_recorded_onlynewdirectory':True}
js(O/'audit/evaluation_gate.json',gate);js(O/'audit/stage1_summary.json',{'coverage':coverage,'overlap':overlap,'legacy_mapping_changes':len(changes),'new_official_fallback_unique_genes':1,'label_cohort_records':109,'Table11_roster_and_training_workbook_match':True,'historical31_all_seen_in_old_heldouts':True})
print('STAGE1_AUDIT_COMPLETE_BLOCKED',flush=True)
for r in coverage:print(json.dumps(r,ensure_ascii=False),flush=True)
for r in overlap:print('OVERLAP',r['cohort_A'],r['cohort_B'],r['original_ID_intersection_count'],r['current_strict_v5_intersection_count'],flush=True)
