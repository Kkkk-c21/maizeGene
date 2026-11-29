# Independent verifier: stdlib/openpyxl only; does not call any registry producer.
from pathlib import Path
import sys,csv,json,hashlib,re,xml.etree.ElementTree as ET,html
from collections import Counter
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
O=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\independent_benchmark_preparation_v1');M=O.parent;P=M.parent.parent;H=M/'historical_issue_resolution_v1'
def rows(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  while True:
   b=f.read(1048576)
   if not b:break
   h.update(b)
 return h.hexdigest()
def emit(p,obj):
 b=json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False).encode('utf-8')
 with p.open('xb') as f:f.write(b)
checks={}
def check(k,x):
 if not x:raise AssertionError(k)
 checks[k]='PASS'
r=rows(O/'positive_evidence_registry.csv');rk={a['record_id']:a for a in r}
check('119_unique_original_positive_records',len(r)==len(rk)==len({a['original_gene_id'] for a in r})==119)
expected={}
for trait in ['kernel','TBN']:
 a=rows(H/('02_kernel_id_audit.csv' if trait=='kernel' else '02_tbn_id_audit.csv'))
 for x in a:
  if x['label']=='1':expected[trait+':'+x['original_ID']]=x
check('exact_original_label_membership_no_TBN_controls',set(rk)==set(expected))
for a in r:
 x=expected[a['record_id']]
 check('label_mapping_network_'+a['record_id'],a['gene_id_v5']==x['strict_v5_ID'] and a['strict_v5_mapping']==('YES' if x['strict_mapping_accepted']=='True' else 'NO') and a['INM_network_present']=='YES' and x['network_present']=='True')
check('mapping_counts_60_53',Counter(x['trait'] for x in r if x['strict_v5_mapping']=='YES')=={'kernel':60,'TBN':53})
check('kernel_unmapped_kept_without_force',[x['original_gene_id'] for x in r if x['trait']=='kernel' and x['gene_id_v5']=='NA']==['Zm00001d015912','Zm00001d052450'])
# Independent read of the author's original workbook, not the extracted CSV alone.
from openpyxl import load_workbook
book=M/'flowering_reproduction/full_prediction_20261123/publication/41588_2022_1262_MOESM3_ESM.xlsx'
w=load_workbook(book,read_only=True,data_only=True); it=w['Supplementary Table 8'].iter_rows(values_only=True)
for z in it:
 if 'V4_ID' in z:head=list(z);break
orig={}
for z in it:
 d=dict(zip(head,z));v=d.get('V4_ID')
 if isinstance(v,str) and v.startswith('Zm00001d'):orig[v]=d
w.close()
check('Table8_original_workbook_contains_63_and_all62',len(orig)==63 and all(a['original_gene_id'] in orig for a in r if a['trait']=='kernel'))
check('Table8_citations_exact',all(a['raw_cited_reference']==orig[a['original_gene_id']]['Reference'] for a in r if a['trait']=='kernel'))
# Verify exactly the fixed ten sources and official metadata identities/dates.
frozen=rows(O/'tables/pilot10_source_frozen.csv');pil={(x['trait'],x['gene_id_v4']):x for x in frozen}
meta=json.loads((O/'references/pilot10_official_publication_metadata.json').read_text(encoding='utf-8-sig'))['resultList']['result'];pm={x['id']:x for x in meta}
check('pilot_frozen_exactly10_and10_metadata',len(pil)==len(pm)==10)
pilrows=[a for a in r if a['pilot10']=='YES']
check('pilot_membership_unchanged',{(a['trait'],a['original_gene_id']) for a in pilrows}==set(pil))
for a in pilrows:
 x=pil[(a['trait'],a['original_gene_id'])];m=pm[x['pmid']]
 check('pilot_source_'+a['record_id'],a['candidate_original_paper_PMID']==x['pmid'] and a['candidate_original_paper_DOI'].lower()==x['doi'].lower()==m['doi'].lower() and a['verified_source_first_publication_date']==m['firstPublicationDate'])
check('grading_counts_A7_B3_D109',Counter(a['evidence_class'] for a in r)=={'A':7,'B':3,'D':109})
check('A_is_single_target_verified_only',all((a['single_gene_target_function_verified']=='YES')==(a['evidence_class']=='A') for a in r))
check('unreviewed_not_false_negative',all(a['single_gene_target_function_verified']=='NA' and a['broader_functional_intervention_supported']=='NA' for a in r if a['evidence_class']=='D'))
check('direct_function_5_kernel_2_TBN',Counter(a['trait'] for a in r if a['single_gene_target_function_verified']=='YES')=={'kernel':5,'TBN':2})
check('direct_function_and_v5_3_2',Counter(a['trait'] for a in r if a['single_gene_target_function_verified']=='YES' and a['strict_v5_mapping']=='YES')=={'kernel':3,'TBN':2})
# Intervention/endpoint support from primary abstracts, not gene-name inference.
for pmid,terms in {'31189659':['transgenic functional complementation','collapsed kernels'],'30535370':['loss-of-function','embryo and endosperm'],'29301905':['seed mutant','endosperm and embryo'],'28981788':['loss of emp11 function','embryo and endosperm'],'26523777':['mutants','defective in seed filling'],'18799737':['mutant','positional cloning'],'21335375':['single mutants','positional cloning']}.items():
 text=re.sub('<[^>]+>','',html.unescape(pm[pmid].get('abstractText',''))).lower()
 check('primary_intervention_abstract_'+pmid,all(t in text for t in terms))
check('UB2_joint_not_single_promoted',rk['TBN:Zm00001d031451']['single_gene_target_function_verified']=='NA' and 'Double mutants' in pm['25512525']['abstractText'])
# TBN identity from existing official aliases plus author reference DOI, without fuzzy ID mapping.
genes={x['gene_id']:x for x in rows(P/'data/maizegdb/core/nodes_gene.csv')};xml=ET.parse(O/'references/TBN_QTG_Miner_author_article.xml').getroot()
refs={x.get('id'):''.join(x.itertext()) for x in xml.iter('ref')}
for x in rows(O/'tables/TBN_pilot_primary_with_author_citation.csv'):
 a=rk['TBN:'+x['gene_id_v4']]
 check('official_symbol_author_source_'+x['gene_id_v4'],genes[a['gene_id_v5']]['symbol'].lower()==x['symbol'].lower() and x['doi'].lower() in refs[x['author_ref_id']].lower())
check('earliest_not_invented',all(a['earliest_global_report_DOI']==a['earliest_global_report_PMID']==a['earliest_global_report_year']=='NA' for a in r))
# Verify all risk-table records match registry and source match is not promoted to causal proof.
l=rows(O/'leakage_risk_matrix.csv');check('risk_119_unique',len(l)==119 and {a['record_id'] for a in l}==set(rk))
check('risk_table_consistent',all(all(str(v)==rk[a['record_id']][k] for k,v in a.items()) for a in l))
check('GO_closure_unassessed_not_safe',all(a['GO_descendant_closure_audited']=='NO' for a in r))
check('all_network_overlap_explicitly_unresolved',all(a['INM_sample_citation_target_overlap'].startswith('POTENTIAL_UNRESOLVED') and a['INM_trait_label_as_raw_edge_input'].startswith('NA;') for a in r))
check('no_false_independence_or_unknown_date',all(a['independent_test_eligible_current_inputs']=='NO' and a['time_out_validation_eligible']=='NO' and a['RAG_current_snapshot_before_label_compilation'].startswith('NO;') for a in r))
check('current_embedding_manifest_2026',json.loads((P/'embeddings/maize-gene-emb-768-full/manifest.json').read_text())['createdAt'].startswith('2026-08-16'))
cohort=rows(O/'validation_cohort_candidates.csv');check('cohort10_eight_mapped_five_endpoint_mapped',len(cohort)==10 and sum(a['strict_v5_mapping']=='YES' for a in cohort)==8 and sum(a['single_gene_target_function_verified']=='YES' and a['strict_v5_mapping']=='YES' for a in cohort)==5)
check('cohort_no_independent_eligibility',all(a['independent_test_eligible_current_inputs']=='NO' for a in cohort))
channels=rows(O/'tables/INM_all_channel_provenance_audit.csv');check('all_four_channels_and_no_claimed_snapshots',len(channels)==4 and all(x['pre_discovery_all_channel_snapshot']=='NA' and x['per_gene_target_source_overlap']=='NA' for x in channels))
# Counts recomputed from CSV independently from summary generator.
s=json.loads((O/'audit/registry_summary.json').read_text())
for t in ['kernel','TBN']:
 a=[x for x in r if x['trait']==t];z=s[t]
 check('summary_'+t,z['original_positive_records']==len(a) and z['strict_v5']==sum(x['gene_id_v5']!='NA' for x in a) and z['evidence_classes']==dict(Counter(x['evidence_class'] for x in a)) and z['knowledge_risk_states']==dict(Counter(x['target_knowledge_risk_state'] for x in a)))
# Historic quality PASS plus all original monitored hashes independently rechecked.
check('historical_independent_PASS',json.loads((H/'audit/final_independent_validation.json').read_text())['status']=='PASS')
history=json.loads((H/'audit/output_hashes.json').read_text());check('historical_output_hashes_unchanged',all(digest(H/p)==v for p,v in history.items()))
for filename in ['baseline_freeze_manifest.csv','evidence_inputs_freeze_manifest.csv']:
 manifest=rows(O/filename);check(filename+'_all_unchanged',all(Path(a['absolute_path']).stat().st_size==int(a['bytes']) and digest(a['absolute_path'])==a['sha256'] for a in manifest))
check('baseline_count150',len(rows(O/'baseline_freeze_manifest.csv'))==150)
for filename in ['positive_evidence_registry.csv','label_provenance_audit.md','leakage_risk_matrix.csv','validation_cohort_candidates.csv','minimal_validation_protocol.md','task_status.md']:
 check('required_'+filename,(O/filename).is_file() and (O/filename).stat().st_size>0)
check('Data11_stopped_after_two_failures',json.loads((O/'references/TBN_Data11_attempt2_receipt.json').read_text())['attempts']==2 and json.loads((O/'references/TBN_Data11_attempt2_receipt.json').read_text())['status']=='BLOCKED')
# No model or full embedding outputs were created; generated artifacts are registries, prose and source checks.
check('no_new_model_or_embedding_files',not any(p.suffix.lower() in {'.pkl','.joblib','.pt','.onnx','.npy','.npz','.faiss'} for p in O.rglob('*') if p.is_file()))
result={'status':'PASS','validator':'independent stdlib/openpyxl direct-source checker; no producer imports','checks':checks,'check_count':len(checks),'frozen_historical_files':150,'original_positive_records':119,'strict_v5_records':113,'source_pilot_records':10,'strict_single_target_verified_records':7,'strict_single_target_and_v5':5,'currently_independent_test_eligible':0,'methodology_remains_BLOCKED':True,'historical_inputs_unchanged':True,'no_new_training_or_retrieval_or_metrics':True}
emit(O/'audit/final_independent_validation.json',result)
outputs={str(p.relative_to(O)):digest(p) for p in sorted(O.rglob('*')) if p.is_file() and p.parent.name!='logs' and p.name!='output_hashes.json'};emit(O/'audit/output_hashes.json',outputs)
print(json.dumps({k:v for k,v in result.items() if k!='checks'},ensure_ascii=False,indent=2),flush=True)
