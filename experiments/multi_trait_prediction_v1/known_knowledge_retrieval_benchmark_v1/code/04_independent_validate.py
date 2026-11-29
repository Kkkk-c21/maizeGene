# Independent result checker: fresh source reads, independent TopK sorting; no producer imports.
from pathlib import Path
import csv,json,hashlib,math,statistics,re,datetime,gzip,collections,sys
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';B=M/'known_knowledge_retrieval_benchmark_v1';H=M/'historical_data_feasibility_v1';I=M/'independent_benchmark_preparation_v1';checks={}
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def hashfile(p):
 d=hashlib.sha256()
 with Path(p).open('rb') as f:
  while True:
   b=f.read(2097152)
   if not b:break
   d.update(b)
 return d.hexdigest()
def ck(key,value):
 if not value:raise AssertionError(key)
 checks[key]='PASS'
def close(x,y):return math.isclose(float(x),float(y),rel_tol=1e-12,abs_tol=1e-14)
reg=rd(I/'positive_evidence_registry.csv');fixed={t:[x for x in reg if x['trait']==t and x['strict_v5_mapping']=='YES'] for t in ['kernel','TBN']}
ck('original119_mapped60_53',len(reg)==119 and [len(fixed[t]) for t in ['kernel','TBN']]==[60,53])
benchmark=rd(B/'retrieval_benchmark.csv');positives=rd(B/'retrieval_positive_ranks.csv');strata=rd(B/'retrieval_leakage_stratification.csv');delta=rd(B/'retrieval_change_by_K.csv')
ck('required_row_counts',len(benchmark)==20 and len(positives)==238 and len(strata)==120 and len(delta)==10)
ck('positive_records_not_dropped',len({(x['record_id'],x['method']) for x in positives})==238)
refs=rd(P/'experiments/rag_gene_ranking_v1/evidence_enrichment_v2/evidence/gene_card_PMID_references_unreviewed.csv');byref=collections.defaultdict(list)
for r in refs:byref[r['gene_id_v5']].append(r['card_reference_text'])
# Entire retained card bibliography, not original-paper-only classification.
explicit={}
for r in reg:
 titlehit=False
 for text in byref[r['gene_id_v5']]:
  if r['trait']=='TBN':titlehit=bool(re.search(r'\btassel\s+branch(?:ing\b|\s+number\b)',text,re.I))
  else:titlehit=bool(re.search(r'(seed|embryo|endosperm|kernel).{0,35}(develop|matur|fill)|(develop|matur|fill).{0,35}(seed|embryo|endosperm|kernel)',text,re.I))
  if titlehit:break
 explicit[r['record_id']]=titlehit or r['target_knowledge_risk_state']=='DIRECT_TARGET_KNOWLEDGE_PRESENT'
ck('new_direct_text_counts17_1',[sum(explicit[x['record_id']] for x in fixed[t]) for t in ['kernel','TBN']]==[17,1])
alltop={};sourcefiles={'kernel':P/'experiments/rag_gene_ranking_v1/rag_gene_ranking_v2/results/A0_A1_all44303.csv','TBN':M/'tassel_branch_number_RAG_v1/results/TBN_RAG_A0_A1_all44303.csv'}
for t,path in sourcefiles.items():
 source=rd(path);d={x['gene_id_v5']:x for x in source};ck('source44303unique_'+t,len(d)==len(source)==44303)
 ids={x['gene_id_v5'] for x in fixed[t]};ck('mapped_positive_coverage_'+t,ids<=set(d))
 for method in ['A0','A1']:
  sc='A0_score' if t=='kernel' and method=='A0' else ('card_similarity' if method=='A0' else 'A1_score');rank=method+'_rank'
  ordered=sorted(source,key=lambda x:(-float(x[sc]),x['gene_id_v5']));ck('independent_sort_equals_stored_'+t+method,all(int(x[rank])==n for n,x in enumerate(ordered,1)))
  positions=[int(d[x][rank]) for x in ids];selected={}
  for k in [20,50,100,500,1000]:
   top={x['gene_id_v5'] for x in ordered[:k]};hits=top&ids;selected[k]=hits
   b=next(x for x in benchmark if x['trait']==t and x['method']==method and int(x['K'])==k)
   ck('metric_'+t+method+str(k),int(b['Hit_at_K_count'])==len(hits) and close(b['Recall_at_K'],len(hits)/len(ids)) and int(b['strict_mapped_denominator'])==len(ids) and int(b['mapped_missing_from_ranking'])==0)
   ck('rank_distribution_'+t+method+str(k),close(b['positive_rank_median'],statistics.median(positions)) and int(b['positive_rank_min'])==min(positions) and int(b['positive_rank_max'])==max(positions) and close(b['positive_rank_mean'],statistics.mean(positions)))
   ck('no_cross_boundary_ties_'+t+method+str(k),float(ordered[k-1][sc])>float(ordered[k][sc]))
   for sr in [x for x in strata if x['trait']==t and x['method']==method and int(x['K'])==k]:
    g=sr['stratum']
    members=[]
    for r in fixed[t]:
     yes=g=='ALL_MAPPED' or g=='DIRECT_TARGET_TEXT' and explicit[r['record_id']] or g=='NO_DIRECT_TARGET_TEXT_DETECTED' and not explicit[r['record_id']] or g=='POTENTIAL_SOURCE_ONLY' and not explicit[r['record_id']] and r['target_knowledge_risk_state']=='POTENTIAL_SOURCE_KNOWLEDGE' or g=='UNRESOLVED_NOT_PROVEN_SAFE' and not explicit[r['record_id']] and r['target_knowledge_risk_state']=='UNRESOLVED_NOT_PROVEN_SAFE' or g=='VERIFIED_TARGET_FUNCTION_STRICT_V5' and r['single_gene_target_function_verified']=='YES'
     if yes:members.append(r)
    mids={r['gene_id_v5'] for r in members};n=len(mids);h=len(mids&top)
    ck('stratum_'+t+method+str(k)+g,int(sr['stratum_positive_denominator'])==n and int(sr['Hit_at_K_count'])==h and ((n==0 and sr['Recall_at_K_within_stratum']=='NA') or n>0 and close(sr['Recall_at_K_within_stratum'],h/n)))
  alltop[t,method]=selected
  for a in [x for x in positives if x['trait']==t and x['method']==method]:
   r=next(x for x in reg if x['record_id']==a['record_id']);mapped=r['strict_v5_mapping']=='YES'
   ck('positive_'+a['record_id']+method,a['gene_id_v5']==r['gene_id_v5'] and a['benchmark_observed_direct_target_text']==('YES' if explicit[r['record_id']] else 'NOT_DETECTED_NOT_SAFE') and (mapped and int(a['retrieval_rank'])==int(d[r['gene_id_v5']][rank]) and close(a['retrieval_score'],d[r['gene_id_v5']][sc]) or not mapped and a['retrieval_rank']=='NA' and a['retrieval_score']=='NA'))
 for k in [20,50,100,500,1000]:
  a=alltop[t,'A0'][k];b=alltop[t,'A1'][k];dr=next(x for x in delta if x['trait']==t and int(x['K'])==k)
  ck('paired_change_'+t+str(k),int(dr['newly_found_count'])==len(b-a) and int(dr['no_longer_found_count'])==len(a-b) and int(dr['net_hit_change'])==len(b)-len(a))
# Resource inventory paths/hashes; distinguish ontology from annotation and exact header versions.
inv=rd(H/'historical_resource_inventory.csv');di={x['resource_id']:x for x in inv}
ck('resource29_four_statuses',len(inv)==29 and len({x['availability_status'] for x in inv})==4)
for x in inv:
 if x['local_exists']=='True':ck('resource_path_sha_'+x['resource_id'],Path(x['local_path']).is_file() and hashfile(x['local_path'])==x['sha256'])
for key in ['GO_DAG_1','GO_DAG_2','GO_DAG_3']:
 with Path(di[key]['local_path']).open(encoding='utf-8-sig') as f:
  header=[next(f).strip() for _ in range(4)]
 ck('ontology_header_'+key,any(di[key]['content_version_or_release'] in z for z in header))
ck('path_date_mismatch_not_hidden',di['GO_DAG_2']['content_version_or_release']=='releases/2026-06-15' and '2026-06-19' in di['GO_DAG_2']['local_path'])
geo=(H/'references/GEO_series_metadata.txt').read_text();zen=json.loads((H/'references/Zenodo_release_metadata.json').read_text())
ck('GEO_official_dates','!Series_status = Public on Oct 30 2022' in geo and '!Series_last_update_date = Jun 03 2024' in geo)
ck('Zenodo_official_date_no_archive_download',zen['metadata']['publication_date']=='2022-10-29' and di['INM_ZENODO_ARCHIVE']['local_exists']=='False' and not any(x.suffix=='.zip' for x in H.rglob('*')))
netreceipt=json.loads((M/'kernel_development_INM_v1/reproduction_20261125_v1/audit/lowconf_download_receipt.json').read_text());ck('network_official_payload_hash',di['INM_LOWCONF']['sha256']==netreceipt['compressed_sha256'])
# Independently recount metadata and GAF dates. No source text/model inference.
keys={x['source_record_key'] for x in rd(P/'embeddings/literature-full-v1/faiss/papers_index.csv')};master=rd(P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0/papers_master.csv');counter=collections.Counter()
for a in master:
 if a['source_record_key'] in keys:counter[a['year'] if re.fullmatch(r'(18|19|20)\d{2}',a['year']) else 'NA_invalid_or_missing']+=1
ys=json.loads((H/'audit/indexed_literature_year_summary.json').read_text());ck('paper_master72467_index71767',len(master)==72467 and len(keys)==71767 and keys<={x['source_record_key'] for x in master} and dict(counter)==ys['indexed_year_counts'])
for a in json.loads((H/'audit/legacy_GAF_date_audit.json').read_text()):
 count=valid=0
 with gzip.open(a['path'],'rt',encoding='utf-8-sig') as f:
  for line in f:
   if line.startswith('!'):continue
   count+=1;fields=line.rstrip('\n').split('\t');s=fields[13] if len(fields)>13 else ''
   if len(s)==8 and s.isdigit():
    try:datetime.date(int(s[:4]),int(s[4:6]),int(s[6:8]));valid+=1
    except ValueError:pass
 ck('GAF_date_'+Path(a['path']).parent.name,count==a['annotation_rows'] and valid==a['strict_valid_dates'] and count-valid==a['invalid_dates'])
ck('no_new_temporal_cohort_claim',json.loads((H/'audit/history_summary.json').read_text())['strict_temporal_fusion_cohort_currently_confirmed']==0)
# Inputs remain byte-identical; no old labels/ranks/vectors/network writes.
for directory in [B,H]:
 before=rd(directory/'audit/input_hashes_before.csv');ck('unchanged_inputs_'+directory.name,all(hashfile(a['path'])==a['sha256'] and Path(a['path']).stat().st_size==int(a['bytes']) for a in before))
extra=json.loads((B/'audit/additional_source_hashes.json').read_text());ck('unchanged_additional_card_sources',all(hashfile(p)==h for p,h in extra.items()))
freeze=rd(I/'baseline_freeze_manifest.csv');ck('prior150_baseline_files_unchanged',len(freeze)==150 and all(hashfile(a['absolute_path'])==a['sha256'] for a in freeze))
for directory,names in [(B,['retrieval_benchmark.csv','retrieval_positive_ranks.csv','retrieval_leakage_stratification.csv','benchmark_interpretation.md']),(H,['historical_resource_inventory.csv','independent_validation_feasibility.md','minimal_data_requirements.md'])]:
 for name in names:ck('deliverable_'+name,(directory/name).stat().st_size>0)
 ck('no_new_model_vectors_'+directory.name,not any(x.suffix.lower() in {'.npy','.npz','.pkl','.pt','.joblib','.faiss'} for x in directory.rglob('*') if x.is_file()))
result={'status':'PASS','independent_checker':'direct source sort/ID intersection; no producer function imports','check_count':len(checks),'checks':checks,'119_original_records_preserved':True,'113_mapped_positives_all_present':True,'rank_or_model_changed':False,'new_embeddings_or_training':False,'independent_fusion_metrics_computed':False,'historical_temporal_validation_remains_BLOCKED':True}
for directory in [B,H]:
 with (directory/'audit/final_independent_validation.json').open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
 hashes={str(p.relative_to(directory)):hashfile(p) for p in directory.rglob('*') if p.is_file() and p.parent.name!='logs' and p.name!='output_hashes.json'}
 with (directory/'audit/output_hashes.json').open('x',encoding='utf-8') as f:json.dump(hashes,f,ensure_ascii=False,indent=2)
print(json.dumps({k:v for k,v in result.items() if k!='checks'},ensure_ascii=False,indent=2),flush=True)
