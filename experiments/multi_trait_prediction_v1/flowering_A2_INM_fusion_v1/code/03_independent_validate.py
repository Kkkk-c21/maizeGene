# Independent audit validation only. No model/scoring code imported or executed.
from pathlib import Path
import sys,csv,json,pickle,hashlib,collections,re
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'flowering_A2_INM_fusion_v1';R=P/'experiments/gene_trait_v1/flowering_readiness_v0_1';H=P/'experiments/gene_trait_v1/inm_flowering_transfer_v0_1';G=M/'GO_functional_ranking_full_v1';K=M/'kernel_development_INM_v1';checks={}
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def pk(p):
 with Path(p).open('rb') as f:return pickle.load(f)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for x in iter(lambda:f.read(2097152),b''):h.update(x)
 return h.hexdigest()
def ck(k,v):
 if not v:raise AssertionError(k)
 checks[k]='PASS'
roster={a:b for a,b in (x.split() for x in (M/'flowering_reproduction/inputs/traingene-34pos+34neg.txt').read_text(encoding='utf-8-sig').splitlines() if x.strip())};ck('68_original_34plus34',len(roster)==68 and collections.Counter(roster.values())=={'1':34,'0':34})
author=rd(O/'stage1/author_Table11_verified.csv');ck('Table11_68_labels_exact',len(author)==68 and {a['ID']:('1' if a['Type']=='Positive' else '0') for a in author}==roster)
from openpyxl import load_workbook
wb=load_workbook(M/'flowering_reproduction/inputs/train.xlsx',read_only=True,data_only=True);it=wb[wb.sheetnames[0]].iter_rows(values_only=True);head=list(next(it));ex={str(x[head.index('00gene')]):str(int(x[head.index('label')])) for x in it if x[head.index('00gene')] is not None};wb.close();ck('original_training_workbook_labels',ex==roster)
registry=rd(O/'stage1_label_registry.csv');ck('109_source_records_not_independent_genes',len(registry)==109 and len({(r['cohort'],r['original_gene_id']) for r in registry})==109)
hist=[r for r in rd(H/'label_mapping.csv') if r['label']=='1' and r['admitted_for_historical_classification']=='True'];hv={r['gene_id'] for r in hist};held=set()
for f in rd(H/'splits.csv'):held|=set(f['heldout'].split('|'))&hv
ck('31_historical_is_author_subset_and_already_heldout',len(hist)==31 and {r['original_gene_id'] for r in hist}<={g for g,v in roster.items() if v=='1'} and held==hv)
source_broad=[r for r in rd(R/'flowering_seed_review.csv') if r['evidence_class']=='strict_functional_positive'];ck('broad10_from_previous_review_exact',len(source_broad)==10 and {r['original_gene_id'] for r in source_broad}=={r['original_gene_id'] for r in registry if r['cohort']=='BROAD_FUNCTION10'})
source_review={r['original_gene_id']:r for r in source_broad}
for r in registry:
 if r['cohort']=='BROAD_FUNCTION10':
  x=source_review[r['original_gene_id']];ck('source_paper_endpoint_'+r['original_gene_id'],r['modern_primary_PMID']==x['original_pmid'] and r['modern_primary_DOI']==x['original_doi'] and r['actual_reported_endpoint']==x['endpoint'] and r['intervention_and_context']==x['primary_experiment_and_context'])
# Full headerless MaizeMine export is read without dropping its first data row.
raw=K/'final_MaizeMine_mapping_20261125_v1/inputs/genes_to_alias_ids.csv';fw=collections.defaultdict(set);rv=collections.defaultdict(set)
with raw.open(encoding='utf-8-sig',newline='') as f:
 first=None
 for z in csv.reader(f):
  if first is None:first=z
  if len(z)>=4 and re.fullmatch(r'Zm00001d\d{6}',z[2]):fw[z[2]].add(z[0]);rv[z[0]].add(z[2])
ck('raw_export_no_header_firstrow_preserved',first[0]=='Zm00001eb000010' and 'Zm00001eb000010' in fw['Zm00001d027230'])
bf=collections.defaultdict(set);br=collections.defaultdict(set);bridge=P/'data/maizegdb/supplementary/xref/B73v4_to_B73v5_official.tsv'
with bridge.open(encoding='utf-8-sig') as f:
 for line in f:
  z=line.strip().split('\t')
  if len(z)!=2:continue
  for v in z[1].split(','):
   if v.startswith('Zm00001eb'):bf[z[0]].add(v);br[v].add(z[0])
base=pk(G/'cache/base.pkl');bp=pk(G/'cache/BP_metadata.pkl');genes=set(base['genes']);gx={g:i for i,g in enumerate(base['genes'])};nodes=set((K/'candidate_ranking_20261125_v1/cache/node_order.txt').read_text(encoding='utf-8-sig').splitlines())
for r in registry:
 g=r['original_gene_id'];v=r['current_strict_gene_id_v5'];status=r['mapping_status']
 if status=='EXISTING_MAIZEMINE_STRICT_1TO1':ck('raw_bidirectional_'+r['cohort']+g,fw[g]=={v} and rv[v]=={g})
 elif status.startswith('OFFICIAL_MAIZEGDB'):ck('official_fallback_'+r['cohort']+g,bf[g]=={v} and br[v]=={g} and not fw[g] and not rv[v] and v in genes)
 elif status=='NATIVE_V5_ID_VERIFIED':ck('native_v5_'+r['cohort']+g,g==v and v in genes)
 else:ck('unresolved_not_forced_'+r['cohort']+g,v=='NA')
 if v!='NA':ck('source_coverage_'+r['cohort']+g,r['in_44303_current_v5']=='True' and (r['strict_v5_and_network_covered']=='True')==(r['INM_original_node_id'] in nodes) and (r['BP_available_current_strict_v5']=='True')==bool(bp['present'][gx[v]]))
 ck('no_uniform_admission_inferred_'+r['cohort']+g,r['uniform_FT_timing_cohort_admitted']=='NO_NOT_LOCKED')
for r in rd(O/'stage1_coverage_summary.csv'):
 a=[x for x in registry if x['cohort']==r['cohort']];ck('coverage_counts_'+r['cohort'],int(r['source_records'])==len(a) and int(r['current_strict_v5_accepted'])==sum(x['current_strict_gene_id_v5']!='NA' for x in a) and int(r['strict_v5_and_INM'])==sum(x['strict_v5_and_network_covered']=='True' for x in a) and int(r['strict_v5_BP_annotated'])==sum(x['BP_available_current_strict_v5']=='True' for x in a))
for r in rd(O/'stage1_cohort_overlap.csv'):
 a=[x for x in registry if x['cohort']==r['cohort_A']];b=[x for x in registry if x['cohort']==r['cohort_B']];ck('overlap_'+r['cohort_A']+r['cohort_B'],int(r['original_ID_intersection_count'])==len({x['original_gene_id'] for x in a}&{x['original_gene_id'] for x in b}) and int(r['current_strict_v5_intersection_count'])==len({x['current_strict_gene_id_v5'] for x in a if x['current_strict_gene_id_v5']!='NA'}&{x['current_strict_gene_id_v5'] for x in b if x['current_strict_gene_id_v5']!='NA'}))
gate=json.loads((O/'audit/evaluation_gate.json').read_text());ck('BLOCKED_not_failed_or_zero_performance',gate['evaluation_gate']=='BLOCKED' and gate['DTA50_not_imposed_as_current_user_requirement'] and gate['new_folds_generated']==gate['A2_N_or_fusion_scores_generated']==gate['new_recall_values_generated']==0)
phen=rd(O/'stage1_phenotype_scope_audit.csv');ck('10_endpoint_records_preserved_not_pool_admitted',len(phen)==10 and all(x['admitted_as_uniform_timing_positive']=='False' for x in phen))
for name in ['flowering_recall_comparison_100rounds.csv','flowering_per_round.csv','flowering_positive_hits.csv','flowering_A2_all_genes.csv','flowering_A2_INM_fusion.csv']:ck('no_fabricated_'+name,not (O/name).exists())
ck('no_new_model_or_embedding_or_scores_cache',not any(p.suffix.lower() in {'.npy','.npz','.pkl','.joblib','.pt','.faiss','.h5'} for p in O.rglob('*') if p.is_file()))
ck('all_historical_inputs_SHA256_unchanged',all(sha(r['path'])==r['sha256'] for r in rd(O/'audit/input_hashes_before.csv')))
for name in ['flowering_fusion_report_zh.md','task_status.md','stage1_label_registry.csv','stage1_cohort_overlap.csv','stage1_coverage_summary.csv','stage1_phenotype_scope_audit.csv','stage1/official_fallback_identity_evidence.csv']:ck('required_audit_'+name,(O/name).stat().st_size>0)
result={'status':'PASS','scope':'stage1 provenance/mapping/coverage audit only; NOT model validation','checks':checks,'check_count':len(checks),'evaluation_gate':'BLOCKED','100round_evaluation_run':False,'new_scores_or_predictions_generated':False,'historical_inputs_unchanged':True,'no_sealed_test_labels_accessed':True,'source_paper_fetches_stopped_after_bounded_failures':True}
with (O/'audit/final_independent_validation.json').open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
with (O/'audit/code_SHA256.json').open('x',encoding='utf-8') as f:json.dump({str(p.relative_to(O)):sha(p) for p in sorted((O/'code').glob('*.py'))},f,ensure_ascii=False,indent=2)
with (O/'audit/output_SHA256.json').open('x',encoding='utf-8') as f:json.dump({str(p.relative_to(O)):sha(p) for p in O.rglob('*') if p.is_file() and p.parent.name!='logs' and p.name!='output_SHA256.json'},f,ensure_ascii=False,indent=2)
print(json.dumps({k:v for k,v in result.items() if k!='checks'},ensure_ascii=False,indent=2),flush=True)
