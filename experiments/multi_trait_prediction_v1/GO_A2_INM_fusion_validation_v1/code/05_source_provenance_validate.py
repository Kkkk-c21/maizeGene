from pathlib import Path
import sys,csv,json,pickle,hashlib
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'GO_A2_INM_fusion_validation_v1';G=M/'GO_functional_ranking_full_v1';K=M/'kernel_development_INM_v1';T=M/'tassel_branch_number_INM_v1'
def rd(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def pk(p):
 with p.open('rb') as f:return pickle.load(f)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for q in iter(lambda:f.read(2097152),b''):h.update(q)
 return h.hexdigest()
b=pk(O/'cache/base.pkl');gb=pk(G/'cache/base.pkl');bp=pk(G/'cache/BP_metadata.pkl');assert b['folds']==json.loads((G/'config/fixed_splits_with_mapping.json').read_text())
k={x['repeat']:x for x in json.loads((K/'candidate_ranking_20261125_v1/validation/splits_100.json').read_text())};t={x['repeat']:x for x in json.loads((T/'validation/splits_100.json').read_text())}
for f in b['folds']:
 x=(k if f['trait']=='kernel' else t)[f['repeat']];assert f['train_original_ids']==x['train_ids' if f['trait']=='kernel' else 'train_positive_ids'];assert f['test_original_ids']==x['test_ids' if f['trait']=='kernel' else 'test_positive_ids']
idx={g:i for i,g in enumerate(gb['genes'])};expected={x['gene_id_original']:x['gene_id_b73v5'] for x in rd(K/'final_MaizeMine_mapping_20261125_v1/tables/kernel_all_candidates_MaizeMine_final.csv') if x['mapping_success']=='True'}
for r in gb['registry']:
 if r['strict_v5_mapping']=='YES':
  if r['original_gene_id'] in expected:assert expected[r['original_gene_id']]==r['gene_id_v5']
  expected[r['original_gene_id']]=r['gene_id_v5']
node_set=set(b['node_order']);expected={g:v for g,v in expected.items() if g in node_set and v in idx};assert dict(zip(b['common_v4'],b['common_v5']))==expected
for r in rd(O/'evaluation/positive_per_round.csv'):
 if r['mapping_status']!='STRICT_1TO1':continue
 i=idx[r['gene_id_v5']];assert r['direct_target_GO']==str(bool(gb['targetflags'][r['trait']][i]));assert r['BP_available']==str(bool(bp['present'][i]))
result={'status':'PASS','all200folds_equal_original_source_ID_lists':True,'common_ID_pairs_equal_existing_audited_strict_mapping':True,'all_mapped_positive_GO_flags_equal_frozen_GO_source':True,'no_new_mapping_or_scores_computed':True}
with (O/'audit/source_provenance_validation.json').open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
p=O/'audit/final_independent_validation.json';a=json.loads(p.read_text());assert a['status']=='PASS';a['source_provenance_checks']='PASS';a['source_provenance_evidence']='audit/source_provenance_validation.json'
with p.open('w',encoding='utf-8') as f:json.dump(a,f,ensure_ascii=False,indent=2)
with (O/'audit/code_version_SHA256.json').open('w',encoding='utf-8') as f:json.dump({str(p.relative_to(O)):sha(p) for p in sorted((O/'code').glob('*.py'))},f,ensure_ascii=False,indent=2)
with (O/'audit/output_hashes.json').open('w',encoding='utf-8') as f:json.dump({str(p.relative_to(O)):sha(p) for p in O.rglob('*') if p.is_file() and p.parent.name!='logs' and p.name!='output_hashes.json'},f,ensure_ascii=False,indent=2)
print('FINAL_VALIDATION',a['status'],'numericchecks',a['independent_check_count'],'sourcechecks',a['source_provenance_checks'])
for trait in ['kernel','TBN']:
 for baseline in ['A2','INM','A1+INM']:
  d=[next(r for r in rd(O/'evaluation/paired_difference_distribution.csv') if r['trait']==trait and r['baseline']==baseline and r['metric']=='Recall@'+str(k)) for k in [50,100,500]]
  print(trait,baseline,' / '.join(f"{100*float(r['mean_difference']):+.2f}" for r in d))
