import csv,json,hashlib,pickle,collections
from pathlib import Path
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'plant_height_prediction_v1'
def rows(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
checks=[]
def check(name,good,detail=''):
 checks.append({'check':name,'pass':bool(good),'detail':detail})
reg=rows(O/'PH_evidence_registry.csv');scope=rows(O/'PH_phenotype_scope_audit.csv');cov=rows(O/'PH_network_GO_coverage.csv');cd={r['gene_id_v5']:r for r in cov}
check('evidence IDs unique',len(set(r['audit_record_id'] for r in reg))==len(reg))
check('phenotype audit has all source records',set(r['audit_record_id'] for r in reg)==set(r['audit_record_id'] for r in scope))
check('coverage is unique genes not evidence rows',len(cd)==len(cov))
check('three permitted evidence tiers only',set(r['evidence_tier_current'] for r in reg)<={'A','B','待核实'})
expected={'Zm00001eb038710','Zm00001eb001570','Zm00001eb034820','Zm00001eb051220','Zm00001eb337600','Zm00001eb403750'}
A={r['gene_id_v5'] for r in reg if r['evidence_tier_current']=='A'}
check('six broad functional genes separately scoped',A==expected)
check('no standardized mature PH cohort invented',not any(r['standard_mature_PH_primary_cohort_admitted']=='True' for r in reg))
fwd=collections.defaultdict(set);rev=collections.defaultdict(set)
mp=M/'kernel_development_INM_v1/final_MaizeMine_mapping_20261125_v1/inputs/genes_to_alias_ids.csv'
with mp.open(encoding='utf-8-sig',newline='') as f:
 for r in csv.reader(f):fwd[r[2]].add(r[0]);rev[r[0]].add(r[2])
network=set((M/'kernel_development_INM_v1/candidate_ranking_20261125_v1/cache/node_order.txt').read_text().splitlines())
base=pickle.load((M/'GO_functional_ranking_full_v1/cache/base.pkl').open('rb'));bp=pickle.load((M/'GO_functional_ranking_full_v1/cache/BP_metadata.pkl').open('rb'));index={g:i for i,g in enumerate(base['genes'])}
ipr=set();pfam=collections.defaultdict(set)
for r in rows(P/'data/maizegdb/relationships/edges_gene_domain.csv'):
 if r['end_id'].startswith('IPR'):ipr.add(r['start_id'])
for r in cov:
 g=r['gene_id_v5'];d=r['strict_gene_id_v4'];one=len(rev[g])==1 and fwd[next(iter(rev[g]))]=={g}
 check('strict mapping '+g, (d!='NA')==one and (d=='NA' or d in rev[g]))
 check('network coverage '+g, (r['common_candidate_space']=='True')==(g in index and one and d in network))
 check('BP coverage '+g,(r['has_GO_BP']=='True')==bool(bp['present'][index[g]]))
 check('InterPro coverage '+g,(r['has_InterPro']=='True')==(g in ipr))
check('par1 strict excluded',cd['Zm00001eb034820']['common_candidate_space']=='False' and len(fwd['Zm00001d031429'])==2)
check('A strict common count 5',sum(cd[g]['common_candidate_space']=='True' for g in A)==5)
check('A BP count 6',sum(cd[g]['has_GO_BP']=='True' for g in A)==6)
check('A InterPro count 5',sum(cd[g]['has_InterPro']=='True' for g in A)==5)
train=rows(O/'tables/historical_train29_audit.csv')
check('train29 no duplicate',len(train)==29 and len({r['gene_id'] for r in train})==29)
check('29 strictly covered in common space',all(r['common_candidate_space']=='True' for r in train))
check('only rth1 broad functional in29', {r['gene_id'] for r in train if r['source_review_tier']=='A_QUALITATIVE_STUNTING_ONLY'}=={'Zm00001eb051220'})
check('no old seed reused as independent test',all(r['reusable_independent_test']=='False' for r in train))
raw=rows(M/'historical_issue_resolution_v1/tables/01_plant_height_evidence_corrected.csv')
check('all 4469 historical evidence retained',len(raw)==4469 and {r['record_id'] for r in raw}<={r['audit_record_id'] for r in reg})
Q=[r for r in raw if r['reported_QTL_raw_field'].strip() not in ('','NA')]
check('112 QTL placeholders and zero recovered intervals',len(Q)==112 and all(r['reported_QTL_raw_field']=='-' and r['QTL_interval_start']=='NA' and r['QTL_interval_end']=='NA' for r in Q))
check('no joint GA20ox3/5 labeled single-gene A',all(r['evidence_tier_current']!='A' for r in reg if r['audit_record_id'] in ('MTPV1:E032','MTPV1:E033')))
check('ambiguous PHYC2 rejected with both candidates',all(r['gene_id_v5']=='NA' and len(r['mapping_candidates_v5'].split('|'))==2 and r['mapping_status']=='ONE_TO_MANY_OR_REVERSE_AMBIGUOUS' for r in reg if r['audit_record_id']=='PHPENDING:PHYC2'))
check('no tissue-only keyword upgraded to direct answer',all(r['card_direct_PH_text_flag']=='False' for r in cov if r['gene_id_v5'] in A))
# Historical input content, including full old prediction files, is unchanged.
manifest=json.loads((O/'config/input_manifest.json').read_text(encoding='utf-8'))
for r in manifest:check('historical input unchanged '+r['role'],digest(Path(r['path']))==r['sha256'])
up=rows(O/'audit/v01_all_manifest_inputs_inventory.csv');check('all23 original manifest inputs found unchanged',len(up)==23 and all(r['exists']=='True' and r['matches_historical']=='True' for r in up))
check('four requested outputs exist',all((O/n).is_file() for n in ['PH_evidence_registry.csv','PH_phenotype_scope_audit.csv','PH_network_GO_coverage.csv','PH_admission_report_zh.md']))
summary={'status':'PASS' if all(r['pass'] for r in checks) else 'FAIL','checks_count':len(checks),'failed_checks':[r for r in checks if not r['pass']],'checks':checks,'historical_inputs_checked':len(manifest),'independence_scope':'separate code implementation of ID/coverage/hash/count validation, not independent biological adjudication','no_new_model_or_Recall':True}
p=O/'audit/independent_validation.json';assert not p.exists();p.write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:summary[k] for k in ['status','checks_count','failed_checks','historical_inputs_checked']},ensure_ascii=False))
assert summary['status']=='PASS','See independent_validation.json; maximum one minimal repair allowed'
# Freeze new deliverables separately from historical inputs.
outputs=[]
for p in sorted(O.rglob('*')):
 if p.is_file() and 'logs' not in p.parts:outputs.append({'path':str(p),'sha256':digest(p),'bytes':p.stat().st_size})
(O/'audit/final_output_hashes.json').write_text(json.dumps(outputs,ensure_ascii=False,indent=2),encoding='utf-8')
