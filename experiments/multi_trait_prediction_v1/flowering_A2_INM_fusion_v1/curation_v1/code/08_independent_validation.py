import csv,json,hashlib,collections,pickle
from pathlib import Path
P=Path(r'D:\cyq\maizeGene');O=P/'experiments/multi_trait_prediction_v1/flowering_A2_INM_fusion_v1';C=O/'curation_v1'
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for z in iter(lambda:f.read(1024*1024),b''):h.update(z)
    return h.hexdigest()
def csvnew(p,rows):
    if p.exists():raise FileExistsError(p)
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
checks=[]
def ck(name,ok,detail=''):
    checks.append(dict(check=name,passed=bool(ok),detail=detail))
r=read(O/'flowering_curated_positive_registry.csv');s=read(O/'flowering_phenotype_subgroup_summary.csv');old=[x for x in read(O/'stage1_label_registry.csv') if x['cohort']=='AUTHOR_POS34']; byold={x['original_gene_id']:x for x in old}
ck('exactly34records',len(r)==34);ck('uniquev4',len({x['original_gene_id'] for x in r})==34);ck('uniquev5',len({x['gene_id_v5'] for x in r})==34);ck('sameauthor34universe',{x['original_gene_id'] for x in r}==set(byold))
for x in r:
    g=x['original_gene_id'];o=byold[g]
    ck(g+'strictv5unchanged',x['gene_id_v5']==o['current_strict_gene_id_v5'])
    ck(g+'strictmappingprovenanceunchanged',x['strict_mapping_source']==o['mapping_source'])
    ck(g+'networkcoveragepreserved',x['in_lowconf_original_id']==o['in_complete_INM_lowconf_by_original_or_verified_reverse'])
    ck(g+'notfalsefunctionalnegative',x['not_a_verified_negative']=='True')
    ck(g+'traceablecitation',bool(x['author_Table11_reference']) and x['original_citation_title']!='NA')
    ck(g+'tierallowed',x['evidence_tier'] in {'A','B','待核实'})
    if x['evidence_tier']=='A':
        ck(g+'A_maizeintervention',x['maize_intervention_verified']=='YES');ck(g+'A_targetphenotype',x['maize_target_phenotype_supported']=='YES');ck(g+'A_source',x['primary_doi']!='NA' and x['source_locator']!='NA' and x['selected_evidence_url'].startswith('https://'))
    if x['narrow_DTA_core_admitted']=='True':ck(g+'core_scope',x['evidence_tier']=='A' and x['genetic_context']=='SINGLE_LOCUS' and 'DTA' in x['endpoint_codes'].split(';'))
expectedcore={'Zm00001d045735','Zm00001d047632','Zm00001d000176','Zm00001d048474','Zm00001d047761'}
ck('DTAcore5explicitIDs',{x['original_gene_id'] for x in r if x['narrow_DTA_core_admitted']=='True'}==expectedcore)
ck('tiercounts',collections.Counter(x['evidence_tier'] for x in r)=={'A':14,'B':16,'待核实':4})
ck('BP32',sum(x['has_BP']=='True' for x in r)==32);ck('mapped34',all(x['gene_id_v5'].startswith('Zm00001eb') for x in r));ck('network34',all(x['in_lowconf_original_id']=='True' for x in r))
q={x['curated_symbol']:x for x in r};ck('PHYC1notindividuallypromoted',q['PHYC1']['evidence_tier']=='待核实' and q['PHYC1']['maize_target_phenotype_supported']=='JOINT_INTERVENTION_ONLY');ck('PHYB1contextnotmain',q['PHYB1']['evidence_tier']=='A' and q['PHYB1']['narrow_DTA_core_admitted']=='False');ck('GI1notDTA_DTS',not ({'DTA','DTS'}&set(q['GI1']['endpoint_codes'].split(';'))));ck('ZMM15_ZCN3notpositive',q['ZMM15']['evidence_tier']=='B' and q['ZCN3/PEBP3']['evidence_tier']=='B');ck('noCCT10forcedinto34',all(x['gene_id_v5']!='Zm00001eb418700' for x in r))
# Compare original author citation IDs against the actual metadata, independent of build functions.
l=read(C/'references/author_cited_primary_metadata_local.csv');doi_by=collections.defaultdict(set)
for x in l:doi_by[x['original_gene_id']].add(x['doi'].lower())
for x in r:
    if x['original_gene_id'] in doi_by:ck(x['original_gene_id']+'originalDOImatcheslocal',x['original_citation_doi'].lower() in doi_by[x['original_gene_id']])
ck('ZFL2003_DOIverified',q['ZFL1']['original_citation_doi']=='10.1242/dev.00457')
# Recompute target flag from asserted GO audit, not from report or summary counts.
asserted=read(C/'audit/author34_asserted_GO_audit.csv');direct=collections.defaultdict(set)
for x in asserted:
    if x['direct_timing_transition_target_or_descendant']=='True':direct[x['original_gene_id']].add(x['go_id_asserted'])
for x in r:ck(x['original_gene_id']+'GOassertionflag_consistent',bool(direct[x['original_gene_id']])==(x['explicit_timing_transition_GO_ids']!='NA'))
ck('A_directtargetGO2',sum(x['evidence_tier']=='A' and bool(direct[x['original_gene_id']]) for x in r)==2)
ck('A_broadGO9',sum(x['evidence_tier']=='A' and x['GO_leakage_flag']!='NO_TARGET_GO_DETECTED_NOT_LEAKAGE_FREE' for x in r)==9)
# Independent group checks from registry memberships, not executable builder imports.
S={x['subgroup']:x for x in s}
for name in S:
    x=S[name];members=[] if x['original_gene_ids']=='NA' else x['original_gene_ids'].split('|');ck(name+'uniquegroupsize',len(set(members))==len(members)==int(x['unique_author_gene_count']));ck(name+'within34',set(members)<=set(byold))
for name,n in {'AUTHOR34_ALL':34,'A_ALL':14,'B':16,'PENDING':4,'PRIMARY_DTA_CORE':5,'MALE_EVENT_CALENDAR_EXTENSION':6,'MALE_EVENT_THERMAL_EXTENSION':7,'A_DTA_CALENDAR':6,'A_DTP':1,'A_DTS_CALENDAR':4,'A_LEAF_PROXY_ONLY':3,'A_TIME_UNSPECIFIED':3,'A_ASI_EFFECT':0}.items():ck(name+'expectedcount',int(S[name]['unique_author_gene_count'])==n)
# SHA256 comparison of every frozen input, including old status/metadata audit files actually used.
after=[]
for x in read(C/'audit/input_hashes_before.csv'):
    p=Path(x['path']);v=sha(p);ok=v==x['sha256'] and p.stat().st_size==int(x['bytes']);ck('inputhash:'+str(p),ok);after.append(dict(path=str(p),sha256_before=x['sha256'],sha256_after=v,unchanged=ok,bytes=p.stat().st_size))
csvnew(C/'audit/input_hashes_after.csv',after)
failed=[x for x in checks if not x['passed']];out={'status':'PASS' if not failed else 'FAILED','checks':len(checks),'failed_checks':failed,'scope':'independent implementation of identity/count/GO/asserted source IDs and hash consistency checks; NOT independent scientific/human literature review','author_records':34,'tier_counts':dict(collections.Counter(x['evidence_tier'] for x in r)),'DTA_core':5,'input_files_hashed':len(after),'models_trained':False,'recall_computed':False,'new_predictions_generated':False,'checks_detail':checks}
p=C/'audit/independent_validation.json'
if p.exists():raise FileExistsError(p)
p.write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf-8')
if failed:
    print(json.dumps({'status':'FAILED','failed':failed},ensure_ascii=False,indent=2));raise SystemExit(2)
report=O/'flowering_label_admission_report_zh.md'
with report.open('a',encoding='utf-8') as f:f.write('\n独立数据校验：PASS，'+str(len(checks))+'项一致性检查通过，'+str(len(after))+'份冻结输入SHA256及字节数不变。仅验证数据/计算一致性，不替代人工生物学来源复审。\n')
files=[O/'flowering_curated_positive_registry.csv',O/'flowering_phenotype_subgroup_summary.csv',report]+sorted([x for x in C.rglob('*') if x.is_file() and x.name!='output_SHA256.csv'])
csvnew(C/'audit/output_SHA256.csv',[dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size) for p in files])
print(json.dumps({'status':'PASS','checks':len(checks),'input_hashes_unchanged':len(after),'author_records':len(r),'tiers':out['tier_counts'],'core_DTA':5,'output_files_hashed':len(files)},ensure_ascii=False))
