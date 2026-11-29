import csv, json, pickle, hashlib, re, sys, collections, platform
from pathlib import Path
sys.stdout.reconfigure(encoding='utf-8', errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene'); M=P/'experiments/multi_trait_prediction_v1'; O=M/'plant_height_prediction_v1'
H1=P/'experiments/gene_trait_v1/height_ranker_v0_1';H2=H1.parent/'height_ranker_v0_2';R=P/'experiments/rag_gene_ranking_v1';K=M/'kernel_development_INM_v1';G=M/'GO_functional_ranking_full_v1'
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def dump(p,x):
 assert not p.exists(),str(p)
 p.write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str),encoding='utf-8')
def out(p,rows,fields=None):
 assert not p.exists(),str(p)
 if fields is None: fields=list(dict.fromkeys(k for r in rows for k in r))
 with p.open('w',encoding='utf-8-sig',newline='') as h:
  w=csv.DictWriter(h,fieldnames=fields);w.writeheader()
  for row in rows:w.writerow({k:('NA' if row.get(k) is None or row.get(k)=='' else row.get(k,'NA')) for k in fields})
def sha(p):
 s=hashlib.sha256()
 with p.open('rb') as h:
  while b:=h.read(2**20):s.update(b)
 return s.hexdigest()
paths={
 'corrected':M/'historical_issue_resolution_v1/tables/01_plant_height_evidence_corrected.csv',
 'quality':M/'historical_issue_resolution_v1/01_quality_validation.json',
 'previous_validation':M/'historical_issue_resolution_v1/audit/final_independent_validation.json',
 'seed_metadata':H1/'height_seed_genes.csv','public_evidence':H1/'height_trait_evidence.csv','review':H1/'source_review.json',
 'legacy_inventory':M/'plant_height_data_preparation_v1/plant_height_label_inventory.csv',
 'prior_direct':M/'plant_height_data_preparation_v1/tables/direct_function_cases.csv',
 'mapping':K/'final_MaizeMine_mapping_20261125_v1/inputs/genes_to_alias_ids.csv',
 'legacy_lookup':R/'corrected_identity_v1/audit/legacy_identity_lookup_used.csv',
 'aliases':R/'corrected_identity_v1/audit/alias_lookup_used.csv',
 'v3xref':P/'data/maizegdb/supplementary/xref/B73v3_to_B73v4_official.tsv',
 'nodes':K/'candidate_ranking_20261125_v1/cache/node_order.txt',
 'genome':P/'data/maizegdb/core/nodes_gene.csv',
 'domains':P/'data/maizegdb/relationships/edges_gene_domain.csv',
 'domain_names':P/'data/maizegdb/core/nodes_protein_domain.csv',
 'go_edges':P/'data/maizegdb/relationships/edges_gene_go.csv',
 'base':G/'cache/base.pkl','bp':G/'cache/BP_metadata.pkl',
 'papers':P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0/papers_master.csv',
 'cards':Path(r'D:\cyq\1\plant-kg-audit-baseline-20260812\PlantKG-data\maizegdb\embeddings\graphrag_index.json'),
 'ledger':M/'trait_evidence/evidence_records.csv',
 'flowering_registry':M/'flowering_A2_INM_fusion_v1/flowering_curated_positive_registry.csv',
 'DTA_registry':M/'flowering_DTA_LOO_and_label_expansion_v1/task_B/DTA_expansion_evidence_registry.csv',
 'feature_matrix':P/'experiments/gene_function_v1/run_20261109_snapshot_proxy/data/features.parquet',
 'prior_report':M/'plant_height_data_preparation_v1/plant_height_legacy_audit.md'
}
for p in sorted(H2.iterdir()):
 if p.is_file():paths['v02_'+p.name]=p
for n in ['height_input_manifest.json','frozen_rank_request.json','height_model_report.md','height_feature_coverage.csv','height_predictions_all_genes.csv','height_novel_candidates.csv','prepare.py','rank.py','common.py','evaluate.py']:
 if (H1/n).exists():paths['v01_'+n]=H1/n
snap=[{'role':k,'path':str(v),'bytes':v.stat().st_size,'sha256':sha(v)} for k,v in paths.items()]
dump(O/'config/input_manifest.json',snap)
print('Frozen inputs',len(snap),flush=True)
assert json.loads(paths['quality'].read_text(encoding='utf-8-sig'))['status']=='PASS'
assert json.loads(paths['previous_validation'].read_text(encoding='utf-8-sig'))['status']=='PASS'
manifest=json.loads((H2/'v0_2_run_manifest.json').read_text(encoding='utf-8-sig'))
checks=[]
for name,expected in manifest['output_sha256'].items():
 p=H2/Path(name).name;checks.append({'file':str(p),'expected':expected,'actual':sha(p),'matches':sha(p)==expected})
assert all(x['matches'] for x in checks)
dump(O/'audit/v02_manifest_output_checks.json',checks)
seeds=[x for x in read(paths['seed_metadata']) if x['partition']=='train'];seedids={x['gene_id'] for x in seeds};assert len(seedids)==29
v5nodes={r['gene_id']:r for r in read(paths['genome'])};base=pickle.load(paths['base'].open('rb'));genes=base['genes'];assert len(genes)==44303 and len(set(genes))==44303
bp=pickle.load(paths['bp'].open('rb'));idx={g:i for i,g in enumerate(genes)}
nodes=set(paths['nodes'].read_text(encoding='utf-8-sig').splitlines());assert len(nodes)==30966
fwd=collections.defaultdict(set);rev=collections.defaultdict(set)
with paths['mapping'].open(encoding='utf-8-sig',newline='') as h:
 for row in csv.reader(h):
  if len(row)==4 and row[0].startswith('Zm00001eb') and row[2].startswith('Zm00001d'):
   fwd[row[2]].add(row[0]);rev[row[0]].add(row[2])
v3=collections.defaultdict(set)
with paths['v3xref'].open(encoding='utf-8-sig',newline='') as h:
 for row in csv.reader(h,delimiter='\t'):
  if len(row)>=2:v3[row[0]].update(re.findall(r'Zm00001d\d+',row[1]))
legacy={r['input_term']:r['gene_id_v5'] for r in read(paths['legacy_lookup'])}
alias={r['alias_normalized']:r for r in read(paths['aliases'])}
def strict4(x):
 z=fwd.get(x,set())
 return next(iter(z)) if len(z)==1 and len(rev[next(iter(z))])==1 else ''
def strictrev(g):
 z=rev.get(g,set())
 return next(iter(z)) if len(z)==1 and fwd[next(iter(z))]=={g} else ''
def resolve(raw,claimed=''):
 raw=raw.strip();cand=set();basis='UNRESOLVED';valid=''
 if raw in v5nodes:valid=raw;cand={raw};basis='OFFICIAL_NATIVE_V5'
 elif raw.startswith('Zm00001d') and re.fullmatch(r'Zm00001d\d+',raw):
  cand=fwd.get(raw,set());valid=strict4(raw);basis='OFFICIAL_V4_RECIPROCAL_1TO1' if valid else ('ONE_TO_MANY_OR_REVERSE_AMBIGUOUS' if cand else 'UNMAPPED')
 elif raw in v3:
  cand={g for d in v3[raw] for g in fwd.get(d,set())}
  if len(v3[raw])==1:
   valid=strict4(next(iter(v3[raw])))
  basis='OFFICIAL_V3_UNIQUE_TO_V4_RECIPROCAL_V5' if valid else 'V3_PATH_AMBIGUOUS_OR_UNMAPPED'
 else:
  ar=alias.get(raw.lower())
  if ar:
   cand=set(ar['gene_id_candidates'].split('|'))
   if ar['unique']=='True' and len(cand)==1:valid=next(iter(cand));basis='OFFICIAL_ALIAS_EXACT_UNIQUE'
   else:basis='AMBIGUOUS_ALIAS'
 if valid and valid not in v5nodes:valid='';basis='UNRESOLVED'
 conflict=bool(claimed and claimed not in ['NA',valid] and valid)
 if conflict:valid='';basis='CONFLICT_WITH_LEGACY_REPORTED_ID'
 return valid,basis,'|'.join(sorted(cand)) or 'NA'
# Carefully selected reusable functional evidence; phenotype scope and locus identity are separate.
facts={
 'Zm00001eb038710':dict(symbol='br2',tier='A',method='maize br2 insertion alleles; genetic dwarf phenotype',endpoint='PH_REPORTED;EAR_HEIGHT;LOWER_INTERNODE_LENGTH',stage='adult/reproductive architecture; exact height measurement stage NA',landmark='NA',scope='ADULT_PH_ENDPOINT_DEFINITION_PENDING',result='shortened lower internodes and reduced plant/ear height',doi='10.1007/s00299-019-02498-8',pmid='31834482',locator='primary abstract; earlier br2 functional study PMID14526073',url='https://pubmed.ncbi.nlm.nih.gov/31834482/'),
 'Zm00001eb034820':dict(symbol='par1',tier='A',method='maize EMS/epiallele, CRISPR and overexpression; prior primary fulltext review reused',endpoint='PH_REPORTED;LEAF_ARCHITECTURE',stage='NA',landmark='NA',scope='PH_ENDPOINT_DEFINITION_PENDING_AND_V4_AMBIGUOUS',result='mutants lower height; overexpression height increase in prior fulltext review',doi='10.1093/plcell/koaf017',pmid='39823309',locator='prior direct_function_cases.csv, Fig2/S5; local primary abstract',url='https://pmc.ncbi.nlm.nih.gov/articles/PMC11780886/'),
 'Zm00001eb001570':dict(symbol='fzt/dcl101',tier='A',method='maize mutant; genetic allelism/complementation evidence reused',endpoint='ADULT_PH;INTERNODE_NUMBER;INTERNODE_LENGTH',stage='maturity for internode quantification',landmark='whole-height landmarks NA',scope='ADULT_PH_WITH_PLEIOTROPY_DEFINITION_PENDING',result='mutants dramatically shorter; fewer and shorter internodes',doi='10.1105/tpc.114.132670',pmid='25465405',locator='primary Results and Fig1; internodes quantified at maturity',url='https://pmc.ncbi.nlm.nih.gov/articles/PMC4311206/'),
 'Zm00001eb051220':dict(symbol='rth1',tier='A',method='maize rth1-1 mutant; gene cloning and independent alleles',endpoint='QUALITATIVE_FIELD_STUNTING;ROOT_HAIR_DEFECT',stage='field-grown plants; quantitative mature PH endpoint NA',landmark='NA',scope='QUALITATIVE_STUNTING_NOT_STANDARD_MATURE_PH',result='stunted field mutants with nutritional/reproductive defects; root primary function',doi='10.1104/pp.105.062174',pmid='15980192',locator='primary2005 Results indexed text; official MaizeGDB extended description; abstract alone does not quantify PH',url='https://pmc.ncbi.nlm.nih.gov/articles/PMC1176433/'),
 'Zm00001eb337600':dict(symbol='GI1',tier='A',method='maize two Mu insertion alleles',endpoint='HEIGHT_PROP_ROOT_TO_FLAG_LEAF;VEGETATIVE_PHASE;FLOWERING',stage='after anthesis and silking',landmark='prop roots to flag leaf',scope='ADULT_HEIGHT_ALTERNATIVE_LANDMARK_NOT_STANDARD_PH',result='gi1 mutant plants taller',doi='10.1111/pce.12067',pmid='23336247',locator='primary Methods plant height; Fig5c',url='https://onlinelibrary.wiley.com/doi/10.1111/pce.12067'),
 'Zm00001eb403750':dict(symbol='ZmMADS1',tier='A',method='maize UBI overexpression and RNAi',endpoint='PH_REPORTED;FLOWERING',stage='flowering/R1 context; uniform maturity NA',landmark='NA',scope='FLOWERING_STAGE_HEIGHT_NOT_HARMONIZED_MATURE_PH',result='strong OE markedly reduces plant height; RNAi height changes in Fig7E',doi='10.1104/pp.16.00285',pmid='27457125',locator='primary Results Fig6E/7E',url='https://pmc.ncbi.nlm.nih.gov/articles/PMC5074603/')
}
# New rows only reuse already present papers/identity evidence; no rankings inform admission.
extra=[]
for eid,g,raw in [('PHNEW:rth1','Zm00001eb051220','Zm00001d033303'),('PHREUSE:GI1','Zm00001eb337600','Zm00001d008826'),('PHREUSE:MADS1','Zm00001eb403750','Zm00001d048474')]:
 d=facts[g];extra.append(dict(record_id=eid,gene_id_original=raw,original_ID_version='AGPv4',gene_id_v5=g,evidence_class='NEW_PRIMARY_PH_REVIEW',publication_id='PMID:'+d['pmid'],source_url=d['url'],source_file=str(paths['papers']),source_database='existing_local_primary_and_targeted_primary_check',original_functional_method=d['method'],notes='PH-specific endpoint curated; not selected from model ranks'))
pending=[('ZmMADS69','Zm00001d042315','Zm00001eb143080','10.1111/nph.15512','30288760','local prior flowering functional paper; PH-specific measurement not fully rechecked'),('ZmELF3.1','Zm00001d044232','Zm00001eb159890','10.1093/plcell/koac296','36173348','PH/ear-height secondary pointer; exact PH endpoint and full primary figure not rechecked'),('D8','Zm00001d033680','Zm00001eb054480','10.1007/BF00201811','NA','differential stature mentioned; precise PH endpoint pending'),('D9','Zm00001d013465','Zm00001eb216610','10.1007/BF00201811','NA','differential stature mentioned; precise PH endpoint pending'),('PHYC2','Zm00001d013262','','10.1111/pbi.13429','32531863','reported PH and ear-height figure; v4 identity mapping unresolved'),('PHYB1','Zm00001d028905','Zm00001eb014850','10.1111/j.1365-313X.2006.02962.x','17181778','stem/sheath elongation must not automatically count as whole plant height'),('PHYB2','Zm00001d047632','Zm00001eb396030','10.1111/j.1365-313X.2006.02962.x','17181778','stem/sheath elongation must not automatically count as whole plant height')]
for symbol,raw,g,doi,pmid,note in pending:
 extra.append(dict(record_id='PHPENDING:'+symbol,gene_id_original=raw,gene_id_v5=g,evidence_class='PH_SPECIFIC_PRIMARY_ENDPOINT_PENDING',publication_id='PMID:'+pmid,source_url='https://doi.org/'+doi,source_file=str(paths['flowering_registry'])+'|'+str(paths['DTA_registry']),source_database='existing_cross_trait_registry',original_functional_method='NA',notes=note))
rawrows=read(paths['corrected']);registry=[]
# Phenotype review based on source-specific actual measurement, never inferred from GO or gene name.
def phenotype(row,g):
 if g in facts and row['record_id'] in ['E000012','Nabcfb40189efde27744e','N3437854873017c40b238','MTPV1:E031','PHNEW:rth1','PHREUSE:GI1','PHREUSE:MADS1']:
  return facts[g]
 pmid=row.get('publication_id','').replace('PMID:','')
 common=dict(tier='B' if row.get('evidence_class','').startswith('B_') else '待核实',symbol=v5nodes.get(g,{}).get('symbol','NA'),method=row.get('original_functional_method','NA'),result='association/auxiliary only; no causal PH attribution established',doi='NA',pmid=pmid or 'NA',url=row.get('source_url','NA'),locator='historical source evidence row, not whole-paper functional validation',landmark='NA',stage='NA',endpoint='UNHARMONIZED_HEIGHT_RELATED_OR_UNRESOLVED',scope='NOT_ADMITTED_TO_FUNCTIONAL_PH_COHORT')
 if pmid=='27379126':common.update(endpoint='FIELD_PH;FIELD_EAR_HEIGHT_SOURCE;ROW_TARGET_NOT_FULLY_HARMONIZED',landmark='source PH soil to main inflorescence tip',stage='field adult; row-specific stage NA',scope='GWAS_ASSOCIATION_ONLY')
 if pmid=='29754325':common.update(endpoint='FIELD_HEIGHT_LOW_NORMAL_PHOSPHORUS',stage='field low/normal P; exact row height landmark NA',scope='GWAS_ASSOCIATION_ONLY')
 if pmid=='33016582':common.update(endpoint='SEEDLING_HEIGHT_LOW_P;TREATMENT_RATIO',stage='greenhouse seedling',scope='SEEDLING_NOT_MATURE_PH')
 if row.get('record_id') in ['MTPV1:E032','MTPV1:E033']:common.update(tier='待核实',endpoint='FIELD_PH_R2;EAR_HEIGHT;INTERNODE_LENGTH',stage='field R2; two environments',method='joint miRNA suppression of GA20ox3 and GA20ox5',result='joint construct shortens plants; single gene independent causality not established',scope='JOINT_INTERVENTION_NOT_TWO_INDEPENDENT_GENE_LABELS',doi='10.1111/pbi.13797',pmid='35244326',url='https://doi.org/10.1111/pbi.13797',locator='primary Fig4/S5; separate attribution and unique gene IDs pending')
 if row.get('record_id','').startswith('PHPENDING:'):common.update(tier='待核实',scope='PH_SPECIFIC_ENDPOINT_OR_ID_PENDING',result=row['notes'])
 if g=='Zm00001eb406780':common['result']='cr4 maize mutant is verified for epidermis/aleurone; PH effect not established by checked primary abstract; do not infer from reviews'
 return common
for row in rawrows+extra:
 raw=row.get('gene_id_original','');claimed=row.get('gene_id_v5','');g,status,cands=resolve(raw,claimed)
 # par1 native v5 is supported by prior curated gene-specific primary evidence, but v4 merge remains unresolved.
 if row['record_id']=='Nabcfb40189efde27744e':g='Zm00001eb034820';status='CURATED_NATIVE_V5_PAR1_NOT_STRICT_V4_MAPPING';cands='|'.join(sorted(fwd['Zm00001d031429']))
 q=phenotype(row,g);d4=strictrev(g) if g else ''
 z=dict(row);z.update(audit_record_id=row['record_id'],legacy_reported_v5=claimed or 'NA',gene_id_v5=g or 'NA',strict_gene_id_v4=d4 or 'NA',mapping_status=status,mapping_candidates_v5=cands,mapping_source=str(paths['mapping'])+'; rawv3->v4 officialxref or exact MaizeGDB alias where relevant',evidence_tier_current=q['tier'],gene_symbol=q['symbol'],functional_intervention=q['method'],PH_endpoint=q['endpoint'],development_stage=q['stage'],measurement_landmark=q['landmark'],phenotype_admission_scope=q['scope'],functional_result_review=q['result'],source_doi_review=q['doi'],source_pmid_review=q['pmid'],primary_review_url=q['url'],source_locator_review=q['locator'],legacy_train29=g in seedids,used_for_v02_seed_similarity=g in seedids,independent_external_evaluation_eligible=False,all_prior_rankings_read_only=True)
 registry.append(z)
# Metadata contains public seed partitions. Actual sealed_test and validation label payload files are never opened.
counts=collections.Counter(z['mapping_status'] for z in registry)
bygene=collections.defaultdict(list)
for z in registry:
 if z['gene_id_v5']!='NA':bygene[z['gene_id_v5']].append(z)
A={z['gene_id_v5'] for z in registry if z['evidence_tier_current']=='A'}
assert A==set(facts),(A,set(facts))
print('Registry',len(registry),'A',len(A),flush=True)
domainnames={r['id']:r for r in read(paths['domain_names'])};domains=collections.defaultdict(set)
for r in read(paths['domains']):domains[r['start_id']].add(r['end_id'])
go=collections.defaultdict(set)
for r in read(paths['go_edges']):go[r['start_id']].add(r['end_id'])
canonical=dict(zip(bp['terms'],bp['names']))
# Do not label hormone, general growth or shoot development as direct height answers.
explicit_rx=re.compile(r'plant height|plant stature|internode elongation|stem elongation',re.I)
indirect_rx=re.compile(r'internode|shoot system development|stem development|cell elongation|gibberellin|auxin|brassinosteroid',re.I)
coverage=[]
for g,rows in sorted(bygene.items()):
 d4=strictrev(g);i=idx.get(g);terms=[canonical[bp['terms'][t]] for t in bp['terminal'][i]] if i is not None else []
 bpids=[bp['terms'][t] for t in bp['terminal'][i]] if i is not None else []
 direct=[t for t in bpids if explicit_rx.search(canonical[t])];indirect=[t for t in bpids if indirect_rx.search(canonical[t])]
 ds=domains.get(g,set());iprs=[d for d in ds if d.startswith('IPR')];pf=[d for d in ds if domainnames.get(d,{}).get('signature_db')=='Pfam' or d.startswith('PF')]
 coverage.append(dict(gene_id_v5=g,strict_gene_id_v4=d4 or 'NA',symbol=facts[g]['symbol'] if g in A else v5nodes.get(g,{}).get('symbol','NA'),highest_evidence_tier='A' if g in A else ('B' if any(r['evidence_tier_current']=='B' for r in rows) else '待核实'),evidence_record_count=len(rows),duplicate_evidence_not_independent_genes=len(rows)>1,in_44303=g in idx,strict_v4_v5_reciprocal=bool(d4),in_lowconf_strict=bool(d4 and d4 in nodes),common_candidate_space=bool(g in idx and d4 in nodes),has_GO_BP=bool(bp['present'][i]) if i is not None else False,BP_terminal_ids='|'.join(bpids) or 'NA',BP_terminal_names='|'.join(terms) or 'NA',explicit_PH_GO_ids='|'.join(direct) or 'NA',indirect_height_growth_GO_ids='|'.join(indirect) or 'NA',PH_GO_status='DIRECT_ENDPOINT_LIKE_TERM' if direct else ('INDIRECT_GROWTH_BIOLOGY_ONLY' if indirect else 'NO_DIRECT_PH_TERM_FOUND_NOT_PROOF_OF_NO_LEAKAGE'),has_InterPro=bool(iprs),InterPro_IDs='|'.join(sorted(iprs)) or 'NA',has_Pfam_signature=bool(pf),domain_IDs='|'.join(sorted(ds)) or 'NA',domain_names='|'.join(sorted({domainnames[d]['name'] for d in ds if d in domainnames})) or 'NA',GO_evidence_codes_NOT_qualifiers='NOT_PRESENT_IN_RELATION_EXPORT; inferred annotations cannot be treated as maize experiments',annotation_release='Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_full_downloads_20260719',ontology_cache='existing GO_functional_ranking_full_v1 BP cache; original OBO 2026-07-26; no new GO build'))
# Streaming original gene-card source, no embedding inference or full json load.
def documents(p):
 dec=json.JSONDecoder()
 with p.open(encoding='utf-8-sig') as h:
  buf=h.read(65536);k=buf.find('"documents"');assert k>=0;pos=buf.find('[',k)+1
  while True:
   while True:
    while pos<len(buf) and (buf[pos].isspace() or buf[pos]==','):pos+=1
    if pos<len(buf):break
    buf=h.read(65536);pos=0
    if not buf:raise ValueError('unexpected EOF in documents')
   if buf[pos]==']':return
   try:doc,end=dec.raw_decode(buf,pos)
   except json.JSONDecodeError:
    more=h.read(65536)
    if not more:raise
    buf=buf[pos:]+more;pos=0;continue
   yield doc;pos=end
   if pos>65536:buf=buf[pos:];pos=0
cardfacts={};phrx=re.compile(r'plant height|plant stature|short.stature|dwarf|stunted|internod|ear height',re.I)
for doc in documents(paths['cards']):
 g=doc.get('geneId',doc.get('gene_id',''));text=doc.get('text','')
 if g not in bygene:continue
 matches=list(phrx.finditer(text));contexts=[' '.join(text[max(0,m.start()-100):min(len(text),m.end()+150)].split()) for m in matches]
 cardfacts[g]=dict(card_found=True,card_PH_keyword_flag=bool(matches),card_PH_keyword_contexts=' || '.join(contexts[:8]) or 'NA',card_PMID_reference_flag=bool(re.search(r'PMID|PubMed',text,re.I)),card_text_sha256=hashlib.sha256(text.encode()).hexdigest(),embedding_leakage_status='POTENTIAL_TARGET_ANSWER_PRESENT_IN_SOURCE_TEXT' if matches else 'NO_EXPLICIT_PH_STRING_FOUND_BUT_LEAKAGE_NOT_EXCLUDED')
for z in coverage:
 z.update(cardfacts.get(z['gene_id_v5'],dict(card_found=False,card_PH_keyword_flag='NA',card_PH_keyword_contexts='NA',card_PMID_reference_flag='NA',card_text_sha256='NA',embedding_leakage_status='SOURCE_CARD_NOT_FOUND')))
 z['embedding_text_vector_binding']='historical original source found; no row-specific reproducible text-to-vector receipt verified; no vectors changed'
assert len(cardfacts)>0,'card parsing/ID association failed'
coverdict={z['gene_id_v5']:z for z in coverage}
for z in registry:
 z['common_candidate_space']=coverdict.get(z['gene_id_v5'],{}).get('common_candidate_space',False)
 z['standard_mature_PH_primary_cohort_admitted']=False
 z['admission_reason']='functional height evidence is heterogeneous or measurement origin/stage unresolved; not a frozen mature PH cohort' if z['evidence_tier_current']=='A' else 'indirect/joint/unverified evidence is not a single-gene functional PH label'
out(O/'PH_evidence_registry.csv',registry)
phen=[]
for z in registry:
 phen.append({k:z[k] for k in ['audit_record_id','gene_id_original','gene_id_v5','gene_symbol','evidence_tier_current','PH_endpoint','development_stage','measurement_landmark','phenotype_admission_scope','functional_intervention','functional_result_review','source_doi_review','source_pmid_review','primary_review_url','source_locator_review','standard_mature_PH_primary_cohort_admitted','admission_reason']})
out(O/'PH_phenotype_scope_audit.csv',phen)
out(O/'PH_network_GO_coverage.csv',coverage)
seedrows=[]
for z in seeds:
 g=z['gene_id'];c=coverdict[g]
 seedrows.append(dict(z,actual_gene_symbol=v5nodes.get(g,{}).get('symbol','NA'),strict_gene_id_v4=strictrev(g),source_review_tier='A_QUALITATIVE_STUNTING_ONLY' if g in A else 'B_GWAS_ONLY_OR_PH_FUNCTION_NOT_YET_VERIFIED',direct_functional_paper=facts[g]['doi'] if g in A else 'NA',common_candidate_space=c['common_candidate_space'],reusable_independent_test=False,reason='already used as v0.1/v0.2 training seed; rth1 has qualitative field stunting, not standardized mature PH'))
out(O/'tables/historical_train29_audit.csv',seedrows)
out(O/'tables/mapping_status_records.csv',[{k:z[k] for k in ['audit_record_id','gene_id_original','legacy_reported_v5','gene_id_v5','mapping_status','mapping_candidates_v5','strict_gene_id_v4','common_candidate_space']} for z in registry])
# Extract only bounded, relevant locally held primary metadata. No corpus download.
wanted={'25465405','31834482','39823309','14526073','15980192','8703079','23336247','27457125','35244326','27379126','29754325','30288760','36173348','32531863','17181778'}
papers=[]
with paths['papers'].open(encoding='utf-8-sig',newline='') as h:
 for z in csv.DictReader(h):
  if z.get('pmid') in wanted or z.get('doi','').lower()=='10.1007/bf00201811':papers.append({k:z.get(k,'NA') for k in ['pmid','doi','title','year','abstract','source','record_id']})
out(O/'references/reused_local_primary_metadata.csv',papers)
# Recover old outputs at the record level, without copying or changing rankings.
pred=read(H2/'height_predictions_v0_2.csv');pc=collections.Counter(x.get('coverage_group','') for x in pred);assert len(pred)==44303
out(O/'audit/historical_asset_inventory.csv',snap)
qtl_nonempty=[z for z in rawrows if z.get('reported_QTL_raw_field','').strip() not in ['', 'NA']]
assert len(qtl_nonempty)==112 and all(z['reported_QTL_raw_field'].strip()=='-' for z in qtl_nonempty)
summary=dict(status='ADMISSION_AUDIT_COMPLETE_MODEL_EVALUATION_BLOCKED',historical_v02_status=manifest['status'],historical_prediction_rows=len(pred),historical_coverage_groups=dict(pc),historical_model_summary=manifest['summary'],historical_train29=len(seedids),historical_train29_functional_broad=len(seedids&A),historical_train29_standardized_mature_PH_functional_confirmed=0,raw_corrected_evidence_rows=len(rawrows),registry_rows=len(registry),unique_mapped_genes=len(bygene),A_unique_genes=len(A),A_symbols=[facts[g]['symbol'] for g in sorted(A)],A_in_genome=sum(coverdict[g]['in_44303'] for g in A),A_in_strict_common_space=sum(coverdict[g]['common_candidate_space'] for g in A),A_in_BP=sum(coverdict[g]['has_GO_BP'] for g in A),A_in_InterPro=sum(coverdict[g]['has_InterPro'] for g in A),A_in_Pfam=sum(coverdict[g]['has_Pfam_signature'] for g in A),A_direct_PH_GO=sum(coverdict[g]['explicit_PH_GO_ids']!='NA' for g in A),A_card_PH_keyword=sum(coverdict[g]['card_PH_keyword_flag'] is True for g in A),A_standardized_mature_PH_cohort=0,original3_functional_strict_common=2,confirmed_QTL_intervals_local_fields=0,QTL_placeholders=112,mapping_status_record_counts=dict(counts),new_models_run=False,recall_computed=False,no_sealed_payloads_opened=True,biological_review='single assistant review with provenance; not independent biological dual review',no_exhaustive_literature_claim=True)
dump(O/'audit/PH_audit_summary.json',summary)
# Frozen parameters describe audit semantics, not a new prediction model.
dump(O/'config/audit_parameters.json',dict(evidence_A='traceable maize intervention supports height-related change; not necessarily standardized mature PH',main_PH_cohort='requires homogeneous height landmark/stage and independently attributable locus; none frozen in this audit',strict_mapping='global AGPv4<->B73v5 reciprocal 1:1; exact unique alias/nativev5 do not override legacy merge ambiguity',pending_no_forced_ID=True,tiers_not_derived_from_model_score=True,no_training=True,no_Recall=True,python=sys.version,cpu_only=True,scope='all prior PH evidence rows plus bounded reuse of existing flowering papers; not exhaustive field literature'))
print(json.dumps(summary,ensure_ascii=False,indent=2),flush=True)
