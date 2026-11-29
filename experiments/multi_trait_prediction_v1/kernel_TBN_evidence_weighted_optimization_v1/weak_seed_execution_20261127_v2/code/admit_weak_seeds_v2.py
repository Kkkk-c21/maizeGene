import csv,json,hashlib,xml.etree.ElementTree as ET,pickle,shutil
from pathlib import Path
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';S=M/'kernel_TBN_evidence_weighted_optimization_v1';O=S/'weak_seed_execution_20261127_v2';OLD=S/'execution_20261127_v1';G=M/'GO_functional_ranking_full_v1';F=M/'GO_A2_INM_fusion_validation_v1'
def rd(p):return list(csv.DictReader(Path(p).open(encoding='utf-8-sig',newline='')))
def cw(p,rs):
 rs=list(rs);keys=list(dict.fromkeys(k for r in rs for k in r))
 with Path(p).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rs)
def js(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
assert not (O/'config/admitted_weak_seeds.json').exists(),'Do not rerun completed admission'
sources=rd(S/'tables/GWAS_source_records_target_and_related.csv');identity=rd(F/'audit/strict_common_identity.csv');rev={r['gene_id_v5']:r['gene_id_original'] for r in identity}
base=pickle.load((G/'cache/base.pkl').open('rb'));old={t:{r['gene_id_v5'] for r in base['registry'] if r['trait']==t} for t in ['kernel','TBN']}
x=ET.parse(O/'references/PMID26801971_original.xml');tab=x.find('.//table-wrap[@id="pbi12519-tbl-0002"]');author=[]
for n,tr in enumerate(tab.findall('.//tbody/tr'),1):
 c=[' '.join(''.join(z.itertext()).split()) for z in list(tr)]
 author.append(dict(author_table='Table2',author_data_row=n,SNP=c[0],trait_as_printed=c[1],original_chr=c[2],original_position=c[3],CN_NAM_QTL_overlap=c[4] or 'NA',US_NAM_QTL_overlap=c[5] or 'NA',author_gene=c[6],tassel_specific_expression=c[7] or 'NA'))
cw(O/'references/PMID26801971_Table2_extracted.csv',author)
pmids={r['pmid'] for r in sources if r['mapped_candidate_gene_ids']};meta={}
with (P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0/papers_master.csv').open(encoding='utf-8-sig',newline='') as f:
 for r in csv.DictReader(f):
  if r.get('pmid','').strip() in pmids:meta[r['pmid'].strip()]={k:r.get(k,'NA') for k in ['pmid','doi','title','year','record_id','source']}
cw(O/'references/local_source_papers.csv',meta.values())
records=[];admitted={'kernel':[],'TBN':[]}
for trait,expected in [('kernel',334),('TBN',226)]:
 ids=sorted({g for r in sources if r['audit_trait']==trait for g in r['mapped_candidate_gene_ids'].split('|') if g})
 assert len(ids)==expected
 for g in ids:
  sr=[r for r in sources if r['audit_trait']==trait and g in r['mapped_candidate_gene_ids'].split('|')]
  matches=[]
  for r in sr:
   if r['pmid']!='26801971':continue
   for a in author:
    if a['trait_as_printed']=='TP' and a['author_gene'].startswith('GRM') and a['author_gene'] in r['reported_gene_cell'].split('|') and r['study_reported_location_original']==f"AGPV2:{a['original_chr']}_{a['original_position']}":matches.append((a,r))
  eligible=trait=='TBN' and bool(matches) and g in rev
  why='ADMITTED_B3_LOW_CONFIDENCE_AUTHOR_NOMINATION_PLUS_TASSEL_EXPRESSION' if eligible else 'BLOCKED_ENDPOINT_FINAL_GRAIN_SIZE_WEIGHT_OR_ROWS_NOT_KERNEL_DEVELOPMENT' if trait=='kernel' else 'AUTHOR_NOMINATED_BUT_NOT_IN_EXISTING_STRICT_COMMON_SET' if matches else 'PENDING_ORIGINAL_AUTHOR_GENE_NOMINATION_NOT_VERIFIED'
  rr=dict(trait=trait,gene_id_v5=g,gene_id_v4_strict=rev.get(g,'NA'),source_record_count=len(sr),source_tsv_lines='|'.join(r['source_tsv_line'] for r in sr),PMID='|'.join(sorted({r['pmid'] for r in sr})),DOI='|'.join(sorted({meta.get(r['pmid'],{}).get('doi','NA') or 'NA' for r in sr})),source_url='|'.join('https://pubmed.ncbi.nlm.nih.gov/'+p+'/' for p in sorted({r['pmid'] for r in sr})),original_gene_ids='|'.join(sorted({r['reported_gene_cell'] for r in sr})),reported_endpoints='|'.join(sorted({r['atlas_trait'] for r in sr})),author_nomination_verified=bool(matches),author_locator='|'.join('Table2 data row '+str(a['author_data_row']) for a,r in matches) or 'NA',author_SNP='|'.join(a['SNP'] for a,r in matches) or 'NA',tassel_expression='|'.join(a['tassel_specific_expression'] for a,r in matches) or 'NA',p_values='|'.join(r['p_value_original'] for a,r in matches) or 'NA',original_threshold='BPP>=0.05 in author-selected QTN analysis; per-locus BPP unavailable' if matches else 'NA_UNVERIFIED',exact_effect_size='NA',effect_direction='NA',SNP_to_causal_gene_LD='NA',gene_is_functionally_validated_by_this_GWAS=False,evidence_tier='B3' if eligible else 'PENDING' if trait=='TBN' else 'B3_RELATED_ENDPOINT_EXCLUDED',evidence_confidence='LOW_EXPLORATORY' if eligible else 'NOT_ADMITTED',genetic_effect_magnitude='UNKNOWN_NOT_IMPLIED_BY_EVIDENCE_TIER',strict_common=g in rev,overlap_historical_positive=g in old[trait],admitted=eligible,decision=why)
  records.append(rr)
  if eligible:
   assert all(a['tassel_specific_expression']=='Yes' for a,r in matches)
   admitted[trait].append(g)
 cw(O/'results'/(trait+'_weak_seed_admission.csv'),[r for r in records if r['trait']==trait])
assert len(admitted['TBN'])==4 and len(admitted['kernel'])==0
js(O/'config/admitted_weak_seeds.json',admitted)
cw(O/'results/weak_seed_admission_all560.csv',records)
cw(O/'literature_increment/source_metadata_and_access.csv',[dict(**meta.get('26801971',{'pmid':'26801971','doi':'10.1111/pbi.12519'}),in_existing_clean_library='26801971' in meta,increment_type='original_fulltext_added_to_experiment_only',official_fulltext='https://pmc.ncbi.nlm.nih.gov/articles/PMC5066742/',original_supplement_url='https://pmc.ncbi.nlm.nih.gov/articles/instance/11388888/bin/PBI-14-1551-s001.xls',supplement_status='BLOCKED_AFTER_TWO_ACCESS_FAILURES; NOT_RETRIED')])
protocol=dict(scope='developmental conditional held-out known-positive recovery, not independent validation',reuse='M0 M1 M1U scores reused, no model rescore; M1U remasked and fixed RRF ranks re-evaluated solely for equal common candidates',TBN_weak=admitted['TBN'],kernel_weak_status='BLOCKED_NO_MATCHING_KERNEL_DEVELOPMENT_ENDPOINT',candidate='same previous M1U candidate set minus newly admitted weak seeds for ALL four models; every mapped heldout positive retained; if admitted weak overlaps heldout, never seed or exclude it',A2_internal_rank_universe='same 44303 minus historical mapped train and qualified functional extras as saved M1U; final common candidate excludes extra weak for every model',models={'M1U':'saved historical train plus qualified functional extras, equal; NOT rerun','M2U':'same base plus four qualified B3 candidates; equal','M3U':'same M2U seeds, legacy reference=1.0 explicitly unverified, A1=1 A2=.8 B1=.6 B2=.4 B3=.2','M4U':'same M2U seeds, total strata legacy+A=.6, B1/B2=.25, B3=.15; missing strata renormalized to available total; equal within present stratum; legacy labels remain unverified'},weights_note='historical labels kept as legacy_reference, never relabeled A1; in current TBN run A and B3 only => total mass .8/.2',GO_E='original unweighted hypergeom BH .05 support>=2; expanded M2U reference set identical for M2U M3U M4U; no weighted hypergeom; weighted effect limited GO-S and network',GO_S='unchanged BP Resnik BMA, weighted mean over BP-annotated reference seeds; normalization over usable weights only',INM='TBN author SD weighted sum [I(d=1)+.01 I(d=2)], complete original lowconf binary graph; shortest hops cached independent of labels',RRF='fixed k60, A2 .5 INM .5; average tied ranks incl zero network',folds='unchanged 100 TBN and existing kernel 100 reused; no sampling or optimization',test_exclusion='both strict v5 and original v4 excluded from EVERY reference tier before features',metrics='expected Recall/AP/MRR over random internal tie order; unique unambiguous vs possible reported separately',no_weight_selection=True)
js(O/'config/predeclared_protocol.json',protocol)
# Freeze all existing scored run files plus immediate scientific inputs before any new scoring.
paths=sorted(p for p in OLD.rglob('*') if p.is_file())+[S/'tables/GWAS_source_records_target_and_related.csv',G/'config/fixed_splits_with_mapping.json',F/'audit/strict_common_identity.csv',G/'cache/base.pkl',G/'cache/BP_metadata.pkl',G/'cache/BP_gene_to_reference_BMA.npy',M/'kernel_development_INM_v1/candidate_ranking_20261125_v1/cache/full_binary_undirected_no_selfloops.npz']
js(O/'audit/frozen_historical_inputs.json',[dict(path=str(p),sha256=sha(p)) for p in paths])
shutil.copyfile(__file__,O/'code/admit_weak_seeds_v2.py')
print(json.dumps(dict(admitted=admitted,reviewed=len(records),frozen_inputs=len(paths)),ensure_ascii=False))
