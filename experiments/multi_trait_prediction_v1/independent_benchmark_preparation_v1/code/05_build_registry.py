from registry_io import *
from collections import defaultdict,Counter
L=P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0'
F=M/'flowering_reproduction/full_prediction_20261123/publication'
pilot=read(O/'tables/pilot10_source_frozen.csv'); pk={(r['trait'],r['gene_id_v4']):r for r in pilot}
km={r['gene_id_v4']:r for r in read(O/'tables/kernel_cited_paper_metadata_local.csv')}
tm={r['gene_id_v4']:r for r in read(O/'tables/TBN_pilot_primary_with_author_citation.csv')}
kt={r['V4_ID']:r for r in read(O/'tables/kernel_author_Table8_raw.csv')}
screen={(r['trait'],r['gene_id_v5']):r for r in read(M/'fusion_validation_feasibility_v2/tables/known_gene_target_information_screen.csv')}
metadata=json.loads((O/'references/pilot10_official_publication_metadata.json').read_text(encoding='utf-8-sig'))['resultList']['result']; official={r['id']:r for r in metadata}
cards=defaultdict(list)
for r in read(R/'evidence_enrichment_v2/evidence/gene_card_PMID_references_unreviewed.csv'):cards[r['gene_id_v5']].append(r)
lit=read(P/'embeddings/literature-full-v1/faiss/papers_index.csv'); litpm={r['pmid'] for r in lit if r['pmid']}; litdoi={r['doi'].lower() for r in lit if r['doi']}
inputs=[L/'papers_master.csv',L/'gene_trait_evidence.csv',P/'embeddings/literature-full-v1/faiss/papers_index.csv',R/'evidence_enrichment_v2/evidence/gene_card_PMID_references_unreviewed.csv',M/'fusion_validation_feasibility_v2/tables/known_gene_target_information_screen.csv',F/'41588_2022_1262_MOESM3_ESM.xlsx',F/'publisher_article_text.txt',Path(r'D:\cyq\1\plant-kg-audit-baseline-20260812\PlantKG-data\maizegdb\embeddings\graphrag_index.json')]
# Optional local evidence table is not used to upgrade functional evidence.
write(O/'evidence_inputs_freeze_manifest.csv',[{'absolute_path':str(p),'bytes':p.stat().st_size,'sha256':sha(p),'role':'local_evidence_readonly'} for p in inputs if p.exists()])
manual={
 'Zm00001d011478':('A','YES','mutant; map-based cloning; transgenic functional complementation','maize dek40 kernel phenotype rescued; seed development endpoint','primary abstract, DOI/PMID official publication metadata'),
 'Zm00001d015912':('A','YES','maize loss-of-function mutant; transport characterization','maize SWEET4c mutant seed filling phenotype; rice results not substituted for maize','primary abstract, DOI/PMID official publication metadata'),
 'Zm00001d052450':('A','YES','maize loss-of-function; genetic background comparison; expression intervention','embryo/endosperm development phenotype; W22/B73 severity differs','primary abstract, DOI/PMID official publication metadata'),
 'Zm00001d002098':('A','YES','maize loss-of-function mutant; mitochondrial splicing analysis','embryo/endosperm arrest in emp12','primary abstract, DOI/PMID official publication metadata'),
 'Zm00001d003543':('A','YES','maize seed mutant; protein and mitochondrial splicing characterization','dek37 delayed embryo/endosperm development','primary abstract, DOI/PMID official publication metadata'),
 'Zm00001d044069':('A','YES','single-gene maize mutant; cloned locus and alleles','spi1 mutant reduced tassel branches; PubMed Figure 1B, locus Figure 2','primary abstract + PubMed figure captions; not full raw-data reanalysis'),
 'Zm00001d008700':('A','YES','single-gene maize mutant; positional cloning','vt2 mutant lacks lateral branches; quantitative TBN Figure 3C','primary abstract + PubMed Figure 3 caption; not raw-data reanalysis'),
 'Zm00001d020430':('B','NA','maize genetics and molecular characterization of branch meristem identity','ra1 has genuine inflorescence branching function; isolated quantitative TBN endpoint not fully reviewed','primary abstract + official metadata; endpoint/data detail incomplete'),
 'Zm00001d022193':('B','NA','maize genetic and molecular analysis of trehalose pathway gene','ra3 controls inflorescence architecture; isolated quantitative TBN endpoint not fully reviewed','primary abstract + official metadata; endpoint/data detail incomplete'),
 'Zm00001d031451':('B','NA','maize ub2/ub3 double mutant and ub2/ub3/tsh4 triple mutant; single mutant figures','joint mutant TBN reduction is not isolated single-gene ub2 TBN proof','primary abstract + PubMed figure captions; single-gene endpoint/data detail incomplete')}
adjud=[]; registry=[]
def truth(x):return x=='True'
def strong(t,s):
 pat=r'(seed|embryo|endosperm|kernel).{0,35}(develop|matur|fill)|(develop|matur|fill).{0,35}(seed|embryo|endosperm|kernel)' if t=='kernel' else r'tassel.{0,20}branch|branch.{0,15}number'
 return bool(re.search(pat,s,re.I))
for trait,src in [('kernel',H/'02_kernel_id_audit.csv'),('TBN',H/'02_tbn_id_audit.csv')]:
 for a in read(src):
  if a['label']!='1':continue
  v4=a['original_ID']; v5=a['strict_v5_ID']; mapped=a['strict_mapping_accepted']=='True'; s=screen.get((trait,v5),{}); p=(km if trait=='kernel' else tm).get(v4,{})
  ps=pk.get((trait,v4)); pmid=p.get('pmid','NA'); doi=p.get('doi','NA'); pub=official.get(pmid,{})
  source=kt.get(v4,{}) if trait=='kernel' else {}
  grade,single,methods,conclusion,scope=manual.get(v4,('D','NA','NA','NA','author label/citation metadata only; primary functional adjudication not completed'))
  symbol=ps['symbol'] if ps else source.get('Gene symbol','NA')
  if trait=='TBN' and v4=='Zm00001d042989':symbol='ba1 (explicit INM article ID statement; no v5 assignment)'
  refs=cards.get(v5,[]); primaryrefs=[x for x in refs if pmid!='NA' and x['pmid']==pmid]
  gotext=s.get('GO_target_records','[]'); domtext=s.get('domain_target_records','[]')
  directgo=strong(trait,gotext); directcard=any(strong(trait,x['card_reference_text']) for x in primaryrefs)
  litpresent=pmid!='NA' and pmid in litpm or doi!='NA' and doi.lower() in litdoi
  # Target knowledge observed is a leakage risk, not proof that a generic citation asserts causality.
  risk='DIRECT_TARGET_KNOWLEDGE_PRESENT' if directgo or directcard else ('POTENTIAL_SOURCE_KNOWLEDGE' if litpresent or truth(s.get('PMIDtitle_target_context')) else 'UNRESOLVED_NOT_PROVEN_SAFE')
  rawref=source.get('Reference','NA') if trait=='kernel' else p.get('cited_reference','NA')
  year=p.get('year','NA')
  if year=='NA':
   years=re.findall(r'\((19\d{2}|20\d{2})\)',rawref);year=years[-1] if years else 'NA'
  row={
   'record_id':trait+':'+v4,'trait':trait,'original_gene_id':v4,'original_genome_version':'AGPv4','gene_symbol':symbol,'gene_id_v5':v5,'strict_v5_mapping':'YES' if mapped else 'NO','mapping_reason':a['mapping_reason'],'mapping_source':a['mapping_source'],'INM_network_present':'YES' if a['network_present']=='True' else 'NO',
   'author_positive_label_source_DOI':'10.1038/s41588-022-01262-1' if trait=='kernel' else '10.1038/s41467-023-41022-1','author_label_table':'Supplementary Table 8; original 62 in-network subset' if trait=='kernel' else 'author Supplementary Data 11 currently unavailable; original 57-positive label file retained',
   'raw_cited_reference':rawref,'candidate_original_paper_title':p.get('title','NA'),'candidate_original_paper_DOI':doi,'candidate_original_paper_PMID':pmid,'candidate_original_paper_year':year,'verified_source_first_publication_date':pub.get('firstPublicationDate','NA'),
   'earliest_global_report_DOI':'NA','earliest_global_report_PMID':'NA','earliest_global_report_year':'NA','earliest_report_status':'NOT_EXHAUSTIVELY_ESTABLISHED; cited source/date not proof of first discovery',
   'evidence_type_verified':methods,'broader_functional_intervention_supported':'YES' if ps else 'NA','single_gene_target_function_verified':single,'evidence_class':grade,'adjudicated_conclusion':conclusion,'review_scope':scope,'paper_URL':'https://pubmed.ncbi.nlm.nih.gov/'+pmid+'/' if pmid!='NA' else 'NA',
   'GO_target_record_text':gotext,'GO_direct_target_name_observed':'YES' if directgo else ('NO_NAME_MATCH_IN_SCREEN' if s else 'NA'),'GO_descendant_closure_audited':'NO','domain_target_record_text':domtext,'domain_target_name_screen':s.get('domain_target_name_match','NA'),
   'card_broad_target_context':s.get('card_target_context','NA'),'card_target_PMID_title_context':s.get('PMIDtitle_target_context','NA'),'candidate_original_PMID_in_card':'YES' if primaryrefs else ('NO_EXACT_MATCH' if mapped else 'NA'),'candidate_original_card_reference_text':' | '.join(x['card_reference_text'] for x in primaryrefs) or 'NA','candidate_original_paper_in_literature_index':'YES' if litpresent else ('NO_EXACT_MATCH' if pmid!='NA' or doi!='NA' else 'NA'),
   'target_knowledge_risk_state':risk,'direct_target_knowledge_flag':'YES' if risk=='DIRECT_TARGET_KNOWLEDGE_PRESENT' else 'NA','knowledge_risk_basis':'structured GO target name or exact cited-source title in card' if risk=='DIRECT_TARGET_KNOWLEDGE_PRESENT' else ('cited-source indexed or target-context PMID title; source association not independently causal' if risk=='POTENTIAL_SOURCE_KNOWLEDGE' else 'screen insufficient; no proof of absence'),
   'embedding_source_target_knowledge':'POTENTIAL_CONTAINED_SOURCE_TEXT; unchanged pre-existing card vectors' if s else 'NA; no strict v5 card assignment','embedding_exact_memory_or_influence':'NA','literature_explicit_A1_bonus':'NO; current A1 uses no unreviewed literature bonus',
   'INM_trait_label_as_raw_edge_input':'NA; no such input reported in four-channel methods','INM_sample_citation_target_overlap':'POTENTIAL_UNRESOLVED; per-gene edge/sample/publication join unavailable','INM_temporal_snapshot_before_discovery':'NA','RAG_current_snapshot_before_label_compilation':'NO; current 2026 resources postdate 2022/2023 label compilation',
   'technically_evaluable_strict_v5':'YES' if mapped else 'NO','time_out_validation_eligible':'NO','independent_test_eligible_current_inputs':'NO','independent_block_reason':'already-used positive; current RAG post-label; no all-channel pre-discovery snapshot; target information not isolated','previously_used_network_positive_seed':'YES','pilot10':'YES' if ps else 'NO'}
  registry.append(row)
  if ps:adjud.append({k:row[k] for k in ['record_id','trait','original_gene_id','gene_symbol','gene_id_v5','candidate_original_paper_DOI','candidate_original_paper_PMID','verified_source_first_publication_date','evidence_class','single_gene_target_function_verified','evidence_type_verified','adjudicated_conclusion','review_scope','paper_URL']})
write(O/'positive_evidence_registry.csv',registry);write(O/'tables/pilot10_primary_adjudication.csv',adjud)
riskfields=['record_id','trait','original_gene_id','gene_id_v5','strict_v5_mapping','GO_direct_target_name_observed','GO_descendant_closure_audited','domain_target_name_screen','card_broad_target_context','card_target_PMID_title_context','candidate_original_PMID_in_card','candidate_original_paper_in_literature_index','target_knowledge_risk_state','direct_target_knowledge_flag','knowledge_risk_basis','embedding_source_target_knowledge','embedding_exact_memory_or_influence','INM_trait_label_as_raw_edge_input','INM_sample_citation_target_overlap','INM_temporal_snapshot_before_discovery','time_out_validation_eligible','independent_test_eligible_current_inputs']
write(O/'leakage_risk_matrix.csv',[{k:r[k] for k in riskfields} for r in registry])
cohort=[]
for r in registry:
 if r['pilot10']!='YES':continue
 cohort.append({k:r[k] for k in ['record_id','trait','original_gene_id','gene_id_v5','strict_v5_mapping','candidate_original_paper_DOI','candidate_original_paper_PMID','verified_source_first_publication_date','evidence_class','single_gene_target_function_verified','target_knowledge_risk_state','technically_evaluable_strict_v5','time_out_validation_eligible','independent_test_eligible_current_inputs','independent_block_reason']})
write(O/'validation_cohort_candidates.csv',cohort)
channels=[('co-expression','31 B73 tissues/stages; new RNA-seq GSE199932 plus 5 tissues PRJNA637713; WGCNA','molecular expression association, not target trait answer'),('co-translation','21 B73 tissues/stages; new Ribo-seq GSE199932 plus 5 tissues PRJNA637713; WGCNA','molecular translation association, not target trait answer'),('chromatin-interaction','ChIA-PET Peng et al.; PRJNA541043','physical chromatin association; historical/sample join missing'),('interactome','new experimental library-v-library Y2H; GSE199932 and IntAct IM-29553; M5P confidence controls','M5P interaction/assay controls are not kernel/TBN trait labels')]
write(O/'tables/INM_all_channel_provenance_audit.csv',[{'channel':c,'published_input_description':d,'interpretation':i,'trait_positive_labels_as_raw_input':'not_reported; does not establish independence','per_gene_target_source_overlap':'NA','pre_discovery_all_channel_snapshot':'NA','source_DOI':'10.1038/s41588-022-01262-1','local_primary_source':str(F/'publisher_article_text.txt')} for c,d,i in channels])
summary={}
for t in ['kernel','TBN']:
 a=[r for r in registry if r['trait']==t]; summary[t]={'original_positive_records':len(a),'strict_v5':sum(r['strict_v5_mapping']=='YES' for r in a),'network_present':sum(r['INM_network_present']=='YES' for r in a),'candidate_DOI_PMID_available':sum(r['candidate_original_paper_DOI']!='NA' and r['candidate_original_paper_PMID']!='NA' for r in a),'pilot_adjudicated':sum(r['pilot10']=='YES' for r in a),'evidence_classes':dict(Counter(r['evidence_class'] for r in a)),'strict_single_gene_target_function_verified':sum(r['single_gene_target_function_verified']=='YES' for r in a),'broader_functional_intervention_supported':sum(r['broader_functional_intervention_supported']=='YES' for r in a),'verified_single_target_and_strict_v5':sum(r['single_gene_target_function_verified']=='YES' and r['strict_v5_mapping']=='YES' for r in a),'knowledge_risk_states':dict(Counter(r['target_knowledge_risk_state'] for r in a)),'card_broad_target_context':sum(r['card_broad_target_context']=='True' for r in a),'independent_eligible':0,'globally_earliest_source_established':0}
js(O/'audit/registry_summary.json',summary)
print(json.dumps(summary,ensure_ascii=False,indent=2),flush=True)
