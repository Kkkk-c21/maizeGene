import sys,csv,json,re,pickle,collections,hashlib,shutil,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from scipy import sparse
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'kernel_TBN_evidence_weighted_optimization_v1';R=P/'experiments/rag_gene_ranking_v1';K=M/'kernel_development_INM_v1'
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def cw(p,rs,fields=None):
 rs=list(rs);assert not p.exists(),p
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields or list(dict.fromkeys(k for r in rs for k in r)));w.writeheader();w.writerows(rs)
def js(p,x):
 assert not p.exists(),p;p.write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str),encoding='utf-8')
def nd(x):return re.sub(r'^(https?://(dx\.)?doi.org/|doi:\s*)','',x.lower().strip()).rstrip('.')
def nt(x):return re.sub('[^a-z0-9]','',re.sub('<[^>]+>','',x).lower())
catalog=rd(O/'tables/library_identity_catalogue.csv');bydoi={nd(x['doi']):x for x in catalog if x['doi']!='NA'};bypmid={x['pmid']:x for x in catalog if x['pmid']!='NA'};bytitle={nt(x['title']):x for x in catalog}
allhits={t:rd(O/(t+'_library_literature_hits.csv')) for t in ['kernel','TBN']};pubs={r['doi']:r for rows in allhits.values() for r in rows if r['doi']!='NA'}
old=rd(M/'independent_benchmark_preparation_v1/positive_evidence_registry.csv');genes=rd(P/'data/maizegdb/core/nodes_gene.csv');gby={x['gene_id']:x for x in genes};canon=set(gby);legacy={r['input_term']:r['gene_id_v5'] for r in rd(R/'corrected_identity_v1/audit/legacy_identity_lookup_used.csv')};aliases=collections.defaultdict(set)
for r in genes:
 for s in [r['symbol']]+r['aliases'].split(';'):
  if s.strip():aliases[s.strip().lower()].add(r['gene_id'])
common=rd(M/'GO_A2_INM_fusion_validation_v1/audit/strict_common_identity.csv');reverse={r['gene_id_v5']:r['gene_id_original'] for r in common};nodes=(K/'candidate_ranking_20261125_v1/cache/node_order.txt').read_text(encoding='utf-8-sig').splitlines();nidx={g:i for i,g in enumerate(nodes)};A=sparse.load_npz(K/'candidate_ranking_20261125_v1/cache/full_binary_undirected_no_selfloops.npz');degree=np.asarray(A.sum(axis=1)).ravel();base=pickle.load((M/'GO_functional_ranking_full_v1/cache/base.pkl').open('rb'));bp=pickle.load((M/'GO_functional_ranking_full_v1/cache/BP_metadata.pkl').open('rb'));gi={g:i for i,g in enumerate(base['genes'])};dom=collections.defaultdict(set)
for r in rd(P/'data/maizegdb/relationships/edges_gene_domain.csv'):dom[r['start_id']].add(r['end_id'])
def identity(raw):
 if raw in canon:return raw,'EXACT_V5'
 if raw in legacy:return legacy[raw],'STRICT_RECOGNIZED_LEGACY'
 if re.match(r'^(Zm00001d|GRMZM)',raw):return None,'UNRESOLVED_LEGACY_NO_ALIAS_FALLBACK'
 cs=aliases.get(raw.lower(),set())
 return (next(iter(cs)),'UNIQUE_OFFICIAL_ALIAS_NATIVE_V5') if len(cs)==1 else (None,'AMBIGUOUS_OR_MISSING_OFFICIAL_ALIAS')
evidence=[]
def add(trait,symbol,raw,tier,doi,pmid,endpoint,method,direction='NA',effect='NA',locator='primary abstract',note='',g=None,exact=True):
 assigned,status=identity(raw)
 if g is not None:assigned=g;status='PREVIOUS_STRICT_ID_AUDIT_REUSED' if g in canon else 'UNRESOLVED'
 candidates=sorted(aliases.get(raw.lower(),set())) if not assigned else [assigned]
 pub=pubs.get(doi,{})
 orig=[r for r in old if r['trait']==trait and (r['original_gene_id']==raw or assigned and r['gene_id_v5']==assigned)]
 excerpt=pub.get('abstract','NA')
 if excerpt!='NA':
  sentences=re.split(r'(?<=[.!?])\s+',excerpt);relevant=[s for s in sentences if symbol.lower() in s.lower() or re.search('mutant|knock|overexp|allelic',s,re.I)];excerpt=' '.join(relevant[:2])[:1000] or excerpt[:500]
 evidence.append(dict(evidence_id=f'{trait}:curated:{len(evidence)+1:04d}',trait=trait,gene_symbol=symbol,original_gene_id=raw,gene_id_v5=assigned or 'NA',mapping_status=status,mapping_candidates='|'.join(candidates) or 'NA',strict_network_v4=reverse.get(assigned,'NA'),in_INM_common=assigned in reverse,evidence_tier=tier,target_endpoint=endpoint,endpoint_scope='TARGET' if exact else 'RELATED_NOT_EQUIVALENT',maize_functional_intervention=method,effect_direction=direction,effect_size=effect,effect_unit='as_stated_only; no score-to-effect conversion',doi=doi,pmid=pmid,title=pub.get('title',bydoi.get(doi,{}).get('title','NA')),source_URL='https://doi.org/'+doi,source_locator=locator,source_excerpt=excerpt,review_scope='single-assistant source adjudication; read scope/limits in locator',historical_positive_overlap=bool(orig),historical_positive_original_ids='|'.join(x['original_gene_id'] for x in orig) or 'NA',new_distinct_gene_vs_historical_positive=not bool(orig),independent_validation_eligible=False,confidence_vs_effect_separate=True,notes=note))
# Reuse source-verified pilot evidence, not the author's unreviewed labels as causal truth.
for r in old:
 if r['single_gene_target_function_verified']=='YES':
  add(r['trait'],r['gene_symbol'],r['original_gene_id'],'A1',r['candidate_original_paper_DOI'],r['candidate_original_paper_PMID'],'kernel/embryo/endosperm development' if r['trait']=='kernel' else 'tassel branch number',r['evidence_type_verified'],locator='previous pilot10_primary_adjudication.csv; original primary locator retained in baseline registry',note=r['adjudicated_conclusion'],g=r['gene_id_v5'] if r['strict_v5_mapping']=='YES' else None)
 elif r['trait']=='TBN' and r['evidence_class']=='B':
  add('TBN',r['gene_symbol'],r['original_gene_id'],'A2',r['candidate_original_paper_DOI'],r['candidate_original_paper_PMID'],'broader inflorescence branching; joint/mutant-context limitations','prior verified broader genetic intervention',locator='prior pilot10; single-gene quantitative TBN not fully adjudicated',note=r['adjudicated_conclusion'],g=r['gene_id_v5'] if r['strict_v5_mapping']=='YES' else None,exact=False)
# Additional original maize experiments. These source abstracts are already held locally.
for sym,d,pm,doi,method,endpoint in [
 ('EMP2','Zm00001d005675','12468731','10.1105/tpc.006726','recessive Mu loss-of-function mutant; protein absent','retarded embryo development and early embryo abortion'),
 ('EMP5','Zm00001d042039','23463776','10.1105/tpc.112.106781','null and additional mutant allele analysis','early embryo and endosperm abortion'),
 ('EMP6','Zm00001d005959','24985738','10.1111/jipb.12234','maize emp6 mutant and transposon tagging','early kernel arrest and defective BETL differentiation'),
 ('DEK35','Zm00001d033749','27596292','10.1016/j.molp.2016.08.008','Mu mutant and four additional independent alleles','lethal seed developmental deficiency'),
 ('DEK39','Zm00001d047013','28981206','10.1111/jipb.12602','maize mutant and map-based gene cloning','delayed embryo/endosperm and reduced kernel size'),
 ('DEK1','Zm00001d028818','12399313','10.1242/dev.129.22.5217','graded allelic mutants and genetic mosaic analysis','embryogenesis block and absent endosperm aleurone'),
 ('CR4','Zm00001d023425','8703079','10.1126/science.273.5280.1406','maize mutation and transposon tagging','aleurone formation inhibited')]:add('kernel',sym,d,'A1',doi,pm,endpoint,method,locator='local original research abstract; exact figure/effect magnitude NA, primary identity crosschecked to prior author list')
add('kernel','ZmMYB127','ZmMYB127','A1','10.1038/s41477-026-02238-3','41857407','endosperm filling, aleurone morphology and kernel weight','maize knockout plus filling-specific overexpression','KO kernel weight decreases','17.3%-19.5% reduction in two mutant lines','primary Fig1/official indexed figure text; local primary abstract',note='2025 texture paper is a separate endpoint/context; do not collapse direction/effect across studies')
add('kernel','ZmGRAS11','ZmGRAS11','A1','10.1016/j.molp.2021.11.013','34848346','endosperm cell expansion and kernel size/weight','maize loss-of-function and overexpression','LOF decrease; OE increase',locator='primary PubMed abstract and local original abstract',note='two official alias candidates; keep identity unresolved; do not choose a model using name alone')
add('kernel','ZmABI19','ZmABI19','A1','10.1093/plcell/koaa008','33751093','defective embryo/endosperm and opaque small mature kernels','maize mutant analysis','mutant reduces kernel size/storage',locator='primary PubMed abstract and local original abstract',note='two adjacent official v5 candidates; unresolved identity retained')
add('kernel','ZmTOP6A','ZmTOP6A','A1','10.1002/tpg2.70210','41728667','small maize kernel','EMS mutant, BSA and allelic verification','mutant small kernels',locator='primary PubMed/local abstract; allelic verification explicitly reported')
add('kernel','ZmADT2','Zm00001d028712','A1','10.1016/j.cj.2024.12.002','NA','small endosperm/kernel and BETL development','maize mmsu mutant; auxin rescue; genetic identity corroborated by 2024 ADT2 source','mutant reduces kernel size',locator='official Crop Journal public abstract; primary phenotype; identity d028712 supported by Plant Physiology kiae115 accession record',note='full figures/statistics of 2025 kernel study not downloaded; effect size NA')
add('kernel','ZmEMF1a','ZmEMF1a','A1','10.1111/nph.71543','42713704','small kernel, persistent endosperm hyperproliferation and compromised expansion','recessive mutant, map-based cloning and genetic allelic validation','small kernels',locator='official primary Summary; supporting FigS3 allelic validation and phenotype TableS2 links inspected',note='late2026 source metadata present locally; no temporal independence inferred')
for s in ['ZmNAC128','ZmNAC130']:add('kernel',s,s,'A2','10.1093/plcell/koad215','37542515','endosperm filling under combined NAC128/NAC130 knockout','double gene-edited mutant','double mutant poorly filled kernels',locator='local primary abstract',note='shared experiment; no single-gene A1 attribution or independent double counting',exact=False)
add('kernel','ZmGE2','ZmGE2','B1','10.1007/s00122-012-1926-3','22772589','embryo:endosperm ratio and kernel oil content','linkage and association mapping; TE insertion','TE associated with increased ratio',locator='existing manually reviewed gene_trait_evidence.csv supporting text',note='ratio/oil endpoint is related, not embryo lethality or all kernel development',exact=False)
add('kernel','ZmMORF3','ZmMORF3','B1','10.1016/j.jia.2026.11.018','NA','arrested embryogenesis and defective endosperm','map-based cloning of natural m497 mutant; full functional validation details pending','mutant development arrest',locator='official journal public indexed abstract/highlights; main fulltext request403 stopped',note='do not upgrade to direct single-gene intervention until primary validation details checked')
# Original author study supplies exact seven locus IDs and primary TBN definition without Data11 download.
for sym,d,method,direction,locator in [
 ('ZmKinesin','Zm00001d042795','EMS and two independent CRISPR knockout alleles','mutant increases TBN','Fig3d-h'),
 ('ZmOXR','Zm00001d052219','EMS mutant vs sibling WT across environments','mutant increases TBN','main Results, Supplementary Fig2; accession numbers'),
 ('NS2','Zm00001d052598','EMS mutant vs sibling WT across environments','mutant increases TBN','main Results, Supplementary Fig2; accession numbers'),
 ('ZmHD-ZIP120','Zm00001d020804','CRISPR knockout allele','mutant decreases TBN','Fig3l-n'),
 ('LRS1','Zm00001d012295','EMS mutant vs sibling WT across environments','mutant increases TBN','main Results, Supplementary Fig2; Fig5 association; accession numbers'),
 ('ZmPRP4K','Zm00001d012452','EMS mutant vs sibling WT across environments','mutant decreases TBN','main Results, Supplementary Fig2; accession numbers'),
 ('ZmVAMP','Zm00001d025939','EMS mutant vs sibling WT across environments','mutant increases TBN','main Results, Supplementary Fig2; accession numbers')]:add('TBN',sym,d,'A1','10.1038/s41467-023-41022-1','37633966','primary tassel branch number after genotyping',method,direction,locator='local author primary XML: '+locator,note='same source study and INM-guided gene discovery; not a new blinded validation set; magnitude NA without source numerical table')
add('TBN','UB3','ub3','A1','10.1371/journal.pgen.1008764','32330129','tassel branch number','native-promoter UB3 transgene in three maize lines','higher expression reduces TBN','UP4 6.43±1.47 vs NT4 7.70±1.40 branches','primary fulltext Results and Fig2C; different from KRN4 ear-row endpoint')
add('TBN','ZmPAT7','GRMZM2G010011','A1','10.3390/ijms23052586','35269730','tassel branch number','maize CRISPR knockout','knockout increases TBN',locator='primary PubMed abstract and Fig6 mutant caption; exact v3 explicitly supplied')
add('TBN','KRN5b','KRN5b','A1','10.1111/pbi.14463','39302972','tassel branch number; KRN separate','maize CRISPR knockout','knockout decreases TBN',locator='primary PubMed Fig2e and abstract; quantitative TBN separately measured',note='KRN primary title does not automatically establish TBN; Fig2e does')
add('TBN','TSH1','tsh1','A2','10.1038/s41477-025-02007-8','40506505','qualitative mature tassel branching and bract outgrowth','two CRISPR promoter alleles; tsh1-ref comparison','branching reduced',locator='primary Extended Data Fig9c-e',note='qualitative branching and regulatory-region intervention; no numerical TBN effect recovered',exact=False)
add('TBN','BIF2','bif2','B1','10.1111/j.1365-313x.2009.03802.x','19154226','tassel architecture/branch zone; mutant TBN background','association in 277 inbreds plus IBM linkage','Mo17 allele reduces branch zone',locator='primary/local abstract',note='natural allelic association; do not reuse previously described knockout as a new experiment',exact=False)
# Explicitly keep important source mismatches and non-protein targets outside the qualified pool.
add('kernel','DEK36','Zm00001d013136','待核实','10.1104/pp.17.00708','28811335','claimed kernel development','candidate source paper does not establish this gene intervention',locator='historical raw_cited_reference and actual primary abstract',note='paper discusses QTL and ZmINCW1 heterologous Arabidopsis rescue; author label retained, citation not causal verification')
add('TBN','zma-miR156h/Tp2','zma-miR156h','A1','10.3389/fpls.2023.1183697','37332723','tassel branch number','maize miRNA overexpression; genetic mapping','OE reduces TBN',locator='primary abstract',note='miRNA/non-protein locus; not silently assigned to adjacent protein gene d025786; outside44303 protein-gene universe')
for t in ['kernel','TBN']:cw(O/(t+'_gene_evidence_expansion.csv'),[r for r in evidence if r['trait']==t])
# External results fallback after one failed direct API subtask. No repeated API requests.
ep=O/'external_literature_search_results.csv'
if ep.exists() and ep.stat().st_size==0:shutil.copyfile(ep,O/'audit/failed_API_empty_export_attempt1.csv');ep.unlink()
external_specs=[('kernel','10.1016/j.jia.2026.11.018','NA','ZmMORF3 orchestrates mitochondrial RNA editing and kernel development through ZmMORF1/8-PPR module in maize','https://www.sciencedirect.com/science/article/pii/S2095311926004478','2026','official indexed abstract; direct page403; no fulltext payload'),('kernel','10.1016/j.cj.2024.12.002','NA','ZmADT2 regulates maize kernel development via the auxin signaling pathway','https://doi.org/10.1016/j.cj.2024.12.002','2025','official Crop Journal public abstract; metadata incomplete'),('TBN','10.3724/SP.J.1006.2026.63022','NA','干旱胁迫下玉米雄穗结构性状的GWAS及全基因组选择','https://zwxb.chinacrops.org/EN/10.3724/SP.J.1006.2026.63022','2026','official indexed metadata; page502; no candidate genes inferred from abstract')]
for r in evidence:
 if r['doi'] not in {x[1] for x in external_specs}:external_specs.append((r['trait'],r['doi'],r['pmid'],r['title'],r['source_URL'],bydoi.get(r['doi'],{}).get('year','NA'),'local primary matched; official external source/DOI crosscheck scope in evidence locator'))
external=[];dup=[]
for t,d,pm,ti,u,yr,scope in external_specs:
 loc=bydoi.get(nd(d)) or bypmid.get(pm) or bytitle.get(nt(ti));external.append(dict(trait=t,doi=d,pmid=pm,pmcid='NA_UNLESS_IN_SOURCE',title=ti,year=yr,authors='NA_NOT_EXTRACTED_IN_FALLBACK',source_URL=u,read_scope=scope,in_existing_library=bool(loc),existing_key=loc['publication_key'] if loc else 'NA',metadata_completeness='PARTIAL_FALLBACK; authors/PMCID/complete legal text may be missing',formal_library_modified=False))
 dup.append(dict(trait=t,doi=d,pmid=pm,title=ti,existing_key=loc['publication_key'] if loc else 'NA',duplicate=bool(loc),basis='DOI_OR_PMID_OR_NORMALIZED_TITLE' if loc else 'NO_MATCH'))
cw(ep,external);cw(O/'literature_duplicate_audit.csv',dup);cw(O/'literature_increment_candidates.csv',[dict(r,increment_status='METADATA_CANDIDATE_ONLY; primary payload not silently fabricated') for r in external if not r['in_existing_library']],fields=list(external[0])+['increment_status'])
js(O/'audit/external_failure_and_fallback.json',dict(status='PARTIALLY_COMPLETED',failed_script='stage1_external_literature.py',program_error='IndexError: list index out of range when writing no rows',direct_API_result='no usable response records from eight queries; exact per-query exception details were not persisted by first script',failure_policy='direct API not repeated; previous Data11 TLS failure not retried',recovery='minimal empty-export repair plus official PubMed/journal browse receipts; metadata completeness explicit',not_claiming_fulltext_download=True))
js(O/'literature_increment/metadata_increment.json',[r for r in external if not r['in_existing_library']])
# Seed-level registry: distinguish unlabeled U from unresolved evidence and known author labels.
entities={t:{} for t in ['kernel','TBN']}
def ent(t,g,raw='',symbol=''):
 key=g if g else 'UNRESOLVED:'+raw
 if key not in entities[t]:entities[t][key]=dict(gene_id_v5=g or 'NA',original_ids=set(),symbols=set(),tiers=set(),refs=set(),endpoints=set(),scopes=set(),historical_positive=False,weak_control=False,gwass=collections.defaultdict(set),gwasrows=0,curated=[],pending_mentions=0)
 e=entities[t][key]
 if raw:e['original_ids'].add(raw)
 if symbol and symbol!='NA':e['symbols'].add(symbol)
 return e
for t in entities:
 for g in sorted(canon):ent(t,g)
for r in old:
 g=r['gene_id_v5'] if r['strict_v5_mapping']=='YES' else None;e=ent(r['trait'],g,r['original_gene_id'],r['gene_symbol']);e['historical_positive']=True;e['refs'].add(r['author_positive_label_source_DOI'])
for line in (M/'tassel_branch_number_INM_v1/inputs/tbn-traingene-57pos+63neg.txt').read_text(encoding='utf-8-sig').splitlines():
 label,raw=line.split();g,_=identity(raw)
 if label=='0':ent('TBN',g,raw)['weak_control']=True
for r in evidence:
 g=r['gene_id_v5'] if r['gene_id_v5']!='NA' else None;e=ent(r['trait'],g,r['original_gene_id'],r['gene_symbol']);e['tiers'].add(r['evidence_tier']);e['refs'].add(r['doi']);e['endpoints'].add(r['target_endpoint']);e['scopes'].add(r['endpoint_scope']);e['curated'].append(r)
# Source association candidates remain indirect; multi-PMID support requires the SAME endpoint.
gwas_selected=[]
for r in rd(P/'experiments/gene_trait_v1/external_gwas_audit/gwas_evidence_levels.csv'):
 endpoint=r['atlas_trait'];trait='TBN' if endpoint=='tassel branch number' else ('kernel' if re.search(r'^(100-grain weight|1000-grain weight|grain (length|width|thickness|volume)|kernel (row number per ear|number per row|weight per ear)|Total Kernel Volume|average grain weight|Kernel Depth|relative (grain weight|hundred grain weight|kernel row number per ear))$',endpoint,re.I) else None)
 if not trait:continue
 gs=set(re.findall(r'Zm00001eb\d+',r['mapped_candidate_gene_ids']));gwas_selected.append(dict(r,audit_trait=trait,candidate_genes_recognized=len(gs),endpoint_scope='TARGET' if trait=='TBN' else 'RELATED_FINAL_SIZE_WEIGHT_OR_ROWS_NOT_DEVELOPMENT_FAILURE'))
 for g in gs&canon:
  e=ent(trait,g);e['tiers'].add('B3');e['gwass'][endpoint].add(r['pmid']);e['gwasrows']+=1;e['refs'].add('PMID:'+r['pmid']);e['endpoints'].add(endpoint);e['scopes'].add('TARGET' if trait=='TBN' else 'RELATED_NOT_EQUIVALENT')
cw(O/'tables/GWAS_source_records_target_and_related.csv',gwas_selected)
for t,es in entities.items():
 for g,e in es.items():
  if any(len(p)>=2 for p in e['gwass'].values()):e['tiers'].add('B2')
  if g in gi:
   i=gi[g]
   if base['targetflags'][t][i] or (t=='TBN' and any(re.search(r'inflorescence|branch meristem|spikelet',bp['names'][x],re.I) for x in bp['terminal'][i])):e['tiers'].add('C');e['refs'].add('current GO-BP annotation; auxiliary not independent validation');e['scopes'].add('GO_DIRECT_TARGET_OR_RELATED_INDIRECT')
 # Candidate mentions are pending, not auxiliary biological evidence automatically.
 for r in rd(O/'tables'/(t+'_automatic_gene_mentions_pending.csv')):
  e=ent(t,r['gene_id_v5']);e['pending_mentions']+=1
order=['A1','A2','B1','B2','B3','C'];registries={};summary=[];overlap=[]
for t,es in entities.items():
 rr=[]
 for key,e in sorted(es.items()):
  g=e['gene_id_v5'];i=gi.get(g);d=reverse.get(g);tiers=e['tiers'];highest=next((x for x in order if x in tiers),('待核实' if e['historical_positive'] or '待核实' in tiers or e['pending_mentions'] else 'U'))
  z=dict(trait=t,gene_id_v5=g,original_gene_ids='|'.join(sorted(e['original_ids'])) or 'NA',gene_symbols='|'.join(sorted(e['symbols'])) or gby.get(g,{}).get('symbol','NA'),highest_evidence_tier=highest,all_evidence_tiers='|'.join(x for x in order+['待核实'] if x in tiers) or ('待核实' if highest=='待核实' else 'U'),historical_author_positive=e['historical_positive'],historical_weak_control=e['weak_control'],weak_control_definition='author supplied non-target-development control; not demonstrated true functional negative' if e['weak_control'] else 'NA',curated_evidence_record_count=len(e['curated']),source_identifiers='|'.join(sorted(e['refs'])) or 'NA',phenotype_endpoints='|'.join(sorted(e['endpoints'])) or 'NA',endpoint_scopes='|'.join(sorted(e['scopes'])) or 'NA',GWAS_source_rows=e['gwasrows'],GWAS_distinct_PMIDs=len(set().union(*e['gwass'].values())) if e['gwass'] else 0,repeated_same_endpoint_PMIDs_max=max((len(x) for x in e['gwass'].values()),default=0),B2_independent_population_status='NOT_CONFIRMED; repeated publications may reuse populations' if 'B2' in tiers else 'NA',automatic_literal_mentions_pending=e['pending_mentions'],strict_v5_identity_available=g in canon,strict_reciprocal_INM_mapping=d is not None,gene_id_v4_network=d or 'NA',in_44303=g in canon,in_INM_lowconf=d in nidx if d else False,network_degree=int(degree[nidx[d]]) if d in nidx else 'NA',GO_BP_available=bool(bp['present'][i]) if i is not None else 'NA',GO_BP_terminal_count=len(bp['terminal'][i]) if i is not None else 'NA',direct_target_GO=bool(base['targetflags'][t][i]) if i is not None else 'NA',Embedding_available=g in canon,InterPro_available=any(x.startswith('IPR') for x in dom.get(g,set())),Domain_available=bool(dom.get(g)),effect_size='NA_UNLESS_IN_CURATED_EVIDENCE; not inferred from confidence or score',usable_functional_positive=highest=='A1',internal_development_only=True,independent_future_test_eligible=False,annotation_and_Embedding_leakage='POTENTIAL_CURRENT_TARGET_KNOWLEDGE; absence of direct target GO is not leak-free proof',notes='No new score/weight assigned; U is unlabeled, pending is unverified evidence; neither is a true negative')
  rr.append(z)
  if e['historical_positive'] and (e['gwasrows'] or e['pending_mentions'] or e['curated']):overlap.append(dict(trait=t,gene_id_v5=g,original_ids=z['original_gene_ids'],historical_test_positive=True,also_GWAS_candidate=e['gwasrows']>0,also_curated_functional=bool(e['curated']),also_literal_library_mention=e['pending_mentions']>0,highest_tier=highest,reference_profile_reentry_risk='YES_IF_WEAK_LAYER_IS_ADDED_WITHOUT_FOLD_EXCLUSION',future_independent_validation=False))
 registries[t]=rr;cw(O/(t+'_existing_evidence_registry.csv'),rr)
 for tier in order+['待核实','U']:
  highest=[x for x in rr if x['highest_evidence_tier']==tier];support=[x for x in rr if tier in x['all_evidence_tiers'].split('|')]
  summary.append(dict(trait=t,evidence_tier=tier,unique_entities_highest_tier=len(highest),unique_entities_any_support=len(support),strict_v5_highest_tier=sum(x['strict_v5_identity_available'] for x in highest),strict_INM_common_highest_tier=sum(x['strict_reciprocal_INM_mapping'] for x in highest),original_historical_positive_in_tier=sum(x['historical_author_positive'] for x in highest),count_unit='unique gene entity; unresolved source symbol/legacy ID retained separately',caveat='B2 repeated source support is not proven independent populations; C GO auxiliary is not causal; A2 not A1'))
cw(O/'evidence_tier_summary.csv',summary);cw(O/'historical_positive_overlap_audit.csv',overlap)
stats={}
for t,rr in registries.items():
 ev=[r for r in evidence if r['trait']==t];a1=[r for r in rr if r['highest_evidence_tier']=='A1'];newa1=[r for r in a1 if not r['historical_author_positive']];extr=[r for r in external if r['trait']==t and not r['in_existing_library']]
 stats[t]=dict(registry_rows=len(rr),historical_author_positive_records=sum(r['trait']==t for r in old),historical_strict_v5=sum(r['trait']==t and r['strict_v5_mapping']=='YES' for r in old),curated_gene_evidence_records=len(ev),curated_distinct_gene_entities=len({r['gene_id_v5'] if r['gene_id_v5']!='NA' else r['original_gene_id'] for r in ev}),A1_total_unique_entities=len(a1),A1_strict_v5=sum(r['strict_v5_identity_available'] for r in a1),A1_strict_INM_common=sum(r['strict_reciprocal_INM_mapping'] for r in a1),A1_new_vs_old_label_unique_entities=len(newa1),A1_new_strict_v5=sum(r['strict_v5_identity_available'] for r in newa1),A1_new_strict_INM_common=sum(r['strict_reciprocal_INM_mapping'] for r in newa1),A1_nonprotein_or_unresolved=sum(not r['strict_v5_identity_available'] for r in a1),GWAS_candidates_any=len([r for r in rr if r['GWAS_source_rows']]),B2_same_endpoint_repeat_candidates=sum('B2' in r['all_evidence_tiers'].split('|') for r in rr),weak_control_entities=sum(r['historical_weak_control'] for r in rr),external_missing_publications=len(extr),historical_test_overlap_GWAS=sum(r['trait']==t and r['also_GWAS_candidate'] for r in overlap),expansion_mapping_success_records=sum(r['gene_id_v5']!='NA' for r in ev),expansion_strict_INM_mapping_records=sum(r['in_INM_common'] for r in ev))
js(O/'audit/evidence_expansion_summary.json',stats)
js(O/'audit/source_adjudication_limitations.json',dict(fulltext_API='blocked and stopped, fallback metadata incomplete; no repeated requests',previous_TBN_Data11_not_retried=True,source_mismatch_DEK36='not upgraded; old citation points to QTL/heterologous rescue study',symbol_conflicts=['ZmABI19 two adjacent v5 models','ZmGRAS11 two official alias candidates'],no_forced_mapping=True,no_automatic_mention_promotion=True,new_independent_validation_claim=False,curation_not_exhaustive=True))
print(json.dumps(stats,ensure_ascii=False,indent=2),flush=True)
