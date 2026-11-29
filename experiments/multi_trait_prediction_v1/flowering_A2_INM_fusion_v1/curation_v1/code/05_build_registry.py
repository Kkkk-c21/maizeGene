import csv,json,pickle,hashlib,collections
from pathlib import Path
P=Path(r'D:\cyq\maizeGene');O=P/'experiments/multi_trait_prediction_v1/flowering_A2_INM_fusion_v1';C=O/'curation_v1'
def read(p): return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def write(p,rs):
    if p.exists():raise FileExistsError(p)
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
def jput(p,x):
    if p.exists():raise FileExistsError(p)
    p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
D=json.loads((C/'audit/manual_A_adjudications.json').read_text(encoding='utf-8'))+json.loads((C/'audit/manual_B_pending_adjudications.json').read_text(encoding='utf-8'))
# Individual-locus attribution rule, fixed without any model or ranking access.
for r in D:
    if r['original_gene_id']=='Zm00001d034038':
        r['evidence_tier']='待核实';r['maize_target_phenotype_supported']='JOINT_INTERVENTION_ONLY';r['admission_reason']='PHYC1/PHYC2联合敲除支持该基因对的作用，但PHYC1单独因果贡献不可识别；单基因OE无花期差异；待核实个体位点，不能纳入高可信单基因标签'
jput(C/'audit/final_adjudication_notes.json',{'PHYC1':'双敲不能归因每一个位点，最终降为待核实；保持实验事实。PHYB1在phyB2固定背景下的对照只改变PHYB1，因子贡献可识别，但仍不进入单独WT背景主要队列。','ZFL1_original_citation_DOI':'草稿打字错误已于交付前按本地原始记录校正为10.1242/dev.00457；最终表使用确切本地元数据。','no_model_results_used_for_admission':True})
d={r['original_gene_id']:r for r in D};a=[r for r in read(O/'stage1_label_registry.csv') if r['cohort']=='AUTHOR_POS34']; assert len(d)==len(a)==34
local=read(C/'references/author_cited_primary_metadata_local.csv'); orig={}
for r in local:
    g=r['original_gene_id']
    if g not in orig or (r['pmid']!='NA' and orig[g]['pmid']=='NA'):orig[g]=r
extra_original={
'Zm00001d003477':{'pmid':'NA','doi':'NA','year':'1998','title':'Flowering time: From photoperiodism to florigen.','url':'https://www.esalq.usp.br/lepse/imgs/conteudo_thumb/mini/Flowering-time-From-photoperiodism-to-florigen-1.pdf'},
'Zm00001d016915':{'pmid':'11951029','doi':'10.1126/science.296.5566.285','year':'2002','title':'Arabidopsis, the Rosetta Stone of Flowering Time?'},
'Zm00001d017241':{'pmid':'NA','doi':'10.1111/j.1469-8137.2008.02681.x','year':'2009','title':'Plant responses to photoperiod.'},
'Zm00001d031662':{'pmid':'19504268','doi':'10.1007/s00425-009-0958-7','year':'2009','title':'Over-expression of CONSTANS-LIKE 5 can induce flowering in short-day grown Arabidopsis.'},
'Zm00001d013465':{'pmid':'NA','doi':'NA','year':'1990','title':'Location and description of dominant dwarf mutants. MNL64 p51','url':'NA'},
'Zm00001d047761':{'pmid':'NA','doi':'10.1101/2021.04.07.438828','year':'2021','title':'Portrait of a genus: the genetic diversity of Zea.'}}
orig.update(extra_original)
G=P/'experiments/multi_trait_prediction_v1/GO_functional_ranking_full_v1/cache';base=pickle.load((G/'base.pkl').open('rb'));bp=pickle.load((G/'BP_metadata.pkl').open('rb'));gi={g:i for i,g in enumerate(base['genes'])}
assertions=read(C/'audit/author34_asserted_GO_audit.csv');ae=collections.defaultdict(list)
for r in assertions:ae[r['gene_id_v5']].append(r)
ti={t:i for i,t in enumerate(bp['terms'])};rr={ti[t] for t in ['GO:0010228','GO:0048510','GO:0048573']};br={ti['GO:0009908']}
years={'10.1111/pbi.14148':'2023','10.1007/BF00201811':'1994','10.1105/tpc.109.068221':'2009','10.1111/j.1365-313X.2006.02962.x':'2007','10.1073/pnas.1718058115':'2018','10.1105/tpc.110.081406':'2011','10.1104/pp.16.00285':'2016','10.1104/pp.110.154211':'2010','10.1111/pbi.13429':'2020','10.1534/genetics.105.048595':'2006','10.1111/pce.12067':'2013','10.1104/pp.006411':'2002','10.1093/pcp/pcq153':'2010','10.1038/s41588-022-01184-y':'2022'}
controls=read(O/'stage1/author_Table11_verified.csv');auth={r['ID']:r for r in controls if r['Type'].lower()=='positive'}
sourcefiles=[str(C/'references/author_cited_primary_metadata_local.csv'),str(C/'references/previous_review_primary_metadata_local.csv'),str(C/'references/additional_primary_metadata_local.csv')]
out=[]
for old in a:
    g=old['original_gene_id'];v=old['current_strict_gene_id_v5'];r=dict(d[g]);o=orig.get(g,{});terms=bp['terminal'][gi[v]];target=[i for i in terms if ({i}|bp['ancestors'][i])&rr];broad=[i for i in terms if ({i}|bp['ancestors'][i])&br]
    if r['primary_doi']=='NA':r['primary_doi']=o.get('doi','NA')
    if r['primary_pmid']=='NA' and r['primary_doi'].lower()==o.get('doi','').lower():r['primary_pmid']=o.get('pmid','NA')
    url=('https://doi.org/'+r['primary_doi']) if r['primary_doi']!='NA' else o.get('url','NA')
    codes=r['endpoint_codes'].split(';');isA=r['evidence_tier']=='A';main=r['main_calendar_anthesis_cohort']=='YES';core=main and 'DTA' in codes
    r.update({'gene_id_v5':v,'author_symbol':auth[g]['Gene symbol'],'author_label':'Positive','author_Table11_reference':auth[g]['reference'],'original_citation_pmid':o.get('pmid','NA'),'original_citation_doi':o.get('doi','NA'),'original_citation_year':o.get('year','NA'),'original_citation_title':o.get('title','NA'),'original_citation_url':('https://doi.org/'+o['doi'] if o.get('doi','NA')!='NA' else o.get('url','NA')),'selected_evidence_year':years.get(r['primary_doi'],o.get('year','NA')),'selected_evidence_url':url,'source_file_local':'|'.join(sourcefiles),'earliest_discovery_verified':'NO_EXHAUSTIVE_PRIORITY_SEARCH','gene_identity_basis':'INM_Table11_explicit_v4_symbol_crosswalk; stage1strict_v5; modernpaper explicitv4 for PHYC1/PRR7; no sequence realignment','database_source':'local MaizeGDB GO export and prior official ID audits','database_gene_record_url':'https://maizegdb.org/gene_center/gene/'+v,'database_record_live_checked':str(g=='Zm00001d047761'),'strict_mapping_status':old['mapping_status'],'strict_mapping_source':old['mapping_source'],'in_44303':old['in_44303_current_v5'],'in_lowconf_original_id':old['in_complete_INM_lowconf_by_original_or_verified_reverse'],'network_node_v4':old['INM_original_node_id'],'has_BP':str(bool(terms)),'asserted_GO_ids':'|'.join(sorted({x['go_id_asserted'] for x in ae[v]})) or 'NA','explicit_timing_transition_GO_ids':'|'.join(bp['terms'][i] for i in target) or 'NA','explicit_timing_transition_GO_names':'|'.join(bp['names'][i] for i in target) or 'NA','broad_flower_process_GO_ids':'|'.join(bp['terms'][i] for i in broad) or 'NA','broad_flower_process_GO_names':'|'.join(bp['names'][i] for i in broad) or 'NA','GO_leakage_flag':'DIRECT_TIMING_TRANSITION_ANSWER_RISK' if target else 'BROAD_FLOWER_PROCESS_POTENTIAL_RISK' if broad else 'NO_TARGET_GO_DETECTED_NOT_LEAKAGE_FREE','GO_evidence_codes_qualifiers':'NA_NOT_RECORDED_IN_LOCAL_EXPORT','GO_annotation_release':'Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_full_downloads_20260719','GO_ontology_release':'2026-07-26; existing BP cache reused; no index rebuilt','narrow_DTA_core_admitted':str(core),'male_event_extended_calendar_admitted':str(main),'male_event_thermal_extension_admitted':str(isA and (main or 'ANTHESIS_GDU' in codes)),'internal_role':('PRIMARY_DTA_CORE_SMALL_SAMPLE' if core else 'AUXILIARY_DTP_EXTENSION' if main else 'AUXILIARY_CONDITIONAL_CONTEXT' if isA and r['genetic_context']!='SINGLE_LOCUS' else 'AUXILIARY_OTHER_FT_ENDPOINT' if isA else 'MANUAL_REVIEW_REQUIRED' if r['evidence_tier']=='待核实' else 'AUXILIARY_NOT_FT_FUNCTIONAL_POSITIVE'),'historical31_external_validation':'NO_REUSED_AUTHOR_SUBSET','broad10_additional_count':'NO_DEDUPLICATE','not_a_verified_negative':'True','embedding_target_knowledge':'POTENTIAL_NOT_REENCODED_OR_CLEARED'})
    out.append(r)
# Dedicated experimental flags are appended by07_register_experiment_flags.py; no model is run.
write(O/'flowering_curated_positive_registry.csv',out)
# Endpoint groups are non-exclusive; count unique genes, author34 only, and never count tested-null as a positive.
groups=[('AUTHOR34_ALL',lambda r:True,'34条作者原始Positive；不是34条合格功能阳性'),('A_ALL',lambda r:r['evidence_tier']=='A','玉米干预+花期/花转变证据；含单列条件背景'),('A_SINGLE_LOCUS_OR_FACTORIAL_EFFECT',lambda r:r['evidence_tier']=='A' and r['genetic_context']=='SINGLE_LOCUS','单一位点实验或可归因的因子设计'),('B',lambda r:r['evidence_tier']=='B','辅助证据，不能作为FT高可信阳性'),('PENDING',lambda r:r['evidence_tier']=='待核实','基因归因或来源未清'),('A_DTA_CALENDAR',lambda r:r['evidence_tier']=='A' and 'DTA' in r['endpoint_codes'].split(';'),'含PHYB1条件背景；日历DTA'),('PRIMARY_DTA_CORE',lambda r:r['narrow_DTA_core_admitted']=='True','单基因日历DTA；各论文散粉阈值和起算点保留，不假设统一DTA50'),('MALE_EVENT_CALENDAR_EXTENSION',lambda r:r['male_event_extended_calendar_admitted']=='True','DTA核心+DTP；相同雄性事件但具体阈值未完全一致'),('MALE_EVENT_THERMAL_EXTENSION',lambda r:r['male_event_thermal_extension_admitted']=='True','再加ZCN2 GDU到首次散粉，不能数值换算成天数'),('A_DTP',lambda r:r['evidence_tier']=='A' and 'DTP' in r['endpoint_codes'].split(';'),'日数到散粉，非抽雄'),('A_DTS_CALENDAR',lambda r:r['evidence_tier']=='A' and 'DTS' in r['endpoint_codes'].split(';'),'日数到吐丝；各环境显著性不同'),('A_THERMAL',lambda r:r['evidence_tier']=='A' and 'ANTHESIS_GDU' in r['endpoint_codes'].split(';'),'热时到散粉/吐丝'),('A_TASSEL_EMERGENCE',lambda r:r['evidence_tier']=='A' and 'TASSEL_EMERGENCE' in r['endpoint_codes'].split(';'),'VT/DTT与DTA分开'),('A_LEAF_PROXY_ONLY',lambda r:r['evidence_tier']=='A' and 'FLORAL_TRANSITION_PROXY' in r['endpoint_codes'].split(';'),'花转变叶数代理，不加入DTA核心'),('A_TIME_UNSPECIFIED',lambda r:r['evidence_tier']=='A' and r['endpoint_codes']=='FLOWERING_TIME_UNSPECIFIED','玉米早/迟花存在；事件定义未取全'),('A_ASI_EFFECT',lambda r:r['evidence_tier']=='A' and 'ASI' in r['endpoint_codes'].split(';'),'本轮没有核实到34条作者正例的直接ASI效应，不能凭DTA/DTS相减推造'),('JOINT_PHYC1_PHYC2',lambda r:r['curated_symbol']=='PHYC1','联合敲除DTA，PHYC1个体因果归因待核实'),('A_TARGET_GO_STRICT',lambda r:r['evidence_tier']=='A' and r['explicit_timing_transition_GO_ids']!='NA','显式时间/转变/花期光周期GO及其有效后代'),('A_ANY_FLOWER_GO',lambda r:r['evidence_tier']=='A' and (r['explicit_timing_transition_GO_ids']!='NA' or r['broad_flower_process_GO_ids']!='NA'),'宽口径含花过程，不能都称DTA直接答案')]
s=[]
for name,fn,definition in groups:
    q=[r for r in out if fn(r)]
    s.append(dict(subgroup=name,definition=definition,unique_author_gene_count=len(q),strict_v5_count=sum(r['gene_id_v5']!='NA' for r in q),in_lowconf_count=sum(r['in_lowconf_original_id']=='True' for r in q),with_BP_count=sum(r['has_BP']=='True' for r in q),symbols='|'.join(r['curated_symbol'] for r in q) or 'NA',original_gene_ids='|'.join(r['original_gene_id'] for r in q) or 'NA',counting='unique original genes; nonexclusive groups; no31or10 cohort added'))
write(O/'flowering_phenotype_subgroup_summary.csv',s)
stats={x['subgroup']:x['unique_author_gene_count'] for x in s};jput(C/'audit/curation_counts.json',stats)
# No extra ZmCCT10 is added to34; retain explicit out-of-network identity evidence separately.
write(C/'audit/extra_ZmCCT10_exclusion.csv',[dict(symbol='ZmCCT10',gene_id_v5='Zm00001eb418700',reverse_v4='Zm00001d024909',in_lowconf='False',author34_member='False',broad10_member='True',disposition='AUXILIARY_ONLY_OUT_OF_COMMON_NETWORK_UNIVERSE',source='stage1_label_registry BROAD_FUNCTION10; official reverse identity audit',doi='10.1073/pnas.1310949110',pmid='24089449')])
print(json.dumps(stats,ensure_ascii=False,indent=2))
