from io_utils import *
tri=M/'project_review_20261126/trait_model_comparison.csv';func=M/'prediction_failure_audit_v1/tables/missed_vs_recovered_network_support.csv';height=M/'plant_height_data_preparation_v1/plant_height_label_inventory.csv'
base=read(tri);funcrows=read(func);hr=read(height)
protected={tri,func,height,P/'experiments/gene_trait_v1/height_ranker_v0_1/height_trait_evidence.csv',M/'research_quality_review_20261126/finalize_retry_once.log',M/'prediction_failure_audit_v1/tables/heldout_rank_and_support_diagnostics.csv',M/'prediction_failure_audit_v1/positive_gene_diagnostics.csv',M/'fusion_validation_feasibility_v2/tables/unresolved_known_labels_exact_reasons.csv',K/'candidate_ranking_20261125_v1/validation/splits_100.json',M/'tassel_branch_number_INM_v1/validation/splits_100.json',M/'tassel_branch_number_INM_v1/validation/per_repeat_metrics.csv',M/'tassel_branch_number_INM_v1/validation/test_positive_ranks.csv',R/'rag_gene_ranking_v2/results/A0_A1_all44303.csv',M/'tassel_branch_number_RAG_v1/results/TBN_RAG_A0_A1_all44303.csv',M/'kernel_rag_inm_fusion_v1/results/fusion_main_A50_N50_k60_zero_tied_all25229.csv',M/'tassel_branch_number_RAG_INM_fusion_v1/results/TBN_RAG_INM_fusion_all_common.csv',P/'embeddings/maize-gene-emb-768-full/maize_gene_emb.npy',K/'final_MaizeMine_mapping_20261125_v1/inputs/genes_to_alias_ids.csv',P/'data/maizegdb/supplementary/xref/B73v4_to_B73v5_official.tsv',R/'corrected_identity_v1/audit/legacy_identity_lookup_used.csv'}
protected.update(Path(r['source_result']) for r in base)
extra=[P/'experiments/gene_trait_v1/external_gwas_audit/gwas_evidence_levels.csv',P/'experiments/gene_trait_v1/feature_enrichment_v0_6/data/gwas/target_trait_association_evidence.csv']
protected.update(extra);assert not any('sealed_test' in p.parts for p in protected)
js(O/'audit/input_hashes_before.json',{str(p):sha(p) for p in sorted(protected)})
rows=[]
def add(trait,model,metric,value,status,source,key,unit='fraction',note='',n='NA'):
 assert status in ['EVALUATED','NA','BLOCKED','FAILED']
 if status=='EVALUATED':assert math.isfinite(float(value))
 else:value='NA'
 rows.append({'record_id':'C%04d'%(len(rows)+1),'trait':trait,'model':model,'metric':metric,'value':str(value),'evaluation_status':status,'unit':unit,'test_positive_per_repeat':str(n),'source_file':str(source),'source_key':key,'interpretation':note})
metrics=[c for c in base[0] if c.startswith(('Recall@','AP_','labeled_ROC_AUC_'))]
for i,r in enumerate(base):
 n='11' if r['trait_id']=='tassel_branch_number' and r['algorithm'] in ['SD_author','LR_L2','random','degree'] else '17' if r['trait_id']=='kernel_development' and not r['algorithm'].startswith('RAG') else 'NA'
 for c in metrics:
  val=r[c].strip();blocked=r['algorithm'].startswith('RAG')
  status='EVALUATED' if val else 'BLOCKED' if blocked else 'NA'
  add(r['trait_id'],r['algorithm'],c,val,status,tri,f'row={i+1};field={c}',note=r['validation_status']+'; '+r['main_limitations'],n=n)
for i,r in enumerate(funcrows):
 unassessed=r['method'] in ['RA_twohop','SD_author','LR_L2'];out=dict(r);out['positive_function_score_appearances']='NA' if unassessed else r['positive_function_score_appearances'];out['function_metric_status']='NA' if unassessed else 'EVALUATED';out['function_metric_note']='not assessed, old0wasmissingnessbug' if unassessed else 'actual storedfunctional score count'
 funcrows[i]=out
 add(r['trait'],r['method'],'positive_function_score_appearances_Top50_hit='+r['Top50_hit'],out['positive_function_score_appearances'],out['function_metric_status'],func,f'trait={r["trait"]};method={r["method"]};Top50_hit={r["Top50_hit"]}',unit='count',note=out['function_metric_note'])
write(O/'tables/01_function_metrics_corrected.csv',funcrows)
qtl_raw=[r.get('reported_QTL_interval','') for r in hr];nonempty=sum(bool(x.strip()) for x in qtl_raw);placeholders=sum(x.strip() in ['-','NA','N/A','null','None'] for x in qtl_raw if x.strip());assert nonempty==112 and placeholders==112
fixed=[]
for r in hr:
 out=dict(r);raw=out.pop('reported_QTL_interval','');out['reported_QTL_raw_field']=raw;out['QTL_interval_start']='NA';out['QTL_interval_end']='NA';out['QTL_interval_status']='NA';out['QTL_field_is_placeholder']=str(raw.strip() in ['-','NA','N/A','null','None']);fixed.append(out)
write(O/'tables/01_plant_height_evidence_corrected.csv',fixed)
# Targeted checkofotheralreadyinventoried coordinate resources; SNP position/gene-bodycoordinates never upgradedtoQTL.
qchecks=[]
for p in extra:
 with p.open(encoding='utf-8-sig',newline='') as h:
  reader=csv.DictReader(h);cols=reader.fieldnames;ph=0;rawq=0;ld=0;valid_ld=0;examples=[]
  for z in reader:
   if not (z.get('trait_accession',z.get('trait_id',''))=='PPTO:0000126' or z.get('atlas_trait','').strip().lower()=='plant height'):continue
   ph+=1;q=z.get('reported_qtl_original',z.get('reported_qtl','')).strip()
   if q not in ['','-','NA','N/A']:rawq+=1;examples.append(q)
   if z.get('ld_start','').strip() not in ['','-','NA'] and z.get('ld_end','').strip() not in ['','-','NA']:
    ld+=1
    try:
     a=float(z['ld_start']);b=float(z['ld_end']);valid_ld+=int(a>=0 and b>=a)
    except ValueError:pass
  qchecks.append({'source':str(p),'plant_height_rows':ph,'nonplaceholder_reported_QTL_field':rawq,'both_LD_endpoints_present':ld,'numeric_valid_LD_intervals':valid_ld,'verified_QTL_intervals':0,'reason':'singleGWASpositions andgene-modelcoordinatesnotQTL; noverifiedQTLconfidenceinterval source','raw_examples':'|'.join(examples[:5])})
assert all(r['numeric_valid_LD_intervals']==0 and r['nonplaceholder_reported_QTL_field']==0 for r in qchecks)
write(O/'tables/01_other_coordinate_resource_audit.csv',qchecks)
for metric,val in [('raw_QTL_nonempty_fields',nonempty),('QTL_placeholder_records',placeholders),('verified_QTL_intervals',0),('legacy_GWAS_weak_training_seeds',29)]:add('plant_height','data_inventory',metric,val,'EVALUATED',height,metric,unit='count',note='29GWASweakseeds areNOT29causallyvalidatedgenes')
add('all','historical_failed_finalizer','successful_final_check',None,'FAILED',M/'research_quality_review_20261126/finalize_retry_once.log','failureatline14',unit='not_numeric',note='historicalfailedrun remainsFAILED; thisrun usesnewindependentpipeline')
write(O/'01_cleaned_summary.csv',rows)
js(O/'audit/01_schema.json',{'value':'finite numeric text onlywhenEVALUATED; literalNA otherwise','evaluation_status':['EVALUATED','NA','BLOCKED','FAILED'],'zero':'onlyactualevaluatedzero','counts':'nonnegativeintegers','method_scope':'strictfusionmetricsBLOCKED, uncomputedmetricsNA; historicalprogramfailureFAILED; numericalresultsretainedwiththeiroriginalscope','source_summary_rows':len(base),'clean_summary_rows':len(rows),'old_failed_script_executed':False})
put(O/'01_fix_report.md','# 阶段一新管线修复\n\n本轮使用标准库CSV/显式状态，未运行旧失败清理脚本。RA/TBN未评估功能计数改为NA，真实计算0保留；融合严格评价标BLOCKED，旧失败检查记录FAILED。原始输入与排名只读。\n\n株高：原非空112，占位112，确认QTL区间0。原字段改为raw保留，端点为NA。其他既有GWAS/坐标资源仅有位点/基因坐标，没有核实的株高QTL区间。保留29弱GWAS种子，不升级因果。\n\n独立校验以01_quality_validation.json为准，只有PASS才可标RESOLVED。\n')
print('STAGE1_GENERATED',len(rows),flush=True)
