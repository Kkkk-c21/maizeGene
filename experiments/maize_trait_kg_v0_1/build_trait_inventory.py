from pathlib import Path
import pandas as pd,re,sys
sys.stdout.reconfigure(encoding="utf-8")
R=Path(r"D:\cyq\maizeGene"); E=R/"experiments/multi_trait_prediction_v1"; O=R/"experiments/maize_trait_kg_v0_1"; O.mkdir(parents=True,exist_ok=True)
IP=O/"trait_inventory.csv"; MP=O/"trait_source_manifest.csv"

def rd(p): return pd.read_csv(p,encoding="utf-8-sig",low_memory=False)
def count(p):
 p=Path(p)
 if not p.exists(): return pd.NA
 try:
  if p.suffix.lower()==".csv": return len(rd(p))
  if p.suffix.lower() in (".xls",".xlsx"):
   x=pd.ExcelFile(p); return sum(len(pd.read_excel(p,sheet_name=s)) for s in x.sheet_names)
 except: return pd.NA
 return pd.NA
M=rd(E/"trait_evidence/trait_evidence_matrix.csv"); G=rd(E/"trait_evidence/local_gwas_trait_coverage.csv")
K=rd(E/"kernel_TBN_evidence_weighted_optimization_v1/weak_seed_execution_20261127_v2/results/kernel_complete_gene_evidence_registry.csv")
T=rd(E/"kernel_TBN_evidence_weighted_optimization_v1/weak_seed_execution_20261127_v2/results/TBN_complete_gene_evidence_registry.csv")
def ac(d):
 p=d.historical_author_positive.fillna(False).astype(bool); u=d.usable_functional_positive.fillna(False).astype(bool)
 return int(p.sum()),int(d.loc[p,"gene_id_v5"].nunique()),int(d.loc[p&u,"gene_id_v5"].nunique())
kp,km,kfun=ac(K); tp,tm,tfun=ac(T)
kpred=E/"kernel_development_INM_v1/final_MaizeMine_mapping_20261125_v1/tables/MaizeGene_kernel_candidates_v5_final.csv"; tpred=E/"tassel_branch_number_INM_v1/results/TBN_candidates_strict_v5.csv"
F=E/"flowering_reproduction/full_prediction_20261123"; ftest=F/"inputs/test.xls"; ftrain=F/"inputs/train.xlsx"; flab=F/"inputs/traingene-34pos+34neg.txt"; fpub=E/"flowering_reproduction/figure_reproduction_v1/inputs/supplementary_table_12.csv"
accmap={"干旱":["PPTO:0000127","PPTO:0000344"],"盐胁迫":[],"高温":[],"低温":[],"开花期":["PPTO:0000155","PPTO:0000104","PPTO:0000108","PPTO:0000343"],"株高":["PPTO:0000126"],"根系发育":[],"穗长":["PPTO:0000112"],"穗粒数":["PPTO:0000352","PPTO:0000119"],"百粒重":["PPTO:0000117","PPTO:0000305"],"产量":["PPTO:0000115","PPTO:0000355"],"大斑病":["PPTO:0000389"],"普通锈病":["PPTO:0000106","PPTO:0001193"],"南方锈病":[],"玉米螟抗性":["PPTO:0000359","PPTO:0000721"],"淀粉含量":["PPTO:0000130","PPTO:0000732"],"籽粒蛋白质含量":["PPTO:0000257","PPTO:0000728"],"籽粒油分":["PPTO:0000353"]}
rows=[]
for _,x in M.iterrows():
 zh=str(x["性状名称"]); aa=accmap[zh]; z=G[G.trait_accession.isin(aa)]; mt=str(x["B73_v5_ID映射情况"]); mm=re.search(r"(\d+)\s*/\s*(\d+)",mt)
 rows.append(dict(trait_id="curated:"+zh,trait_name_zh=zh,trait_name_en="",phenotype_definition=x["性状定义"],functional_validation_gene_count_reported=x["P1直接功能验证基因数量"],functional_validation_count_basis=x["P1计数口径"],P1_gene_symbols=x["P1基因符号"],GWAS_QTL_association_evidence_count_reported=x["P2遗传关联证据数量"],GWAS_QTL_count_unit=x["P2计数单位"],local_GWAS_reported_candidate_gene_sum_not_deduplicated=int(pd.to_numeric(z.distinct_reported_candidate_b73_v5_genes,errors="coerce").fillna(0).sum()) if len(z) else pd.NA,local_GWAS_record_count=int(pd.to_numeric(z.records,errors="coerce").fillna(0).sum()) if len(z) else pd.NA,local_GWAS_accessions="|".join(aa),P3_auxiliary_evidence_count_reported=x["P3辅助证据数量"],independent_studies_reported=x["独立研究数量"],model_prediction_candidate_count=pd.NA,prediction_count_basis="未发现性状专属预测结果",genome_version_and_ID_system=mt,strict_v5_mapped_P1_count=int(mm.group(1)) if mm else pd.NA,historical_label_gene_count=pd.NA,historical_label_strict_v5_mapped_count=pd.NA,independent_train_test_labels="未发现冻结的独立训练/测试标签",traceable_source_status="来源ID/URL见trait_evidence_matrix；逐基因独立性与映射仍需核实",model_entry_status=x["初步建模可行性"],count_caveat="矩阵计数为局部核实下界；Atlas reported candidate为不同term的报告数之和，不去重且非因果基因。"))
extra=[
("kernel_development","籽粒发育","kernel development","胚、胚乳和籽粒发育；粒重、粒宽、穗行数等端点分开。",kfun,"62个作者阳性与可用直接功能标记交集；不等同全部标签为因果基因。",334,"历史弱关联候选行；包含非等价产量构成端点，不能当籽粒发育阳性。",count(kpred),"AGPv4 original; strict output B73v5",km,kp,"62作者阳性、60严格映射；45/17百轮是开发性留出，不是外部测试。","候选数以严格v5表实际行数为准；此前30,904与后续统一映射空间口径不同。"),
("tassel_branch_number","雄穗分枝数","tassel branch number (TBN)","雄穗分枝数；雄穗长度、分枝区长度和一般花序分枝分开。",tfun,"57个作者阳性与可用直接功能标记交集。",226,"遗传关联/弱候选；非已知阳性或可信阴性。",count(tpred),"AGPv4 original; strict output B73v5",tm,tp,"57阳性、53严格映射；100轮46/11内部留出；63作者对照未验证为真阴性。","候选表不是独立测试数据。"),
("ear_height","穗位高","ear height / above-ear plant height","地面至雌穗着生节位高度；与成熟株高、节间长度分开。",pd.NA,"未建立穗位高专属直接功能阳性清单。",0,"Atlas PPTO:0000319报告candidate genes=0，63条关联记录；不是无效数据。",pd.NA,"多来源版本未统一",pd.NA,pd.NA,"无冻结的独立训练/测试标签。","PH混合高度记录不能转成穗位高因果阳性。"),
("days_to_anthesis","散粉期DTA","days to anthesis (DTA)","播种至雄穗散粉日数；日历日/GDU和群体阈值分别保留。",5,"严格单基因日历DTA核心阳性。",83,"Atlas days-to-flowering报告候选基因；关联非因果。",15231,"AGPv4 original test.xls; 12,705 strict v5 mapped of raw prediction pool",5,34,"原广义34正/34对照经严格映射；仅5个DTA核心适合小样本留一，不能稳定百轮。","原34正例与同质DTA队列不同；Supplementary Table12为2,651候选。"),
("days_to_silking","吐丝期DTS","days to silking (DTS)","播种至吐丝日数；不与DTA、ASI合并。",4,"A层中4个有DTS实测记录的基因（与其他终点可重叠）。",1,"Atlas报告candidate gene=1、985条记录；须按原term核验。",pd.NA,"multi-source genome versions",pd.NA,34,"无冻结独立DTS队列；花期总标签不可直接作为DTS集。","Atlas关联数不是直接功能基因数。"),
("days_to_tassel","抽雄时间","days to tassel","抽雄/雄穗抽出时间；不同于散粉DTA。",pd.NA,"未单独核实直接功能阳性数。",49,"Atlas报告候选49，177条记录、5 study IDs。",pd.NA,"source versions mixed",pd.NA,pd.NA,"未发现冻结训练/测试标签。","不能自动并入DTA。"),
("anthesis_silking_interval","散粉—吐丝间隔ASI","anthesis-silking interval","按研究定义记录ASI；不可由DTA/DTS单独替代。",pd.NA,"无单独确认的单基因ASI直接功能阳性清单。",45,"Atlas PPTO:0000104报告候选数45、543条关联记录；relative ASI另列。",pd.NA,"source versions mixed",pd.NA,pd.NA,"无冻结ASI训练/测试基因标签。","关联不等于因果验证。")]
atlas_ids={"tassel_branch_number":"PPTO:0000448","ear_height":"PPTO:0000319","days_to_anthesis":"PPTO:0000155","days_to_silking":"PPTO:0000108","days_to_tassel":"PPTO:0000343","anthesis_silking_interval":"PPTO:0000104"}
for q in extra:
 id,zh,en,definition,p1,p1b,p2,p2b,pred,gen,mapped,lab,indep,caveat=q; a=G[G.trait_accession.eq(atlas_ids.get(id,""))]
 rows.append(dict(trait_id=id,trait_name_zh=zh,trait_name_en=en,phenotype_definition=definition,functional_validation_gene_count_reported=p1,functional_validation_count_basis=p1b,P1_gene_symbols="",GWAS_QTL_association_evidence_count_reported=p2,GWAS_QTL_count_unit=p2b,local_GWAS_reported_candidate_gene_sum_not_deduplicated=int(a.distinct_reported_candidate_b73_v5_genes.iloc[0]) if len(a) else (334 if id=="kernel_development" else pd.NA),local_GWAS_record_count=int(a.records.iloc[0]) if len(a) else pd.NA,local_GWAS_accessions=atlas_ids.get(id,""),P3_auxiliary_evidence_count_reported=pd.NA,independent_studies_reported="NA",model_prediction_candidate_count=pred,prediction_count_basis="historical candidate/prediction rows where available; not performance",genome_version_and_ID_system=gen,strict_v5_mapped_P1_count=mapped,historical_label_gene_count=lab,historical_label_strict_v5_mapped_count=mapped if id in ("kernel_development","tassel_branch_number","days_to_anthesis") else pd.NA,independent_train_test_labels=indep,traceable_source_status="Local registry/Atlas source found; specific endpoint/source needs per-record review",model_entry_status="Only exploratory use if endpoint and labels match; unknown genes are not negatives",count_caveat=caveat))
# Correctly separate mapped author-label totals from mapped P1 functional positives.
for z in rows:
    if z["trait_id"]=="kernel_development":
        z["strict_v5_mapped_P1_count"]=kfun
        z["historical_label_gene_count"]=kp
        z["historical_label_strict_v5_mapped_count"]=km
    elif z["trait_id"]=="tassel_branch_number":
        z["strict_v5_mapped_P1_count"]=tfun
        z["historical_label_gene_count"]=tp
        z["historical_label_strict_v5_mapped_count"]=tm
    elif z["trait_id"]=="days_to_anthesis":
        z["historical_label_gene_count"]=34
        z["historical_label_strict_v5_mapped_count"]=34
    elif z["trait_id"]=="days_to_silking":
        z["historical_label_gene_count"]=pd.NA
        z["historical_label_strict_v5_mapped_count"]=pd.NA
# Source manifest rows. One row per real source artifact; summary aggregates are not labels.
man=[]
def add(p,tr,origin,gen,ids,fields,basis,lim=""):
 p=Path(p); exists=p.exists(); nr=nc=pd.NA; cols=""
 if exists and p.suffix.lower()==".csv":
  try: d=rd(p); nr=len(d); nc=len(d.columns); cols="|".join(map(str,d.columns))
  except Exception as e: cols="read error: "+str(e)
 man.append(dict(related_traits=tr,file_name=p.name,absolute_path=str(p),exists=exists,file_format=p.suffix.lower().lstrip("."),rows=nr,columns=nc,observed_field_names=cols,data_source_or_origin=origin,genome_version=gen,gene_ID_system=ids,fields_used=fields,statistical_basis=basis,limitations=lim))
sources=[
("trait_evidence/trait_evidence_matrix.csv","18 scoped traits","MaizeGene local evidence synthesis","source-specific","symbols/source IDs","phenotype,P1/P2/P3,URLs","18 rows; curation lower bounds","Not exhaustive."),
("trait_evidence/evidence_records.csv","curated traits","MaizeGene evidence register","mixed","original and v5 IDs","evidence tier,gene,method,DOI,URL,mapping","79 records; records are not unique genes","Some IDs/evidence unresolved."),
("trait_evidence/local_gwas_trait_coverage.csv","321 ontology terms","local GWAS/MaizeGDB summary","mixed source assemblies","reported mapped v5 IDs","accession,records,candidates,PMIDs,studies","per-term association summary","Candidate counts are not causal labels."),
("trait_evidence/local_trait_evidence_summary.csv","73 named plus 1 missing literature category","local literature retrieval summary","mixed","varied","trait,rows,mapped genes,papers,tiers","74 groups, 7,380 evidence rows, 4,650 paper-identifier tallies","Mentions are not labels."),
("trait_evidence/p1_id_mapping.csv","P1 evidence across traits","MaizeGene mapping audit","mixed to v5","source IDs/symbols","original ID,v5,status,source","record-level mapping","Only strict reciprocal one-to-one counts."),
("resource_inventory/resource_inventory.csv","shared resources","MaizeGene resource inventory","mixed","multiple","path,format,size,assembly,ID,source,trait applicability","resource-level","Availability does not create labels."),
("kernel_TBN_evidence_weighted_optimization_v1/weak_seed_execution_20261127_v2/results/kernel_complete_gene_evidence_registry.csv","kernel development","INM/GWAS evidence registry","mixed to v5","v5+original IDs","positive,endpoint,tier,source,mapping","44,303-gene universe; 62 historical positives","Related endpoints stay separate."),
("kernel_development_INM_v1/final_MaizeMine_mapping_20261125_v1/tables/MaizeGene_kernel_candidates_v5_final.csv","kernel development","INM-lowconf rank output","AGPv4 to v5","v4/v5 IDs","score,rank,mapping","candidate output row count","Final rank table is not held-out candidate set."),
("kernel_development_INM_v1/inputs/edge-slimio-lowconf.txt","kernel/TBN","NCBI GEO GSE199932 INM lowconf","original INM IDs","network IDs","edges/weight","network only","Not highconf; weights are not calibrated probabilities."),
("kernel_TBN_evidence_weighted_optimization_v1/weak_seed_execution_20261127_v2/results/TBN_complete_gene_evidence_registry.csv","TBN","INM/GWAS evidence registry","mixed to v5","v5+original IDs","positive/control,endpoint,tier,mapping","44,303 gene universe; positive/control flags","Controls are not verified functional negatives."),
("tassel_branch_number_INM_v1/inputs/tbn-traingene-57pos+63neg.txt","TBN","INM Section4 author labels","AGPv4","AGPv4 IDs","57 pos+63 controls","source label rows","Control truth unconfirmed."),
("tassel_branch_number_INM_v1/results/TBN_candidates_strict_v5.csv","TBN","INM candidate ranking","AGPv4 to v5","v4/v5 IDs","score,rank,mapping","strict candidate rows","Predictions are not test labels."),
("flowering_reproduction/full_prediction_20261123/inputs/train.xlsx","flowering","INM Section5 author training workbook","AGPv4","workbook IDs","sheets/features","34 positive+34 controls","Broad endpoint; not homogeneous DTA."),
("flowering_reproduction/full_prediction_20261123/inputs/test.xls","flowering","INM Section5 candidate pool","AGPv4","workbook IDs","candidate IDs/features","15,231 original candidates","Original .xls preserved."),
("flowering_reproduction/full_prediction_20261123/inputs/traingene-34pos+34neg.txt","flowering","INM Section5 author labels","AGPv4","AGPv4 IDs","34pos+34neg","label rows","Controls not verified true negatives."),
("flowering_A2_INM_fusion_v1/flowering_curated_positive_registry.csv","flowering/DTA/DTS","MaizeGene flowering evidence curation","original to v5","original/v5 IDs","tier,endpoint,DOI,intervention,mapping","34 labels: 14 A,16 B,4 pending; narrow DTA=5","A spans several endpoints."),
("flowering_reproduction/figure_reproduction_v1/inputs/supplementary_table_12.csv","flowering","Nature Genetics Supplementary Table12","AGPv4","AGPv4 genes","published candidate IDs","2,651 published candidate records","Not an accuracy measure."),
("plant_height_prediction_v1/PH_evidence_registry.csv","PH/ear height and related endpoints","MaizeGene PH audit","mixed to v5","original/v4/v5 IDs","class,endpoint,source,mapping","4,479 records; 384 unique v5; 3 direct records; standard adult PH admitted=0","Do not collapse seedling, ear, internode and mature height."),
("plant_height_prediction_v1/tables/historical_train29_audit.csv","legacy PH v0.2","MaizeGene PH audit","mixed legacy","legacy IDs","29 seed audit","29 records","Not verified P1 labels."),
("data/maizegdb/core/nodes_gene.csv","shared candidate universe","MaizeGDB","B73v5","v5 IDs","gene identifiers","gene universe","Not labels."),
("data/maizegdb/relationships/edges_gene_go.csv","shared feature","MaizeGDB GO export","B73v5/GO release","v5+GO IDs","gene-GO edges","feature","Not independent causal labels."),
("data/maizegdb/relationships/edges_gene_domain.csv","shared feature","MaizeGDB domain export","B73v5","v5+InterPro IDs","gene-domain edges","feature","Not labels."),
("data/maizegdb/supplementary/expression/edges_gene_expression.csv","shared feature","MaizeGDB expression export","B73v5","v5 IDs","tissue,stage,value","feature","Not causal labels."),
("embeddings/maize-gene-emb-768-full/maize_gene_emb.npy","shared feature","existing embedding asset","B73v5 paired with row-order ID list","v5 IDs","vector rows","44,303x768 per prior project inventory","Need paired ID file/query encoder to be portable."),
("collaboration/MaizeGene_24Traits_Prediction_Base_v1/examples/kernel/positive_evidence_registry.csv","24Traits package examples","local collaboration package","mixed","trait IDs","kernel example registry","example only","No canonical 24-trait gold-label roster found.")
]
for rel,tr,ori,gen,ids,fields,basis,lim in sources: add((R/rel if rel.startswith(("data/","embeddings/","collaboration/")) else E/rel),tr,ori,gen,ids,fields,basis,lim)
idlist={"tassel_branch_number":"PPTO:0000448","ear_height":"PPTO:0000319","days_to_anthesis":"PPTO:0000155","days_to_silking":"PPTO:0000108","days_to_tassel":"PPTO:0000343","anthesis_silking_interval":"PPTO:0000104"}
for a in [q for q in G.trait_accession.astype(str) if q in set(idlist.values())]:
 z=G[G.trait_accession.eq(a)].iloc[0]
 add(E/"trait_evidence/local_gwas_trait_coverage.csv",next(v for v,k in idlist.items() if k==a),"local GWAS coverage table", "source-specific","reported B73v5 candidates","accession,trait,records,candidate IDs,studies",f"{z['records']} records; {z['distinct_reported_candidate_b73_v5_genes']} reported candidate genes; not causal","Cross-term overlap not deduplicated.")
I=pd.DataFrame(rows); S=pd.DataFrame(man)
I.to_csv(IP,index=False,encoding="utf-8-sig"); S.to_csv(MP,index=False,encoding="utf-8-sig")
assert len(I)==25 and I.trait_id.is_unique
print("INVENTORY",IP,"rows",len(I),"cols",len(I.columns))
print("MANIFEST",MP,"rows",len(S),"cols",len(S.columns),"missing_sources",int((~S.exists).sum()))
print("FULL SUMMARY")
print(I[["trait_name_zh","functional_validation_gene_count_reported","GWAS_QTL_association_evidence_count_reported","local_GWAS_reported_candidate_gene_sum_not_deduplicated","model_prediction_candidate_count","strict_v5_mapped_P1_count","independent_train_test_labels","model_entry_status"]].to_string(index=False,max_colwidth=38))
print("QA unique trait IDs",I.trait_id.nunique(),"duplicate",int(I.trait_id.duplicated().sum()),"manifest rows",len(S))
