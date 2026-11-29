import json
from pathlib import Path
C=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\flowering_A2_INM_fusion_v1\curation_v1')
# Correct a draft citation against the exact local primary record before delivery.
p=C/'audit/manual_A_adjudications.json';d=json.loads(p.read_text(encoding='utf-8'))
for r in d:
    if r['original_gene_id']=='Zm00001d026231':r['source_locator']=r['source_locator'].replace('10.1242/dev.00445','10.1242/dev.00457')
p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
p=C/'code/03_manual_A.py';p.write_text(p.read_text(encoding='utf-8-sig').replace('10.1242/dev.00445','10.1242/dev.00457'),encoding='utf-8-sig')
D=[]
def b(s,sym,exp,ep,outcome,reason,tier='B',maize='NOT_SHOWN_IN_CHECKED_SOURCE',doi='NA',pmid='NA',loc='Author-cited primary abstract and local Table11'):
    D.append(dict(original_gene_id='Zm00001d'+s,curated_symbol=sym,evidence_tier=tier,maize_intervention_verified=maize,maize_target_phenotype_supported='NOT_ESTABLISHED',primary_doi=doi,primary_pmid=pmid,intervention=exp,endpoint_codes=ep,endpoint_unit='NA',experimental_result=outcome,source_locator=loc,genetic_context='NA',main_calendar_anthesis_cohort='NO',admission_reason=reason,source_access_level='LOCAL_PRIMARY_ABSTRACT_OR_VERIFIED_ORIGINAL_CITATION'))
b('042212','LDP1/ZmLD','maize cDNA cloning/expression; transgenic Arabidopsis only','HETEROLOGOUS_MERISTEM_DEVELOPMENT','maize intervention not demonstrated in cited work','B：同源/表达及异源发育结果，不作为玉米花期直接功能证据')
b('049543','CCA1','maize circadian expression; OE performed in Arabidopsis','HETEROLOGOUS_FLOWERING;CIRCADIAN_EXPRESSION','Arabidopsis OE delays flowering; not maize FT intervention','B：明确区分实验物种，不能从拟南芥结果升级为玉米因果标签')
b('013259','ZMM15','maize UBI overexpression','DTP_GDU_TESTED_NO_CHANGE;DTS_GDU_TESTED_NO_CHANGE;LEAF_NUMBER_TESTED_NO_CHANGE','ZMM15 OE no significant flowering/leaf effect; ZMM4 in same paper is positive','B：有玉米实验但该实验未支持花期效应；不当作真实功能阴性',maize='YES',loc='2008 Results Overexpression; TableI; seven independent events; distinguish ZMM4')
b('028216','DRL1','maize mutant alleles; genetic interactions','FLORET_ORGAN_MORPHOLOGY;FLORAL_MERISTEM_DETERMINACY','unfused carpels/sterility; extra stamens; floral development defects','B：玉米花器官实验证据真实，但不是开花时间或营养到生殖转变的证据',maize='YES',loc='2019 primary Abstract; drl1 floret phenotype')
b('048083','DRL2','natural/transposon drl2 alleles enhancing drl1','FLORET_ORGAN_MORPHOLOGY;FLORAL_MERISTEM_DETERMINACY','drl2 enhances drl1 floral meristem indeterminacy','B：联合背景的花器官实验证据；不能直接充当花期阳性',maize='YES',loc='2019 primary Abstract; drl2 enhancement of drl1')
b('023420','ZCN3/PEBP3','maize UBI overexpression','FLOWERING_TESTED_NO_CHANGE;TASSEL_MORPHOLOGY','ZCN3 OE no flowering delay; tassel spikelet-density phenotype','B：区分ZCN2与ZCN3，未见花期效应不是经过验证的全局阴性',maize='YES',doi='10.1104/pp.110.154211',pmid='20200067',loc='2010 TableI; Results compare ZCN3 and ZCN6 with ZCN2')
b('003477','CRY2','author cites Arabidopsis CRY2 review, not maize intervention','HETEROLOGOUS_FLOWERING','review discusses Arabidopsis CRY2 photoperiodic control','B：物种/证据不合格；玉米该ID功能需另找原始实验',loc='Ma1998 CurrBiol8 R690-R692; university-hosted original Dispatch PDF')
b('006212','PRRH1','selection/orthology study','NA','exact maize locus-specific intervention/endpoint not recovered','待核实：作者表指向PRRH1，但当前原文摘要只支持跨物种选择扫描；须核对基因级来源',tier='待核实')
b('007949','ZAP1','gene family cloning/map/expression','FLORAL_ORGAN_EXPRESSION','no maize FT intervention demonstrated in checked citation','B：克隆和表达不能证明该位点改变花期')
b('013402','PHYA2','gene family structure and seedling expression; newer phyA study discusses photomorphogenesis','SEEDLING_EXPRESSION','checked original paper does not test maize flowering intervention','B：未检得足够玉米花期终点依据；新近幼苗表型不能自动升级为花期证据')
b('016915','CRY1','Arabidopsis flowering review','HETEROLOGOUS_FLOWERING','review not maize CRY1 locus functional study','B：原引用为综述与异种机制，具体玉米位点花期效应未核实',doi='10.1126/science.296.5566.285',pmid='11951029',loc='Simpson&Dean2002 Review Abstract')
b('017241','TOC2','general photoperiod review','NA','exact maize TOC2 locus and individual intervention not resolved','待核实：不能把TOC1/PRR7/PRR37家族名称直接对应该ID',tier='待核实',doi='10.1111/j.1469-8137.2008.02681.x',loc='Jackson2009 Tansley review; no verified locus-specific maize intervention')
b('020364','UNNAMED_Zm00001d020364','author-described Sorghum early-flowering4 orthology; selection study','NA','gene-level maize experimental endpoint not recovered','待核实：保留原ID及严格映射；不以高粱同源功能补写玉米表型',tier='待核实')
b('031662','COL16','Arabidopsis COL5 overexpression/loss-of-function experiments','HETEROLOGOUS_FLOWERING','cited gene is Arabidopsis COL5, not maize COL16 intervention','B：异种及不同基因命名不构成玉米直接实验',doi='10.1007/s00425-009-0958-7',pmid='19504268',loc='Hassidim2009 primary Abstract')
b('033799','PHYA1','gene family structure and seedling expression; newer phyA study discusses photomorphogenesis','SEEDLING_EXPRESSION','no maize flowering-time effect established in checked original citation','B：原引用仅结构/表达；后续研究以幼苗/光形态为主，不能自动升为花期阳性')
b('037565','GA2OX1','KN1 binding, promoter reporter and expression in kn1 mutants','MOLECULAR_REGULATION','ga2ox1 is direct KN1 target; maize phenotype of ga2ox1 intervention not shown','B：KN1突变表型不能转移为ga2ox1功能标签',loc='2009 Abstract/Results molecular regulation; kn1 not ga2ox1 is manipulated')
b('039589','GI2','diurnal expression/sequence homology; author cites CONZ1 expression paper','CIRCADIAN_EXPRESSION','no gene-specific maize GI2 timing intervention shown by cited study','B：不能用GI1干预或后续双基因结果代替该位点独立实验')
b('007951','ZmHD6','maize CK2alpha cDNA sequence cloning','NA','sequence determined; no maize FT intervention in citation','B：克隆/同源命名不能证明开花时间因果作用')
b('052781','ZmCCT23','multi-omics/gene-family and public QTL association analysis','DTS_ASSOCIATION','Table4 days-to-silk association points to region containing multiple genes','B：遗传关联为辅助，不将QTL区间或同家族其他基因实验等同该位点因果',loc='Dong2021 Table4: locus zma19806124 includes d052781/d052784/d052783; primary Abstract')
p=C/'audit/manual_B_pending_adjudications.json'
if p.exists():raise FileExistsError(p)
p.write_text(json.dumps(D,ensure_ascii=False,indent=2),encoding='utf-8');print('B/pending',len(D))
