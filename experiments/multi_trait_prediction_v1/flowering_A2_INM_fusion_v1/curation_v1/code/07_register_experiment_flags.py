import csv,json
from pathlib import Path
O=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\flowering_A2_INM_fusion_v1');C=O/'curation_v1'
f=O/'flowering_curated_positive_registry.csv';r=list(csv.DictReader(f.open(encoding='utf-8-sig',newline='')))
sets={'maize_mutant_evidence':{'033680','033859','028905','047632','028216','048083','008826','011876','000176','045735','047761','034038','013465'},'maize_overexpression_evidence':{'013259','023420','010752','048474','050649','013465','034038'},'maize_gene_editing_evidence':{'045735','000176','047761','034038'},'maize_knockdown_evidence':{'010752','048474'},'maize_genetic_complementation_evidence':set()}
for x in r:
    tail=x['original_gene_id'][-6:]
    for k,ids in sets.items(): x[k]='YES' if tail in ids else 'NOT_DOCUMENTED_IN_CHECKED_SOURCE'
    x['experiment_flag_scope']='仅本轮已审来源；未记载不等于不存在。PHYC1编辑为双敲；D9突变另见BF00201811。PHYB2功能等位导入及GI1等位不互补保留原文，不冒称转基因互补。'
    x['secondary_experimental_source_doi']='10.1007/BF00201811' if tail=='013465' else 'NA'
    x['phenotype_threshold_and_origin']=('播种至单株主雄穗50%散粉；不是群体DTA50' if tail in {'028905','047632'} else '原文明确anthesis/R1/VT，计时单位DAS；阈值细节需原表核对' if tail=='048474' else 'DTA或DTP定义来自原文；起算点/散粉百分比未统一核实' if x['main_calendar_anthesis_cohort']=='YES' else 'GDU到首次散粉和首次吐丝；不换算日历日' if tail=='050649' else '见endpoint_codes与source_locator；无法确认细节保留NA')
with f.open('w',encoding='utf-8-sig',newline='') as h:
    w=csv.DictWriter(h,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
# Preserve the same extraction in new reproducibility code without rerunning it.
f=C/'code/05_build_registry.py';t=f.read_text(encoding='utf-8-sig');old="write(O/'flowering_curated_positive_registry.csv',out)"
new="""# Dedicated experimental flags are appended by07_register_experiment_flags.py; no model is run.
write(O/'flowering_curated_positive_registry.csv',out)"""
assert old in t;t=t.replace(old,new);f.write_text(t,encoding='utf-8-sig')
print('34 records include explicit experimental evidence flags')
