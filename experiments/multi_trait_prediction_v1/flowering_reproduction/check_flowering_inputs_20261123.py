from pathlib import Path
import sys,json,csv,hashlib,ast,gzip,re
from collections import defaultdict,Counter
W=Path(__file__).resolve().parent;sys.path.insert(0,str(W/'python_deps'))
import pandas as pd,openpyxl
ROOT=Path(r'D:\cyq\maizeGene');OUT=W/'flowering_audit_20261123'
train=ROOT/'reference/INM_Section5/train.xlsx';test=ROOT/'reference/INM_Section5/test.xls'
td=pd.read_excel(train,engine='openpyxl');pd_=pd.read_excel(test,engine='xlrd')
txt=pd.read_csv(OUT/'inputs/traingene-34pos+34neg.txt',sep='\t',header=None,names=['gene','label'])
labels=txt.set_index('gene').reindex(td['00gene'])['label'].to_numpy()
genes=set(pd.read_csv(ROOT/'data/maizegdb/core/nodes_gene.csv',usecols=['gene_id']).gene_id)
fw=defaultdict(set)
with (ROOT/'data/maizegdb/supplementary/xref/B73v4_to_B73v5_official.tsv').open(encoding='utf-8-sig') as f:
    for a,b in csv.reader(f,delimiter='\t'):fw[a].update(x for x in re.split('[,;| ]+',b) if x)
rv=defaultdict(set)
for a,bs in fw.items():
    for b in bs:rv[b].add(a)
mapping=[]
for gid in pd_['00gene']:
    targets=fw.get(gid,set())&genes
    status='unmapped' if not targets else 'multiple_targets' if len(targets)>1 else 'strict_reciprocal_one_to_one' if len(rv[next(iter(targets))])==1 else 'unique_forward_nonreciprocal'
    mapping.append({'original_v4_gene_id':gid,'mapping_status':status,'b73_v5_gene_id':next(iter(targets)) if status=='strict_reciprocal_one_to_one' else '', 'all_target_candidates':'|'.join(sorted(targets))})
with (OUT/'original_candidate_v4_v5_mapping.csv').open('w',encoding='utf-8-sig',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(mapping[0]));writer.writeheader();writer.writerows(mapping)
summary={'train':{'path':str(train),'bytes':train.stat().st_size,'sha256':hashlib.sha256(train.read_bytes()).hexdigest(),'sheets':pd.ExcelFile(train,engine='openpyxl').sheet_names,'rows':len(td),'columns':len(td.columns),'column_names':td.columns.tolist(),'label_distribution':td.label.value_counts().to_dict(),'duplicate_gene_ids':int(td['00gene'].duplicated().sum()),'missing_cells':int(td.isna().sum().sum())},'test':{'path':str(test),'bytes':test.stat().st_size,'sha256':hashlib.sha256(test.read_bytes()).hexdigest(),'sheets':pd.ExcelFile(test,engine='xlrd').sheet_names,'rows':len(pd_),'columns':len(pd_.columns),'column_names':pd_.columns.tolist(),'duplicate_gene_ids':int(pd_['00gene'].duplicated().sum()),'missing_cells':int(pd_.isna().sum().sum())},'feature_order_match':td.drop(columns='label').columns.tolist()==pd_.columns.tolist(),'row_id_order_equals_anchor_column_order':td['00gene'].tolist()==td.columns[2:70].tolist(),'train_prediction_gene_overlap':sorted(set(td['00gene'])&set(pd_['00gene'])),'text_label_mismatches':int((labels!=td.label.to_numpy()).sum()),'v5_mapping_status_counts':dict(Counter(m['mapping_status'] for m in mapping)),'v5_mapping_rule':'official map; strict reciprocal 1:1 and in current 44303-gene universe; all candidates retained without forced assignment'}
assert summary['feature_order_match'] and summary['text_label_mismatches']==0
published=[]
for p in (OUT/'publication_sources').glob('*.xlsx'):
    try:
        b=openpyxl.load_workbook(p,read_only=True,data_only=True)
        published.append({'path':str(p),'sheets':[{'name':s.title,'rows':s.max_row,'columns':s.max_column} for s in b]});b.close()
    except Exception as e:published.append({'path':str(p),'error':str(e)})
summary['retrieved_paper_workbooks']=published
snapshot=json.loads((OUT/'baseline_file_metadata.json').read_text(encoding='utf-8'))
books=[]
for rec in snapshot:
    p=Path(rec['path'])
    if p.suffix.lower()!='.xlsx' or re.search('sealed|final_test|test_labels',str(p),re.I):continue
    b=openpyxl.load_workbook(p,read_only=True,data_only=True)
    parts=[]
    for s in b:
        it=s.iter_rows(values_only=True);header=next(it,());n=sum(1 for _ in it)
        parts.append({'sheet':s.title,'rows_excluding_header':n,'header':[str(x) for x in header]})
    b.close();books.append({'path':str(p),'sheets':parts})
(OUT/'xlsx_project_structure_scan.json').write_text(json.dumps(books,ensure_ascii=False,indent=2),encoding='utf-8')
summary['project_xlsx_sheets_with_2651_data_rows']=[{'path':b['path'],'sheet':s['sheet']} for b in books for s in b['sheets'] if s['rows_excluding_header']==2651]
profiles=json.loads((W/'resource_profiles.json').read_text(encoding='utf-8'))
current={r['path']:r for r in snapshot}
summary['cached_csv_profiles_revalidated_by_size_mtime']=sum(p['suffix']=='.csv' and p['absolute_path'] in current and current[p['absolute_path']]['bytes']==p['bytes'] and current[p['absolute_path']]['mtime_ns']==p['mtime_ns'] for p in profiles)
summary['cached_csv_2651_rows']=[p['absolute_path'] for p in profiles if p['suffix']=='.csv' and p.get('rows')==2651 and p['absolute_path'] in current and not re.search('sealed|final_test|test_labels',p['absolute_path'],re.I)]
raw=ROOT/'data/raw/GSE199932'
summary['resource_completeness']=[{'requested':'GSE199932_edge-slimio-highconf.txt.gz','exact_name_exists':(raw/'GSE199932_edge-slimio-highconf.txt.gz').exists(),'available_uncompressed_payload':str(raw/'edge-slimio-highconf.txt'),'payload_exists':(raw/'edge-slimio-highconf.txt').exists(),'required_for_direct_workbook_prediction':False}, {'requested':'transcriptome/translatome','local_geo_paths':[str(raw/'GSE199932_slim-transcriptome.tpm.txt'),str(raw/'GSE199932_translatome.tpm.txt')],'previous_verified_expression_columns':[26,16],'author_workbook_expression_columns':[31,21],'note':'Different snapshots; original prediction uses complete workbook features directly, no new feature regeneration performed.'}]
(OUT/'original_data_check.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in summary.items() if k not in ['train','test','resource_completeness']},ensure_ascii=True,indent=2),flush=True)
