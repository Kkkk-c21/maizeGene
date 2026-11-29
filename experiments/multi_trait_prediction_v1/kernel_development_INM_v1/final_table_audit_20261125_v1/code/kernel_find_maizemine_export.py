from pathlib import Path
import os,json,re
ROOT=Path(r'D:\cyq\maizeGene')
OUT=ROOT/'experiments/multi_trait_prediction_v1/kernel_development_INM_v1/final_table_audit_20261125_v1'
OUT.mkdir(parents=True,exist_ok=True)
prune={'.git','.venv','.pytest_cache','__pycache__','node_modules','embeddings','vectorstore','kernel_development_INM_v1'}
profiles=[];n=0;skipped=[]
for folder,dirs,files in os.walk(ROOT):
    dirs[:]=[d for d in dirs if d.lower() not in prune and not any(k in d.lower() for k in ['sealed','final_test','test_labels'])]
    for name in files:
        p=Path(folder)/name
        if p.suffix.lower() not in {'.csv','.tsv','.txt','.json','.jsonl','.xlsx'}:continue
        try:
            if p.suffix.lower()=='.xlsx':
                if p.stat().st_size>2*1024*1024:continue
                import openpyxl
                wb=openpyxl.load_workbook(p,read_only=True,data_only=True)
                text='\n'.join(str(row) for ws in wb for row in ws.iter_rows(min_row=1,max_row=2,values_only=True));wb.close()
            else:
                with p.open('rb') as f:raw=f.read(8192)
                if b'\0' in raw:continue
                text=raw.decode('utf-8-sig',errors='replace')
            n+=1
            v4=bool(re.search(r'Zm00001d\d{6}',text));v5=bool(re.search(r'Zm00001eb\d{6}',text))
            named='maizemine' in name.lower();marker='maizemine' in text.lower()
            if named or (v4 and v5):
                profiles.append({'path':str(p),'name_mentions_MaizeMine':named,'first8KiB_or_XLSX_first2rows_has_v4':v4,'first8KiB_or_XLSX_first2rows_has_v5':v5,'MaizeMine_text_marker':marker,'kind':'MaizeMine_named_ID_list_without_v5_pairs' if named and v4 and not v5 else 'potential_pair_or_derived_table_requires_provenance_review'})
        except (OSError,ValueError,KeyError) as e:skipped.append({'path':str(p),'reason':type(e).__name__})
receipt={'scope':'Read-only tabular-prefix search within project; protect sealed/test-label paths. No network requests. Kernel derived outputs excluded as nonindependent source.','text_prefix_limit_bytes':8192,'XLSX_limit_bytes':2097152,'XLSX_rows_per_sheet':2,'profiles_examined':n,'potential_sources':profiles,'skipped_files':skipped,'not_all_ID_pair_tables_are_independent_exports':True}
path=OUT/'mapping_export_search.json'
if path.exists():raise RuntimeError('Refuse overwrite existing search receipt')
path.write_text(json.dumps(receipt,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps(receipt,indent=2,ensure_ascii=True),flush=True)
