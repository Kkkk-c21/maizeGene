from pathlib import Path
import os,re,csv,json,hashlib
from collections import Counter
import pandas as pd
ROOT=Path(r'D:\cyq\maizeGene');W=Path(__file__).resolve().parent
OUT=W/'flowering_audit_20261123';OUT.mkdir(exist_ok=True)
EXCLUDE={'.git','.venv','node_modules','__pycache__','.pytest_cache'}
PAT=re.compile(r'flower|花期|开花|\bINM\b|predresult|candidate[_ -]?genes|(?<!\w)FT(?!\w)',re.I)
PROTECT=re.compile(r'sealed|final_test|test_labels|lock|claim',re.I)
allfiles=[];matches=[];protected=[];errors=[]
for base,dirs,files in os.walk(ROOT,followlinks=False):
    dirs[:]=[d for d in dirs if d not in EXCLUDE and not (Path(base)/d).is_symlink()]
    for name in files:
        p=Path(base)/name;rel=str(p.relative_to(ROOT));size=p.stat().st_size
        allfiles.append({'path':str(p),'bytes':size,'mtime_ns':p.stat().st_mtime_ns})
        if PROTECT.search(rel):protected.append(str(p));continue
        pathmatch=bool(PAT.search(rel));hits=[];scope='path_only'
        if p.suffix.lower() in {'.py','.md','.json','.log','.txt','.csv','.tsv','.html','.js','.ps1','.yml'} and size<25000000 and name!='.env':
            # No deserialization of models or access to hidden credentials.
            try:
                with p.open(encoding='utf-8-sig',errors='replace') as f:
                    for i,line in enumerate(f,1):
                        if PAT.search(line):
                            if len(hits)<8:hits.append({'line':i,'text':line.rstrip()[:400]})
                scope='full_text_keyword_scan'
            except Exception as e:errors.append({'path':str(p),'error':str(e)})
        if pathmatch or hits:matches.append({'absolute_path':str(p),'relative_path':rel,'bytes':size,'path_matched':pathmatch,'read_scope':scope,'content_hit_examples':hits})
(OUT/'history_file_scan.json').write_text(json.dumps({'files_enumerated':len(allfiles),'excluded_directories':sorted(EXCLUDE),'protected_metadata_only':protected,'matches':matches,'errors':errors},ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'baseline_file_metadata.json').write_text(json.dumps(allfiles,ensure_ascii=False,indent=2),encoding='utf-8')
with (OUT/'history_file_inventory.csv').open('w',encoding='utf-8-sig',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=['absolute_path','relative_path','bytes','path_matched','read_scope','content_hit_examples']);writer.writeheader();writer.writerows({**r,'content_hit_examples':json.dumps(r['content_hit_examples'],ensure_ascii=False)} for r in matches)
preds=[]
for r in matches:
    p=Path(r['absolute_path']);rel=r['relative_path']
    if p.suffix=='.csv' and any(x in p.name.lower() for x in ['pred','rank','candidate']) and 'multi_trait_prediction_v1' not in rel:
        try:
            df=pd.read_csv(p,low_memory=False)
            cols=df.columns.tolist()
            gene=next((c for c in ['gene_id','Gene','gene','b73_v5_gene_id'] if c in cols),None)
            scores=[c for c in cols if re.search(r'score|prob|rank|predresult',c,re.I)]
            vals={c:{'finite_count':int(pd.to_numeric(df[c],errors='coerce').notna().sum()),'min':float(pd.to_numeric(df[c],errors='coerce').min()) if pd.to_numeric(df[c],errors='coerce').notna().any() else None,'max':float(pd.to_numeric(df[c],errors='coerce').max()) if pd.to_numeric(df[c],errors='coerce').notna().any() else None} for c in scores}
            preds.append({'path':str(p),'rows':len(df),'columns':cols,'gene_column':gene,'unique_genes':int(df[gene].nunique()) if gene else None,'duplicate_gene_rows_beyond_first':int(df[gene].duplicated().sum()) if gene else None,'missing_cells_by_column':{c:int(n) for c,n in df.isna().sum().items()},'scores':vals,'contains_exactly_2651_rows':len(df)==2651,'status_counts':{c:df[c].value_counts(dropna=False).astype(int).to_dict() for c in ['prediction_status','evidence_status','model_version'] if c in df}})
        except Exception as e:errors.append({'path':str(p),'error':'table inspection '+str(e)})
(OUT/'history_prediction_tables.json').write_text(json.dumps(preds,ensure_ascii=False,indent=2,default=str),encoding='utf-8')
print(json.dumps({'files_enumerated':len(allfiles),'matched':len(matches),'protected_metadata_only_count':len(protected),'prediction_tables':len(preds),'exact2651_tables':[p['path'] for p in preds if p['contains_exactly_2651_rows']],'errors':errors},ensure_ascii=True),flush=True)
for p in preds:print(json.dumps({'path':p['path'],'rows':p['rows'],'unique_genes':p['unique_genes'],'score_columns':list(p['scores'])},ensure_ascii=True))
