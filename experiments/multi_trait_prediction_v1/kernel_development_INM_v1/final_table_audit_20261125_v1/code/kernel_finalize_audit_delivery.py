from pathlib import Path
import json,hashlib,csv,io
W=Path(__file__).resolve().parent
OUT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_development_INM_v1\final_table_audit_20261125_v1')
mirror=W.parent/'outputs/kernel_final_table_audit_20261125'
mirror.mkdir(parents=True,exist_ok=True)
def put(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    data=data.encode('utf-8') if isinstance(data,str) else data
    if path.exists():
        if path.read_bytes()!=data:raise RuntimeError('Refuse overwrite '+str(path))
    else:
        with path.open('xb') as f:f.write(data)
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
summary=json.loads((OUT/'audit/result_audit_summary.json').read_text(encoding='utf-8'))
assert summary['valid_candidate_records']==30904 and summary['v5_pair_agreement_candidate_records']==12411
put(OUT/'audit/packaging_repair_receipt.json',json.dumps({'first_attempt':'All audit tables/report/manifests completed; mirror copy failed because its parent directory did not exist.','error_type':'FileNotFoundError during final review-copy step','repair':'Create mirror directory and copy existing completed artifacts only','retry_number':1,'audit_reexecuted':False,'scores_recomputed':False,'network_propagation_run':False,'validation_repeated':False,'original_audit_code_and_outputs_preserved':True},indent=2))
put(OUT/'code/kernel_finalize_audit_delivery.py',Path(__file__).read_bytes())
records=[]
for p in sorted(OUT.rglob('*')):
    if p.is_file() and p.name!='file_manifest_final.csv':records.append({'relative_path':str(p.relative_to(OUT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)})
buffer=io.StringIO(newline='');writer=csv.DictWriter(buffer,fieldnames=['relative_path','bytes','sha256']);writer.writeheader();writer.writerows(records)
put(OUT/'file_manifest_final.csv',buffer.getvalue())
paths=[OUT/'final_table_audit_report.md',OUT/'final_table_metadata.json',OUT/'audit/result_audit_summary.json',OUT/'audit/mapping_inconsistent.csv',OUT/'audit/mapping_crosscheck_23329.csv',OUT/'audit/TopK_audit.csv',OUT/'file_manifest_final.csv',*list((OUT/'tables').glob('*.csv'))]
for p in paths:
    put(mirror/p.name,p.read_bytes())
    assert sha(mirror/p.name)==sha(p)
print(json.dumps({k:summary[k] for k in ['MaizeMine_derived_pair_crosscheck_counts','valid_candidate_records','nonzero_score_candidates','zero_score_candidates','v5_pair_agreement_candidate_records','v5_pair_agreement_nonzero_score_candidates','exact_score_tied_groups_gt1','positive_score_tied_groups_gt1','conflict_detail_counts']},indent=2))
print(json.dumps({'mirror':str(mirror),'report':str(OUT/'final_table_audit_report.md'),'copied_files':len(paths),'copy_hashes_verified':True},indent=2))
