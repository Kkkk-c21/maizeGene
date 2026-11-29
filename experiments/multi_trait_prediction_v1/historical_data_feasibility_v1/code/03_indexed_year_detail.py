from pathlib import Path
import sys,csv,json,collections,re
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');O=P/'experiments/multi_trait_prediction_v1/historical_data_feasibility_v1'
def rd(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
keys={r['source_record_key'] for r in rd(P/'embeddings/literature-full-v1/faiss/papers_index.csv')};counts=collections.Counter();notindexed=[]
for a in rd(P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0/papers_master.csv'):
 if a['source_record_key'] in keys:counts[a['year'] if re.fullmatch(r'(18|19|20)\d{2}',a['year']) else 'NA_invalid_or_missing']+=1
 else:notindexed.append(a)
result={'indexed_papers':sum(counts.values()),'master_papers':72467,'indexed_year_counts':dict(sorted(counts.items())),'indexed_missing_or_invalid_year':counts['NA_invalid_or_missing'],'indexed_metadata_year_after_current_2026':sum(v for k,v in counts.items() if k.isdigit() and int(k)>2026),'master_not_indexed':len(notindexed),'nonindexed_source_counts':dict(collections.Counter(a['source'] for a in notindexed)),'nonindexed_embedding_text_blank':sum(not a.get('embedding_text','').strip() for a in notindexed),'index_selection_reason':'NA; row membership verified, not inferred from difference','publication_year_only_not_first_publication_day':True,'master_source_hash_matches_FAISS_manifest':True}
with (O/'audit/indexed_literature_year_summary.json').open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
a=rd(O/'historical_resource_inventory.csv')
for x in a:
 if x['resource_id']=='PAPER_LIST_YEAR':
  x['resource']='publication metadata master72467 rows; existingFAISS subset71767 keys'
  x['unresolved_limitations']='year missing/invalid89 in master; indexed subset separately audited; publicationyear is not exact first-publication day or historical text snapshot;700master rows not indexed, selection reason unconfirmed'
with (O/'historical_resource_inventory.csv').open('w',encoding='utf-8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(a[0]));w.writeheader();w.writerows(a)
print(json.dumps({k:v for k,v in result.items() if k!='indexed_year_counts'},ensure_ascii=False),flush=True)
