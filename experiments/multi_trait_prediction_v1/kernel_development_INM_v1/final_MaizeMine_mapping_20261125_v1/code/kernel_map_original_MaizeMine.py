from pathlib import Path
from collections import defaultdict,Counter
import json,hashlib,re
import numpy as np,pandas as pd
ROOT=Path(r'D:\cyq\maizeGene')
BASE=ROOT/'experiments/multi_trait_prediction_v1/kernel_development_INM_v1'
SRC=BASE/'candidate_ranking_20261125_v1'
OUT=BASE/'final_MaizeMine_mapping_20261125_v1'
RAW=Path('D:/下载/genes_to_alias_ids.csv')
W=Path(__file__).resolve().parent
for d in ['inputs','tables','audit','code']:(OUT/d).mkdir(parents=True,exist_ok=True)
def put(path,data):
    path.parent.mkdir(parents=True,exist_ok=True);data=data.encode('utf-8') if isinstance(data,str) else data
    if path.exists():
        if path.read_bytes()!=data:raise RuntimeError('Refuse overwrite '+str(path))
    else:
        with path.open('xb') as f:f.write(data)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
candidate_path=SRC/'results/kernel_candidates_all.csv'
oldmap_path=ROOT/'data/maizegdb/supplementary/xref/B73v4_to_B73v5_official.tsv'
oldstrict_path=SRC/'results/kernel_candidates_b73v5_strict.csv'
input_hash={str(p):sha(p) for p in [RAW,candidate_path,oldmap_path,oldstrict_path]}
raw=pd.read_csv(RAW,header=None,names=['gene_id_v5','target_release','gene_id_v4','source_release'],dtype=str,keep_default_na=False)
assert len(raw)==32927 and not (raw=='').any().any()
assert raw.gene_id_v5.str.fullmatch(r'Zm00001eb\d{6}').all() and raw.gene_id_v4.str.fullmatch(r'Zm00001d\d{6}').all()
assert set(raw.target_release)=={'B73 Zm00001eb.1'} and set(raw.source_release)=={'AGPv4_Zm00001d.2'}
assert raw.iloc[0].gene_id_v5=='Zm00001eb000010' and raw.iloc[0].gene_id_v4=='Zm00001d027230'
assert not raw.duplicated().any()
put(OUT/'inputs/genes_to_alias_ids.csv',RAW.read_bytes())
forward=defaultdict(set);reverse=defaultdict(set)
for r in raw.itertuples(index=False):forward[r.gene_id_v4].add(r.gene_id_v5);reverse[r.gene_id_v5].add(r.gene_id_v4)
oldf=defaultdict(set);oldr=defaultdict(set)
for line in oldmap_path.read_text(encoding='utf-8-sig').splitlines():
    g,values=line.split('\t')
    for v in values.split(','):
        v=v.strip()
        if v and v not in {'NA','-'}:oldf[g].add(v);oldr[v].add(g)
local_v5=set(pd.read_csv(ROOT/'data/maizegdb/core/nodes_gene.csv',usecols=['id']).id)
cand=pd.read_csv(candidate_path,float_precision='round_trip')
known=set((BASE/'inputs/62kernel.txt').read_text().splitlines())
assert len(cand)==30904 and cand.gene_id_original.is_unique and not cand.is_known_seed.any() and not set(cand.gene_id_original)&known
assert np.isfinite(cand.association_score).all() and (cand.association_score>=0).all()
assert list(cand.candidate_rank)==list(range(1,30905))
assert list(cand.sort_values(['association_score','gene_id_original'],ascending=[False,True],kind='mergesort').gene_id_original)==list(cand.gene_id_original)
mapping=[]
for g in cand.gene_id_original:
    targets=sorted(forward[g]);primary='';final='';reasons=[];oldtargets=sorted(oldf[g]);raw_strict=False
    if not re.fullmatch(r'Zm00001d\d{6}',g):status='non_AGPv4_network_ID'
    elif not targets:status='no_AGPv4_alias_in_original_export'
    elif len(targets)>1:status='many_to_many_ambiguous' if any(len(reverse[t])>1 for t in targets) else 'one_to_many'
    elif len(reverse[targets[0]])>1:status='many_to_one'
    else:
        raw_strict=True;primary=targets[0]
        if oldtargets and primary not in oldf[g]:reasons.append('old_bridge_forward_targets_disagree')
        if len(oldr[primary])==1 and g not in oldr[primary]:reasons.append('old_bridge_unique_reverse_gene_disagrees')
        if reasons:status='cross_source_conflict_quarantined'
        elif primary not in local_v5:status='raw_strict_target_not_in_local_B73v5'
        else:status='strict_reciprocal_one_to_one';final=primary
    mapping.append({'gene_id_original':g,'gene_id_v4':g if re.fullmatch(r'Zm00001d\d{6}',g) else '', 'gene_id_b73v5':final,'mapping_status':status,'raw_export_strict_1to1':raw_strict,'raw_export_unique_target_before_conflict_review':primary,'raw_export_all_v5_targets':'|'.join(targets),'raw_export_forward_target_count':len(targets),'raw_export_reverse_source_count':len(reverse[primary]) if primary else None,'old_bridge_v5_candidates':'|'.join(oldtargets),'old_bridge_sources_for_raw_unique_v5':'|'.join(sorted(oldr[primary])) if primary else '', 'conflict_reason':'|'.join(reasons),'mapping_source':'user_provided_original_MaizeMine_genes_to_alias_ids.csv','mapping_source_original_path':str(RAW),'mapping_source_sha256':input_hash[str(RAW)],'source_v4_release':'AGPv4_Zm00001d.2','target_v5_release':'B73 Zm00001eb.1'})
mapping=pd.DataFrame(mapping)
counts={k:int(v) for k,v in mapping.mapping_status.value_counts().items()}
assert int(mapping.raw_export_strict_1to1.sum())==25286
assert counts['cross_source_conflict_quarantined']==57
put(OUT/'audit/mapping_all_candidates.csv',mapping.to_csv(index=False))
conflicts=mapping[mapping.mapping_status=='cross_source_conflict_quarantined']
put(OUT/'audit/mapping_cross_source_conflicts.csv',conflicts.to_csv(index=False))

# Revisit the previously reported23329 mappings using the COMPLETE original export.
oldstrict=pd.read_csv(oldstrict_path,usecols=['gene_id_original','gene_id_b73v5'])
prior=[]
for r in oldstrict.itertuples(index=False):
    targets=forward[r.gene_id_original]
    if len(targets)==1 and len(reverse[next(iter(targets))])==1:
        target=next(iter(targets));result='consistent' if target==r.gene_id_b73v5 else 'inconsistent';detail='raw_strict_pair_comparison'
    elif targets:
        result='unverifiable';detail='raw_export_relationship_is_not_bidirectional_one_to_one'
    elif len(reverse[r.gene_id_b73v5])==1 and r.gene_id_original not in reverse[r.gene_id_b73v5]:
        result='inconsistent';detail='raw_unique_reverse_pair_disagreement'
    else:result='unverifiable';detail='not_covered_by_original_raw_export'
    prior.append({'gene_id_original':r.gene_id_original,'previous_v5':r.gene_id_b73v5,'raw_export_v5_candidates':'|'.join(sorted(targets)),'result':result,'detail':detail})
prior=pd.DataFrame(prior)
put(OUT/'audit/previous_23329_raw_export_crosscheck.csv',prior.to_csv(index=False))

final=cand.rename(columns={'candidate_rank':'rank_original_candidates','method':'method_name'}).merge(mapping,on='gene_id_original',validate='one_to_one')
final['rank']=final.rank_original_candidates.astype(int)
final['rank_scope']='all30904_original_nonseed_candidates'
final['is_zero_score']=final.association_score==0
final['has_nonzero_association']=~final.is_zero_score
final['mapping_success']=final.mapping_status=='strict_reciprocal_one_to_one'
final['score_type']='network_association_score_not_probability'
first=['gene_id_original','gene_id_v4','gene_id_b73v5','association_score','rank','rank_original_candidates','method_name','is_known_seed','is_zero_score','mapping_status','mapping_success','mapping_source']
final=final[first+[c for c in final if c not in first]]
assert np.array_equal(final.association_score.to_numpy(),cand.association_score.to_numpy())
assert list(final.gene_id_original)==list(cand.gene_id_original)
accepted=final[final.mapping_success].copy()
assert accepted.gene_id_b73v5.is_unique and not accepted.gene_id_b73v5.isna().any() and (accepted.gene_id_b73v5!='').all()
accepted['rank_v5_mapped_candidates']=np.arange(1,len(accepted)+1)
put(OUT/'tables/kernel_all_candidates_MaizeMine_final.csv',final.to_csv(index=False,float_format='%.17g'))
put(OUT/'tables/MaizeGene_kernel_candidates_v5_final.csv',accepted.to_csv(index=False,float_format='%.17g'))
put(OUT/'tables/kernel_nonzero_candidates_MaizeMine_final.csv',final[~final.is_zero_score].to_csv(index=False,float_format='%.17g'))
put(OUT/'tables/MaizeGene_kernel_nonzero_candidates_v5_final.csv',accepted[~accepted.is_zero_score].to_csv(index=False,float_format='%.17g'))
put(OUT/'tables/kernel_zero_score_candidates_marked.csv',final[final.is_zero_score].to_csv(index=False,float_format='%.17g'))
unresolved=final[~final.mapping_success]
put(OUT/'tables/kernel_mapping_unresolved.csv',unresolved.to_csv(index=False,float_format='%.17g'))
for status,part in unresolved.groupby('mapping_status'):
    put(OUT/'tables'/f'kernel_mapping_{status}.csv',part.to_csv(index=False,float_format='%.17g'))
stats=[]
def stat(scope,frame):
    stats.append({'scope':scope,'total_candidates':len(frame),'raw_export_bidirectional_unique_before_conflict_review':int(frame.raw_export_strict_1to1.sum()),'successful_final_v5_mapping':int(frame.mapping_success.sum()),'cross_source_conflicts_held':int((frame.mapping_status=='cross_source_conflict_quarantined').sum()),'not_finally_mapped':int((~frame.mapping_success).sum()),'nonzero_score_candidates':int((~frame.is_zero_score).sum()),'successful_final_v5_nonzero_candidates':int((frame.mapping_success&~frame.is_zero_score).sum()),'zero_score_candidates':int(frame.is_zero_score.sum())})
stat('all_original_candidates',final);stat('all_nonzero_score_candidates',final[~final.is_zero_score]);stat('all_zero_score_candidates',final[final.is_zero_score])
for K in [100,500,1000]:
    top=final.head(K);assert len(top)==K and not top.is_known_seed.any()
    stat(f'original_candidate_Top{K}_no_refilling',top)
    put(OUT/'tables'/f'kernel_Top{K}_original_candidates_MaizeMine.csv',top.to_csv(index=False,float_format='%.17g'))
    mappedtop=accepted.head(K);assert len(mappedtop)==K and mappedtop.mapping_success.all() and not mappedtop.is_known_seed.any()
    put(OUT/'tables'/f'MaizeGene_kernel_Top{K}_v5.csv',mappedtop.to_csv(index=False,float_format='%.17g'))
put(OUT/'mapping_counts_by_scope.csv',pd.DataFrame(stats).to_csv(index=False))
metadata={'state':'COMPLETED_ORIGINAL_MAIZEMINE_MAPPING_NO_SCORE_RECOMPUTATION','raw_input':{'path':str(RAW),'sha256':input_hash[str(RAW)],'bytes':RAW.stat().st_size,'rows':len(raw),'header':False,'first_data_row_retained':True,'source_release':'AGPv4_Zm00001d.2','target_release':'B73 Zm00001eb.1','unique_v4':raw.gene_id_v4.nunique(),'unique_v5':raw.gene_id_v5.nunique()},'strict_relation_definition':'For a v4ID exactly1 distinct v5 in full32927-row raw export AND that v5 has exactly1 distinct v4 in the same full raw export; identical duplicates would not create ambiguity (actual duplicates0).','conflict_policy':'Raw-unique mappings disjoint from old nonempty forward targets, or contradicting an old unique reverse source, are quarantined. Do not choose either source. Older nonunique relations compatible with the raw unique target are not manually resolved; final assignment derives only from globally unique raw export.','candidate_mapping_status_counts':counts,'raw_strict_candidates_before_conflict_review':int(mapping.raw_export_strict_1to1.sum()),'final_v5_candidates':len(accepted),'nonzero_candidates_total':int((~final.is_zero_score).sum()),'final_v5_nonzero_candidates':int((~accepted.is_zero_score).sum()),'zero_candidates_total':int(final.is_zero_score.sum()),'previous_23329_crosscheck_counts':{k:int(v) for k,v in prior.result.value_counts().items()},'mapping_counts_by_scope':stats,'score_and_rank_unchanged':True,'rank_rule':'Original score descending, then originalID ascending for exact ties; fixedK, no tie expansion. rank/rank_original_candidates retain original30904 universe. rank_v5_mapped_candidates is a separate filtered-subset ordinal.','TopK_scope':'mapping_counts_by_scope uses ORIGINAL TopK with no replacement of unmapped rows. Additional MaizeGene_TopK_v5 files are firstK of mapped subset, a different universe.','zero_semantics':'Zero score rows retained and explicitly flagged; absence of direct neighbor support, not proof of no kernel function.','source_input_hashes':input_hash,'no_network_scoring_validation_training':True,'no_website_Neo4j_flowering_modifications':True}
assert all(sha(Path(p))==h for p,h in input_hash.items())
put(OUT/'mapping_metadata.json',json.dumps(metadata,indent=2,ensure_ascii=False))
lines=['|范围|候选数|最终成功映射|非零评分|非零且成功映射|隔离冲突|','|---|---:|---:|---:|---:|---:|']
for r in stats:lines.append(f"|{r['scope']}|{r['total_candidates']}|{r['successful_final_v5_mapping']}|{r['nonzero_score_candidates']}|{r['successful_final_v5_nonzero_candidates']}|{r['cross_source_conflicts_held']}|")
report=f'''# 籽粒候选最终原始MaizeMine映射

原文件：`{RAW}`，SHA256 `{input_hash[str(RAW)]}`。32927行、4列、**无表头**；第一行已保留。导出版本AGPv4_Zm00001d.2 → B73 Zm00001eb.1，唯一v4为31723、唯一v5为32290，完整重复行0。原始文件字节副本保存于inputs，未修改提供的文件。

在全部原始导出行上建立正反关系，不只在候选子集中判断唯一性。30,904候选中25,286满足原始导出严格双向一对一；其中57条与旧MaizeGDB表存在明确跨来源冲突，全部隔离。最终可交付v5候选**{len(accepted)}条**，其中非零评分**{int((~accepted.is_zero_score).sum())}条**。所有不明确或冲突关系的最终v5字段为空，原始候选关系及冲突原因保留。源表重复次数不等同关系多重性；本表无重复行。

{chr(10).join(lines)}

全部7,714个非零评分候选保留；23,190个零分候选单独标记is_zero_score并另存，未删去、未解释成阴性。相对旧23,329条映射的完整原始导出核对：{json.dumps(metadata['previous_23329_crosscheck_counts'],ensure_ascii=False)}，明细见audit。

主表：tables/MaizeGene_kernel_candidates_v5_final.csv；非零v5表：tables/MaizeGene_kernel_nonzero_candidates_v5_final.csv；全30,904候选及未映射关系、原Top100/500/1000均保留。字段含原始v4、最终v5、原评分、原排名、方法、已知种子标记、零分标记、映射状态、来源路径/哈希及发布版本。

统计表中的TopK是**原始全候选TopK，不补位**；另附MaizeGene_kernel_TopK_v5是映射成功子集的前K条，两者不混称。分数降序、同分原ID升序，固定K不扩展并列。所有TopK均无已知种子。原rank保留，v5子集名次另列rank_v5_mapped_candidates。

没有重新运行网络评分、传播、模型验证或训练；没有修改网站、Neo4j、花期和旧映射结果。评分及原排名逐值保持，原始输入前后哈希一致。映射的一对多、多对一、多对多及跨来源冲突均未强制选定目标。
'''
put(OUT/'final_mapping_report.md',report)
put(OUT/'code/kernel_map_original_MaizeMine.py',Path(__file__).read_bytes())
manifest=[]
for p in sorted(OUT.rglob('*')):
    if p.is_file() and p.name not in {'file_manifest.csv','SHA256SUMS.txt'}:manifest.append({'relative_path':str(p.relative_to(OUT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)})
put(OUT/'file_manifest.csv',pd.DataFrame(manifest).to_csv(index=False))
put(OUT/'SHA256SUMS.txt',''.join(r['sha256']+'  '+r['relative_path']+'\n' for r in manifest))
mirror=W.parent/'outputs/kernel_original_MaizeMine_final_20261125';mirror.mkdir(parents=True,exist_ok=True)
for p in [OUT/'final_mapping_report.md',OUT/'mapping_metadata.json',OUT/'mapping_counts_by_scope.csv',OUT/'file_manifest.csv',*list((OUT/'tables').glob('*.csv'))]:
    put(mirror/p.name,p.read_bytes());assert sha(mirror/p.name)==sha(p)
print(json.dumps({'candidate_status':counts,'final_mapped':len(accepted),'nonzero_total':int((~final.is_zero_score).sum()),'mapped_nonzero':int((~accepted.is_zero_score).sum()),'scopes':stats,'report':str(OUT/'final_mapping_report.md'),'mirror':str(mirror)},indent=2),flush=True)
