from pathlib import Path
from collections import defaultdict,Counter
import json,hashlib,re
import numpy as np,pandas as pd
from scipy import sparse
ROOT=Path(r'D:\cyq\maizeGene')
BASE=ROOT/'experiments/multi_trait_prediction_v1/kernel_development_INM_v1'
SRC=BASE/'candidate_ranking_20261125_v1'
OUT=BASE/'final_table_audit_20261125_v1'
W=Path(__file__).resolve().parent
for d in ['tables','audit','code']:(OUT/d).mkdir(exist_ok=True)
def put(p,s):
    b=s.encode('utf-8') if isinstance(s,str) else s
    if p.exists():
        if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
    else:
        with p.open('xb') as f:f.write(b)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def read(p,**kw):return pd.read_csv(p,float_precision='round_trip',**kw)
inputs={
 'all_nodes':SRC/'results/kernel_scores_all_network_nodes.csv',
 'candidates':SRC/'results/kernel_candidates_all.csv',
 'strict_v5':SRC/'results/kernel_candidates_b73v5_strict.csv',
 'mapping':SRC/'results/kernel_gene_id_mapping_all_nodes.csv',
 'official_bridge':ROOT/'data/maizegdb/supplementary/xref/B73v4_to_B73v5_official.tsv',
 'available_MaizeMine_derived_pairs':ROOT/'experiments/multi_trait_prediction_v1/flowering_reproduction/inputs/flowering_v5_strict_1to1_13546.csv',
 'seeds':BASE/'inputs/62kernel.txt',
}
initial_hashes={name:sha(p) for name,p in inputs.items()}
alln=read(inputs['all_nodes']);cand=read(inputs['candidates']);strict=read(inputs['strict_v5']);mapping=read(inputs['mapping'],keep_default_na=False)
known=set(inputs['seeds'].read_text(encoding='utf-8').splitlines())
assert len(alln)==30966 and len(cand)==30904 and len(strict)==23329 and len(known)==62
for frame in [alln,cand,strict,mapping]:
    assert frame.gene_id_original.notna().all() and frame.gene_id_original.is_unique
for frame in [alln,cand,strict]:
    assert np.isfinite(frame.association_score).all() and (frame.association_score>=0).all()
assert set(alln.loc[alln.is_known_seed,'gene_id_original'])==known
assert not set(cand.gene_id_original)&known and not cand.is_known_seed.any()
assert not set(strict.gene_id_original)&known and not strict.is_known_seed.any() and strict.gene_id_b73v5.is_unique
ordered=cand.sort_values(['association_score','gene_id_original'],ascending=[False,True],kind='mergesort')
assert list(ordered.gene_id_original)==list(cand.gene_id_original)
assert list(cand.candidate_rank)==list(range(1,30905))
score_lookup=alln.set_index('gene_id_original').association_score
assert np.array_equal(cand.association_score.to_numpy(),score_lookup.reindex(cand.gene_id_original).to_numpy())
assert np.array_equal(strict.association_score.to_numpy(),score_lookup.reindex(strict.gene_id_original).to_numpy())
existing_top_checks=[]
for K in [100,500,1000]:
    t=read(SRC/'results'/f'kernel_candidates_Top{K}.csv')
    assert len(t)==K and list(t.gene_id_original)==list(cand.head(K).gene_id_original) and not set(t.gene_id_original)&known
    existing_top_checks.append({'K':K,'count':len(t),'known_seed_count':0,'matches_full_candidate_prefix':True})

# Read-only structural check of existing sparse cache, not new network building/propagation.
A=sparse.load_npz(SRC/'cache/full_binary_undirected_no_selfloops.npz')
nodes=(SRC/'cache/node_order.txt').read_text().splitlines()
assert A.shape==(30966,30966) and A.nnz==6309678 and A.has_canonical_format
diag_nonzero=int(np.count_nonzero(A.diagonal()));assert diag_nonzero==0
cached_degree=np.asarray(A.sum(axis=1)).ravel()
assert np.array_equal(cached_degree,alln.set_index('gene_id_original').degree_no_selfloops.reindex(nodes).to_numpy())
del A

# Full original official bridge reciprocity is rechecked; no ambiguous target chosen.
fwd=defaultdict(set);rev=defaultdict(set)
for line in inputs['official_bridge'].read_text(encoding='utf-8-sig').splitlines():
    fields=line.split('\t');assert len(fields)==2
    for target in fields[1].split(','):
        target=target.strip()
        if target and target not in {'NA','-'}:fwd[fields[0]].add(target);rev[target].add(fields[0])
counter=read(inputs['available_MaizeMine_derived_pairs'],usecols=['gene_id_v4','gene_id_v5','mapping_status','mapping_source','source_v4_release','target_v5_release'],keep_default_na=False)
assert len(counter)==13546
mf=defaultdict(set);mr=defaultdict(set)
for r in counter.itertuples(index=False):mf[r.gene_id_v4].add(r.gene_id_v5);mr[r.gene_id_v5].add(r.gene_id_v4)
cross=[]
for r in strict.itertuples(index=False):
    g=r.gene_id_original;v5=r.gene_id_b73v5
    internal_ok=fwd[g]=={v5} and rev[v5]=={g}
    mine=mf[g];reverse=mr[v5]
    if len(mine)>1 or len(reverse)>1:
        result='unverifiable';detail='ambiguous_available_counterpart_no_target_selected'
    elif mine:
        if mine=={v5} and reverse=={g}:result='consistent';detail='same_pair_in_both_existing_tables'
        else:result='inconsistent';detail='forward_pair_disagreement'
    elif reverse:
        result='inconsistent';detail='reverse_pair_disagreement'
    else:result='unverifiable';detail='not_covered_by_available_MaizeMine_derived_subset'
    if not internal_ok:result='unverifiable';detail='original_bridge_reciprocity_not_reconfirmed'
    cross.append({'gene_id_original':g,'gene_id_b73v5_original_bridge':v5,'original_candidate_rank':int(r.candidate_rank),'association_score':r.association_score,'bridge_recheck_consistent':internal_ok,'maizemine_crosscheck_result':result,'crosscheck_detail':detail,'MaizeMine_v5_targets_for_v4':'|'.join(sorted(mine)),'MaizeMine_v4_sources_for_original_v5':'|'.join(sorted(reverse)),'counterpart_file':str(inputs['available_MaizeMine_derived_pairs']),'counterpart_is_derived_not_raw_export':True,'raw_MaizeMine_export_located':False})
cross=pd.DataFrame(cross)
counts={k:int(v) for k,v in cross.maizemine_crosscheck_result.value_counts().items()}
assert counts=={'consistent':12411,'unverifiable':10902,'inconsistent':16},counts
put(OUT/'audit/mapping_crosscheck_23329.csv',cross.to_csv(index=False,float_format='%.17g'))
for result,part in cross.groupby('maizemine_crosscheck_result'):
    put(OUT/'audit'/f'mapping_{result}.csv',part.to_csv(index=False,float_format='%.17g'))

cross_short=cross[['gene_id_original','maizemine_crosscheck_result','crosscheck_detail']]
def enrich(frame):
    out=frame.rename(columns={'candidate_rank':'original_candidate_rank','method':'method_name'}).copy()
    cols=['gene_id_original','gene_id_b73v5','mapping_status','mapping_source_path','mapping_source_sha256']
    out=out.merge(mapping[cols].rename(columns={'gene_id_b73v5':'gene_id_b73v5_original_bridge'}),on='gene_id_original',validate='one_to_one')
    out=out.merge(cross_short,on='gene_id_original',how='left',validate='one_to_one')
    out['maizemine_crosscheck_result']=out.maizemine_crosscheck_result.fillna('not_applicable_original_mapping_not_strict')
    out['crosscheck_detail']=out.crosscheck_detail.fillna('original_non_strict_or_unmapped_relationship_retained_no_target_selected')
    out['gene_id_v4']=np.where(out.gene_id_system=='AGPv4',out.gene_id_original,'')
    out['gene_id_b73v5']=np.where(out.maizemine_crosscheck_result=='consistent',out.gene_id_b73v5_original_bridge,'')
    out['mapping_source']='MaizeGDB_local_official_bridge;crosscheck_with_existing_MaizeMine_derived_pairs'
    out['MaizeMine_raw_export_available']=False
    out['mapping_pair_review_required']=out.maizemine_crosscheck_result!='consistent'
    out['mapping_verification_level']=np.where(out.maizemine_crosscheck_result=='consistent','two_existing_tables_agree_raw_MaizeMine_export_unavailable','pending_or_conflicting_not_assigned_in_final_v5_field')
    out['has_nonzero_association']=out.association_score>0
    out['score_type']='network_association_score_not_probability'
    return out
final=enrich(cand)
final['rank']=final.original_candidate_rank.astype(int)
final['rank_scope']='all_original_nonseed_candidates'
final['tie_size_in_rank_scope']=final.groupby('association_score').association_score.transform('size')
final['tie_rank_min_in_scope']=final.groupby('association_score')['rank'].transform('min')
final['tie_rank_max_in_scope']=final.groupby('association_score')['rank'].transform('max')
first=['gene_id_original','gene_id_v4','gene_id_b73v5','association_score','rank','original_candidate_rank','method_name','is_known_seed','mapping_status','maizemine_crosscheck_result','mapping_source']
final=final[first+[c for c in final if c not in first]]
verified=final[final.maizemine_crosscheck_result=='consistent'].copy()
verified=verified.sort_values(['association_score','gene_id_original'],ascending=[False,True],kind='mergesort').reset_index(drop=True)
verified['rank']=np.arange(1,len(verified)+1)
verified['rank_scope']='v5_pair_agreement_candidate_subset'
verified['tie_size_in_rank_scope']=verified.groupby('association_score').association_score.transform('size')
verified['tie_rank_min_in_scope']=verified.groupby('association_score')['rank'].transform('min')
verified['tie_rank_max_in_scope']=verified.groupby('association_score')['rank'].transform('max')
assert len(verified)==12411 and verified.gene_id_b73v5.is_unique and (verified.gene_id_b73v5!='').all()
assert not set(verified.gene_id_original)&known and np.isfinite(verified.association_score).all()
put(OUT/'tables/kernel_candidates_all_audited.csv',final.to_csv(index=False,float_format='%.17g'))
put(OUT/'tables/MaizeGene_kernel_candidates_v5_pair_agreement.csv',verified.to_csv(index=False,float_format='%.17g'))
put(OUT/'tables/kernel_known62_seeds_audited.csv',enrich(alln[alln.is_known_seed]).to_csv(index=False,float_format='%.17g'))
put(OUT/'tables/kernel_candidates_mapping_pending.csv',final[final.mapping_pair_review_required].to_csv(index=False,float_format='%.17g'))
topmeta=[]
for label,frame,prefix in [('all_original_candidates',final,'kernel_all_candidates'),('v5_pair_agreement_subset',verified,'MaizeGene_kernel_v5')]:
    for K in [100,500,1000]:
        top=frame.head(K);assert len(top)==K and not set(top.gene_id_original)&known
        put(OUT/'tables'/f'{prefix}_Top{K}.csv',top.to_csv(index=False,float_format='%.17g'))
        score=float(top.association_score.iloc[-1]);tie=frame[frame.association_score==score]
        topmeta.append({'universe':label,'K':K,'count':K,'known_seed_count':0,'boundary_score':score,'boundary_tie_size':len(tie),'selected_boundary_ties':int((top.association_score==score).sum()),'tie_rule':'score descending, original v4/networkID ascending; do not expandK for ties'})
put(OUT/'audit/TopK_audit.csv',pd.DataFrame(topmeta).to_csv(index=False,float_format='%.17g'))
tie_groups=final.groupby('association_score').agg(count=('gene_id_original','size'),rank_min=('rank','min'),rank_max=('rank','max')).reset_index().sort_values('association_score',ascending=False)
put(OUT/'audit/rank_tie_groups.csv',tie_groups.to_csv(index=False,float_format='%.17g'))
summary={'state':'COMPLETED_RESULT_AUDIT_AND_TABLE_ASSEMBLY','no_network_propagation_or_100_validation_repeated':True,'source_rows_unchanged':True,'raw_MaizeMine_export_located':False,'available_crosscheck_source':str(inputs['available_MaizeMine_derived_pairs']),'available_crosscheck_source_kind':'existing13546-row derived prediction table with user-exported-official-MaizeMine mapping_source, not raw genes_to_alias_ids.csv','counterpart_v4_unique':counter.gene_id_v4.nunique()==len(counter),'counterpart_v5_unique':counter.gene_id_v5.nunique()==len(counter),'original23329_bridge_pairs_reconfirmed':int(cross.bridge_recheck_consistent.sum()),'MaizeMine_derived_pair_crosscheck_counts':counts,'conflict_detail_counts':{k:int(v) for k,v in cross[cross.maizemine_crosscheck_result=='inconsistent'].crosscheck_detail.value_counts().items()},'valid_candidate_records':len(final),'AGPv4_candidate_records':int((final.gene_id_system=='AGPv4').sum()),'nonzero_score_candidates':int(final.has_nonzero_association.sum()),'zero_score_candidates':int((final.association_score==0).sum()),'v5_pair_agreement_candidate_records':len(verified),'v5_pair_agreement_nonzero_score_candidates':int(verified.has_nonzero_association.sum()),'duplicate_original_IDs':0,'duplicate_v5_IDs_in_pair_agreement_table':0,'missing_or_nonfinite_score_count':0,'known_seeds_in_candidates_or_TopK':0,'selfloops_in_existing_score_graph':diag_nonzero,'degree_columns_agree_with_existing_cached_graph':True,'exact_score_tied_groups_gt1':int((tie_groups['count']>1).sum()),'rows_in_exact_score_ties':int(tie_groups.loc[tie_groups['count']>1,'count'].sum()),'positive_score_tied_groups_gt1':int(((tie_groups.association_score>0)&(tie_groups['count']>1)).sum()),'TopK':topmeta,'tie_rule':'Keep original64bit score, descending, then ascending original Gene ID. No rounding-based tie merging.','v5_rank_scope':'rank refers to12411 pair-agreement subset; original_candidate_rank retained, not equivalent to whole-network TopK.','provenance_limit':'No direct raw MaizeMine export replay. Pair agreement only against available derived subset.16 conflicts quarantined;10902 uncovered strict mappings remain pending. No ambiguous relationship selected.','input_hashes':{k:{'path':str(v),'sha256':initial_hashes[k]} for k,v in inputs.items()}}
assert all(sha(p)==initial_hashes[k] for k,p in inputs.items())
put(OUT/'audit/result_audit_summary.json',json.dumps(summary,indent=2,ensure_ascii=False))
put(OUT/'audit/search_scope_addendum.json',json.dumps({'note':'Initial search listed kernel derived tables despite intended directory pruning due lowercase comparison mismatch. Those rows were explicitly excluded as independent sources during review. No rescan or model run was made.','accepted_comparison_table':str(inputs['available_MaizeMine_derived_pairs']),'raw_export':'genes_to_alias_ids.csv not located in project or exact known download/workspace paths checked.','comparison_is_partial_secondary_evidence':True},indent=2))
report=f'''# 籽粒候选最终表审计

本轮仅复用candidate_ranking_20261125_v1；没有重新计算评分/传播或100次验证，没有修改原模型、花期、网站、Neo4j。

## 映射核对

- 现有23,329条严格映射与原MaizeGDB官方桥接表再次核对：23,329一致，未发现反向非唯一或源表缺失。
- 新定位`flowering_reproduction/inputs/flowering_v5_strict_1to1_13546.csv`，13,546对v4/v5均在该表内唯一；mapping_source注明源于用户导出的MaizeMine genes_to_alias_ids.csv。**它是派生预测表，原始导出文件尚未定位，不能宣称完成原始官方导出的直接独立核验。**
- 按这一现有MaizeMine派生对应集核对23,329条：**一致12,411；冲突16；未覆盖、无法核实10,902**。冲突分类：{json.dumps(summary['conflict_detail_counts'],ensure_ascii=False)}。逐条关系见audit/mapping_crosscheck_23329.csv及mapping_inconsistent.csv；未选取任何冲突或歧义目标。
- 最终v5对照一致表只纳入12,411条；其余映射的原MaizeGDB建议值保存在gene_id_b73v5_original_bridge，最终gene_id_b73v5留空。10,902条未覆盖记录不能按“无冲突”视为已证实一致。原有非严格关系也未升级。

## 候选与结构检查

有效候选记录30,904，其中AGPv4基因30,594，其他原网络ID310；分数>0有7,714，零分23,190。**零分记录只为保持全量，不代表有直接邻居关联支持。**ID重复0、评分缺失/NaN/Inf 0；原评分逐值未变。62种子单列，待预测候选及所有TopK中种子数均0。

复用已有CSR检查：对角非零0，度数列与现有缓存一致；未重新构建网络。原图2,634自环在评分缓存中已去除，未发现自环处理异常。

存在{summary['exact_score_tied_groups_gt1']}个多记录精确并列组（含23,190条零分大并列），不对原分数四舍五入。规则：**分数降序，精确同分按原v4/网络ID升序，TopK固定K条、不扩展并列。**

## 最终表

- tables/kernel_candidates_all_audited.csv：30,904条全候选，保留原排名、所有源关系与核对状态。
- tables/MaizeGene_kernel_candidates_v5_pair_agreement.csv：12,411条双表对应一致的v5候选；原始v4、v5、关联分数、方法、原候选排名、当前子集排名、映射来源和种子标记齐全。原始MaizeMine导出仍待补齐，表中有验证层级字段，不能误标为已直接核验原始导出。
- 两套Top100/500/1000均输出，数量严格100/500/1000，已知种子0。一套沿用30,904原候选空间；另一套在12,411对应一致子集内排序。后者rank是该子集内名次，original_candidate_rank仍保留，两套TopK不可混称。
- tables/kernel_candidates_mapping_pending.csv：所有非一致、无法核实及原本非严格的关系保留；最终v5字段为空，原建议值及来源不丢失。
- tables/kernel_known62_seeds_audited.csv：单列62种子。

所有表明确score_type为network_association_score_not_probability。无新参数、无新模型；源文件执行前后哈希一致。完整统计、输入哈希与TopK并列边界见audit/result_audit_summary.json和TopK_audit.csv。
'''
put(OUT/'final_table_audit_report.md',report)
put(OUT/'code/kernel_final_table_audit.py',Path(__file__).read_bytes())
put(OUT/'code/kernel_find_maizemine_export.py',(W/'kernel_find_maizemine_export.py').read_bytes())
put(OUT/'final_table_metadata.json',json.dumps({'source_run':str(SRC),'final_table_status':'schema_valid_existing_table_pair_agreement_raw_MaizeMine_export_unavailable','counts':{'all_candidates':30904,'pair_agreement_v5':12411,'mapping_conflicts_quarantined':16,'strict_bridge_mappings_unverifiable_by_available_counterpart':10902},'rank_rule':summary['tie_rule'],'v5_rank_scope':summary['v5_rank_scope'],'score_definition_unchanged':'Degree_normalized_neighbor; network association, not probability','mapping_sources':summary['input_hashes'],'unknown_not_false':True,'tables_have_utf8_encoding_without_BOM':True},indent=2,ensure_ascii=False))
manifest=[]
for p in sorted(OUT.rglob('*')):
    if p.is_file() and p.name not in {'file_manifest.csv','SHA256SUMS.txt'}:manifest.append({'relative_path':str(p.relative_to(OUT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)})
put(OUT/'file_manifest.csv',pd.DataFrame(manifest).to_csv(index=False))
put(OUT/'SHA256SUMS.txt',''.join(r['sha256']+'  '+r['relative_path']+'\n' for r in manifest))
mirror=W.parent/'outputs/kernel_final_table_audit_20261125'
for p in [OUT/'final_table_audit_report.md',OUT/'final_table_metadata.json',OUT/'audit/result_audit_summary.json',OUT/'audit/mapping_inconsistent.csv',OUT/'file_manifest.csv',*list((OUT/'tables').glob('*.csv'))]:
    put(mirror/p.name,p.read_bytes())
print(json.dumps({k:summary[k] for k in ['MaizeMine_derived_pair_crosscheck_counts','valid_candidate_records','nonzero_score_candidates','v5_pair_agreement_candidate_records','v5_pair_agreement_nonzero_score_candidates','exact_score_tied_groups_gt1','positive_score_tied_groups_gt1','conflict_detail_counts']},indent=2),flush=True)
print(str(OUT/'final_table_audit_report.md'),flush=True)
