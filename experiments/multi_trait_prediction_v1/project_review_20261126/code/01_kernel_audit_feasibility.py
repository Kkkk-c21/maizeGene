from common import *
O=M/'kernel_rag_inm_validation_v1';(O/'audit').mkdir(exist_ok=True)
F=M/'kernel_rag_inm_fusion_v1';prior=json.loads((F/'audit/independent_final_checks.json').read_text(encoding='utf-8'));assert prior['status']=='PASS'
put(F/'task_status.md','# 任务一：完成，直接复用\n\n既有独立审计全部通过，25,229个共同候选的RRF、ID、分数、并列及TopK一致。未重建融合。详见fusion_audit_summary_zh.md及audit/independent_final_checks.json。权重变化导致Top50更换50%，表达覆盖偏差仍存在。\n')
seed=pd.read_csv(K/'kernel_evidence_reranking_v2/recovered_run_20261125_v3/audit/seed_feature_links.csv',keep_default_na=False)
splits=json.loads((K/'candidate_ranking_20261125_v1/validation/splits_100.json').read_text(encoding='utf-8'));assert len(splits)==100
map4=dict(zip(seed.gene_id_original,seed.gene_id_b73v5));allseed=set(seed.gene_id_original);v5s=set(seed.gene_id_b73v5)-{''}
rows=[]
for d in card_reader():
 if d.get('geneId') in v5s:
  text=d.get('text','');hits=[l for l in text.splitlines() if re.search(r'kernel|endosperm|embryo|aleurone|seed\s+(?:development|maturation|dormancy)|grain',l,re.I)]
  rows.append({'gene_id_v5':d['geneId'],'card_target_related_text':bool(hits),'PMID_in_card':'PMID:' in text,'target_related_lines':'\n'.join(hits),'interpretation':'lexical risk screen, not causal evidence or proof all leakage removed'})
assert len(rows)==len(v5s)
csv(O/'audit/known_seed_card_leakage_screen.csv',pd.DataFrame(rows))
fold=[]
for s in splits:
 tr=set(s['train_ids']);te=set(s['test_ids']);assert len(tr)==45 and len(te)==17 and not tr&te and tr|te==allseed
 missing=[g for g in te if not map4[g]]
 fold.append({'repeat':s['repeat'],'train_positive':45,'test_positive':17,'strict_mapped_test':17-len(missing),'unmapped_test':len(missing),'unmapped_test_v4':'|'.join(sorted(missing)),'test_in_final_fusion':0,'per_fold_network_candidates':30966-45})
csv(O/'audit/fold_mapping_and_candidate_coverage.csv',pd.DataFrame(fold));csv(O/'audit/known62_mapping.csv',seed)
status={'state':'BLOCKED_STRICT_FUSION_VALIDATION_LEAKAGE_AND_UNIVERSE','known_positive':62,'strict_mapped_seed_count':len(v5s),'unmapped_seed_count':62-len(v5s),'cards_with_target_related_lines':sum(x['card_target_related_text'] for x in rows),'cards_with_PMID':sum(x['PMID_in_card'] for x in rows),'folds_checked':100,'train_test_counts':'45/17 each','test_seed_in_final25229':0,'current_final_table_legal_holdout_test_genes':0,'strict_fold_RAG_features_available':False,'network_existing_fold_logic':'full network and training45 only, prior audited caches reusable; no rerun','target_information_risk':'fixed old card vectors may contain seed functional conclusions and PMID titles; GO/domain/grain evidence also knowledge contaminated; lexical screening cannot certify target-free','metrics_not_reported':['fusion Recall@20/50/100/500/1000','fusion AP','fusion accuracy'],'minimum_next_work':['construct heldout-target-masked or temporally/source-independent card and GO/domain/paper evidence','retain all17 heldout genes in fold-specific universe; explicitly handle unmapped IDs','reuse existing per-fold N scores and fixedRRF, not finalnonseedCSV'],'no_model_run':True}
js(O/'validation_feasibility.json',status)
put(O/'task_status.md','# 任务二：严格融合验证阻塞，审计完成\n\n'+json.dumps(status,ensure_ascii=False,indent=2)+'\n\n不能用静态全基因RAG与排除62种子的最终CSV声称留出性能。本轮不重建全部Embedding，不生成融合Recall。各轮17基因及映射情况见audit。继续独立TBN任务。\n')
print(json.dumps(status,ensure_ascii=False,indent=2),flush=True)
