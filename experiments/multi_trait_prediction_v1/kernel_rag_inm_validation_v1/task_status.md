# 任务二：严格融合验证阻塞，审计完成

{
  "state": "BLOCKED_STRICT_FUSION_VALIDATION_LEAKAGE_AND_UNIVERSE",
  "known_positive": 62,
  "strict_mapped_seed_count": 60,
  "unmapped_seed_count": 2,
  "cards_with_target_related_lines": 47,
  "cards_with_PMID": 55,
  "folds_checked": 100,
  "train_test_counts": "45/17 each",
  "test_seed_in_final25229": 0,
  "current_final_table_legal_holdout_test_genes": 0,
  "strict_fold_RAG_features_available": false,
  "network_existing_fold_logic": "full network and training45 only, prior audited caches reusable; no rerun",
  "target_information_risk": "fixed old card vectors may contain seed functional conclusions and PMID titles; GO/domain/grain evidence also knowledge contaminated; lexical screening cannot certify target-free",
  "metrics_not_reported": [
    "fusion Recall@20/50/100/500/1000",
    "fusion AP",
    "fusion accuracy"
  ],
  "minimum_next_work": [
    "construct heldout-target-masked or temporally/source-independent card and GO/domain/paper evidence",
    "retain all17 heldout genes in fold-specific universe; explicitly handle unmapped IDs",
    "reuse existing per-fold N scores and fixedRRF, not finalnonseedCSV"
  ],
  "no_model_run": true
}

不能用静态全基因RAG与排除62种子的最终CSV声称留出性能。本轮不重建全部Embedding，不生成融合Recall。各轮17基因及映射情况见audit。继续独立TBN任务。
