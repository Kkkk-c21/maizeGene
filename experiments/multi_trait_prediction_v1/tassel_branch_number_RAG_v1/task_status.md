# 任务五：独立TBN检索排序完成

{
  "state": "COMPLETE_TBN_KNOWN_KNOWLEDGE_RAG_RETRIEVAL",
  "genes": 44303,
  "existing_gene_vectors_rebuilt": 0,
  "query_encoding_calls": 1,
  "GO_available_genes": 30337,
  "domain_available_genes": 27512,
  "GO_TBN_context_query_positive": 47,
  "domain_TBN_context_query_positive": 0,
  "TBN_expression_available": 0,
  "papers_index": 71767,
  "papers_retrieved": 1000,
  "genes_with_automatic_paper_mentions": 210,
  "gene_paper_pairs": 352,
  "reviewed_functional_evidence": 0,
  "known_positive_strict_mapped": 53,
  "known_control_strict_mapped": 59,
  "knownpositive_knowledge_TopK_counts": {
    "20": 1,
    "50": 5,
    "100": 6,
    "500": 14,
    "1000": 18
  },
  "label_source_publication_in_retrieved_Top1000": true,
  "head_coverage": [
    {
      "K": 20,
      "A0_A1_intersection": 1,
      "A1_GO_available": 20,
      "A1_domain_available": 20,
      "A1_expression_available": 0,
      "A1_with_auto_paper": 3
    },
    {
      "K": 50,
      "A0_A1_intersection": 30,
      "A1_GO_available": 46,
      "A1_domain_available": 46,
      "A1_expression_available": 0,
      "A1_with_auto_paper": 8
    },
    {
      "K": 100,
      "A0_A1_intersection": 81,
      "A1_GO_available": 95,
      "A1_domain_available": 85,
      "A1_expression_available": 0,
      "A1_with_auto_paper": 11
    },
    {
      "K": 500,
      "A0_A1_intersection": 485,
      "A1_GO_available": 474,
      "A1_domain_available": 426,
      "A1_expression_available": 0,
      "A1_with_auto_paper": 21
    }
  ],
  "strict_prediction_validation_complete": false,
  "INM_scores_used_in_RAG": false,
  "expression_missing_preserved": true,
  "old_card_known_function_literature_not_removed": true
}

A1沿用固定权重，表达项为全体相同0.5中性分数，不冒称已使用TBN表达。没有采用籽粒表达、INM分数或文献加分。GO/结构域限定花序/雄穗/小穗/分枝分生组织文字上下文，仍属辅助注释。文献只保留标题摘要可追溯片段，缺少全文段落和审校实验功能证据。原卡片可能已有目标答案，因此这里只是已有知识检索。
