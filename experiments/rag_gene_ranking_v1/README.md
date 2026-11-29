# RAG gene ranking v1 — known-knowledge retrieval prototype

{
  "state": "RETRIEVAL_AND_KNOWN_KNOWLEDGE_RANKING_COMPLETE",
  "fixed_query": "maize kernel development and seed development",
  "gene_vectors_reused": 44303,
  "paper_index_reused": 71767,
  "papers_retrieved": 1000,
  "papers_with_at_least1attributable_gene": 67,
  "genes_with_attributable_retrieved_paper": 90,
  "distinct_gene_paper_links": 100,
  "unconfirmed_mentions_not_assigned": 24,
  "reviewed_functional_evidence_count": 0,
  "audit20_genes_with_paper": 10,
  "audit20_identity_gate": true,
  "card_input_field_counts": {
    "indexed_GO_text": 30337,
    "indexed_expression_text": 30485,
    "indexed_explicit_InterPro_description": 0,
    "indexed_PMID_title_text": 24624
  },
  "score_rule": "0.8*max(0,gene_card_cosine)+0.2*literature_relevance; fixed prior prototype weights, never optimized on known62; max prevents repeated-paper count inflation",
  "known62_only_posthoc": {
    "strict_v5_links": 60,
    "unmapped": 2,
    "TopK_counts_not_predictive_Recall": {
      "20": 4,
      "50": 8,
      "100": 13,
      "500": 16,
      "1000": 18
    }
  },
  "no_N_NF_comparison": true,
  "no_remote_Neo4j_website_operations": true,
  "query_encoding_calls": 1
}

Audit20 table: examples/audit20_summary.md; complete quotes/identity sources inCSV. Identity attribution gate is not biological functional validation. Paper vectors represent existing embedding_text documents; generic mentions,annotation-method PMIDtitles,and same-paper multiple genes do not prove kernel function. Full evidence trace and unresolved associations retained. InterPro in a paper title is not counted as an indexed protein-domain description. Expression coverage means some indexed tissue description, not complete kernel-stage coverage.

Weights0.8/0.2 fixed before query and anyknown62read. Literature feature is maxquerycosine over attributable distinct retrieved publications, no paper-count or reviewed-statusboost. MissingL=0means no attributable retrieval, not biological negative. Canonical identifiers and globallyunique sourced aliases only; old-IDambiguities never forced. Possible non-maize gene name mentions/indirect comparisons remain automatic-only; full sentence-level review is stillneeded.

Existing vectors/index/backend files hashed unchanged. CPUquery only,temporarylocalhostencoder stopped after one query; no fullgeneembedding,rereankingmodel,LLMgeneration,training,server,Neo4j,websiteorjxcgjchanges. No direct comparison toINMholdoutRecall; gene cards/papers may encode known62conclusions. Missing future work: fulltext/paragraph-level evidence andspecies-context resolution,expandedvalidated aliases,reviewedgene-traitstudy evidence,independent temporal/source evaluation.
