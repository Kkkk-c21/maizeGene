# RAG gene ranking v2

{
  "state": "COMPLETE_FIXED_HYBRID_RETRIEVAL_NO_INM_FUSION",
  "gene_count": 44303,
  "explicit_literature_bonus_removed": true,
  "full_newGemma_embeddings_generated": 0,
  "independent_BM25_indexes_built": [
    "GO",
    "domain",
    "expression"
  ],
  "pilot20_passed": true,
  "evidence_coverage": {
    "GO": 30337,
    "domain": 27512,
    "expression": 26328
  },
  "query_positive_evidence": {
    "GO": 1799,
    "domain": 152,
    "expression": 26328
  },
  "InterPro_ID_genes": 26805,
  "Pfam_only_genes": 707,
  "grain_FPKM_observations": 104849,
  "grain_missing_cells": 116666,
  "upstream_expression_origin_unconfirmed": true,
  "Top20_Top50_A0_A1_overlap": {
    "20": 3,
    "50": 13,
    "100": 25,
    "500": 112
  },
  "head_composition": [
    {
      "method": "A0",
      "K": 20,
      "paper_mention_genes": 0,
      "GO_available": 20,
      "domain_available": 13,
      "grain_expression_available": 19,
      "all5grain_tissues": 11,
      "GO_query_matches": 13,
      "domain_query_matches": 0,
      "expression_query_matches": 19
    },
    {
      "method": "A0",
      "K": 50,
      "paper_mention_genes": 0,
      "GO_available": 46,
      "domain_available": 36,
      "grain_expression_available": 47,
      "all5grain_tissues": 31,
      "GO_query_matches": 24,
      "domain_query_matches": 0,
      "expression_query_matches": 47
    },
    {
      "method": "A0",
      "K": 100,
      "paper_mention_genes": 1,
      "GO_available": 92,
      "domain_available": 78,
      "grain_expression_available": 91,
      "all5grain_tissues": 63,
      "GO_query_matches": 37,
      "domain_query_matches": 2,
      "expression_query_matches": 91
    },
    {
      "method": "A0",
      "K": 500,
      "paper_mention_genes": 4,
      "GO_available": 460,
      "domain_available": 395,
      "grain_expression_available": 472,
      "all5grain_tissues": 323,
      "GO_query_matches": 106,
      "domain_query_matches": 6,
      "expression_query_matches": 472
    },
    {
      "method": "A1",
      "K": 20,
      "paper_mention_genes": 0,
      "GO_available": 20,
      "domain_available": 18,
      "grain_expression_available": 20,
      "all5grain_tissues": 15,
      "GO_query_matches": 17,
      "domain_query_matches": 5,
      "expression_query_matches": 20
    },
    {
      "method": "A1",
      "K": 50,
      "paper_mention_genes": 0,
      "GO_available": 50,
      "domain_available": 46,
      "grain_expression_available": 50,
      "all5grain_tissues": 37,
      "GO_query_matches": 44,
      "domain_query_matches": 8,
      "expression_query_matches": 50
    },
    {
      "method": "A1",
      "K": 100,
      "paper_mention_genes": 0,
      "GO_available": 100,
      "domain_available": 91,
      "grain_expression_available": 100,
      "all5grain_tissues": 75,
      "GO_query_matches": 88,
      "domain_query_matches": 14,
      "expression_query_matches": 100
    },
    {
      "method": "A1",
      "K": 500,
      "paper_mention_genes": 6,
      "GO_available": 494,
      "domain_available": 466,
      "grain_expression_available": 467,
      "all5grain_tissues": 355,
      "GO_query_matches": 469,
      "domain_query_matches": 33,
      "expression_query_matches": 467
    }
  ],
  "common_INM_strict_IDs_retained": 25229,
  "posthoc_known62_NOT_prediction_Recall": {
    "A0": {
      "20": 0,
      "50": 0,
      "100": 2,
      "500": 3
    },
    "A1": {
      "20": 0,
      "50": 0,
      "100": 1,
      "500": 5
    }
  },
  "literature_text_still_implicit_in_oldcard_vectors": true,
  "no_fusion_score_or_ranking": true,
  "missing_score_policy": "neutral0.5, notFPKM0; groupbiasaudit required, availabilitynotprovenirrelevant",
  "fusion_readiness": "TechnicalID/data readiness for exploratory experiment; independentpredictionvalidity andexpressionorigin remainunconfirmed; A1notdeclaredsuperior basedknown62"
}

This is actual retrieval integration, notCSV-only enrichment. ExistingA0scores reused. Source-richGO/domain/observedgraintexts are stored perv5gene and independently indexed byBM25. Sources/IDs/missingmarkers/limitations/PMIDs areNOT indexed; numericFPKM enters an additional within-tissuepercentile component. Gene-card neuralvectors are unchanged. Newindexcounts are sparselexicalpostings, NOT newEmbeddingGemmaembeddings. Pilot20passedbeforefullindexes.

A1=.5Pcard+.2PGO+.2Pdomain+.1(.5Pexpressiontext+.5Pexpressionvalues). Percentilesareaverageascendingranks,missingfieldscore.5. ActualFPKMNAisnever0. Neutralmissingisaconvention,notproof ofnoavailabilitybias; inspectaudit/missing_evidence_rank_strata.csv. Expressionabundanceisnotkernel-specificityorfunction. Originalv4provenanceabsentfor104849records. NoLiteraturebonus, butoldcardvectorsretainembeddedPMIDtitletext. No claim thoseimplicitfeatureswereerased. Unreviewedpapermentionsdisplayonly. Allscores/ranks areknown-knowledgeretrieval, notindependentunknown-functionperformance. Fixedqueryexpansionandweightsfrozenbeforepilot; no62-basedtuning. CurrentA0baseline remainsvalidcomparison; A1isnotdeclaredoptimal.

All44303genesand25229strictINMcommonIDsretained. NoINMscoreusedintheRAGformula. CommonidentitytablecontainsRAGscoresonly,notfusion. Originalvectors/indexes/backend/oldrankingshashunchanged. NoLLMqueries,models,server,Neo4j,websiteorjxcgjoperations.
