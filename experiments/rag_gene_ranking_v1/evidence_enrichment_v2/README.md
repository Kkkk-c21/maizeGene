# RAG evidence enrichment v2

{
  "RAG_genes": 44303,
  "domain_or_family_genes": 27512,
  "InterPro_ID_genes": 26805,
  "Pfam_only_no_InterPro_ID_genes": 707,
  "gene_domain_unique_pairs": 37230,
  "domain_transcript_records": 73786,
  "grain_expression_any_gene": 26328,
  "grain_expression_all5_gene": 14953,
  "grain_observations": 104849,
  "grain_missing_cells": 116666,
  "reported_zero_FPKM_cells": 0,
  "tissue_coverage": [
    {
      "tissue_ID": "EXPR:Embryo 20 DAP",
      "tissue": "Embryo",
      "DAP": 20,
      "unit": "FPKM",
      "observed_genes": 22910,
      "missing_genes": 21393
    },
    {
      "tissue_ID": "EXPR:Embryo 38 DAP",
      "tissue": "Embryo",
      "DAP": 38,
      "unit": "FPKM",
      "observed_genes": 22314,
      "missing_genes": 21989
    },
    {
      "tissue_ID": "EXPR:Endosperm 12 DAP",
      "tissue": "Endosperm",
      "DAP": 12,
      "unit": "FPKM",
      "observed_genes": 21032,
      "missing_genes": 23271
    },
    {
      "tissue_ID": "EXPR:Endosperm Crown 27 DAP",
      "tissue": "Endosperm Crown",
      "DAP": 27,
      "unit": "FPKM",
      "observed_genes": 16470,
      "missing_genes": 27833
    },
    {
      "tissue_ID": "EXPR:Pericarp/Aleurone 27 DAP",
      "tissue": "Pericarp/Aleurone",
      "DAP": 27,
      "unit": "FPKM",
      "observed_genes": 22123,
      "missing_genes": 22180
    }
  ],
  "expression_origin_status_counts": {
    "optional_original_ID_absent": 104849
  },
  "indexed_GO_text_genes": 30337,
  "indexed_expression_any_tissue_text_genes": 30485,
  "indexed_InterPro_text_genes": 0,
  "card_PMID_reference_genes": 24624,
  "card_PMID_gene_pairs": 79578,
  "card_PMID_reference_genes_with_publication_in_index": 21434,
  "current_query_automatic_paper_genes": 89,
  "current_query_automatic_gene_paper_links": 99,
  "text_cues_NOT_reviewed_evidence": {
    "ordinary_mention_no_function_inference": 37,
    "functional_wording_candidate_requires_review": 35,
    "experiment_wording_candidate_requires_review": 27
  },
  "reviewed_functional_association_genes": 0,
  "reviewed_experimental_validation_genes": 0,
  "InterPro_not_newly_encoded": true,
  "fusion_IDs": {
    "strict_intersection": 25229,
    "RAG_only": 19074,
    "INM_strict_only": 0,
    "INM_original_unresolved": 5675,
    "intersection_nonzero_original_N_score": 6869,
    "intersection_zero_original_N_score": 18360,
    "unresolved_status_counts": {
      "no_AGPv4_alias_in_original_export": 3644,
      "many_to_one": 823,
      "one_to_many": 787,
      "non_AGPv4_network_ID": 310,
      "cross_source_conflict_quarantined": 57,
      "many_to_many_ambiguous": 54
    }
  },
  "no_fusion_ranking_computed": true,
  "baseline_rank_unchanged": true
}

Score diagnosis:
{
  "normalization": "Query/document vectors L2-normalized, then cosine; raw cosine scores NOT percentile/minmax/zscore normalized. Negative cosine clipped0 in fixed score (actual cardnegative count0).",
  "weights": [
    0.8,
    0.2
  ],
  "missing_literature_zero_semantics": "No attributable paper in fixedTop1000, NOT negative biology; numerically gives no literature bonus",
  "paper_gene_rank_gain_median": 10546.0,
  "paper_gene_rank_gain_mean": 14827.61797752809,
  "no_paper_rank_loss_median": 19.0,
  "no_paper_rank_loss_max": 89,
  "mean_literature_bonus_for_paper_genes": 0.12711168380265825,
  "weighted_card_std": 0.015969174890527123,
  "mean_bonus_to_card_std_ratio": 7.959815373933978,
  "TopK": [
    {
      "K": 20,
      "RAG_TopK_paper_genes": 20,
      "card_TopK_paper_genes": 0,
      "RAG_vs_card_TopK_overlap": 0
    },
    {
      "K": 50,
      "RAG_TopK_paper_genes": 50,
      "card_TopK_paper_genes": 0,
      "RAG_vs_card_TopK_overlap": 0
    },
    {
      "K": 100,
      "RAG_TopK_paper_genes": 89,
      "card_TopK_paper_genes": 1,
      "RAG_vs_card_TopK_overlap": 12
    },
    {
      "K": 500,
      "RAG_TopK_paper_genes": 89,
      "card_TopK_paper_genes": 4,
      "RAG_vs_card_TopK_overlap": 415
    },
    {
      "K": 1000,
      "RAG_TopK_paper_genes": 89,
      "card_TopK_paper_genes": 5,
      "RAG_vs_card_TopK_overlap": 916
    }
  ],
  "no_weight_tuning_or_new_prediction_rank": true
}

Descriptions are verbatim existing annotation names, not inferred biochemical mechanisms; nonintegratedPfam records do not receive inventedInterProIDs. Grain expression covers5available developing-grain tissue/timepoints in the23tissue atlas. Missing FPKM staysNaN; nativev5keys checked, optional upstreamv4metadata explicitly marked absent/unresolved/conflict. TimepointDAPandFPKM preserved. Expression-unit provenance comes from source atlas ledger, not aTPMconversion.

Gene-cardPMIDreferences are bibliography, not proof of gene-specific function. Many references are shared among numerousgenes; commonreference table retained. Existing99literalpaperlinks remain unreviewed; experiment/function keywords are review-priority cues only, not evidence upgrades. No new paper search,embedding,inference,LLMreview,weightfit,or62-positive-basedtuning. No statement of reviewed functional/experimental evidence beyond existing curatedrecords (0).

Scoreaudit uses only existing card/rag ranks, no alternatepredictionrank. Fixed0.8/0.2weights are on rawcosines, not calibratedrelativeevidence strengths; no-paper0isabsenceofretrieval andgivesasystematicbonusonlyto89attributedgenes.

UnifiedIDs useexistingstrictMaizeMineacceptedmapping only. ZerooriginalonehopNscoresareexplicitlydistinguished fromnonzero; existingNFrank retained asmetadata, not recalculated. No force-mapping of5675unresolvedcandidates; RAG-only IDs kept. No fusedscore/rank created.

Allpreviousinputhashesunchanged. BaselineRAGvectorsandrankings unchanged; newlystructuredInterPro/grain data were NOT encoded into oldvectors.20exampleIDsreuseprioraudit,notknown62selection. Seeexamples/,scores_audit/,evidence/,id_alignment/.
