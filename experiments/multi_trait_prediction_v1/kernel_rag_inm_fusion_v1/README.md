# RAG A1 + INM N weightedRRF v1

{
  "state": "COMPLETE_FIXED_WEIGHT_RRF_DIAGNOSTICS_ONLY",
  "effective_candidates": 25229,
  "RAG_only": 19074,
  "INM_unresolved": 5675,
  "N_positive_candidates": 6869,
  "N_zero_candidates": 18360,
  "N_zero_tie_rank_common": 16049.5,
  "main_formula": ".5/(60+rA_common)+.5/(60+rN_common)",
  "TopK_intersections": [
    {
      "K": 20,
      "main_vs_A1_common": 10,
      "main_vs_N_common": 10,
      "main_vs_NF_common": 0
    },
    {
      "K": 50,
      "main_vs_A1_common": 25,
      "main_vs_N_common": 25,
      "main_vs_NF_common": 1
    },
    {
      "K": 100,
      "main_vs_A1_common": 52,
      "main_vs_N_common": 47,
      "main_vs_NF_common": 6
    },
    {
      "K": 500,
      "main_vs_A1_common": 259,
      "main_vs_N_common": 256,
      "main_vs_NF_common": 101
    }
  ],
  "joint_high_region": [
    {
      "K": 20,
      "in_both_route_TopK": 0,
      "in_A1_TopK_only": 10,
      "in_N_TopK_only": 10,
      "in_neither_route_TopK": 0,
      "in_both_route_fixedTop500": 2
    },
    {
      "K": 50,
      "in_both_route_TopK": 0,
      "in_A1_TopK_only": 25,
      "in_N_TopK_only": 25,
      "in_neither_route_TopK": 0,
      "in_both_route_fixedTop500": 3
    },
    {
      "K": 100,
      "in_both_route_TopK": 0,
      "in_A1_TopK_only": 52,
      "in_N_TopK_only": 47,
      "in_neither_route_TopK": 1,
      "in_both_route_fixedTop500": 7
    },
    {
      "K": 500,
      "in_both_route_TopK": 15,
      "in_A1_TopK_only": 244,
      "in_N_TopK_only": 241,
      "in_neither_route_TopK": 0,
      "in_both_route_fixedTop500": 15
    }
  ],
  "main_head_coverage": [
    {
      "scenario": "A50_N50__zero_tied",
      "K": 20,
      "N_zero_genes": 3,
      "GO_available": 16,
      "domain_available": 17,
      "grain_expression_available": 19,
      "all5grain_tissues": 7,
      "unreviewed_paper_mention_genes": 0,
      "mean_N_rrf_fraction": 0.5157698671471638
    },
    {
      "scenario": "A50_N50__zero_tied",
      "K": 50,
      "N_zero_genes": 6,
      "GO_available": 41,
      "domain_available": 40,
      "grain_expression_available": 49,
      "all5grain_tissues": 23,
      "unreviewed_paper_mention_genes": 0,
      "mean_N_rrf_fraction": 0.5067965937188151
    },
    {
      "scenario": "A50_N50__zero_tied",
      "K": 100,
      "N_zero_genes": 18,
      "GO_available": 90,
      "domain_available": 82,
      "grain_expression_available": 99,
      "all5grain_tissues": 51,
      "unreviewed_paper_mention_genes": 0,
      "mean_N_rrf_fraction": 0.48639582849163565
    },
    {
      "scenario": "A50_N50__zero_tied",
      "K": 500,
      "N_zero_genes": 127,
      "GO_available": 465,
      "domain_available": 444,
      "grain_expression_available": 479,
      "all5grain_tissues": 292,
      "unreviewed_paper_mention_genes": 2,
      "mean_N_rrf_fraction": 0.501191878603686
    }
  ],
  "weight_sensitivity": [
    {
      "scenario": "A50_N50__zero_tied",
      "Top50_overlap_with_equal_weight": 50,
      "Top20_overlap_with_equal_weight": 20
    },
    {
      "scenario": "A25_N75__zero_tied",
      "Top50_overlap_with_equal_weight": 25,
      "Top20_overlap_with_equal_weight": 10
    },
    {
      "scenario": "A75_N25__zero_tied",
      "Top50_overlap_with_equal_weight": 25,
      "Top20_overlap_with_equal_weight": 10
    },
    {
      "scenario": "A_only__zero_tied",
      "Top50_overlap_with_equal_weight": 25,
      "Top20_overlap_with_equal_weight": 10
    },
    {
      "scenario": "N_only__zero_tied",
      "Top50_overlap_with_equal_weight": 25,
      "Top20_overlap_with_equal_weight": 10
    }
  ],
  "zero_policy_main_sensitivity": [
    {
      "weights": "A50_N50",
      "K": 20,
      "TopK_overlap": 20,
      "zero_in_tied_policy": 3,
      "zero_in_no_contribution": 3
    },
    {
      "weights": "A50_N50",
      "K": 50,
      "TopK_overlap": 50,
      "zero_in_tied_policy": 6,
      "zero_in_no_contribution": 6
    },
    {
      "weights": "A50_N50",
      "K": 100,
      "TopK_overlap": 100,
      "zero_in_tied_policy": 18,
      "zero_in_no_contribution": 18
    },
    {
      "weights": "A50_N50",
      "K": 500,
      "TopK_overlap": 498,
      "zero_in_tied_policy": 127,
      "zero_in_no_contribution": 125
    }
  ],
  "all20network_trace_checks_match_saved_N": true,
  "INM_N_only_not_NF_used": true,
  "strict_prediction_validation_ready": "Implementationassetsareavailable,butNOTyetvalidated: mustrebuildperfold45/17scoresandcontrolheldoutfunctionalannotation/paperleakage. ThisfinalnonseedtablecannotestimateRecall.",
  "no_Recall_accuracy_or_independence_claim": true
}

Protocol fixed before fusion: config/predeclared_protocol.json. BothRRFinputranksarecommon25229scoremidranks. All18360zerosshare16049.5; historicallexicalNrankisretainedONLYasmetadata. All exactpositive ties alsoaveraged. RRFoutputtiesusev5IDonlyfordisplay. SensitivityzeronocontributiondoesNOTrenormalizeweights.

TopKcomparisonreferencesareallCOMMONuniverse, not44303RAGfullor30904Nfull. Originalrankssavedseparately. NFusedforauditonly. RAG-only19074retainownrawdatawithoutfabricatedNscore; unresolved5675keptwithoutmapping. Widefilecontainsall10prespecifiedweight/zeropolicyscoresanddisplayranks. No score tuning orknown62validation.

Evidencecoveragebiasmustbeassessedfromscenario_head_coverage.csv; sourceindependenceunconfirmed. NavoidsdirectNFGO/InterProdoubleinputbutbiology/expression/curationoverlapremains. Top20CSV/JSONLcontainactualGO/domainnames,timepointFPKM,andcandidate-seedbinaryedgeswithdegreefactorsverifiedagainstsavedNfor20rowsONLY. No fullnetwork prediction rerun. The inputfullgenescardknowledgecancontainknownpositivefunctionalconclusions. Thisfinalcandidateuniverseexcludesall62seeds; NORecallclaim. Strictfuturevalidationneedsperfoldseed-onlyconstructionandindependent/temporallymaskedfunctional/literatureevidence.

Alloldinputsverifiedhashunchanged; no embeddings,server,website,Neo4j,floweringorjxcgjchanges.
