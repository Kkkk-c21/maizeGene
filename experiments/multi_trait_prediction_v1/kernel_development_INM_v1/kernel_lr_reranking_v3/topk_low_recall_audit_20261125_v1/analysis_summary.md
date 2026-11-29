# Top20/50 low recall audit

No model fitting, parameter selection, new draws, or prediction-table changes. Exact cached LR score vectors and stored model preprocessing/coefficients were used. N/NF score order restored using existing cached matrices and recorded splits; all recorded Recall values match.

```json
{
  "no_training_or_new_sampling": true,
  "existing_prediction_files_unchanged": true,
  "n_splits": 100,
  "unique_heldout_genes": 62,
  "heldout_appearances_per_method": 1700,
  "accounting": {
    "ensemble_mean_R500": 0.3223529411764705,
    "individual_draw_means": {
      "draw1_R500": 0.3158823529411764,
      "draw2_R500": 0.3141176470588235,
      "draw3_R500": 0.3152941176470588
    },
    "pooled_mean_three_draws_R500": 0.31509803921568624,
    "ensemble_minus_mean_draws": 0.007254901960784283,
    "all_cached_scores_reproduce_recorded_R500": true,
    "explanation": "Rank(mean of3decision score vectors) differs from mean Recall of3separately ranked models; not a denominator mismatch"
  },
  "rank_distribution": [
    {
      "method": "LR_PU",
      "heldout_appearances": 1700,
      "unique_known_genes": 62,
      "median_rank": 1986.5,
      "rank25": 386.75,
      "rank75": 8698.25,
      "unique_Top50_recovered_genes": 5,
      "Top1_gene_share_Top50_hits": 0.5625,
      "Top3_genes_share_Top50_hits": 0.875,
      "cumulative_Top20": 0,
      "cumulative_Top50": 16,
      "cumulative_Top100": 74,
      "cumulative_Top500": 548,
      "cumulative_Top1000": 720,
      "rank_bin_1-20": 0,
      "rank_bin_21-50": 16,
      "rank_bin_51-100": 58,
      "rank_bin_101-500": 474,
      "rank_bin_501-1000": 172,
      "rank_bin_1001-5000": 385,
      "rank_bin_5001-30921": 595
    },
    {
      "method": "N",
      "heldout_appearances": 1700,
      "unique_known_genes": 62,
      "median_rank": 5242.0,
      "rank25": 1180.5,
      "rank75": 16853.0,
      "unique_Top50_recovered_genes": 3,
      "Top1_gene_share_Top50_hits": 0.6428571428571429,
      "Top3_genes_share_Top50_hits": 1.0,
      "cumulative_Top20": 1,
      "cumulative_Top50": 42,
      "cumulative_Top100": 67,
      "cumulative_Top500": 242,
      "cumulative_Top1000": 387,
      "rank_bin_1-20": 1,
      "rank_bin_21-50": 41,
      "rank_bin_51-100": 25,
      "rank_bin_101-500": 175,
      "rank_bin_501-1000": 145,
      "rank_bin_1001-5000": 447,
      "rank_bin_5001-30921": 866
    },
    {
      "method": "NF",
      "heldout_appearances": 1700,
      "unique_known_genes": 62,
      "median_rank": 3584.5,
      "rank25": 480.75,
      "rank75": 10153.5,
      "unique_Top50_recovered_genes": 5,
      "Top1_gene_share_Top50_hits": 0.2972972972972973,
      "Top3_genes_share_Top50_hits": 0.8648648648648649,
      "cumulative_Top20": 0,
      "cumulative_Top50": 37,
      "cumulative_Top100": 89,
      "cumulative_Top500": 435,
      "cumulative_Top1000": 510,
      "rank_bin_1-20": 0,
      "rank_bin_21-50": 37,
      "rank_bin_51-100": 52,
      "rank_bin_101-500": 346,
      "rank_bin_501-1000": 75,
      "rank_bin_1001-5000": 545,
      "rank_bin_5001-30921": 645
    }
  ],
  "Top50_known_genes": [
    {
      "method": "LR_PU",
      "gene_id_original": "Zm00001d003543",
      "Top50_hits": 1
    },
    {
      "method": "LR_PU",
      "gene_id_original": "Zm00001d003776",
      "Top50_hits": 9
    },
    {
      "method": "LR_PU",
      "gene_id_original": "Zm00001d022480",
      "Top50_hits": 4
    },
    {
      "method": "LR_PU",
      "gene_id_original": "Zm00001d034111",
      "Top50_hits": 1
    },
    {
      "method": "LR_PU",
      "gene_id_original": "Zm00001d049576",
      "Top50_hits": 1
    },
    {
      "method": "N",
      "gene_id_original": "Zm00001d003776",
      "Top50_hits": 27
    },
    {
      "method": "N",
      "gene_id_original": "Zm00001d022480",
      "Top50_hits": 1
    },
    {
      "method": "N",
      "gene_id_original": "Zm00001d049576",
      "Top50_hits": 14
    },
    {
      "method": "NF",
      "gene_id_original": "Zm00001d002098",
      "Top50_hits": 1
    },
    {
      "method": "NF",
      "gene_id_original": "Zm00001d022480",
      "Top50_hits": 10
    },
    {
      "method": "NF",
      "gene_id_original": "Zm00001d034111",
      "Top50_hits": 11
    },
    {
      "method": "NF",
      "gene_id_original": "Zm00001d034253",
      "Top50_hits": 11
    },
    {
      "method": "NF",
      "gene_id_original": "Zm00001d045089",
      "Top50_hits": 4
    }
  ],
  "evidence_groups": [
    {
      "method": "LR_PU",
      "category": "direct_seed_neighbor_present",
      "missed_Top50_appearances": 878,
      "unique_genes": 37
    },
    {
      "method": "LR_PU",
      "category": "no_NF_similarity_and_expression_missing",
      "missed_Top50_appearances": 124,
      "unique_genes": 6
    },
    {
      "method": "LR_PU",
      "category": "no_NF_similarity_but_expression_observed",
      "missed_Top50_appearances": 20,
      "unique_genes": 2
    },
    {
      "method": "LR_PU",
      "category": "no_direct_neighbor_but_function_similarity",
      "missed_Top50_appearances": 662,
      "unique_genes": 40
    },
    {
      "method": "N",
      "category": "direct_seed_neighbor_present",
      "missed_Top50_appearances": 852,
      "unique_genes": 35
    },
    {
      "method": "N",
      "category": "no_NF_similarity_and_expression_missing",
      "missed_Top50_appearances": 124,
      "unique_genes": 6
    },
    {
      "method": "N",
      "category": "no_NF_similarity_but_expression_observed",
      "missed_Top50_appearances": 20,
      "unique_genes": 2
    },
    {
      "method": "N",
      "category": "no_direct_neighbor_but_function_similarity",
      "missed_Top50_appearances": 662,
      "unique_genes": 40
    },
    {
      "method": "NF",
      "category": "direct_seed_neighbor_present",
      "missed_Top50_appearances": 857,
      "unique_genes": 37
    },
    {
      "method": "NF",
      "category": "no_NF_similarity_and_expression_missing",
      "missed_Top50_appearances": 124,
      "unique_genes": 6
    },
    {
      "method": "NF",
      "category": "no_NF_similarity_but_expression_observed",
      "missed_Top50_appearances": 20,
      "unique_genes": 2
    },
    {
      "method": "NF",
      "category": "no_direct_neighbor_but_function_similarity",
      "missed_Top50_appearances": 662,
      "unique_genes": 40
    }
  ],
  "ties": [
    {
      "method": "LR_PU",
      "heldout_in_nontrivial_ties": 295,
      "heldout_tied_across_Top20": 0,
      "heldout_tied_across_Top50": 0,
      "expected_Top20_hits": 0.0,
      "lexical_Top20_hits": 0,
      "expected_Top50_hits": 16.0,
      "lexical_Top50_hits": 16
    },
    {
      "method": "N",
      "heldout_in_nontrivial_ties": 1004,
      "heldout_tied_across_Top20": 1,
      "heldout_tied_across_Top50": 0,
      "expected_Top20_hits": 0.5,
      "lexical_Top20_hits": 1,
      "expected_Top50_hits": 42.0,
      "lexical_Top50_hits": 42
    },
    {
      "method": "NF",
      "heldout_in_nontrivial_ties": 553,
      "heldout_tied_across_Top20": 0,
      "heldout_tied_across_Top50": 0,
      "expected_Top20_hits": 0.0,
      "lexical_Top20_hits": 0,
      "expected_Top50_hits": 37.0,
      "lexical_Top50_hits": 37
    }
  ],
  "all_test_appearances_evidence": {
    "no_direct_training_seed_edge": 806,
    "with_direct_training_seed_edge": 894,
    "function_missing": 93,
    "no_positive_function_similarity": 179,
    "expression_missing": 678
  },
  "known62_support": {
    "zero_connections_to_other61": 25,
    "no_shared_function_IDs_with_other61": 6,
    "function_unavailable": 3,
    "expression_unavailable": 24
  },
  "Top50_head_evidence_means": {
    "LR_PU": {
      "degree_median": 37.19,
      "degree_mean": 89.9282,
      "training_seed_neighbors_median": 1.8,
      "N_raw_median": 0.0014284237641513046,
      "N_raw_mean": 0.001718000931291101,
      "N_raw_max": 0.006146388692573327,
      "F_raw_median": 0.355380998420475,
      "expression_coverage": 0.42219999999999996,
      "function_coverage": 0.7418,
      "LR_N_contribution_mean": 5.952741058067256,
      "LR_E_contribution_mean": 0.003241571957016196,
      "LR_F_contribution_mean": 0.9591343525176509
    },
    "N": {
      "degree_median": 21.15,
      "degree_mean": 32.8572,
      "training_seed_neighbors_median": 1.135,
      "N_raw_median": 0.0015355375686345936,
      "N_raw_mean": 0.0019010714404669594,
      "N_raw_max": 0.006146388692573327,
      "F_raw_median": 0.1088581316050001,
      "expression_coverage": 0.36219999999999997,
      "function_coverage": 0.6386,
      "LR_N_contribution_mean": 6.453831689279022,
      "LR_E_contribution_mean": -0.021984408228726743,
      "LR_F_contribution_mean": 0.1216941783994877
    },
    "NF": {
      "degree_median": 160.505,
      "degree_mean": 223.0746,
      "training_seed_neighbors_median": 3.27,
      "N_raw_median": 0.000522692478025713,
      "N_raw_mean": 0.0005887194014573639,
      "N_raw_max": 0.0015272208432174303,
      "F_raw_median": 0.5259477276734549,
      "expression_coverage": 0.6459999999999999,
      "function_coverage": 1.0,
      "LR_N_contribution_mean": 1.9232894800066418,
      "LR_E_contribution_mean": 0.01774080257727747,
      "LR_F_contribution_mean": 2.320611097335329
    }
  },
  "LR_score_gap_to_Top50_boundary_mean": {
    "score_gap_to_Top50_boundary": 3.498651416447728,
    "gap_N": 2.4080198776034427,
    "gap_E": -0.026252945153891726,
    "gap_F": 1.1168844839981764
  },
  "Top50_method_overlap_means": {
    "N_NF_Top50_overlap": 3.72,
    "N_LR_Top50_overlap": 33.92,
    "NF_LR_Top50_overlap": 18.27
  },
  "stored_coefficients_mean": {
    "N_coef": 0.4071087721525597,
    "E_coef": 0.16952875589823943,
    "F_coef": 0.5346934906558063
  },
  "limitations": [
    "All1700 counts are repeated heldout appearances of62genes, not1700independent genes",
    "No direct seed edge is absence of evidence for this one-hop feature, NOT absence of any network/path or biological association",
    "Unlabeled TopK may contain true kernel genes; low known-gene recall is not false-positive rate or precision",
    "Contribution gap is descriptive of fixed models, not a causal attribution or proof that reweighting will improve heldout performance",
    "Only identity/order reconstruction, no LogisticRegression.fit, model parameter/C/threshold changes or new U sampling"
  ]
}
```
