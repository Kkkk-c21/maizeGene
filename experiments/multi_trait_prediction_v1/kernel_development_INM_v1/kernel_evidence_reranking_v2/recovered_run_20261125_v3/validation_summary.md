# Kernel evidence reranking v2

Reused30904 nonseed candidates and original network scores, existing full graph and exact100 splits. No propagation, original model or old1000-fold experiment rerun. Only45-training-seed neighbor features were reconstructed for leakage-safe evaluation; baseline metrics matched saved v1 in every fold to1e-12. Final N scores and original ranks are unchanged.

Evidence availability: {
  "network_nodes": 30966,
  "nonseed_candidates": 30904,
  "seed_v5_feature_links": 60,
  "expression_source": "https://download.maizegdb.org/GeneFunction_and_Expression/Sekon_expression_atlas/",
  "expression_source_claim": "Local evidence ledger: Sekon expression atlas (Walley et al.); citation and individual sample linkage unverified, therefore not independently certified and excluded from final adoption",
  "expression_unit": "FPKM as recorded in source evidence note; positive-only table, missing never imputed0",
  "expression_grain_tissues": [
    "EXPR:Embryo 20 DAP",
    "EXPR:Embryo 38 DAP",
    "EXPR:Endosperm 12 DAP",
    "EXPR:Endosperm Crown 27 DAP",
    "EXPR:Pericarp/Aleurone 27 DAP"
  ],
  "expression_background_tissues": [
    "EXPR:6-7 internode",
    "EXPR:7-8 internode",
    "EXPR:B73 Mature Pollen",
    "EXPR:Ear Primordium 2-4 mm",
    "EXPR:Ear Primordium 6-8 mm",
    "EXPR:Female Spikelet Collected on day as silk",
    "EXPR:Leaf Zone 1 (Symmetrical)",
    "EXPR:Leaf Zone 2 (Stomatal)",
    "EXPR:Leaf Zone 3 (Growth)",
    "EXPR:Mature Leaf 8",
    "EXPR:Primary Root 5 Days",
    "EXPR:Root - Cortex 5 Days",
    "EXPR:Root - Elongation Zone 5 Days",
    "EXPR:Root - Meristem Zone 5 Days",
    "EXPR:Secondary Root 7-8 Days",
    "EXPR:Silk",
    "EXPR:Vegetative Meristem 16-19 Day"
  ],
  "expression_explicit_ID_conflicts": 0,
  "expression_optional_original_v4_missing_rows": 411350,
  "expression_eligible_nodes": 17140,
  "expression_eligible_seeds": 38,
  "function_eligible_nodes": 23276,
  "function_eligible_seeds": 59,
  "domain_unique_pairs_all_v5": 37230,
  "safe_GO_MFCC_pairs_all_v5": 107739,
  "GO_pairs_excluded_from_F": 80103,
  "function_columns": 7008,
  "GO_raw_source": "local B73_v5_GO.out ARGOT annotations; MF/CC pairs must also occur in local gene-GO relationship",
  "domain_source": "MaizeGDB B73v5 InterProScan IDs",
  "seed_target_annotation_exposure": "No trait names/BP/text used. Gene-level sequence annotations are retained for heldouts, without their target labels. Seed selection may still induce retrospective annotation/curation bias; no dated external validation available."
}

Protocol and leakage controls: see audit/predeclared_protocol.json. Expression is exploratory because source/sample independence and source citation are not fully verified. Missing expression is not0. All expression evidence IDs match the ledger; existing native-v5 keys link exactly to reused strict mapping. Optional original-v4 metadata is not required when absent and is recorded as unverified. Explicit original-ID conflicts cause a stop, never silent deletion. Global tissue schema is23; individual genes may have fewer observed tissues. GO BP/unknown aspect and descriptions excluded; domain+MF/CC identifiers are one correlated functional block. Both functional IDF and centroid use only45 training seeds; test trait labels never enter features. The fixed annotation vocabulary is label-free. Current annotations lack time-stamped provenance, so absolute absence of retrospective curation bias cannot be certified. Test genes without auxiliary features remain in17-gene denominator. Unlabeled background is not a verified negative set; AP is retrieval AP, not biological precision.

Metric mean and SD (Recall fractions):
```
method,Recall@100_mean,Recall@100_std,Recall@500_mean,Recall@500_std,Recall@1000_mean,Recall@1000_std,AP_mean,AP_std
N,0.03941176470588235,0.037442066675407455,0.1423529411764706,0.0734515333268743,0.22764705882352942,0.08715119314904868,0.0035833941817840858,0.0018894472183303272
NE,0.03470588235294118,0.04431624935629754,0.06529411764705882,0.054758534326094455,0.11176470588235293,0.06394791841230693,0.0029451760641517177,0.0021049642587068415
NEF,0.028823529411764706,0.03965440865913075,0.2058823529411765,0.09660266598815852,0.30941176470588233,0.1015830105646166,0.00620636117260995,0.0054637067976750645
NF,0.05235294117647059,0.060807309778039165,0.2558823529411765,0.08663633413105346,0.3,0.09328958365867752,0.006020859744156486,0.003114831739110466

```
Selection: {
  "selected_scheme": "NF",
  "retained_v1_ranking": false,
  "comparisons": [
    {
      "method": "NE",
      "eligible_for_adoption": false,
      "mean_R500_gain": -0.07705882352941176,
      "R500_win_fraction": 0.11,
      "passes_performance_gate": false,
      "R500_gain_ge_.02": false,
      "R500_win_fraction_ge_.60": false,
      "AP_noninferior": false,
      "R1000_noninferior": false
    },
    {
      "method": "NF",
      "eligible_for_adoption": true,
      "mean_R500_gain": 0.11352941176470589,
      "R500_win_fraction": 0.81,
      "passes_performance_gate": true,
      "R500_gain_ge_.02": true,
      "R500_win_fraction_ge_.60": true,
      "AP_noninferior": true,
      "R1000_noninferior": true
    },
    {
      "method": "NEF",
      "eligible_for_adoption": false,
      "mean_R500_gain": 0.06352941176470589,
      "R500_win_fraction": 0.63,
      "passes_performance_gate": true,
      "R500_gain_ge_.02": true,
      "R500_win_fraction_ge_.60": true,
      "AP_noninferior": true,
      "R1000_noninferior": true
    }
  ],
  "expression_schemes_exploratory_only": true,
  "independent_external_validation": false
}

Selected scheme **NF**. Final candidate count30904; strict accepted v5 candidates25229. Nonzero original N candidates7714; v5 nonzero N candidates6869. All zero-N candidates retained and flagged. Missing E/F is neutral0.5 in fixed equal-percentile fusion; observations with0 similarity are not missing. No test-based weight tuning. Equal-block means are heuristic association scores, not calibrated probabilities. Correlated annotation redundancy and informative missingness are limitations.

Export ties: score descending, original ID ascending; fixedK. TopK_v5 files rank the mapped subset and may differ from the original-universe TopK. All seed62 genes excluded from final tables. rank_N is original network order; rank_NE/NF/NEF are exploratory comparisons; final_rank follows selected_scheme. Repeated splits share genes/training sets and provide internal comparative evidence, not100 independent tests or external causal validation. Original v1 random/degree/matched controls copied without rerunning. No website/server/Neo4j/jxcgj/flowering changes.
