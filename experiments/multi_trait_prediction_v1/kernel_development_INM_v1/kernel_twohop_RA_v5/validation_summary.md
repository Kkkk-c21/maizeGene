# Fixed two-hop resource allocation v5

Formula fixed before evaluation: RA=A D^-1 A q, q=uniform mass over45train seeds. The inverse degree is on the common intermediate neighbor only. No fitted parameters, source/candidate normalization, mixture, or hyperparameter search. Complete existing binary lowconf network/no-selfloops cache reused; no new network or download. Two sparse matrix-vector multiplies per split; never materialize denseA². Pair-level formula checks are saved. Original INM Perl pairwise RA reference preserved with hash; numerical aggregation differs only in using0instead ofNA for no shared neighbor and taking mean45RA pair scores. Current cached node degree belongs to the same processed graph. Heldout seed mass0 every split. Unlabeled heldout nodes remain in the full graph, no target labels used. All45train genes excluded from30921-node candidate evaluation.

References: INM similarity.pl source is recorded in references/sources.json. DADA is BioData Mining2011, DOI10.1186/1756-0381-4-19 (not Bioinformatics); fullDADA statistical adjustments are NOT implemented here. PLOS2019 DOI10.1371/journal.pcbi.1007276 supports attention to validation/degree bias; no claim that its numbers transfer to maize. User requested no additional algorithm variants.

Mean andsampleSD over100exact saved45/17splits; Recall fractions andgrouped tie-awareAP:
```
method,Recall@20_mean,Recall@20_std,Recall@50_mean,Recall@50_std,Recall@100_mean,Recall@100_std,Recall@500_mean,Recall@500_std,AP_mean,AP_std
LR_PU,0.0,0.0,0.009411764705882352,0.021673702892792385,0.04352941176470588,0.04701423912951176,0.32235294117647056,0.11508803291993433,0.006845100487283338,0.003111001982894998
N,0.000294117647058823,0.00294117647058823,0.024705882352941175,0.029179115514638716,0.03941176470588235,0.037442066675407455,0.14235294117647057,0.07345153332687429,0.003583394181784038,0.0018894472183303309
NF,0.0,0.0,0.02176470588235294,0.03706679219044512,0.05235294117647058,0.06080730977803916,0.25588235294117645,0.08663633413105344,0.006020859744156437,0.003114831739110462
RA_twohop,0.0,0.0,0.002352941176470588,0.0115850815039372,0.007058823529411764,0.01921168425712297,0.060588235294117644,0.05698554568399419,0.0017220655854008763,0.0008590844628972123
```
Unique recovered known genes (fixedID tie rule):
```
method,unique_known_Top20,unique_known_Top50,unique_known_Top100,unique_known_Top500,actual_hits_Top20,actual_hits_Top50,actual_hits_Top100,actual_hits_Top500
LR_PU,0,5,7,27,0,16,74,548
N,1,3,4,15,1,42,67,242
NF,0,5,11,20,0,37,89,435
RA_twohop,0,2,3,8,0,4,12,103
```
PairedRA-minusNF differences (mean andsampleSD, not independent-fold confidence intervals):
```
metric,mean_RA_minus_NF,SD_paired_difference,wins,ties,losses
Recall@20,0.0,0.0,0,100,0
Recall@50,-0.01941176470588235,0.039264675283334875,3,68,29
Recall@100,-0.04529411764705881,0.06575607539907724,7,42,51
Recall@500,-0.19529411764705876,0.08764109691128402,1,1,98
AP,-0.0042987941587555615,0.0029201483095304156,1,0,99
```
The25genes with no edge to other61known genes are post-scoring subgroup only, never used to set weights or scoring. Counts below are repeated heldout appearances, NOT independent genes. Macro subgroup Recall has per-fold denominator equal to subgroup genes actually heldout; pooled Recall uses total subgroup appearances. Both are saved to avoid denominator confusion. No direct edge is not absence of all network/path evidence.
```
method,unique_subgroup_genes,heldout_appearances,median_rank,actual_hits_Top20,actual_hits_Top50,actual_hits_Top100,actual_hits_Top500,unique_known_Top20,unique_known_Top50,unique_known_Top100,unique_known_Top500,pooled_Recall@20,pooled_Recall@50,pooled_Recall@100,pooled_Recall@500,macro_Recall@20_mean,macro_Recall@20_SD,macro_Recall@50_mean,macro_Recall@50_SD,macro_Recall@100_mean,macro_Recall@100_SD,macro_Recall@500_mean,macro_Recall@500_SD
LR_PU,25,684,7629.5,0,0,0,144,0,0,0,7,0.0,0.0,0.0,0.21052631578947367,0.0,0.0,0.0,0.0,0.0,0.0,0.22266666666666665,0.1522037756472563
N,25,684,18727.0,0,0,0,0,0,0,0,0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0
NF,25,684,9454.0,0,0,0,0,0,0,0,0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0
RA_twohop,25,684,15225.0,0,0,0,0,0,0,0,0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0
```
Conclusion:
```json
{
  "state": "FIXED_RA_EVALUATION_COMPLETED_NO_AUTOTUNING",
  "early_both_R20_R50_exceed_NF": false,
  "next_action": "Report exploratory results only; no six-submodules or automatic parameter changes",
  "current_default": "NF_pending_any_independent_validation",
  "RA_Top50_unique_known": 2,
  "subgroup25_heldout_appearances": 684,
  "subgroup25_positive_RA_appearances": 614,
  "subgroup25_positive_RA_unique_genes": 23,
  "reused62_repeated_splits_exploratory": true,
  "final62_ranking_generated": false
}
```
This reuses62curated positive genes and100splits already studied inv1-v4, so all comparisons are exploratory, not external validation or biological accuracy. Background is unlabeled. NF/LR references are saved historical metrics, not retrained. Expected tie-awareRecall andlexical counts may differ; all actual ranks and tie intervals saved. No historical files changed (input hashes unchanged). No original data/code modifications, no website/server/Neo4j/jxcgj/flowering operations. No final62candidate generation or mapping, no automatic follow-up tuning or six-module modeling.
