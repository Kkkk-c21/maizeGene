# L2-LR PU v4: fixed head-ranking exploration

Protocol saved before validation: audit/predeclared_protocol.json. All100original splits reused. Original LR/N/NF reference metrics cached; no baseline retraining, downloads, graph or raw evidence rebuilding. Three-feature definitions identical to v3. Inner seed profiles and functional IDF use30Ponly; outer45Ponly; self contribution excluded. Hard matching distances/scale never use15inner or17outer heldout positives. LogNscale uses training-positive values only. Imputation, standard scaling and C selection are training-only. Allcontrols are unlabeled, not true negatives.

Main4 mean/SD:
```
method,Recall@20_mean,Recall@20_std,Recall@50_mean,Recall@50_std,Recall@100_mean,Recall@100_std,Recall@500_mean,Recall@500_std,AP_mean,AP_std
LR_original,0.0,0.0,0.009411764705882352,0.021673702892792385,0.04352941176470588,0.04701423912951176,0.32235294117647056,0.11508803291993433,0.006845100487283338,0.003111001982894998
LR_log_random,0.0,0.0,0.013529411764705884,0.027546307616399934,0.047058823529411764,0.0597081434026532,0.31661764705882356,0.1122393329230925,0.007176423524032913,0.0035289231329670473
LR_raw_hard1000,0.000588235294117647,0.005882352941176472,0.013529411764705884,0.026246826078733743,0.046470588235294125,0.04677200173284927,0.2923529411764706,0.09873372542994553,0.006549064040756963,0.0029428560995927457
LR_log_hard1000,0.001176470588235294,0.008276782008017042,0.02176470588235294,0.03308072470381359,0.05647058823529412,0.047236740321003605,0.28941176470588237,0.09447348064200718,0.006887494647808658,0.0030895960971285856

```
Unique recovered known IDs:
```
method,unique_known_genes_Top20,unique_known_genes_Top50,unique_known_genes_Top100,actual_hits_Top20,actual_hits_Top50,actual_hits_Top100,actual_hits_Top500,actual_hits_Top1000
LR_log_hard1000,1,4,7,2,37,96,492,591
LR_log_hard2000,1,3,7,1,36,85,526,634
LR_log_hard500,1,4,8,2,32,104,479,562
LR_log_random,0,3,8,0,23,80,539,727
LR_original,0,5,7,0,16,74,548,720
LR_raw_hard1000,1,4,6,1,23,79,497,596
LR_raw_hard2000,0,3,5,0,21,67,526,633
LR_raw_hard500,1,4,5,2,24,92,477,571
N,1,3,4,1,42,67,242,387
NF,0,5,11,0,37,89,435,510

```
Stability gates:
```json
{
  "exploratory_only": true,
  "not_independent_confirmatory_validation": true,
  "schemes_frozen_before_validation": true,
  "gates": [
    {
      "method": "LR_log_random",
      "stable_internal_improvement_gate_pass": false,
      "tests": {
        "R50gain_ge_.01": false,
        "R50wins_ge60": false,
        "R20_noninferior": true,
        "R100_AP_noninferior": false,
        "Top50_unique_coverage_noninferior": false,
        "all3draw_R50_noninferior": false,
        "both_fixed_sensitivity_windows_gain": true
      },
      "paired_R50_wins": 6,
      "mean_R50_gain": -0.008235294117647058
    },
    {
      "method": "LR_raw_hard1000",
      "stable_internal_improvement_gate_pass": false,
      "tests": {
        "R50gain_ge_.01": false,
        "R50wins_ge60": false,
        "R20_noninferior": true,
        "R100_AP_noninferior": false,
        "Top50_unique_coverage_noninferior": false,
        "all3draw_R50_noninferior": false,
        "both_fixed_sensitivity_windows_gain": false
      },
      "paired_R50_wins": 10,
      "mean_R50_gain": -0.008235294117647058
    },
    {
      "method": "LR_log_hard1000",
      "stable_internal_improvement_gate_pass": false,
      "tests": {
        "R50gain_ge_.01": false,
        "R50wins_ge60": false,
        "R20_noninferior": true,
        "R100_AP_noninferior": true,
        "Top50_unique_coverage_noninferior": false,
        "all3draw_R50_noninferior": false,
        "both_fixed_sensitivity_windows_gain": false
      },
      "paired_R50_wins": 18,
      "mean_R50_gain": 2.220446049250313e-18
    }
  ],
  "any_reliable_internal_gain": false,
  "current_preferred_method": "NF",
  "no_final62_refit_or_deployment": true
}
```

Windows500/2000 and3draws are prespecified sensitivity checks only; no best-window selection. Matched U may enrich genuine positives; Fsimilarity/coverage shifts saved as descriptive indicators, not estimated contamination rates. No unknown genes are declared negative and no U removed using target-function annotation. AllLRscores mean3decision logits, never biological probabilities. Recall/AP are known-gene retrieval against unlabeledbackground. Repeated100splits overlap and were examined in previous versions; no independent significance claims. Sourceexpression independence fromINM remains unconfirmed. Complete pairedN/NF/v3LR comparisons and allvariant metrics saved; no final full-network refit or production table in this evaluation-only run. Historical inputs hashed unchanged.
