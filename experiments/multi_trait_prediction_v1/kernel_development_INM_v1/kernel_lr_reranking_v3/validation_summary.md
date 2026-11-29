# Kernel L2-logistic PU reranking v3

No reliable biological negative labels are available in the supplied62-seed/v2 evidence. All other network nodes are UNLABELED, never called genuine negatives. Each outer split uses45 known positives and450 sampled U with balanced LR loss.17 tests and all62 known IDs are excluded from U;3 independent draws assess sensitivity. Imbalanced U may contain true kernel genes. No class prior, SCAR/SAR assumption or biological posterior is estimated.

Only3 input features reused from v2 (N,E,F). Expression raw per-node values/missingness are reused directly. The unweighted full graph/node order and100 splits are unchanged; no network propagation/model rerun. V2 did not persist its binary functional matrix, so the exact same Domain+GO-MF/CC identifier projection was restored from existing local annotation files and cached here. No BP, descriptions, target annotations, GWAS or new data used. Profiles and functional IDF are fitted to current training positive IDs only. Training-positive functional self-similarity is removed analytically; selfloops are already0. LR uses median imputation and standard scaling fitted inside each training partition.3-fold C selection uses only outer training45P/450U, with new30-P profiles in each inner fold. Inner validation PU AP guides C, not heldout17 or final-network ranks.3 draws' decision logits are averaged, not probabilities of biological function.

N/NF match prior v2 at R100/500/1000/AP to1e-12 in all100 folds. New R20/R50 and grouped-AP evaluated on the exact same full30921-node test universe. Expected Recall handles boundary ties; lexical integer counts separately saved. Degree-matched controls shuffle scores within fixed degree bins without labels.100 split repetitions overlap and are not100 independent external studies. Expression source independence from INM remains unverified; LR is exploratory even if internal selection passes. Annotation/seed ascertainment and incomplete labels remain limitations.

Selection:
{
  "selected_method": "NF",
  "LR_stably_better_than_NF": false,
  "tests": {
    "R500_gain_ge_.02": true,
    "paired_R500_win_ge_.60": true,
    "AP_noninferior": true,
    "R1000_noninferior": true,
    "R20_R50_noninferior": false,
    "all_draws_mean_R500_AP_noninferior": true,
    "exceeds_degree_matched_null": true
  },
  "mean_R500_gain": 0.06647058823529411,
  "paired_R500_win_fraction": 0.67,
  "LR_exploratory_PU_not_biological_probability": true,
  "expression_independence_unconfirmed": true,
  "outer_validation_completed_before_final_fit": true
}

Metrics (mean/SD; Recall fractions):
```
method,Recall@20_mean,Recall@20_std,Recall@50_mean,Recall@50_std,Recall@100_mean,Recall@100_std,Recall@500_mean,Recall@500_std,Recall@1000_mean,Recall@1000_std,AP_mean,AP_std,expected_hits@20_mean,expected_hits@20_std,expected_hits@50_mean,expected_hits@50_std,lexical_hits@20_mean,lexical_hits@20_std,lexical_hits@50_mean,lexical_hits@50_std
Degree,0.0,0.0,0.0,0.0,0.0,0.0,0.02,0.028005601680560196,0.05529411764705882,0.04862227561442383,0.0008844658550293899,0.00021843917596301216,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0
Degree_matched_LR_PU,0.0,0.0,0.001176470588235294,0.008276782008017042,0.001176470588235294,0.008276782008017042,0.02176470588235294,0.03412092511963206,0.03775871459694989,0.0477417528517884,0.0007889908660122687,0.00043032098157753343,0.0,0.0,0.02,0.14070529413628968,0.0,0.0,0.02,0.14070529413628968
Degree_matched_NF,0.0,0.0,0.001176470588235294,0.00827678200801704,0.0029411764705882353,0.01288487726809355,0.01411764705882353,0.03141708069428632,0.03411764705882353,0.04816002126356851,0.0008010723955821048,0.0003911512831952755,0.0,0.0,0.02,0.1407052941362897,0.0,0.0,0.02,0.1407052941362897
LR_PU,0.0,0.0,0.009411764705882352,0.021673702892792388,0.04352941176470588,0.047014239129511776,0.32235294117647056,0.11508803291993433,0.4235294117647059,0.10171367285338398,0.006845100487283389,0.0031110019828949976,0.0,0.0,0.16,0.36845294917747073,0.0,0.0,0.16,0.36845294917747073
LR_PU_draw1,0.0,0.0,0.011176470588235295,0.023192779082568386,0.046470588235294125,0.04896253361875547,0.3158823529411765,0.11361325828504994,0.4205882352941177,0.1045519507808404,0.0068612976945473325,0.0031134572138176927,0.0,0.0,0.19,0.39427724440366246,0.0,0.0,0.19,0.39427724440366246
LR_PU_draw2,0.0,0.0,0.008235294117647058,0.022152208745676978,0.04117647058823529,0.0469249432480862,0.31411764705882356,0.10714243272982744,0.4188235294117647,0.1074876656477432,0.006667031166829652,0.0029898723113316117,0.0,0.0,0.14,0.3765875486765088,0.0,0.0,0.14,0.3765875486765088
LR_PU_draw3,0.0,0.0,0.01,0.025158961265029797,0.04764705882352941,0.04995191844257645,0.31529411764705884,0.11326355258512455,0.4205882352941177,0.10719298430774074,0.006844111654213813,0.003130342442677807,0.0,0.0,0.17,0.42770234150550657,0.0,0.0,0.17,0.42770234150550657
N,0.0002941176470588235,0.0029411764705882353,0.024705882352941178,0.02917911551463872,0.03941176470588235,0.037442066675407455,0.1423529411764706,0.0734515333268743,0.22764705882352942,0.08715119314904868,0.0035833941817840858,0.0018894472183303272,0.005,0.049999999999999996,0.42,0.4960449637488581,0.01,0.09999999999999999,0.42,0.4960449637488581
NF,0.0,0.0,0.02176470588235294,0.03706679219044513,0.05235294117647059,0.060807309778039165,0.2558823529411765,0.08663633413105346,0.3,0.09328958365867752,0.006020859744156486,0.003114831739110466,0.0,0.0,0.37,0.6301354672375671,0.0,0.0,0.37,0.6301354672375671
Random,0.001176470588235294,0.008276782008017042,0.0029411764705882353,0.01288487726809355,0.004705882352941176,0.016038819079075926,0.019411764705882354,0.029029000744176085,0.03529411764705882,0.04095944846016419,0.0009954014489429574,0.0020191982463965965,0.02,0.1407052941362897,0.05,0.21904291355759034,0.02,0.1407052941362897,0.05,0.21904291355759034

```

PU sensitivity (mean splitwise SD over3draws):
{
  "draw_SD_Recall@20":0.0,
  "draw_SD_Recall@50":0.008557062,
  "draw_SD_Recall@500":0.0322789617,
  "draw_SD_AP":0.0003938258
}

All outer evaluation completed before final62-positive profiles/fits. Final C still uses inner CV of62P/620U per draw, not outer test performance. All30904 nonseed candidates retained;25229 previously audited strict v5 mappings reused unchanged. Tables include N original rank, NF rank, LR rank, selected rank, individual draw scores and sources. TopK all-original and mapped-subset universes are separate. Score ties broken by originalID ascending with fixedK. No website/server/Neo4j/jxcgj/v1/v2 modifications. All inputs rehashed unchanged at completion.
