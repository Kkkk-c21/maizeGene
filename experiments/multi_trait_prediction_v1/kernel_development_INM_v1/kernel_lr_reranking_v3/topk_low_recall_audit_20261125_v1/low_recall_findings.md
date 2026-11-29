# Top20/50 low recall: concise findings

No model fitting or new U sampling. Existing scores, fitted preprocessing/coefficients and same100 holdouts were inspected. N/NF ordering restored from existing cached formulas, matching recorded Recall. Prediction tables and final models unchanged.

R500: mean-of-score-vectors ensemble32.2353%; average of separately ranked draws31.5098% (draws31.5882%,31.4118%,31.5294%). Ranking and Recall are nonlinear; same denominator17 and same100splits. Cached scores reproduce all recorded values.

Cumulative actual-ID-tiebreak hits over1700 appearances (62unique genes,100repeated holdouts):
N: Top20=1,50=42,100=67,500=242,1000=387; medianrank5242.
NF: Top20=0,50=37,100=89,500=435,1000=510; medianrank3584.5.
LR: Top20=0,50=16,100=74,500=548,1000=720; medianrank1986.5.

Top50 hits concentrate on3/5/5known genes forN/NF/LR; union8/62. LR003776 alone9/16hits; top3genes account for87.5%. NFtop3account86.5%; Ntop3account100%. Complete original IDs/counts recorded inTop50_recovered_known_genes.csv.

Evidence:25/62 have no direct edge to any other61known seeds.806/1700test appearances have no edge to that fold's45training seeds; this is no ONE-HOP seed support, not absence of all network/path evidence. Function absent3/62; expression absent24/62. For LR's1684misses outsideTop50:878stillhave direct training-seed neighbors,1506have positive functional similarity. Missing coverage alone cannot explain most misses. Among these misses:878N-present;662noN butF-positive;20noN/FbutE-observed;124noN/FandE-missing (6distinct genes acrossthese124appearances; categories can vary byfold).

Degree: LRTop50 average within-fold median degree37.19; missed known appearances median104. Normalized one-hop scoring can strongly favor low-degree seed neighbors. NFTop50 average median degree160.505. LRhead overlaps Nhead33.92/50onaverage vsNFhead18.27/50.

Fixed LR contribution audit: head50mean network5.9527,function0.9591,expression0.00324 logits. Mean score deficit toTop50boundary3.49865, of whichN2.40802 (~68.83%),F1.11688,E-0.02625. This is descriptive of these fixed linear models, not causal evidence. Raw scaled N long tail dominates the extreme head despite F having the larger average standardized coefficient.

Ties: no heldout crossesTop20/50tie boundary forNF/LR. Only1NTop20case spans a tie boundary, lexicalhit1vs expectedhit0.5 acrossall100. Main low head recall is not a tie-breaking artifact.

Next most targeted experiment (NOT performed): keep PU labels, assess training-only quantile/log compression of long-tailed network scores and score-/degree-matched hard unlabeled control sampling, rather than an unrestricted linear raw-N extrapolation. Retain strict nested heldout isolation; inspectTop50rather than optimizing onlyR500. Annotation missingness and genes with no direct seed support need separate handling. Expression sample independence remains unconfirmed. Unlabeled top-ranked genes may be genuine kernel genes; low known-gene recall is not biological precision or false-positive rate.

Additional control-exposure findings:
```json
{
  "Top50_known_gene_union_count": 8,
  "known_gene_union": [
    "Zm00001d002098",
    "Zm00001d003543",
    "Zm00001d003776",
    "Zm00001d022480",
    "Zm00001d034111",
    "Zm00001d034253",
    "Zm00001d045089",
    "Zm00001d049576"
  ],
  "LR_Top50_mean_number_seen_as_U_per_draw": 0.6833333333333333,
  "LR_Top50_mean_number_seen_as_U_any_of3draws": 2.01,
  "LR_score_gap_fraction_network": 0.6882708766820697
}
```
