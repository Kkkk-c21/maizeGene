# 任务三、四：完成

{
  "state": "COMPLETE_AUTHOR_SD_REPRODUCTION_PLUS_EXPLORATORY_LR",
  "network_nodes": 30966,
  "positive": 57,
  "weak_controls": 63,
  "outer_repeats": 100,
  "train_labels_each": 96,
  "test_labels_each": 24,
  "test_positive_counts": [
    11
  ],
  "novel_candidates": 30846,
  "strict_v5_candidates": 25177,
  "unresolved": 5669,
  "original_SD_author_match_max_error": 1.0658141036401503e-14,
  "summary": [
    {
      "method": "LR_L2",
      "repeats": 100,
      "Top50_unique_display_recovered": 1,
      "Recall@20_mean": 0.01,
      "Recall@20_std": 0.02858782161229277,
      "Recall@50_mean": 0.015454545454545453,
      "Recall@50_std": 0.034320469824421544,
      "Recall@100_mean": 0.018181818181818177,
      "Recall@100_std": 0.038763766610110995,
      "Recall@500_mean": 0.1272727272727273,
      "Recall@500_std": 0.0857099128710967,
      "Recall@1000_mean": 0.19636363636363632,
      "Recall@1000_std": 0.11018732768594348,
      "AP_known_positive_retrieval_mean": 0.0030139165811762215,
      "AP_known_positive_retrieval_std": 0.004803217008031392
    },
    {
      "method": "SD_author",
      "repeats": 100,
      "Top50_unique_display_recovered": 1,
      "Recall@20_mean": 0.005454545454545454,
      "Recall@20_std": 0.021698477870540207,
      "Recall@50_mean": 0.013506493506493506,
      "Recall@50_std": 0.03233845521482486,
      "Recall@100_mean": 0.015454545454545453,
      "Recall@100_std": 0.034320469824421544,
      "Recall@500_mean": 0.10081547742874976,
      "Recall@500_std": 0.08904043362116512,
      "Recall@1000_mean": 0.17029156367031267,
      "Recall@1000_std": 0.10227423314322308,
      "AP_known_positive_retrieval_mean": 0.0019708319885888255,
      "AP_known_positive_retrieval_std": 0.0019100941867573576
    },
    {
      "method": "degree",
      "repeats": 100,
      "Top50_unique_display_recovered": 0,
      "Recall@20_mean": 0.0,
      "Recall@20_std": 0.0,
      "Recall@50_mean": 0.0,
      "Recall@50_std": 0.0,
      "Recall@100_mean": 0.0,
      "Recall@100_std": 0.0,
      "Recall@500_mean": 0.014545454545454544,
      "Recall@500_std": 0.03349572265249736,
      "Recall@1000_mean": 0.05818181818181818,
      "Recall@1000_std": 0.0690048277243669,
      "AP_known_positive_retrieval_mean": 0.0006094317352094869,
      "AP_known_positive_retrieval_std": 0.00026948012319196986
    },
    {
      "method": "random",
      "repeats": 100,
      "Top50_unique_display_recovered": 2,
      "Recall@20_mean": 0.0009090909090909091,
      "Recall@20_std": 0.009090909090909097,
      "Recall@50_mean": 0.0018181818181818182,
      "Recall@50_std": 0.01279139037602635,
      "Recall@100_mean": 0.0036363636363636364,
      "Recall@100_std": 0.01790421686972111,
      "Recall@500_mean": 0.014545454545454545,
      "Recall@500_std": 0.04230601392937186,
      "Recall@1000_mean": 0.03363636363636363,
      "Recall@1000_std": 0.05429234202172403,
      "AP_known_positive_retrieval_mean": 0.0007023663265722913,
      "AP_known_positive_retrieval_std": 0.0014904577312810983
    }
  ],
  "paired_LR_minus_SD": [
    {
      "metric": "Recall@20",
      "LR_minus_SD_mean": 0.004545454545454545,
      "difference_std": 0.019912992141599133,
      "positive_difference_repeats": 5,
      "negative_difference_repeats": 0
    },
    {
      "metric": "Recall@50",
      "LR_minus_SD_mean": 0.001948051948051948,
      "difference_std": 0.012838585106807321,
      "positive_difference_repeats": 3,
      "negative_difference_repeats": 0
    },
    {
      "metric": "Recall@100",
      "LR_minus_SD_mean": 0.002727272727272727,
      "difference_std": 0.015586055272524128,
      "positive_difference_repeats": 3,
      "negative_difference_repeats": 0
    },
    {
      "metric": "Recall@500",
      "LR_minus_SD_mean": 0.02645724984397753,
      "difference_std": 0.057858817829658654,
      "positive_difference_repeats": 27,
      "negative_difference_repeats": 5
    },
    {
      "metric": "Recall@1000",
      "LR_minus_SD_mean": 0.026072072693323713,
      "difference_std": 0.07569421954556169,
      "positive_difference_repeats": 30,
      "negative_difference_repeats": 12
    },
    {
      "metric": "AP_known_positive_retrieval",
      "LR_minus_SD_mean": 0.0010430845925873955,
      "difference_std": 0.003070117238493865,
      "positive_difference_repeats": 72,
      "negative_difference_repeats": 28
    }
  ],
  "selected_network_for_fusion": "original_author_SD, notLR and noGO/domain",
  "strictness": "network label-isolated100holdouts complete; reused57knownpositives exploratorysupplement, controls weak; not independentexternalvalidation",
  "control_biological_definition": "author0 labels; experimentallyexcludedTBNfunction notverified"
}

原作者距离与最终分数均复现；100轮及嵌套训练内LR参数选择是新增评价。严格隔离留出标签，但无外部独立验证。最终候选排除全部120已用于建模的标签；全网络表另保留它们并标记。AP为已知阳性对未标注背景的检索AP，不能当作真实全基因组Precision。
