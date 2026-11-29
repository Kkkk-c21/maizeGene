# 任务六：融合与诊断完成，严格验证阻塞

{
  "state": "COMPLETE_EXPLORATORY_TBN_RAG_SD_FUSION",
  "common_candidates": 25177,
  "RAG_only": 19126,
  "unresolved_network": 5669,
  "known120_excluded_from_final_novel_candidates": true,
  "zero_network_candidates": 3348,
  "zero_network_tie_rank": 23503.5,
  "TopK_intersections": [
    {
      "K": 20,
      "RAG_vs_network": 0,
      "fusion_vs_RAG": 10,
      "fusion_vs_network": 9,
      "fusion_in_both_route_TopK": 0
    },
    {
      "K": 50,
      "RAG_vs_network": 0,
      "fusion_vs_RAG": 25,
      "fusion_vs_network": 25,
      "fusion_in_both_route_TopK": 0
    },
    {
      "K": 100,
      "RAG_vs_network": 1,
      "fusion_vs_RAG": 50,
      "fusion_vs_network": 49,
      "fusion_in_both_route_TopK": 1
    },
    {
      "K": 500,
      "RAG_vs_network": 19,
      "fusion_vs_RAG": 259,
      "fusion_vs_network": 260,
      "fusion_in_both_route_TopK": 19
    }
  ],
  "weight_sensitivity": [
    {
      "weights": "A25_N75",
      "Top20_overlap_main": 9,
      "Top50_overlap_main": 25,
      "Top100_overlap_main": 51
    },
    {
      "weights": "A50_N50",
      "Top20_overlap_main": 20,
      "Top50_overlap_main": 50,
      "Top100_overlap_main": 100
    },
    {
      "weights": "A75_N25",
      "Top20_overlap_main": 10,
      "Top50_overlap_main": 26,
      "Top100_overlap_main": 51
    }
  ],
  "coverage": {
    "GO_available": {
      "all_common": 22575,
      "all_common_fraction": 0.8966517059220718,
      "main_Top50": 49
    },
    "domain_available": {
      "all_common": 20617,
      "all_common_fraction": 0.8188823132223855,
      "main_Top50": 48
    },
    "TBN_expression_available": {
      "all_common": 0,
      "all_common_fraction": 0.0,
      "main_Top50": 0
    }
  },
  "label_paper_in_RAG_Top1000": true,
  "independence": "unconfirmed; GO/cardknownfunctionalanswers, networkmultiomics andexpressioncanoverlap; directGO/Domain doubleinput avoided byusingSDonly",
  "strict_fusion_prediction_validation_complete": false,
  "blocked_reason": "fixedcardvectorsandGO may containheldouttargetanswers; no perlabel primarysource cutoff; staticknownpositives excludedfromnovelcandidateuniverse",
  "allowed_claim": "retrieval+networkexploratoryranking, noRecallimprovement orfunctionprobability"
}

两路固定共同集合平均名次、等权RRF，未按阳性表现选择权重。RAG独有与未映射网络基因分表保存。标签来源论文与RAG文献检索重叠，单基因标签原始研究来源未齐，卡片及GO可能直接给出目标答案。因此不计算静态融合留出Recall/AP。
