# 后续交接

项目D:\cyq\maizeGene。先读本目录overall_status.md、blocked_tasks.md和finalize_retry_once.log。没有后台训练。

文件入口：
- prediction_failure_audit_v1/positive_gene_diagnostics.csv：逐基因各方法找回与网络特征。
- prediction_failure_audit_v1/tables/fold_positive_network_support.csv：2800条逐轮阳性网络关系。
- fusion_validation_feasibility_v2/tables/unresolved_known_labels_exact_reasons.csv：2籽粒+8TBN标签映射失败原因。
- fusion_validation_feasibility_v2/config/target_masking_specification_v1.json：尚未认证的屏蔽规则。
- plant_height_data_preparation_v1/plant_height_label_inventory.csv：4469资源记录，QTL字段保留原始“-”，不能当实际区间。
- plant_height_data_preparation_v1/plant_height_network_coverage.csv：P1、旧29弱种子、B级GWAS分开。
- plant_height_data_preparation_v1/config/future_plant_height_RAG_queries.json：仅配置，未计算排名。

代码在本目录code/01_failure_audit.py、02_fusion_feasibility.py、03_plant_height_preparation.py。它们已成功运行，不重跑到相同输出。04_finalize_review.py失败并停止，不再本轮重试。

下一会话允许修复时：仅在新版本输出中将未评估功能字段显式置缺失（需先明确dtype），把原QTL字段按raw存储、将“-”作为占位符；不要重算模型或把原报告误当已清理完毕。原向量、图、旧结果和封存标签保持不动。

只读入口命令：
    Get-Content -LiteralPath 'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\research_quality_review_20261126\overall_status.md' -Encoding UTF8

Python沿用D:\cyq\maizeGene\.venv\Scripts\python.exe -B。禁止打开sealed_test标签，不修改服务器、网站、Neo4j、jxcgj或历史文件。
