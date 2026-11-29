# 阶段一新管线修复

本轮使用标准库CSV/显式状态，未运行旧失败清理脚本。RA/TBN未评估功能计数改为NA，真实计算0保留；融合严格评价标BLOCKED，旧失败检查记录FAILED。原始输入与排名只读。

株高：原非空112，占位112，确认QTL区间0。原字段改为raw保留，端点为NA。其他既有GWAS/坐标资源仅有位点/基因坐标，没有核实的株高QTL区间。保留29弱GWAS种子，不升级因果。

独立校验以01_quality_validation.json为准，只有PASS才可标RESOLVED。

独立结果：01_quality_validation.json=PASS，最终audit/final_independent_validation.json=PASS。已校验修复DQ01–DQ03可标RESOLVED；旧失败脚本未运行。
