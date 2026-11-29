# 玉米多性状关联预测项目 v1：资源启动阶段

项目根目录：`D:\cyq\maizeGene`  
本阶段目录：`D:\cyq\maizeGene\experiments\multi_trait_prediction_v1`  
审计日期：2026-11-22

仅盘点数据、整理来源和审计建模条件；不训练，不修改网站/Neo4j/历史模型，不删除或覆盖原始数据。目录写入使用独占创建，已有同内容文件复用，冲突立即停止。

## 先读什么

1. [阶段评估](reports/trait_resource_assessment.md)：回答可行性、正例规模、验证缺口、复用/清洗和首发性状建议。
2. [资源总清单](resource_inventory/resource_inventory.csv)：1276份结构化资源/容器/历史代码参考，完整绝对路径与核实范围。
3. [18性状证据矩阵](trait_evidence/trait_evidence_matrix.csv)：P1单基因下界、P2/P3来源数、映射/交集与缺口。
4. [逐条证据](trait_evidence/evidence_records.csv)、[来源台账](references/source_catalog.csv)：每个计数可追到稳定URL/DOI和核实范围。
5. [待核问题](audit_questions.md)、[计数政策](config/assessment_policy.json)。

P1/P2/P3不是历史A/B/C/D的重命名；0表示本次未核实到条目，NA表示未确认。P2/P3数量按来源计，独立研究数量目前NA；去重论文不是独立群体。联合干预、不同终点和无注释均不能随意升级或作为负类。

## 目录

```text
multi_trait_prediction_v1/
├─ README.md
├─ audit_questions.md
├─ resource_inventory/
│  ├─ resource_inventory.csv
│  ├─ core_resource_summary.csv
│  └─ project_file_manifest.csv
├─ trait_evidence/
│  ├─ trait_evidence_matrix.csv
│  ├─ evidence_records.csv
│  ├─ p1_id_mapping.csv
│  ├─ local_trait_evidence_summary.csv
│  └─ local_gwas_trait_coverage.csv
├─ data_audit/
│  ├─ file_profiles.json
│  ├─ focused_resource_audit.json
│  ├─ modality_gene_coverage.csv
│  ├─ source_integrity.csv
│  ├─ source_schema_issues.csv
│  ├─ evidence_count_review.json
│  └─ verification.json
├─ references/
│  ├─ source_catalog.csv
│  ├─ targeted_research_notes.json
│  ├─ search_strategy.md
│  └─ INM_audit_reference.md
├─ reports/
│  └─ trait_resource_assessment.md
└─ config/
   ├─ assessment_policy.json
   ├─ delivery_manifest.csv
   └─ directory_tree.txt
```

本阶段新推荐优先做开花期证据准入，其次株高；两者均未达到新的独立监督评价准入。报告中的高温4个/花期3个P1为本次检索下界，不是领域总数。已有花期10个广义功能记录需复审，严格DTA50_DAP历史同口径记录为0。
