# 任务状态

日期：2026-11-26。

| 工作项 | 状态 | 真实结果 |
|---|---|---|
| 历史独立PASS及基线冻结 | COMPLETED | 原历史校验PASS，150份关键文件SHA256；结束时再独立核对 |
| 119条原始阳性逐条登记 | COMPLETED_WITH_NA | 原ID/映射/网内/风险/资格均保留，缺证字段NA，不擅自删除 |
| 原始功能研究核验 | PARTIALLY_COMPLETED | 10个试点已核查；56籽粒候选论文元数据，5TBN来源，未宣称全119完成原始因果审校 |
| TBN Supplementary Data11 | BLOCKED | 官方URL连续2次TLS失败，已停止；其余52个TBN逐基因原始来源待补 |
| A/B/C/D与泄漏分层 | COMPLETED_AS_AUDIT | A7/B3/D109，C0；D不是阴性；A不是独立测试资格 |
| 合法独立融合测试集 | BLOCKED | 全通道历史快照/目标知识隔离/外部新标签条件未成立，当前独立资格0 |
| 最低成本知识找回协议 | READY_NOT_RUN | 可复用现排名，不宣称未知功能性能，本轮不算指标 |

## 核心文件

- positive_evidence_registry.csv：119条记录，包含来源、证据、严格映射和资格。
- label_provenance_audit.md：证据判定和不同计数分母解释。
- leakage_risk_matrix.csv：119条RAG与INM分开审计。
- validation_cohort_candidates.csv：最多10个来源明确的试点，全部当前独立资格NO。
- minimal_validation_protocol.md：三种方案的门槛和最低成本路径。
- baseline_freeze_manifest.csv / evidence_inputs_freeze_manifest.csv：路径和SHA256。
- tables/pilot10_primary_adjudication.csv、references/：原始研究定位、官方元数据、失败回执。
- audit/final_independent_validation.json：最终独立校验；只有该文件PASS才宣称本轮交付通过。

不修改历史排名、标签、模型、网络、Embedding、指标或任何服务器/网站/Neo4j/jxcgj文件；没有新训练、检索推理或融合评价。
