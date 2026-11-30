# 后端联调交付 V1

分支：`release/backend-integration-v1`，基于origin/main `8ab6918fc2169ad33eacf03fef8dd15ff8b50151`。
正式SQLite发布：`sd_721_20261130_v1`。原工作区及前端分支未修改，历史实验没有整体合入。

## 实际测试

- 后端回归及契约：84项通过，0失败，0错误，0跳过。包括Mock工程测试和真实SQLite测试，二者未混称。
- 真实SQLite只读核对：44,303基因、298功能（90性状/208GO）、13,202,294状态、6,800,779可评分、2,687,529正分；数据库7,829,819,392字节，不上传Git。
- 正式分页、区间过滤、保留全局同分排名、基因反查、网络证据及44,303行单功能完整导出通过；固定查询不会调用SD。
- 新增部署路径和直接数据加载适配，SD score函数AST与原后端完全一致，作者30,966基因评分逐项回归通过；不重新评价121折或训练模型。
- 36个API操作由实际OpenAPI导出；12个真实本地SQLite/目录/证据请求样例已脱敏，另有manifest。没有启动HTTP网站。
- Neo4j真实连接尝试返回ServiceUnavailable。本轮没有生成真实图谱成功样例；图谱/文献降级有Mock回归，不能等同真实环境验收。
- DeepSeek为Beta。此前真实生成调用成功由用户确认，本轮未调用付费API；数值校验仍可能误拦截合法内容，前端必须保留结构化排名及证据降级。
- 全环境pip check发现既有matplotlib 3.10.0 / pyparsing 2.2.0冲突。后端不依赖matplotlib，所用运行模块均成功导入；未修改共享环境。httpx TestClient有弃用提示，但84项测试实际通过。

## 前端当前可以开发

基因详情和关联页布局、GO/Domain/PanGene/同源字段展示、文献候选与已核验证据分区、功能目录与歧义选择、正式候选分页/区域/反查/导出、自定义参考校验及实时预测结果展示、证据卡片与QA Beta降级。无完整数据时使用真实脱敏样例进行布局；涉及数据库服务的联通仍需实际环境。

接口、参数、响应字段及错误见[frontend_integration_v1.md](frontend_integration_v1.md)；完整机器契约见[frontend_openapi_v1.json](frontend_openapi_v1.json)。[Mock目录](mock/backend_integration_v1/)，[独立数据依赖](backend_runtime_data_v1.md)，[校验结果](backend_integration_verification_v1.json)。文件清单SHA256按UTF-8文本剥离可选BOM、统一LF换行后计算，避免Windows/Linux检出编码和换行造成误报；清单本身不做递归自哈希。

## 剩余工作

服务器提供外置SQLite、功能证据包、严格映射和自定义预测图；配置Neo4j及向量/FAISS路径后复测真实联通。LLM配置必须由管理员保管，继续处理答案数字校验及科研语义人工审核。多粒度Embedding、意图识别与解释、基因语义检索优化没有替换稳定接口。前端联调、部署、认证及反向代理配置均未在本轮执行。

## 明确提交文件

- `.gitignore`
- `.env.example`
- `backend/README.md`
- `backend/main.py`
- `backend/requirements.txt`
- `backend/requirements-test.txt`
- `backend/requirements-import.txt`
- `backend/api_v1_prediction.py`
- `backend/literature_api.py`
- `backend/api_v1_custom_prediction.py`
- `backend/api_v1_function_prediction.py`
- `backend/api_v1_rankings.py`
- `backend/api_v1_scientific_qa.py`
- `backend/function_data_release.py`
- `backend/function_prediction_data_release.json`
- `backend/function_prediction_service.py`
- `backend/integrated_scientific_qa.py`
- `backend/prediction_rank_schema.sql`
- `backend/prediction_rank_store.py`
- `backend/ranking_precompute.py`
- `backend/runtime_config.py`
- `backend/sd_runtime.py`
- `backend/scientific_qa_service.py`
- `backend/release_contract.json`
- `backend/tests/test_function_prediction.py`
- `backend/tests/test_release_contract.py`
- `backend/tests/test_scientific_qa.py`
- `backend/tests/test_system_integration.py`
- `scripts/build_frontend_contract.py`
- `scripts/export_frontend_examples.py`
- `scripts/import_sd_production.py`
- `docs/backend_runtime_data_v1.md`
- `docs/frontend_integration_v1.md`
- `docs/frontend_openapi_v1.json`
- `docs/backend_integration_verification_v1.json`
- `docs/backend_integration_release_v1.md`
- `docs/backend_integration_files_v1.csv`
- `docs/mock/backend_integration_v1/candidates.json`
- `docs/mock/backend_integration_v1/evidence.json`
- `docs/mock/backend_integration_v1/function_detail.json`
- `docs/mock/backend_integration_v1/function_seeds.json`
- `docs/mock/backend_integration_v1/functions.json`
- `docs/mock/backend_integration_v1/gene_functions.json`
- `docs/mock/backend_integration_v1/invalid_interval.json`
- `docs/mock/backend_integration_v1/manifest.json`
- `docs/mock/backend_integration_v1/qa_capabilities.json`
- `docs/mock/backend_integration_v1/qa_evidence.json`
- `docs/mock/backend_integration_v1/region.json`
- `docs/mock/backend_integration_v1/unknown_function.json`
- `docs/mock/backend_integration_v1/versions.json`
