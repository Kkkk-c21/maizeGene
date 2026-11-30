# 后端联调独立数据依赖

代码分支不包含以下数据。正式版本为`sd_721_20261130_v1`，298功能=90性状+208GO，完整V5空间44,303基因。统计可由部署后的只读SQLite重新核对，不重新计算SD。

|模块|部署文件|配置及说明|
|---|---|---|
|固定排名查询、分页、区间、反向查询、证据和导出|`prediction_rankings_v1.sqlite`|`MAIZE_RANKING_DB`；原文件约7.83GB，精确字节见交付报告。SQLite读取使用mode=ro/query_only，不写入数据库|
|功能名称/同义词、规范定义及参考种子|`catalog.json`、`catalog_manifest.json`、`function_coverage_summary.csv`|`MAIZE_FUNCTION_DATA`指向已准入721版release目录；保留正式data_version与SHA256|
|功能及文献证据|同目录`evidence.sqlite`、`qa_incremental_evidence.json`、`prediction_freeze_manifest.json`|逐条保留来源，不包含完整文献Embedding；新代码freeze校验使用backend/release_contract.json，不依赖旧电脑源码绝对路径|
|覆盖口径问答|release下`coverage/`中的已有核对CSV/JSON|默认随release，或`MAIZE_COVERAGE_DATA`；保留coverage_set_reconciliation.csv、go_difference_summary.json、effective_seed_count_distribution.csv、candidate_union_coverage.csv等被问答引用的文件|
|自定义实时SD|`node_order.txt`、`full_binary_undirected_no_selfloops.npz`|`MAIZE_INM_CACHE`；固定30966原始AGPv4节点及原始SlimIO-lowconf稀疏图，无需Web端下载|
|严格版本转换|`strict_identity.json`|`MAIZE_STRICT_IDENTITY`；保持官方来源的冻结双向一对一v4_to_v5，不强制匹配|
|基因信息及坐标|`gene_registry.csv`、`agpv4_gene_coordinates.csv`|`MAIZE_GENE_REGISTRY`、`MAIZE_V4_COORDINATES`；版本坐标不混用|
|动态结果和距离缓存|可写空目录|`MAIZE_RUNTIME_CACHE`，与只读原始数据分离；不入Git；旧距离列可以只读复用，未命中的必要列按冻结SD实时计算|
|基因基础、GO/Domain/Transcript、PanGene、同源及知识图谱问答|已有Neo4j实例和图谱数据|只读查询；`NEO4J_URI/DATABASE/USER/PASSWORD`，支持旧NEO4J_AUTH。不复制Neo4j目录到Git|
|文献检索|`index.faiss`、`papers_index.csv`、`papers_master.csv`|`MAIZE_LITERATURE_INDEX`、`MAIZE_LITERATURE_CSV`；与768维EmbeddingGemma查询服务相容|
|历史基因语义检索|`maize_gene_emb.npy`、`maize_gene_ids.txt`|`MAIZE_GENE_EMBEDDINGS`；`EMBEDDING_API_URL`。稳定旧接口保留，尚在开发的语义/切片实验不替换它|
|Embedding查询|现有免费本地模型服务|`MAIZE_EMBEDDING_URL/MODEL`与旧`EMBEDDING_API_URL`分别配置；不随Git上传GGUF或向量|
|AI生成Beta|已授权模型服务|服务端环境配置MAIZE_QA_LLM_PROVIDER、BASE_URL、MODEL、API_KEY、ALLOWED_HOSTS；无配置时仅证据检索正常工作|
|旧GO/性状模型兼容路由|原冻结数据和原模型适配脚本|`MAIZEGENE_FROZEN_PROJECT`；可选历史依赖，不影响正式SQLite路由。该旧模块未在本轮迁移为新算法|

优先部署已完成的SQLite文件。仅当需要重新导入已有生产交付（不是重算排名）时使用：

```bash
python -m pip install -r backend/requirements.txt
python -m pip install -r backend/requirements-import.txt
python scripts/import_sd_production.py --source /srv/maizegene-data/production_bundle --db /srv/maizegene-data/prediction_rankings_v1.sqlite
```

外部production_bundle保留`current_release.json`、`releases/`、`objects/`、`shared/`及作者交付的`sqlite_import_rows.py`。导入脚本只消费该适配器的既有行，不重新生成网络、评分或排名。拒绝覆盖已有数据库和.building文件；完成总数、完整性、外键检查后才发布并启用。失败的.building文件保留待检查，不在本轮自动删除。

若不保留原目录层级，使用上表的单独环境变量；若保留层级，可只设置`MAIZE_DATA_ROOT`再覆盖数据库路径。所有路径在进程启动前配置，项目根目录.env也会在读取模块配置前加载。配置模板见根目录`.env.example`，不能提交真实.env。

本分支将运行代码与外部数据根目录分开，不需要把D盘路径写死到服务器。后端可从任意部署代码目录导入；本轮未启动网站或配置服务器反向代理。
