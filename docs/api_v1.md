# MaizeGene API v1 扩展

API 复用正式项目的 FastAPI 应用、Neo4j 连接池和冻结模型文件。基因页通过同源地址读取已有 GO 注释，并使用站点内的分类表展示。基因页的 BLAST 图是模拟演示。

## 请求

| 接口 | 请求示例 |
| --- | --- |
| 泛基因组 | `GET /api/v1/genes/Zm00001eb070010/pan?limit=5&family_limit=2` |
| 跨物种同源 | `GET /api/v1/genes/Zm00001eb274190/orthologs?species=Oryza%20sativa&homology_type=ortholog_one2many&limit=5` |
| 小麦同源 | `GET /api/v1/genes/Zm00001eb274190/orthologs?species=Triticum%20aestivum&limit=5` |
| 基因 GO | `GET /api/v1/genes/br2/predictions?limit=3` |
| GO 候选基因 | `GET /api/v1/go/GO:0000723/genes?limit=3` |
| 无 GO 注释基因候选 | `GET /api/v1/predictions/unknown-genes?namespace=BP&limit=3` |
| 基因性状 | `GET /api/v1/genes/Zm00001eb000060/traits?limit=3` |
| 性状关联基因 | `GET /api/v1/traits/PPTO:0000126/genes?limit=3` |
| 开花时间证据 | `GET /api/v1/traits/PPTO:0000155/genes?limit=3` |
| 籽粒产量证据 | `GET /api/v1/traits/PPTO:0000355/genes?limit=3` |

`limit` 范围为 1–100，`offset` 为 0–100000。Pan 家族使用独立的 `family_limit`（1–10）与 `family_offset`，`limit/offset` 应用于每个家族的成员。基因 GO 查询独立分页已有注释和三个 GO 分支。性状查询独立分页关联基因、证据上下文和每个覆盖组。每条已知关联内部的来源记录用 `evidence_limit`（1–50）与 `evidence_offset` 分页。已知对象无关联或候选时返回 200 和空列表。未知对象返回 404，无法唯一映射的基因别名返回 409，参数格式不合法返回 422，依赖资源不可用返回 503。

## 返回示例

以下 JSON 为主要字段节选。Pan 和 Ortholog 示例的成员或来源元数据使用 Mock。生产图尚未联调。

**Pan 家族**

```json
{"gene_id":"Zm00001eb070010","families":[{"pan_gene_id":"pan-zea.v4.pan00001","member_count":3,"member_data_status":"available","members":[{"member_gene_id":"mock_member_001","material_id":"mock_material","source_id":"maizegdb"}],"member_page":{"limit":1,"offset":1,"has_more":true}}]}
```

节点和关系投影沿用现有只读导出定义。PanGene ID 取 `pan_gene_id` 或 `id`。PanMember 基因取 `gene_model_id` 或 `id`，材料取 `accession`、`material_id` 或 `line`。成员数按图中去重的 PanMember 节点统计。缺少 PanMember 子图时返回 `member_count: null` 和 `pan_member_data_unavailable`。实图恢复可用后，可用下面的参数化查询核对属性。`gene_id` 绑定为 `Zm00001eb070010`。

```cypher
MATCH (g:Gene {gene_id:$gene_id})-[r:MEMBER_OF_PANGENE|MEMBER_OF_PAN_GENE]->(p:PanGene)
WITH r,p LIMIT 3
OPTIONAL MATCH (p)-[m:HAS_MEMBER]->(member:PanMember)
RETURN keys(p) AS family_fields, type(r) AS family_relationship,
       keys(member) AS member_fields, type(m) AS member_relationship
LIMIT 5
```

**Ortholog**

```json
{"gene_id":"Zm00001eb274190","orthologs":[{"target_gene_id":"BGIOSGA020710","species":"Oryza sativa","taxon_id":"4530","homology_type":"ortholog_one2many","target_perc_id":95.7101,"evidence_id":"mock_evidence","source_id":"ensembl_compara","dataset_release_id":"mock_release"}],"page":{"limit":1,"offset":2,"has_more":true}}
```

`species` 对源物种名称做不区分大小写的精确匹配。`target_perc_id` 是原始字段，降序排列，空值放在末尾。

**基因 GO**

```json
{"gene_id":"Zm00001eb000060","annotation_status":"no_observed_annotation","observed_go":[],"go_branches":[{"namespace":"BP","status":"exploratory_prediction","abstention_reason":null,"candidates":[{"GO_id":"GO:0000723","GO_name":"telomere maintenance","score":0.09999999403953552,"rank":1,"feature_modalities":["pan"],"source":"go_v1_frozen_deployment_cache"}]}],"model_version":"MaizeGene GO v1.0 snapshot_proxy"}
```

**GO 反向查询**

```json
{"GO_id":"GO:0000723","GO_name":"telomere maintenance","namespace":"BP","status":"exploratory_ranking_enabled","model_version":"MaizeGene GO v1.0 snapshot_proxy"}
```

`candidates` 返回冻结模型的正分候选及原始 GO 术语内排名，过滤快照中已有该术语的基因。快照存在但超出冻结预测词表的术语返回 `outside_frozen_prediction_vocabulary`。基因 GO 查询的已有注释与 BP、MF、CC 候选分开，功能特征字段表示可用模态。

**无 GO 注释基因候选**

```json
{"annotation_scope":"no_GO_in_frozen_snapshot","candidates":[{"gene_id":"Zm00001eb000060","GO_id":"GO:0000723","namespace":"BP","score":0.09999999403953552,"rank":1,"source":"go_v1_published_unknown_gene_predictions"}],"page":{"limit":1,"offset":0,"has_more":true}}
```

该接口分页单位是候选关系，按基因 ID、GO 分支、分支内名次展示。要查询特定基因的弃权原因，使用基因 GO 预测接口。

**基因性状**

```json
{"gene_id":"Zm00001eb000030","known_associations":[],"exploratory_predictions":[],"enabled_trait_scores":[{"trait_id":"PPTO:0000126","trait_name":"株高","score":null,"rank":null,"coverage_group":"none","abstention_reason":"abstained_no_comparable_features","model_version":"MaizeGene-Trait Similarity Ranker v0.2"}]}
```

**性状关联基因**

```json
{"trait":{"trait_id":"PPTO:0000126","trait_name":"株高","prediction_status":"exploratory_ranking_enabled","frozen_seed_count":29},"rank_scope":"within_exact_coverage_group","unscored_genes_by_status":{"abstained_no_comparable_features":6232}}
```

`known_associations` 含证据及来源编号，`exploratory_groups` 包含独立的七个株高覆盖组。73 个主题可检索，只有株高启用了探索性排序。其他主题返回 `evidence_only`、空探索性覆盖组和空模型版本。相关但不等同的表型、仅定位到 GWAS 位点的记录及文献辅助证据保留在 `evidence_context`。GWAS 记录是关联候选。GO 与性状分数是冻结模型的排序量，株高组间未校准。

## 验收和兼容性

新增测试 14 项、原有后端测试 12 项全部通过。与 040dad2 对照，7 条原 OpenAPI 路径及原响应结构一致。

- Pan 和 Ortholog 通过 HTTP 层与 Neo4j 驱动 Mock 验证参数绑定、只读事务和分页。使用现有 Neo4j 凭据尝试实际只读连接时，Bolt 拒绝连接，实图 Cypher 和 PanMember 属性尚待确认。
- GO 和性状通过 FastAPI 内存客户端读取真实冻结模型及输出，包含 `br2`、`Zm00001eb000060`、`Zm00001eb000030`、GO 反查、株高七组、开花时间、籽粒产量和 404 测试。
- 原基因详情、基因文献、语义检索、统一检索与静态前端继续走原实现。兼容性测试使用内存客户端和依赖 Mock。原前端 7 个文件与基线一致。

## 本地验证

在正式项目目录运行测试。默认从项目根目录读取现有冻结资产。如需指定另一个已发布的资产位置，可用 `MAIZEGENE_FROZEN_PROJECT`。Neo4j、Embedding 和文献索引继续使用项目原有配置。

```powershell
Set-Location 'D:\cyq\maizeGene'
& .\.venv\Scripts\python.exe -B -m unittest discover -s tests -v
& .\.venv\Scripts\python.exe -B -m unittest discover -s backend/tests -v
```

## 修改文件

- `backend/main.py` 仅导入并注册两个新增路由。
- `backend/api_v1_graph.py`、`backend/api_v1_prediction.py`。
- `tests/test_pan_api.py`、`tests/test_ortholog_api.py`、`tests/test_prediction_api.py`。
- `docs/api_v1.md`。
