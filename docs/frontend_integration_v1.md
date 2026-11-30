# MaizeGene 后端联调 V1

正式排名发布：`sd_721_20261130_v1`。298功能（90性状、208GO），44,303个B73 v5基因。
本交付不修改前端、不启动网站、不部署。基于最新main选择性移植后端；未合并任何前端分支。

## 前端页面与接口对应

|页面功能|优先接口|说明|
|---|---|---|
|基因详情、GO、Domain、转录本|`GET /genes/{gene_id}`|分别读取gene/go/protein_domains/transcripts/counts，不把注释当实验验证|
|PanGene及同源|`GET /api/v1/genes/{gene_id}/pan`、`.../orthologs`|分页独立，保留关系来源|
|基因文献|`GET /genes/{gene_id}/literature`|include_semantic默认false；提及与已审校证据分开|
|文献语义检索|`POST /literature/search`|需要已有FAISS及Embedding服务|
|功能名称、同义词检索|`GET /api/v1/function-prediction/functions?q=...`|现有规范名称和别名规则；不接入开发中的多粒度Embedding或意图模块|
|正式298功能目录|`GET /api/v1/rankings/functions`|只返回发布版已预计算功能|
|功能候选、分页、区域|`GET /api/v1/rankings/functions/{function_id}/candidates`|SQLite只读，不运行SD|
|基因反查功能|`GET /api/v1/rankings/genes/{gene_id}/functions`|返回包括零分、无覆盖在内的状态；原始分数不能跨功能比较|
|候选网络与文献证据|`GET /api/v1/rankings/functions/{function_id}/evidence?gene_id=...`|网络距离与参考文献分开展示|
|正式完整CSV导出|`GET /api/v1/rankings/functions/{function_id}/export`|流式全部44,303状态行，固定release，不仅导出当前页|
|自定义参考基因|`POST /api/v1/custom-predictions/validate`、`.../predict`|先校验再显式实时SD，不使用语义分数代替网络评分|
|科研证据和AI问答Beta|`POST /api/v1/qa/retrieve`、`.../answer`|建议先mode=evidence；可读SQLite和配置好的只读Neo4j|
|MCL模块|`GET /api/v1/function-prediction/modules`、`.../modules/{module_id}`|成员查询，不是因果阳性或SD评分|

## 固定查询与实时预测边界

固定功能查询使用`/api/v1/rankings/...`，不会因缺少记录自动运行SD。缺少数据库返回503；未预计算功能返回404。
`/api/v1/function-prediction/predict`是保留兼容的历史实时接口，可接受function_id/query或seed_genes，并支持评价排除参数；新页面固定功能不得用它代替预计算查询。自定义种子优先使用明确命名的custom-predictions接口。
`/api/v1/genes/{gene_id}/predictions`、`/api/v1/go/{go_id}/genes`、`/api/v1/predictions/unknown-genes`、`/api/v1/traits/{trait_id}/genes`属于历史冻结模型兼容接口，数据和版本独立，不是正式298功能SD排名；需单独可用的旧数据包。实际保留路径以以下路由表为准。

## 分页、评分与状态

正式分页参数为limit（默认20，1–200）和offset（0–1,000,000），响应items/total/limit/offset/has_more。图谱分页上限和family_page见各接口参数。不要将一个接口的offset上限套到另一接口。
候选排序sort=score_desc（默认）、score_asc、gene、rank。基因ID仅固定显示顺序，同分的统计排名不因显示顺序改变。
|字段|类型|准确含义|
|---|---|---|
|gene_id / native_gene_id|string / string或null|正式SQLite中的V5 / 原始V4；实时接口对应gene_id_v5 / original_gene_id|
|score / original_score|number或null|`N1 + 0.01*N2`网络关联分数，不是概率；不跨功能校准|
|score_units|integer或null|`100*N1+N2`，用于精确同分比较|
|N1 / N2|integer或null|与实际参考种子无向无权最短距离恰为1 / 恰为2的种子数量；距离0和>2不贡献|
|rank_min / rank_max|integer或null|完整可评分非参考V5背景中的同分组首/末名；不能将rank_min当成唯一确定名次|
|status|string|下表六种正式状态|
|release / run_id / model_id / data_version|object / string|发布、功能计算批次、模型与输入版本；请求可显式固定release_id|
|chromosome / start / end|string或null / integer或null|B73v5一基闭区间；过滤保留全局排名，不重排区间|
|network_support|array|reference_gene_v4及distance；参考文献支持参考基因，不证明候选因果功能|

|status|界面含义|
|---|---|
|SCORED|正分候选，有网络关联支持|
|ZERO_SCORE|可评分但SD为0；不是功能阴性|
|REFERENCE|已知参考基因，排除候选排名|
|UNMAPPED|没有严格V4–V5对应；score/rank均null|
|NO_NETWORK_SUPPORT|基因不在网络；不是功能阴性|
|NO_REFERENCE_SUPPORT|没有有效网络参考，弃权|

默认候选查询返回全部状态。若只展示具有正向网络证据的候选，请显式status=SCORED。不得把null转0，也不得把UNMAPPED视为未知基因不存在。
区间参数chromosome必须与start/end配合，start/end为正整数且start≤end。染色体别名接受1/chr1等；不能用V4坐标过滤V5正式排名。

## AI问答Beta与降级

`/api/v1/qa/capabilities`增加generation_status=BETA及数值校验限制。此前真实DeepSeek调用由用户确认成功，本轮没有调用DeepSeek，也没有再次验证生成语义质量。
`mode=evidence`仅返回证据摘要，generation_used=false；`auto`在未配置/生成失败时回退证据；`generate`要求显式模型配置，失败可能503。provider=compatible、HTTPS /v1、host allowlist、模型名和服务端API Key缺一不可，密钥不进请求或前端。
`status=NEEDS_CLARIFICATION`显示clarification_options，不自动选择相近性状；`INSUFFICIENT_EVIDENCE`显示资料不足。
`ANSWER_WITHHELD`或answer_type=generation_rejected时禁止展示未通过的答案；显示rejection_reason，继续展示authoritative_rankings、evidence、source_warnings，可调用/retrieve重新获得证据。
当前数字校验可能误拦截合法基因名/背景/数值描述，未认定完全解决。引用ID校验不等于科研结论蕴含验证；validation.scientific_entailment_review保留NOT_AUTOMATICALLY_VERIFIED。
结构化SQLite数值始终作为权威预测数值，生成文字不得覆盖score/rank。Neo4j缺失产生NEO4J_NOT_CONFIGURED或NEO4J_READ_UNAVAILABLE等来源警告，不伪装成无生物学证据。

## HTTP错误

422：非法ID/分页/区间/未知自定义参考；404：未知基因或功能/缺少已发布结果；409：歧义功能、基因映射冲突或旧实时缓存版本；503：外部数据库、索引、证据、模型服务不可用。
排名、实时预测和QA通常返回`{"detail":{"code":"...","message":"..."}}`；早期基因图谱接口可能返回字符串detail；FastAPI字段校验为数组detail。前端应兼容三种，不能假设所有错误都有统一字符串。

## 实际请求示例

```http
GET /api/v1/rankings/functions/trait:kernel_development/candidates?status=SCORED&limit=20&offset=0&release_id=sd_721_20261130_v1
GET /api/v1/rankings/genes/Zm00001eb040690/functions?limit=20
GET /api/v1/rankings/functions/trait:kernel_development/evidence?gene_id=Zm00001eb040690&limit=20
```

```json
{"seed_genes":["Zm00001eb040690"],"region":{"assembly":"B73v5","chromosome":"1","start":1,"end":300000000}}
```
以上JSON发往POST /api/v1/custom-predictions/validate或/predict。参考由用户提供，不自动具有功能验证资格。

```json
{"question":"籽粒发育候选的网络证据是什么？","function_ids":["trait:kernel_development"],"mode":"evidence","max_evidence":3}
```
以上JSON发往POST /api/v1/qa/answer。

## 真实响应样例与字段契约

[Mock样例目录](mock/backend_integration_v1/)中的JSON均由进程内真实SQLite/功能证据查询脱敏生成，封装为sample_type/request/status_code/response；前端绑定response。它们不是独立Mock服务器，不包含模型生成答案。manifest记录来源和实际耗时。
本轮本地Neo4j未连通，所以没有冒充真实图谱成功响应；基因详情、PanGene和同源的返回类型仍由[OpenAPI](frontend_openapi_v1.json)中的GeneDetail/PanResponse/OrthologResponse完整定义，历史Mock回归与真实连接验证分别计数。
真实首位籽粒候选：Zm00001eb040690，N1=3、N2=5、score=3.05、rank_min=rank_max=1。仅为固定发布内容示例，不是准确率证明。
所有路径、参数类型、范围、必填条件、请求体及有声明的响应模型见以下清单与机器可读[OpenAPI](frontend_openapi_v1.json)。未声明response_model的端点，其真实输出字段见mock JSON；未取得真实数据的返回不伪造样例。

## 全部当前注册API

### POST `/literature/search`

Search Literature

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|

JSON请求体：`backend__literature_api__SearchRequest`；完整字段见OpenAPI.components.schemas。

### GET `/api/v1/genes/{gene_id}/pan`

Gene Pan

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|gene_id|path|string|True|{"minLength": 1, "maxLength": 100, "pattern": "^[A-Za-z0-9][A-Za-z0-9_.:-]{0,99}$"}|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 100}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 100000}|
|family_limit|query|integer|False|{"default": 3, "minimum": 1, "maximum": 10}|
|family_offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 100000}|

成功响应类型：`PanResponse`。

### GET `/api/v1/genes/{gene_id}/orthologs`

Gene Orthologs

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|gene_id|path|string|True|{"minLength": 1, "maxLength": 100, "pattern": "^[A-Za-z0-9][A-Za-z0-9_.:-]{0,99}$"}|
|species|query|string / null|False|{}|
|homology_type|query|string / null|False|{}|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 100}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 100000}|

成功响应类型：`OrthologResponse`。

### GET `/api/v1/genes/{gene_id}/predictions`

Gene Predictions

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|gene_id|path|string|True|{"minLength": 1, "maxLength": 100}|
|limit|query|integer|False|{"default": 10, "minimum": 1, "maximum": 100}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 100000}|

成功响应类型：`GenePredictions`。

### GET `/api/v1/go/{go_id}/genes`

Go Genes

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|go_id|path|string|True|{"pattern": "(?i)^GO:[0-9]{7}$"}|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 100}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 100000}|

成功响应类型：`GOTermGenes`。

### GET `/api/v1/predictions/unknown-genes`

Unknown Genes

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|namespace|query|string / null|False|{}|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 100}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 100000}|

成功响应类型：`UnknownGenes`。

### GET `/api/v1/genes/{gene_id}/traits`

Gene Traits

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|gene_id|path|string|True|{"minLength": 1, "maxLength": 100}|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 100}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 100000}|
|evidence_limit|query|integer|False|{"default": 10, "minimum": 1, "maximum": 50}|
|evidence_offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 100000}|

成功响应类型：`GeneTraits`。

### GET `/api/v1/traits/{trait_id}/genes`

Trait Genes

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|trait_id|path|string|True|{"minLength": 1, "maxLength": 150}|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 100}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 100000}|
|evidence_limit|query|integer|False|{"default": 10, "minimum": 1, "maximum": 50}|
|evidence_offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 100000}|

成功响应类型：`TraitGenes`。

### GET `/api/v1/function-prediction/functions`

Functions

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|q|query|string|False|{"default": "", "maxLength": 1000}|
|kind|query|string / null|False|{}|
|rankable|query|boolean / null|False|{}|
|retrievable|query|boolean / null|False|{}|
|evaluated|query|boolean / null|False|{}|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 200}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 1000000}|

### GET `/api/v1/function-prediction/coverage`

Coverage

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|

### GET `/api/v1/function-prediction/functions/{function_id}`

Function

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|function_id|path|string|True|{}|

### GET `/api/v1/function-prediction/functions/{function_id}/seeds`

Seeds

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|function_id|path|string|True|{}|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 200}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 1000000}|

### GET `/api/v1/function-prediction/evidence`

Evidence

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|function_id|query|string / null|False|{}|
|gene_id|query|string / null|False|{}|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 200}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 1000000}|

### GET `/api/v1/function-prediction/modules`

Modules

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|network|query|string / null|False|{}|
|gene_id|query|string / null|False|{}|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 200}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 1000000}|

### GET `/api/v1/function-prediction/modules/{module_id}`

Module

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|module_id|path|string|True|{}|
|limit|query|integer|False|{"default": 100, "minimum": 1, "maximum": 200}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 1000000}|

### POST `/api/v1/function-prediction/predict`

Predict

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 200}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 1000000}|

JSON请求体：`PredictionRequest`；完整字段见OpenAPI.components.schemas。

### GET `/api/v1/function-prediction/predictions/{prediction_id}`

Prediction

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|prediction_id|path|string|True|{}|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 200}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 1000000}|

### GET `/api/v1/function-prediction/predictions/{prediction_id}/candidates/{gene_id}/evidence`

Explanation

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|prediction_id|path|string|True|{}|
|gene_id|path|string|True|{"pattern": "^(?:Zm00001eb\\d{6}&#124;Zm00001d\\d{6})$"}|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 200}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 1000000}|

### GET `/api/v1/function-prediction/predictions/{prediction_id}/export`

Export

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|prediction_id|path|string|True|{}|

实际响应为UTF-8 BOM text/csv流及Content-Disposition附件头，非JSON。

### GET `/api/v1/qa/capabilities`

Capabilities

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|

### POST `/api/v1/qa/retrieve`

Retrieve

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|

JSON请求体：`RetrievalRequest`；完整字段见OpenAPI.components.schemas。

### POST `/api/v1/qa/answer`

Answer

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|

JSON请求体：`AnswerRequest`；完整字段见OpenAPI.components.schemas。

### GET `/api/v1/rankings/versions`

Versions

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|

### GET `/api/v1/rankings/functions`

Functions

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|q|query|string|False|{"default": "", "maxLength": 1000}|
|kind|query|string / null|False|{}|
|release_id|query|string / null|False|{}|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 200}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 1000000}|

### GET `/api/v1/rankings/functions/{function_id}/candidates`

Candidates

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|function_id|path|string|True|{}|
|release_id|query|string / null|False|{}|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 200}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 1000000}|
|sort|query|string|False|{"default": "score_desc", "enum": ["score_desc", "score_asc", "gene", "rank"]}|
|status|query|string / null|False|{}|
|chromosome|query|string / null|False|{}|
|start|query|integer / null|False|{}|
|end|query|integer / null|False|{}|

### GET `/api/v1/rankings/genes/{gene_id}/functions`

Gene Functions

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|gene_id|path|string|True|{"pattern": "^(?:Zm00001eb\\d{6}&#124;Zm00001d\\d{6})$"}|
|release_id|query|string / null|False|{}|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 200}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 1000000}|

### GET `/api/v1/rankings/functions/{function_id}/evidence`

Evidence

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|function_id|path|string|True|{}|
|gene_id|query|string / null|False|{}|
|release_id|query|string / null|False|{}|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 200}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 1000000}|

### GET `/api/v1/rankings/functions/{function_id}/export`

Export

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|function_id|path|string|True|{}|
|release_id|query|string / null|False|{}|

实际响应为UTF-8 BOM text/csv流及Content-Disposition附件头，非JSON。

### POST `/api/v1/custom-predictions/validate`

Validate

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|

JSON请求体：`CustomRequest`；完整字段见OpenAPI.components.schemas。

### POST `/api/v1/custom-predictions/predict`

Predict

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|limit|query|integer|False|{"default": 20, "minimum": 1, "maximum": 200}|
|offset|query|integer|False|{"default": 0, "minimum": 0, "maximum": 1000000}|

JSON请求体：`CustomRequest`；完整字段见OpenAPI.components.schemas。

### GET `/health`

Health

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|

### GET `/genes/{gene_id}`

按基因 ID 查询 Gene、GO、ProteinDomain 和 Transcript

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|gene_id|path|string|True|{"minLength": 1, "maxLength": 100, "pattern": "^[A-Za-z0-9][A-Za-z0-9_.:-]{0,99}$"}|

成功响应类型：`GeneDetail`。

### GET `/genes/{gene_id}/literature`

按基因 ID 查询候选文献与已核验证据

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|
|gene_id|path|string|True|{"minLength": 1, "maxLength": 100, "pattern": "^[A-Za-z0-9][A-Za-z0-9_.:-]{0,99}$"}|
|offset|query|integer|False|{"default": 0, "minimum": 0}|
|limit|query|integer|False|{"default": 5, "minimum": 1, "maximum": 25}|
|include_semantic|query|boolean|False|{"default": false}|

成功响应类型：`GeneLiterature`。

### GET `/`

Home

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|

### POST `/search`

Search Genes

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|

JSON请求体：`backend__main__SearchRequest`；完整字段见OpenAPI.components.schemas。

### POST `/api/search`

Unified Search

|参数|位置|类型|必填|默认/约束|
|---|---|---|---|---|

JSON请求体：`UnifiedSearchRequest`；完整字段见OpenAPI.components.schemas。

## 服务端数据与未验收事项

独立数据清单与配置：[backend_runtime_data_v1.md](backend_runtime_data_v1.md)。数据库/模型/FAISS/文献/网络/虚拟环境不会随Git发布。
尚未替换稳定接口：多粒度切片、意图识别和理由、基因语义检索优化；本轮不重新编码向量，不推送实验实现。
本轮离线测试不启动HTTP监听端口；不等同于服务器联调、正式Neo4j连接验收或DeepSeek完整质量验收。跨域、反向代理、认证策略及服务器路径需要部署阶段配置，本轮未部署。
