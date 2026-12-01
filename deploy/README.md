# MaizeGene Windows 本地部署

正式入口为 [http://127.0.0.1:8000/site/](http://127.0.0.1:8000/site/)。
页面和基因 API 由同一个 FastAPI 提供，Rankings 由独立进程提供。

## 启动

先打开 Docker Desktop，确认已有 Neo4j 容器和数据卷。主后端使用项目
Python 3.12 虚拟环境，并从现有项目 `.env` 读取 Neo4j 凭据。

~~~powershell
Set-Location -LiteralPath 'C:\Users\11692\Desktop\maizeGene'
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\deploy\start-local.ps1
~~~

`Bypass` 仅应用于此次 Windows PowerShell 5.1 进程。脚本按 Neo4j、主 FastAPI、
Rankings 的顺序启动。已运行且符合要求的服务显示 `reused`，新启动的服务显示
`started`。遇到端口冲突会报告监听进程并退出。新启动进程的日志位于
`%LOCALAPPDATA%\MaizeGene\logs\<运行时间>\`，每个 Uvicorn 服务各有
stdout 和 stderr 文件。

## 端口和数据

| 用途 | 本机端点 | 容器、数据或启动方式 |
|---|---|---|
| 正式 FastAPI | HTTP `8000`，网页 `/site/`，接口文档 `/docs` | 项目 `.venv\Scripts\python.exe -m uvicorn backend.main:app --host 127.0.0.1 --port 8000`，由启动脚本传入 Bolt 地址 |
| 完整 Neo4j | Bolt `18688`，HTTP `18475` | Neo4j 5.26.32，容器 `maize-neo4j-homology-20261201`，`/data` 挂载 `maize_neo4j_homology_validation_20261201` |
| Rankings | HTTP `18081` | 独立工作目录 `D:\frontend_local_backend_delivery_v1`，使用自身 `.venv`、`rankings_app:app` 和 `prediction_rankings_compact_v1.sqlite` |
| 同源验证 API | HTTP `18082` | 连接完整 Neo4j `18688` |
| 回滚 Neo4j | Bolt `17688`，HTTP `17475` | 容器 `maize-neo4j-validation-20261201`，卷 `maize_neo4j_validation_20261201` |
| 回滚验证 API | HTTP `18083` | 已验证的旧版后端，连接回滚 Neo4j `17688` |

以上端点绑定 `127.0.0.1`。原始卷 `maize_neo4j_data` 由已停止的
`maize-neo4j` 保留。原有 Compose 服务 `maizegene-neo4j` 的 Bolt 为
`7688`，使用项目空库目录 `neo4j/data`。现有 Compose Web 配置会把 API
连到该 Compose 库。Caddy 不参与 Windows 正式部署，现场使用本页的启动脚本。

项目 `.env` 保留回滚地址 `17688`。启动脚本仅为新主 FastAPI 进程设置
`NEO4J_URI=bolt://127.0.0.1:18688`。直接运行 Uvicorn 时，若没有进程级覆盖，
则会读取 `.env` 并连接回滚库。

Rankings 可独立启动。在 `D:\frontend_local_backend_delivery_v1` 中运行已有的
`start_rankings.ps1`，其实际命令为
`.\.venv\Scripts\python.exe -m uvicorn rankings_app:app --host 127.0.0.1 --port 18081`。
该 SQLite 服务不依赖主 Neo4j。

## 就绪检查

脚本先执行 Bolt 认证和只读查询，再检查主后端健康、同源路由及实际 Bolt 连接，
最后核对 Rankings 的活动发布版本。也可手动检查：

~~~powershell
$main = 'http://127.0.0.1:8000'
$rankings = 'http://127.0.0.1:18081'
$gene = 'Zm00001eb081920'
Invoke-RestMethod "$main/health"
Invoke-RestMethod "$main/genes/$gene"
Invoke-RestMethod "$main/api/v1/genes/$gene/pan"
Invoke-RestMethod "$main/api/v1/genes/$gene/orthologs"
Invoke-RestMethod "$rankings/health"
Invoke-RestMethod "$rankings/api/v1/rankings/versions"
~~~

目标基因详情应返回 HTTP 200，Pan-genome 应返回 `pan-zea.v4.pan31832`
和 1 条 B73 成员，Ortholog 应返回 2 条小麦记录。Rankings 的
`active_release` 应为 `sd_721_20261130_v1`。

## 重启和回滚

重启主后端前，先确认没有运行中的 BLAST 任务，并保留需要的已完成结果。
BLAST 任务状态保存在进程内存中。用
`Get-NetTCPConnection -State Listen -LocalPort 8000` 查询监听 PID，
核对进程命令和创建时间后，只停止这个进程。确认端口释放后重新运行启动脚本。
Neo4j、Rankings 和验证服务保持运行。脚本已验证可重复运行，尚未进行
Windows 整机重启恢复验收。

若新版启动失败，保留日志。确认只能停止本次启动的新版 `8000` 进程，
并确认端口释放后，用已在 `18083` 验收的旧版副本恢复：

~~~powershell
$python = 'C:\Users\11692\Desktop\maizeGene\.venv\Scripts\python.exe'
$rollback = Join-Path $env:LOCALAPPDATA 'MaizeGene\rollback\96e8e0d-20261201-213104-4058\run-rollback.py'
& $python $rollback --port 8000
~~~

回滚入口读取项目 `.env` 的凭据，并在自己的进程内连接 `17688`。
复验 `/health` 和 `/genes/Zm00001eb081920` 均为 HTTP 200，
OpenAPI 应与 `18083` 的旧版一致，共 8 个操作。旧版没有两个同源路由。
保留所有原始卷、正式卷、验证卷及回滚目录，避免运行
`docker compose down -v` 或其他删除卷的命令。

## 最终交付清单

| 状态 | 内容 |
|---|---|
| 已完成 | 一键启动及复用检查、精确 Gene ID 查询、Gene Detail、GO、B73 范围 Pan-genome、Ortholog、独立 Rankings、40 条文献的 CSV 导入和检索。BLAST 手工提交、等待和同一 RID 重试已用本地桩验证，归档结果已验证解析和绘图。 |
| 待组员集成 | 交付匹配当前基因版本的向量和 Embedding 服务，接入可追溯的 BLAST 序列来源，补齐基因文献的 `papers_index.csv` 和 `papers_master.csv` 及接口，接入真实 AI 问答和证据检索服务。 |
| 暂不可用 | 语义关键词搜索、BLAST 自动取序列（HTTP 501）、Gene Detail 文献关联、AI 问答和证据检索。完整跨材料 Pan-genome 家族大小也未提供，页面成员数只覆盖 B73。 |

语义搜索需要 `embeddings/maize-gene-emb-768-full/` 下配套的
`maize_gene_ids.txt`、`maize_gene_emb.npy` 和 Embedding 服务
（默认 `127.0.0.1:18084`）。当前两份文件缺失，`POST /search` 返回 HTTP 503，
页面提示改用完整 Gene ID。`GET /genes/{gene_id}` 继续直接查询 Neo4j。
Literature Search 需要在浏览器导入现有 `website/literature.csv`。
实时 BLAST 依赖 NCBI，发布验收使用归档和本地测试响应。

### Git 保留范围

当前分支为 `frontend-integration`。本机交付需保留已验收的后端
`backend/main.py`、`backend/blast_service.py`，前端
`website/ai.html`、`website/gene.html`、`website/gene-blast.js`、
`website/gene-homology.js`、`website/gene-literature.js`、`website/index.html`、
`website/search.html`、`website/trait.html`，以及已跟踪的
`website/literature.csv`、`deploy/README.md` 和示例配置 `.env.example`。

当前未跟踪但应纳入交付的文件为 `deploy/start-local.ps1`、
`website/home.css`、`website/home-maize.png`。后两项由首页直接引用。

数据库卷、`neo4j/data`、库备份、Rankings SQLite、`.env`、密钥、虚拟环境、
服务日志及回滚目录应保留在本机，避免加入 Git。未跟踪的
`blast-test-*`、`blast_browser_test.py`、`maizegene-home-4.0-desktop.png`、
`BLAST_TEST_REPORT.md` 和 `FRONTEND_REVIEW.md` 是本机验收产物或工作记录，
与最小部署源文件分开保留。

原有 Compose/Caddy 和语音测试配置可参考
[Compose Web 配置](../compose.web.yml)与[后端说明](../backend/README.md)。
