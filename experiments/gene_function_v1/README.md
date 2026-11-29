
# 玉米 B73 v5 基因—GO 功能关联预测 v1.0

## 本次运行

离线图谱快照基准已完成。运行目录为 run_20261109_snapshot_proxy。主模型是 BP、MF、CC 分支各自选 k 的正例 KNN，输出关联分数和贡献邻居。快照标签缺少逐条文献、证据代码和限定符，结果适用于衡量留出基因上的快照注释恢复。独立实验级 GO 功能评价等待带 PMID 的合格标签。

- 数据审计见 run_20261109_snapshot_proxy/reports/data_quality_report.md。
- 封存与风险见 run_20261109_snapshot_proxy/reports/leakage_audit.md。
- 指标及区间见 run_20261109_snapshot_proxy/reports/final_test_report.md。
- 未知候选见 run_20261109_snapshot_proxy/results/unknown_gene_predictions.csv。
- 只读导出见 readonly_exports.cypher。

## 运行命令

在实验目录打开 PowerShell。项目现有 Python 3.12 虚拟环境已满足 requirements.txt。$run 必须指向新的空路径。图谱、性状和 ontology 的输入 SHA256 由准备程序记录。下面是同一快照上的工程复现入口，同一固定种子产生同一个留出队列。已消费的队列只能用于复现，修改模型后应由数据保管方提供新的独立测试队列。

~~~powershell
$project = 'D:\cyq\maizeGene'
$py = Join-Path $project '.venv\Scripts\python.exe'
$ontology = 'D:\cyq\1\plant-kg-audit-baseline-20260812\PlantKG-data\ontology\go-basic.obo'
$run = Join-Path $PWD 'run_reproduction_01'

& $py -B -u .\src\prepare_run.py --project $project --ontology $ontology --run $run --allow-snapshot-proxy
& $py -B -u .\src\train_model.py --run $run
& $py -B -u .\src\freeze_predictions.py --run $run
& $py -B -u .\src\evaluate_final_test.py --run $run
& $py -B -u .\src\predict_unknown_genes.py --run $run
~~~

每条命令成功后继续下一条。准备时可选用 --roadmap 记录路线文档的指纹。一次性评价入口在开启标签前核对哈希并独占创建 claim。运行目录被同一 OS 用户控制，封存是逻辑隔离。应保留已消费的 claim 和 lock。

取得可信实验注释时，在准备命令中使用 --verified-go <TSV>，由数据保管方提供唯一 B73 v5 ID 和 gene_id、GO_id、evidence_code、reference_id、qualifier 列。该入口要求明确的 PMID 和实验型 GO 证据代码，排除 NOT、根术语和废弃术语，并将共享 PMID 的连通组共同划分。组大小可能导致实际比例偏离目标，须在冻结前检查各分支覆盖。请在输入端保存原始 GAF/GPAD 和 ID 映射来源以复核输入 TSV。

## 双向查询

使用已生成的运行目录和部署缓存，重复查询复用相同分数。--gene 支持唯一 gene_id、转录本、符号及历史映射，--go 支持标准 GO ID、可解析 alt ID 和精确术语名。出现歧义时返回候选并退出。GO 到基因查询默认包含 44,303 个基因，--top 仅输出所指定的排名数。

~~~powershell
$run = Join-Path $PWD 'run_20261109_snapshot_proxy'
& $py -B -u .\src\predict_unknown_genes.py --run $run --gene 'Zm00001eb385180' --top 10 --output '.\gene_query.csv'
& $py -B -u .\src\predict_unknown_genes.py --run $run --go 'GO:0006415' --output '.\concept_query.csv'
~~~

配对分数由同一个稀疏矩阵提供。排名在方向与分支内独立。功能找基因时，分支可评分而该术语没有邻居支持的基因以 0 分排在正分之后。无训练词表支持或无可比较模态时分数留空。评价只使用获得正分的模型排名，避免因基因 ID 排序在零分尾部碰巧命中。基因查询可额外列出未入预测榜的快照已有注释。术语只有 GO ID 和精确名称两种文本入口。

未知候选按缺少目标 GO 分支注释筛选，每基因每分支至多五项。no_snapshot_GO_any_branch=True 可筛出整个 GO 快照均无注释的基因。无预测时该分支仍有一条状态行。关联分数由正相似度邻居的归一化权重得到，数值用于排序。supporting_domains 是贡献邻居共享的命中，ortholog_support 与 pan_genome_support 是候选基因的可观察证据概况，需结合 supporting_neighbors 与 coverage 解读。已有注释可能来自自动计算，模型候选仅供进一步核验。

