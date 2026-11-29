# MaizeGene Multi-Trait v0.3

使用现有 B73 v5 数据做本地、只读的基因与性状双向查询。73 个规范化性状和响应主题均可检索，其中 22 个有可唯一定位的已收录关联或候选基因。株高复用 v0.2 用 29 个弱监督种子生成的冻结排名，是当前唯一启用探索性排序的性状。开花时间、籽粒产量及其他 70 个主题仅提供证据检索。

## 运行

在 PowerShell 中使用项目现有 Python 环境。

```powershell
$root = 'D:\cyq\maizeGene'
$py = "$root\.venv\Scripts\python.exe"
$q = "$root\experiments\gene_trait_v1\multi_trait_v0_3\query.py"

& $py -B $q catalog
& $py -B $q trait '株高' --top 5
& $py -B $q trait '开花时间' --top 5
& $py -B $q trait '籽粒产量' --top 5
& $py -B $q trait '耐旱性' --top 5
& $py -B $q gene 'br2' --top 5
& $py -B $q gene 'Zm00001eb000060' --top 5
& $py -B $q demo --top 3
```

性状支持规范名、已收录别名及目录 ID。已有同义对应时使用 PPTO ID，其他主题使用项目内 ID。基因支持 B73 v5 ID 或能唯一定位的现有别名。`--top` 对每个结果列表、GO 分支或覆盖组分别限量，`--top 0` 返回全部。已有 GO 注释和已知性状关联在基因查询中完整返回。需要落盘时，把 `--output <新文件路径>` 放在子命令前。

## 读结果

- `known_associations` 和 `known_trait_associations` 合并展示唯一映射的文献 A/B 级证据和同义表型下的 GWAS 报告候选。原始证据类型、分级和来源随记录返回。GWAS 候选表示关联线索。文献辅助或不明确记录、只有位点或基因映射不明确的记录、相关但不等同的表型分别放在 `literature_context`、`gwas_locus` 和 `related_endpoint`。
- `observed_go` 来自 GO v1.0 的冻结注释快照，`go_candidates` 来自冻结部署缓存。候选按 BP、MF、CC 分别返回原分支排名，并排除已注释的 GO 项。基因缺少特征或邻居支持时，`go_branch_status` 给出弃权或证据不足原因。
- 株高候选展示原始模态分数、百分位、支持种子及所属覆盖组。名次沿用各组全体可评分基因的冻结名次，已收录关联从探索性列表中过滤后可出现名次间隔。七个覆盖组独立输出。缺少可比较特征的基因保留空分数和弃权状态。分数是相似性排序量，未做跨组校准。
- `trait_catalog.csv` 是目录快照，`query_examples.json` 是四个性状和两个基因的实际查询，`ranking_registry.json` 登记已启用的冻结排序。查询复用旧版本文件，不训练模型。示例展示查询行为，未用于评价模型性能。
