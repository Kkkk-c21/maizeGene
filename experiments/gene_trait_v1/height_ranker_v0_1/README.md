
# MaizeGene-Trait Similarity Ranker v0.1

本版本提供株高（PPTO:0000126）的 B73 v5 全基因组排序与基因反查。评分表示与弱监督种子的特征相似程度。发布前已固定配置、训练种子及留出组。完整结果见 [模型报告](height_model_report.md)。

## 查询已发布运行

在 PowerShell 中使用项目现有虚拟环境。先进入本目录，再运行以下命令。

    $py = "D:\cyq\maizeGene\.venv\Scripts\python.exe"
    $env:PYTHONIOENCODING = "utf-8"
    & $py -B rank.py trait "株高" --run . --top 20
    & $py -B rank.py trait "株高" --run . --top 20 --novel
    & $py -B rank.py gene Zm00001eb038710 --run . --evidence

基因查询接受唯一 B73 v5 ID 或唯一冻结别名。重名时列出候选 ID。带 `--evidence` 会返回该基因的冻结特征、既有性状证据、支持种子及其 GWAS 证据。候选表每条记录可沿 `height_evidence_record_ids`、`*_supporting_seeds`、`height_feature_coverage.csv` 和 `height_input_manifest.json` 追溯。训练种子在全基因组发布排名中使用自排除评分。

## 在新目录复现

使用 Python 3.11 或更新版本及已有 NumPy、SciPy、PyArrow 环境。本次项目环境中实测的包版本可用下列命令检查。已有项目目录以及存档 GWAS 快照须可读。

    & $py -c "import numpy, scipy, pyarrow; print(numpy.__version__, scipy.__version__, pyarrow.__version__)"
    $newRun = Join-Path $PWD "reproduction_001"
    & $py -B prepare.py --project "D:\cyq\maizeGene" --run $newRun
    & $py -B rank.py freeze --run $newRun
    & $py -B evaluate.py --run $newRun

可通过 `prepare.py --gwas-raw PATH` 指定已有同名归档。默认使用 `inputs/` 中的本地快照复制件，以 GWAS Atlas 先前审计 manifest 的 SHA256 校验。输入表、快照特征和代码的 SHA256 在相应 manifest 和锁中记录。源数据与冻结产物以只读方式访问。复现运行的锁含新时间戳，预测 CSV 可逐字节比较。

## 证据与评价

- 证据表保留原文献记录、原 GWAS 源行与 gene token。B 级要求可靠 B73 v5 单一基因、有效 P 值和双向转换后落在报告基因体内，再按预先记录的研究来源准入。表内保留苗期和特征依赖风险研究的候选。三条 A 级是已核实的玉米功能实验案例，全部留出。
- 按同基因、同精确位点或共享及疑似共享群体归并。缺少统一 LD 区块和所有群体的样本级清单。`height_study_group_audit.csv` 记录出处、重复基因、研究处理和分组原因。
- `prepare.py` 写入划分和封存文件，再锁定配置与 SHA256。`rank.py freeze` 只按训练 ID 和特征评分，不打开封存标签、验证标签或证据 CSV。`evaluate.py` 在核对预测、锁和特征覆盖表的哈希后读取本轮封存文件，并拒绝重复打开同一运行。封存用于防止流程误用。原公开研究仍可用于追溯。
- 三模态分别取最相似的最多 5 个可比较种子并取均值。融合只在可评分模态上等权。Ortholog 使用稻麦同源统计轮廓，Pan 使用 PanGene Jaccard 与成员模型计数比的平均值。Pan 的模型计数是粗略代理。真实材料组成、跨物种同源身份及玉米家族分组需要另行可验证的数据。
- 完整候选集合包含所有非训练基因，弃权保留在分母。共同集合只包含三模态均可评分的基因。`height_validation_metrics.csv` 为 GWAS 找回率，`height_heldout_gene_ranks.csv` 分开给出三条功能实验案例的排名。探索性候选表排除已收录证据、可定位的歧义候选和留出基因。
- 后续性状可复用排序和评价框架，在新版本中提供对应的性状 ID、来源准入审核、训练及封存策略。当前配置仅启用株高。

本次探索榜前五仅有 Ortholog 可评分。缺失模态不参与均值，单模态与多模态记录的分数构成因此不同。查看候选时应同时查看特征覆盖、单模态分数和支持种子。
