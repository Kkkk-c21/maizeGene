# MaizeGene v0.6 特征工程交付

该目录保存实际获取的 GEO 表达与互作、作者发布的 B73 物理关联预测、本地目标 GWAS 证据和统一 B73 v5 特征索引。未训练模型。

## 复现与验证

用正式项目已有的 Python。重算只写新目录，直接复用这里的原始文件。

```powershell
Set-Location D:\cyq\maizeGene
$env:PYTHONUTF8 = '1'
$root = '.\experiments\gene_trait_v1\feature_enrichment_v0_6'
& .\.venv\Scripts\python.exe -B "$root\run.py" --raw "$root\data\raw" --output "$root\reproduced_run"
& .\.venv\Scripts\python.exe -B "$root\validate_features.py" "$root\reproduced_run"
```

## 接口

- `data/metadata/b73_gene_order.csv` 定义 Parquet 和稀疏网络共用的 44,303 个 B73 v5 基因。CSR 矩阵可由 `scipy.sparse.load_npz` 读取。
- `data/expression/geo_gene_features.parquet` 含样本级 TPM、log1p TPM、可空正值标记和 ID 映射状态。样本属性见 `data/metadata/geo_expression_samples.csv`。GEO 原始表、样本 SOFT、映射排除和零值计数均保留。
- `data/expression/walley_gene_features.parquet` 含两个节间和营养分生组织的独立来源 FPKM 组内中位数。GEO 库和表达列仅做可核对的组织组级对应。全部原始列及未解析状态单独保存。
- `data/ppi` 分开保存 GEO 实验 Y2H 和 Poretsky B73 预测物理关联。两种邻接矩阵不混合。Y2H 的邻接权重为 1 表示该表存在一条边，源分数保持空值。Poretsky 权重沿用归档值。蛋白亚型在源表缺失时留空。
- `data/gwas` 是审计证据区。关联行、功能证据锚点和分组依赖分别存储。不得将关联字段或覆盖标记用于性状训练。
- `data/metadata/feature_coverage.csv` 给出新模态覆盖和相对旧模态新增覆盖。 `manifests/feature_manifest.json` 明确按性状和数据源设置的准入条件。
- `reports` 下各报告记录来源与未解决缺口。 `manifests/SHA256SUMS.txt` 可核对全部交付。
