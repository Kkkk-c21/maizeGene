# MaizeGene INM 花期迁移 v0.1

这里的全基因组模型以公开 INM 历史名单的 B73 v5 映射重训。历史对照用于二分类比较，未标注基因仅用于候选排序。

## 复现

```powershell
Set-Location D:\cyq\maizeGene
$env:PYTHONUTF8 = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$exp = '.\experiments\gene_trait_v1\inm_flowering_transfer_v0_1'
& .\.venv\Scripts\python.exe -B "$exp\run_transfer.py" --output "$exp\reproduced_run"
& .\.venv\Scripts\python.exe -B "$exp\report_transfer.py" "$exp\reproduced_run"
& .\.venv\Scripts\python.exe -B "$exp\verify_transfer.py" "$exp\reproduced_run"
```

M3 使用公开工作簿真实的 124 列，在相同历史留出标签上做无自距的嵌套逻辑回归。原公开复跑结果作为历史参照。M4 是独立实现的 B73 v5 数据适配，使用实验 Y2H、Han RNA TPM、同项目 GEO Ribo TPM、Walley FPKM 组级值。

网络最短路由冻结图和训练折参考名单确定。程序可预计算不含标签的图距离，内外折都只取各自训练锚点；训练行自距始终为空。中位填补、标准化和筛选只拟合训练折。基因家族代理分组使用 Ortholog 和 PanGene 连通分量的并集。未执行需要独立的来源分组验证。

`fold_metrics.csv` 把历史分类和全基因组排序列分开。以训练折内阈值计算 Domain/PPR 的 F1，LR 用 0.5。全基因组的 Top 1% 固定为 443。配对比较使用共同可评分背景及相同的留出标签池。训练基因从候选池移除。

`trained_model.joblib` 保存估计器、预处理和最终锚点。将 `b73v5_transfer_features.parquet` 中至少有一个有限值的行输入所保存的 imputer、scaler 和 estimator，即可重算预测分数。完全缺失行保持弃权。最终排序排除 61 个历史标签基因。支持特征为绝对值最高的三个已观测特征的标准化线性贡献。分数对应历史病例对照拟合，无法据此估计全基因组真实概率。
