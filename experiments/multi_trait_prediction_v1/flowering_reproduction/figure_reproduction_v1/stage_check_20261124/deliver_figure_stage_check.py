from pathlib import Path
import json,hashlib,zipfile,datetime
import numpy as np,pandas as pd
W=Path(__file__).resolve().parent
OUT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\flowering_reproduction\figure_reproduction_v1')
A=OUT/'stage_check_20261124'
def put(p,data):
    p.parent.mkdir(parents=True,exist_ok=True)
    raw=data.encode('utf-8') if isinstance(data,str) else data
    if p.exists():
        if p.read_bytes()!=raw:raise RuntimeError('Refuse overwrite '+str(p))
    else:p.write_bytes(raw)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
s=json.loads((A/'stage_check_summary.json').read_text(encoding='utf-8'))
num=json.loads((A/'input_numeric_audit.json').read_text(encoding='utf-8'))
events=[json.loads(x) for x in (OUT/'logs/figure5a_events.jsonl').read_text(encoding='utf-8').splitlines()]
ivals=np.array([x['test_auc'] for x in events if x.get('feature')=='allfeature' and 'test_auc' in x])
assert len(ivals)==20
for name in ['figure5a_source_audit.json','figure5a_runner_static_review.json','figure5a_reuse_metadata_checks.json','figure5a_original_software_version_audit.json','figure5a_numeric_diagnostic.json','figure9a_local_evidence_audit.json','figure9a_external_audit.json']:
    put(A/'source_audits'/name,(W/name).read_bytes())
for source in (W/'figure_reproduction_v1').glob('*'):
    if source.is_file():put(A/'preserved_logs'/source.name,source.read_bytes())
put(A/'preserved_logs/figure5a_events.jsonl',(OUT/'logs/figure5a_events.jsonl').read_bytes())
for name in ['41588_2022_1262_MOESM2_ESM.pdf','reporting_summary_render-1.png','reporting_summary_render-2.png','reporting_summary_version_transcription.txt']:
    p=W/'full_prediction_publication'/name
    if p.exists():put(OUT/'references/reporting_summary'/name,p.read_bytes())
for source in (W/'figure9a_external').rglob('*'):
    if source.is_file():put(OUT/'references/ED9a_external'/source.relative_to(W/'figure9a_external'),source.read_bytes())
for name in ['supplementary_table_11.csv','supplementary_table_12.csv','supplementary_table_14.csv']:
    put(OUT/'inputs'/name,(W/'full_prediction_publication'/name).read_bytes())
put(OUT/'references/paper_figure5.png',(W/'figure_reproduction_v1/paper_figure5.png').read_bytes())
put(OUT/'Extended_Data_Fig9a.png',(W/'figure_reproduction_v1/rendered/Extended_Data_Fig9a.png').read_bytes())
put(OUT/'reproduction_code/make_figure_reproduction_artifacts.py',(W/'make_figure_reproduction_artifacts.py').read_bytes())
put(A/'deliver_figure_stage_check.py',Path(__file__).read_bytes())
pause={'state':'PAUSED_FIT_STOPPED_AT_USER_REQUEST','stopped_main_pid':32752,'stopped_child_pids':[27088,32808,35328],'termination_method':'CommandLine verified as run_figure5a_lr_reproduction.py, then taskkill /PID32752 /T /F','original_exec_exit_code_after_user_stop':1,'natural_model_exception_was_not_observed':True,'last_completed_trans_repeat':5,'interrupted_trans_repeat':6,'no_AUC_for_interrupted_round':True,'new_prediction_model_fits_in_stage_check':0,'existing_files_not_modified':True,'memory_state_not_resumable':'Disk artifacts and exact reconstructed split preserved; a future approved restart must start the paused fit again.'}
put(A/'pause_receipt.json',json.dumps(pause,indent=2))
report=f'''# 花期图形复现：暂停后阶段检查

日期：2026-11-24。目录：`{OUT}`。

## 当前结论

**拟合已按用户要求停止，不再继续NaN迭代。**停止的是本轮Figure5a进程树，原始数据、源码、已有模型和日志均保留。本次阶段检查没有拟合预测模型，没有改变求解器、数据划分、参数、特征或已有AUC。停止前已完成25个留出评估；四组各20次尚未完成，不能宣称Figure5a完整复现。

| 特征组合 | 已完成 | 状态 |
|---|---:|---|
| Integrative omics | 20/20 | 已核实历史LR模型后，仅对原14留出行推理；属于兼容环境结果 |
| Co-expression | 5/20 | 第6轮网格中的Newton-CG内部状态出现NaN，已停止；该轮无AUC |
| Co-translation | 0/20 | 尚未开始 |
| Interactome | 0/20 | 尚未开始 |

Integrative实际均值{ivals.mean():.8f}；总体SD(ddof=0)={ivals.std(ddof=0):.8f}，样本SD(ddof=1)={ivals.std(ddof=1):.8f}。论文0.93±0.09；均值差{ivals.mean()-.93:+.8f}，两种SD差分别{ivals.std(ddof=0)-.09:+.8f}/{ivals.std(ddof=1)-.09:+.8f}。原Fig5a标准差约定未明确，不能任选更接近者。这20项也不能称严格原论文软件环境复现，原因见版本审计。

已完成与暂停记录见`stage_check_20261124/completed_AUCs_and_paused_attempt.csv`：25个真实数值、1个暂停空值；未伪造80个AUC，也未生成冒称完整结果的Figure5a.png或Figure5a_AUC_20repeats.csv。

## 1. NaN具体发生在哪里

组合为**Co-expression，31列原始trans TPM，第6次54训练/14测试划分**。输入切片与作者F脚本第134–137行一致。NaN发生在内层Newton-CG优化状态，而非已核实输入。堆栈显示loss、gradient norm、CG curvature为NaN，max_iter=10000、maxinner=200；不同快照已推进到不同内层折和C路径，属于有界但可能非常慢的非有限迭代，不能称完全死锁，也不能保证等待后会产生有效模型。

首次生成NaN的精确运算仍未定位。未看到自然异常返回；本次exit_code=1来自用户要求终止，不能伪称作者算法已经自然抛出FitFailed异常。stdout、空stderr（如无警告）、事件记录、堆栈及局部变量均原样复制到preserved_logs，含SHA256清单。

## 2. 原代码模型与输入

固定提交4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb，`Training_results_for_different_features.py`（F）：第30行LogisticRegressionCV()；34–40行网格fit_intercept=[True,False]，solver=[newton-cg,lbfgs,liblinear,sag,saga]，random_state=0，max_iter=10000；370–374行外层GridSearchCV(cv=5,scoring=roc_auc,refit=True)；392行fit；400/402行one-hot标签与ROC-AUC。执行仅将n_jobs=-1改为2，未改科学参数。LogisticRegressionCV还内含C选择，不能误写成普通LogisticRegression。

train.xlsx为公开原始68×126，34正/34作者选non-FT对照；SHA256 `{s['train_sha256']}`。本阶段原件哈希不变，GeneID使用AGPv4。失败组全矩阵68×31；该轮训练54×31、测试14×31，GeneID列与网络列均未误入表达特征。初始NumPy状态已保存；重放前5轮行索引与实际文件逐位一致，据此恢复第6轮精确划分，没有另选seed或换样本。

## 3. 数值与完全分离检查

全部68×124原始数值特征，以及失败组train/test，**NaN=0、Inf=0**。

| 失败轮54×31训练矩阵指标 | 实测 |
|---|---:|
| 最小/最大 | 0 / {num['failed_outer_train54']['max']:.8f} |
| 最小正值 | {num['failed_outer_train54']['minimum_positive']} |
| 中位数 / 99%分位 | {num['failed_outer_train54']['median']:.6f} / {num['failed_outer_train54']['p99']:.6f} |
| 零值 / 常量列 | {num['failed_outer_train54']['zero_cells']} / 0 |
| 各列SD最大/最小比 | {num['failed_outer_train54']['max_to_min_nonzero_column_sd_ratio']:.6f} |
| 矩阵秩 / 奇异值条件数 | 31 / {num['failed_outer_train54']['singular_value_condition_number']:.6f} |

这说明原始TPM有宽数值范围、未经跨列缩放；尚无证据指控输入损坏、出现Inf或某个异常值必然导致NaN。全部124特征跨组SD比约5.85×10^7，但本次失败只使用31个trans列，不能把跨组尺度差异或距离哨兵值直接归为此次原因。

**完全分离存在可验证证据**：线性可行性条件 y_i(X_iw+b)≥1，在全部68个表达样本、失败轮54个训练样本、有/无截距两种情况下均得到可行解；原坐标最小有符号间隔约1。当前环境的25个内层训练子集×2种截距也全部通过（50/50）。这只是线性可行性诊断，不是训练分类器；仅在LP内部作正对角坐标变换，证书再在未改变的原始TPM上验证，未把缩放矩阵用于LR。

完全分离可能加重数值困难，**不等于已证明NaN根因**：源码是有限C、L2正则LR，不能照搬无正则Logistic的无限MLE结论。详见input_numeric_audit.json、逐列范围CSV、strict_separation_feasibility.csv/json及审计源码。

## 4. 原始软件版本的新证据与影响

出版社[Reporting Summary](https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-022-01262-1/MediaObjects/41588_2022_1262_MOESM2_ESM.pdf)第1页Software and code / Data analysis明确写 **Scikit-learn-0.21.2**。PDF是轮廓文本，已渲染视觉确认，不能因文字提取为空而说作者没提供版本。Python、SciPy等完整依赖仍未报告。

| 项目 | 作者报告0.21.2 | 本次1.1.3 |
|---|---|---|
| LogisticRegressionCV未指定cv | 实际内部3折 | 实际内部5折 |
| GridSearchCV未指定iid | 按折测试样本数加权 | 等权折均值 |
| KNNImputer | 尚不存在 | 存在 |

公开F源码使用KNNImputer，而该API在0.22引入：作者版本声明与HEAD存在矛盾，尚未恢复一套无冲突的原环境。不能只把新环境cv设3便宣称完全复现，也不能因当前20个LR显式网格一致就称原环境等价。

当前1.1.3+SciPy1.10.1另有NaN搜索排名风险，不能假设GridSearch自动丢弃坏候选并选择有效solver。[1.2修复NaN排名](https://scikit-learn.org/1.2/whats_new/v1.2.html)不等于修复Newton-CG非有限循环；[1.4改进Newton-CG](https://scikit-learn.org/1.4/whats_new/v1.4.html)会改变实现及数值结果，也不能预先保证成功。未升级、降级或安装新的模型环境来继续拟合。

## 5. 哪些数值预处理有原文依据

可确认原始输入为TPM，源码转换float并用KNNImputer；当前输入无缺失，既往逐值检查该填补路径改动0单元格。未找到作者对该LR组使用StandardScaler、MinMax、log1p、截尾、winsorization或删除极端值的证据。也没有依据删除newton-cg、降低max_iter、换划分或重选seed。**所以目前不能靠新增预处理声称忠实复现**，没有实施上述改动。

优先应解决软件版本/隐式默认值与HEAD不一致的问题。若需以后做兼容数值敏感性实验，必须独立命名、固定本次失败划分、保留同一特征与网格，单列差异；不得混入作者原始结果或替换失败轮AUC。本阶段不执行任何重拟合。

## 6. ED9a继续追查的结果

已取得真实Table12：2,651唯一AGPv4预测ID；原图也已取得，显示值与用户给定一致。正文和图注直接ref43确为Liu等Plant Cell2020，[DOI10.1105/tpc.19.00934](https://doi.org/10.1105/tpc.19.00934)；其明确引用的CUBIC [DOI10.1186/s13059-020-1930-x](https://doi.org/10.1186/s13059-020-1930-x)是间接GWAS来源，不能直接替换引用。

已下载检查两篇官方补充材料、作者GWAS存档和FLOR-ID[原文及补充材料](https://doi.org/10.1093/nar/gkv1054)。仍未恢复Han使用的完整历史FLOR-ID名单、原玉米同源映射、GWAS支持GeneID集合及SNP-to-gene规则、background名单/分母/排除规则。CUBIC的54条sQTL与49条hQTL是区间，不等同因果基因或ED9a成员；Table14的局部FLOR-ID证据不能冒充完整名单。

三项显示值合计100.19%/100.04%，不能当常规舍入后的互斥三分类。若分母相同、Others为并集补集，才条件提示两证据重叠；实际重叠名单未知。以2651为固定分母，2.39%和3.84%不对应通常两位小数舍入下的整数计数；不能据此猜另一个分母来凑图。

`Extended_Data_Fig9a.png`只是**显著标注的已发表参考值重绘，未独立复现**。`Extended_Data_Fig9a_gene_evidence.csv`保留2651ID，完整支持与background未知字段为空，不填False或负样本；逐基因比例与差异不能计算，未填写0。

## 7. 当前阻塞与下一步（均未启动）

1. **先解决版本证据冲突**：围绕作者0.21.2、KNNImputer引入历史和实际用于Fig5a的代码版本核查；建立有证据的旧版隔离环境方案，明确所有隐式CV/加权/错误处理行为。不能把自选新版本冒称作者环境。
2. **复核失败轮而非换轮**：保留同一54/14索引与31列输入；后续如获明确恢复指令，先在审计后的环境检查这一轮，记录NaN首发点和候选分数有效性，再考虑继续其余轮次。未批准任何改solver/参数/样本或新增缩放。
3. **ED9a只接收可溯源作者集合**：需要历史FLOR-ID成员、AGPv4映射、FT-GWAS支持基因规则及background IDs；现有公开资料已详细留档，拿不到时保持未复现，不按百分比逆推。

完整文件及SHA256见stage_file_manifest.csv；失败日志和各来源证据均保留。没有修改网站/Neo4j，没有覆盖历史实验，没有打开封存测试标签。
'''
put(OUT/'validation_summary.md',report)
put(A/'validation_summary.md',report)
manifest=[]
for p in sorted(OUT.rglob('*')):
    if p.is_file() and p.name not in {'stage_file_manifest.csv','SHA256SUMS_stage.txt'}:
        manifest.append({'relative_path':str(p.relative_to(OUT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)})
put(OUT/'stage_file_manifest.csv',pd.DataFrame(manifest).to_csv(index=False))
put(OUT/'SHA256SUMS_stage.txt',''.join(f"{r['sha256']}  {r['relative_path']}\n" for r in manifest))
mirror=W.parent/'outputs/figure_reproduction_stage_check_20261124';mirror.mkdir(parents=True,exist_ok=True)
for p in [OUT/'validation_summary.md',OUT/'stage_file_manifest.csv',A/'stage_check_summary.json',A/'completed_AUCs_and_paused_attempt.csv',A/'coexpression_feature_numeric_ranges.csv',A/'strict_separation_feasibility.csv',A/'failed_trans_repeat06_partition.json']:
    put(mirror/p.name,p.read_bytes())
archive=mirror/'figure_reproduction_stage_check_20261124.zip'
if archive.exists():raise RuntimeError('Refuse archive overwrite')
with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED,compresslevel=5) as z:
    for p in sorted(OUT.rglob('*')):
        if p.is_file():z.write(p,arcname='figure_reproduction_v1/'+str(p.relative_to(OUT)))
print(json.dumps({'report':str(OUT/'validation_summary.md'),'mirror':str(mirror),'archive_bytes':archive.stat().st_size,'files':len(manifest),'model_fits_in_stage':0},indent=2))
