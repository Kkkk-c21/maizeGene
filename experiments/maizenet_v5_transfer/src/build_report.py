"""Build a self-contained Chinese report and convenient result extracts."""
from pathlib import Path
import json
import html
import pandas as pd
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/'results'

def read(p,**kw): return pd.read_csv(p,encoding='utf-8-sig',low_memory=False,**kw)
def pct(v): return 'NA' if pd.isna(v) else f'{100*float(v):.4f}%'
def num(v): return 'NA' if pd.isna(v) else f'{float(v):.6f}'
def tbl(d): return '<div class="scroll">'+d.to_html(index=False,escape=True,border=0,na_rep='NA')+'</div>'

def main():
    traits=read(RES/'trait_seed_and_coverage.csv')
    mapping=json.loads((ROOT/'audit/mapping_summary.json').read_text())
    cell=json.loads((ROOT/'audit/cellulose_reproduction.json').read_text())
    hist=read(RES/'history/historical_summary_metrics.csv')
    current=hist[(hist.protocol.eq('global_safe_seed_mismatch')) & hist.candidate_space.eq('frozen_K2_abstain') & hist.method.eq('MaizeNet')]
    performance=[]
    for t in traits.itertuples():
        rows=current[current.trait_id.eq(t.trait_id)]
        r=dict(trait_id=t.trait_id,trait_name_zh=t.trait_name_zh,effective_network_seeds=t.effective_network_seeds,
               v5_scored_candidates=t.v5_scored_candidates,prediction_coverage_all_nonseed_v5=t.prediction_coverage_all_nonseed_v5)
        for name in ['Recall@50','Recall@100','Recall@500','Recall@1000','AUROC','positive_coverage','prediction_coverage']:
            r['historical_'+name]=float(rows.iloc[0][name+'_mean']) if len(rows) else np.nan
        r['historical_AUROC_valid_folds']=int(rows.iloc[0]['AUROC_valid_folds']) if len(rows) else 0
        r['evaluation_status']='historical_conditional_exact_endpoint' if len(rows) else 'NO_FROZEN_BENCHMARK_FOR_EXACT_PLANNED_ENDPOINT'
        r['seed_protocol']='v03_exact_trait_global_safe'
        performance.append(r)
    performance=pd.DataFrame(performance)
    performance.to_csv(RES/'trait_performance.csv',index=False,na_rep='NA',encoding='utf-8-sig')
    frozen=hist[(hist.protocol.eq('matched_historical_train')) & hist.candidate_space.eq('frozen_K2_abstain')].copy()
    shared=hist[(hist.protocol.eq('matched_historical_train')) & hist.candidate_space.eq('shared_scored_evidence')].copy()
    comparison=pd.concat([frozen,shared],ignore_index=True)
    comparison.to_csv(RES/'historical_comparison.csv',index=False,na_rep='NA',encoding='utf-8-sig')
    scored=[];edges=[]
    for t in traits.trait_id:
        d=read(RES/'predictions_v5'/f'{t}.csv.gz')
        scored.append(d[d.status.eq('scored')])
        edges.append(read(RES/'network_evidence'/f'{t}.csv.gz'))
    pd.concat(scored,ignore_index=True).to_csv(RES/'scored_candidates_v5.csv',index=False,encoding='utf-8-sig')
    pd.concat(edges,ignore_index=True).to_csv(RES/'network_evidence.csv',index=False,encoding='utf-8-sig')
    showtraits=traits[['trait_name_zh','trait_id','eligible_global_v5_seeds','strictly_mappable_seeds','effective_network_seeds','native_scored_candidates','v5_scored_candidates','prediction_coverage_all_nonseed_v5']].copy()
    showtraits.prediction_coverage_all_nonseed_v5=showtraits.prediction_coverage_all_nonseed_v5.map(pct)
    showtraits.columns=['性状','精确端点','全局安全V5种子','严格可回溯V3种子','有效网络种子','原网络候选','V5有证据候选','全基因组非种子覆盖率']
    def metric_table(df, auc=False):
        cols=['trait_id','method']+(['candidate_count_mean','AUROC_mean','AUROC_valid_folds'] if auc else ['effective_maizenet_seed_count_mean','prediction_coverage_mean','positive_coverage_mean','Recall@50_mean','Recall@100_mean','Recall@500_mean','Recall@1000_mean'])
        d=df[cols].copy()
        for c in d:
            if c.endswith('_mean'):
                d[c]=d[c].map(pct if 'coverage' in c or 'Recall' in c else num)
        d=d.rename(columns={'trait_id':'性状','method':'方法','candidate_count_mean':'共同候选均数','AUROC_mean':'AUROC','AUROC_valid_folds':'有效折',
            'effective_maizenet_seed_count_mean':'该折MaizeNet有效种子均数','prediction_coverage_mean':'候选评分覆盖率','positive_coverage_mean':'测试基因评分覆盖率',
            **{f'Recall@{k}_mean':f'Recall@{k}' for k in (50,100,500,1000)}})
        return tbl(d)
    globalshow=performance[['trait_name_zh','effective_network_seeds','historical_Recall@50','historical_Recall@100','historical_Recall@500','historical_Recall@1000','historical_prediction_coverage','historical_AUROC','historical_AUROC_valid_folds','evaluation_status']].copy()
    for c in globalshow:
        if c.startswith('historical_') and c!='historical_AUROC_valid_folds':
            globalshow[c]=globalshow[c].map(num if c=='historical_AUROC' else pct)
    globalshow.columns=['性状','有效种子','R@50','R@100','R@500','R@1000','冻结候选评分覆盖率','条件AUROC','AUROC有效折','评价状态']
    excluded=pd.DataFrame(list(mapping['mapping_status_counts'].items()),columns=['映射状态','网络基因数'])
    article='https://onlinelibrary.wiley.com/doi/10.1111/tpj.14341'
    faq='https://www.inetbio.org/maizenet/faq.php'
    analysis='https://www.inetbio.org/maizenet/'
    webverify=json.loads((ROOT/'audit/website_comparison.json').read_text())
    verification=json.loads((ROOT/'audit/delivery_verification.json').read_text())
    body=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>MaizeNet V5 迁移实验报告</title><style>
body{{font-family:system-ui,"Microsoft YaHei",sans-serif;max-width:1320px;margin:36px auto;padding:0 24px;color:#172c35;line-height:1.7;background:#f7f9fa}}
h1,h2{{color:#154a50}}h2{{margin-top:34px}}p{{max-width:1100px}}a{{color:#096775}}.card{{background:white;padding:18px 24px;border-left:5px solid #2c7d78;margin:18px 0}}.warn{{border-color:#b47522;background:#fff8ea}}
.scroll{{overflow:auto;background:white;margin:16px 0;border:1px solid #d6e0e2}}table{{border-collapse:collapse;width:100%;font-size:13px}}td,th{{padding:9px 11px;border-bottom:1px solid #dce5e7;text-align:left;white-space:nowrap}}th{{background:#e8f0f1}}code{{font-family:Consolas,monospace}}small{{color:#52676e}}@media print{{body{{background:white;margin:0;max-width:none}}.scroll{{overflow:visible}}table{{font-size:9px}}td,th{{white-space:normal;padding:4px}}}}
</style><h1>MaizeNet → B73 V5：原方法复现与 24 性状迁移</h1>
<p>执行日期：2026-11-29（Asia/Shanghai）。实验目录：<code>D:\\cyq\\maizeGene\\experiments\\maizenet_v5_transfer</code>。</p>
<div class="card"><b>结论：</b>原始候选评分与当前官网前 50 条结果一致，论文评价仅部分复现。19,499 个原网络基因可严格迁移至 V5；24 性状中仅 5 个性状各有 1 个有效种子，共得到 940 条有证据的 V5 基因—性状预测。当前不具备 24 性状正式网站预测集成条件。</div>
<h2>来源、公式与许可</h2>
<p>原始完整网络已取得并通过规模、对称性、重复边及自环核查：26,624 节点、922,039 无向边、43,071,232 字节。源文件无版本日期字段，以 SHA256 固定本次下载快照：<code>592a94eaae65bfefa81e5c395832edbdbe4fba17168d8028dcc5ab062a5ecfce</code>。<a href="https://www.inetbio.org/maizenet/download.php">官方网络下载页</a>。</p>
<p>原网络使用 RefGen_v3；V4 通过编号对照接受输入。边权衡量共功能证据：<code>LLS = ln[(P(L|D)/P(¬L|D))/(P(L)/P(¬L))]</code>。组件集成为 <code>WS=L₀+Σᵢ Lᵢ/(D×i)，L≥T</code>。本实验直接复用已经集成的边，不重新选择 D 或 T；其数值未在本轮读取的说明中核实。候选分数为 <code>S(g)=Σ[s∈有效种子且(g,s)存在原始边] w(g,s)</code>，24 性状使用同一规则，无拟合参数。<a href="{faq}">官方 FAQ</a>；<a href="{analysis}">官网评分说明</a>。</p>
<p>论文的数据许可链接指向 <a href="https://creativecommons.org/licenses/by-sa/4.0/">CC BY-SA 4.0</a>；文案虽称 Attribution，应保留其实际链接对应的 ShareAlike 要求。FAQ 明示支持学术和商业下载。交付保留作者署名、来源、许可和变更说明；该网络许可不自动覆盖本地种子数据或论文文字。<a href="{article}">论文 Results：网络与许可</a>。</p>
<p>已读取出版商全文并核实补充材料目录。原始论文 PDF 与 S1–S5 XLSX、Legend DOCX 的二进制文件未取得：官方访问返回 Cloudflare 403 或缓存不可用。准确链接与尝试状态见 <code>sources/download_attempts.csv</code>。另取得官方 9 页教程并检查第 4、5 页；教程仅标示 ROC/AUROC，未给出其完整算法。教程及当前官网结果不能替代 2019 补充表。</p>
<h2>纤维素案例：评分成功，论文 AUROC 尚未复现</h2>
<p>采用官网内置 20 个 V3 种子，16 个在网络内；得到 499 个直接相连候选，种子内部无向边 49 条。官网前 {webverify['compared_rows']} 行的基因、competition rank 与四位小数评分均匹配，最大显示分值差 {webverify['max_abs_score_difference']:.8f}（小于 0.00005）。GRMZM2G110735 排名第 4，关联 9 个种子。<a href="{analysis}">当前官网示例</a>；原始完整浮点分数见 <code>results/cellulose_candidates.csv</code>。</p>
<div class="card warn">论文报告 AUROC 0.8729；本地对网络内 16 个已知基因与其他网络节点计算为 {cell['reproduced_AUROC_network_guides_vs_other_network_nodes']:.8f}，逐个留出种子的折均 AUROC 为 {cell['mean_LOO_fold_AUROC_one_positive_vs_other_network_nodes']:.8f}。这些数值未吻合。论文/教程未提供足以确定该案例负类背景与缺失基因处理的实现，当前官网 AUROC 字段也未返回值。因此不能宣布原论文评价完整复现。作者报告的 top30 中 7 个 cell-wall 基因、23 倍富集及 P=2.24×10⁻⁸ 仅作为作者结果；缺少 S2 与原注释背景，未独立重算。<a href="{article}">论文 Fig.3 与 Supporting Information</a>。</div>
<h2>严格 V5 映射</h2>
<p>对已有官方完整 V3→V4、V4→V5 表分别检查全表正反向唯一性，串联两段，并排除既有审计对照冲突与 V5 主表之外的目标。没有按网络子集重新定义“一对一”，也没有选择多对多结果。先在完整 V3 图计算，再迁移预测；保留未能迁移的原始候选。</p>
<p><b>19,499 / 26,624 = {mapping['fraction_of_network_nodes']:.4%}</b> 原网络节点被严格映射；覆盖 V5 主表 <b>19,499 / 44,303 = {mapping['fraction_of_v5_registry']:.4%}</b>。分母不能混用。</p>{tbl(excluded)}
<h2>24 性状种子与全基因组预测</h2>
<p>只使用 <code>maize_multitrait_v0_3/gene_trait_functional_labels.csv</code> 中精确 trait_id 且 <code>approved_training_global=True</code> 的基因，检查其与全局测试/连通来源隔离标记不相交。再要求严格可回溯 V3 且属于网络。上下位性状不自动合并。耐寒两个安全种子中一个不能严格回溯，耐盐的一个安全种子不能严格回溯；其余 18 性状原本就无安全种子，最终 19 性状无有效网络种子。</p>
{tbl(showtraits)}
<p>全基因组表逐性状保留全部 44,303 个 V5 基因（共 1,063,272 行）。无有效种子、无严格网络身份、无直接种子边以及已知种子分别标记；缺失评分和排名均为 NA。排名按原始浮点总分降序，平分采用官网的 competition rank，同时保留并列区间；同时提供原网络排名与严格 V5 候选排名。网络证据是原始整合边及关联种子；发布的三列整合网络不含 21 组件的逐边来源，未伪造该层证据。</p>
<h2>各性状预测表现：v0.3 全局安全种子</h2>
<p>只有籽粒发育和雄穗分枝数存在相同精确端点的历史 K2 基准，各 100 个冻结划分。其余 22 性状评价为 NA；不借用 DTA、成熟期株高等不同端点。此表采用实际全局安全种子，历史基线使用不同种子，因此不作为同训练集对照。</p>{tbl(globalshow)}
<h2>历史方法对照：相同历史训练标签与冻结候选空间</h2>
<p>另设 matched_historical_train 对照：每折复用历史原始训练标签，将其 V4 编号严格回溯至 V3，排除该折测试基因；不加入全局安全新种子。A2、INM 与可取得的 kernel PPR 均从冻结完整分数缓存读取；不重训、不新增融合。候选集合为原 25,289 个严格共同基因减去该折训练基因；每折检查候选 ID 哈希及历史缓存 checkpoint 哈希。PPR 的 TBN 同折完整缓存未取得，标记缺失。</p>
<p>下表 Recall@K 使用冻结映射测试基因的固定分母。未评分测试基因计为未命中，平分按随机打破并列的期望命中计算；原始未映射测试分母的结果另存 raw_denominator 列。候选/测试覆盖率均显式报告，未补零分。</p>{metric_table(frozen)}
<p>可比 AUROC 使用相同的 <b>shared_scored_evidence</b> 子集：每折由 MaizeNet 的直接种子边决定，所有方法限制到完全相同的基因集合。它是标签无关的证据条件分析；其 Recall 不能替代完整候选空间的 Recall。无正例或无未标记背景的折不计算 AUROC，以下给出有效折数。完整冻结表中的 MaizeNet AUROC 也只针对其已评分候选，不能直接与其他方法全覆盖 AUROC 比高低。</p>{metric_table(shared,True)}
<p>AUROC 的背景是未标记基因，不是经过实验确认的阴性。100 次重复拆分共用已知正例；冻结候选和测试集合不等于独立外部验证，也不证明网络金标准不存在历史知识重合。本轮不据此做显著性优劣或全新功能验证结论。</p>
<h2>验证与网站集成判断</h2>
<p>交付验证：{verification['status']}。原始网络逐行重新读取，对 940 条生产预测的种子边和总分独立核对；24×44,303 行、缺失值规则、400 份折协议审计、测试种子零重叠与方法间候选哈希一致性通过。浮点读取使用 round-trip 解析，以保留原边权双精度值。</p>
<p><b>暂不具备 24 性状正式网站集成条件。</b> 可作为离线网络证据与研究候选资源；19 个性状没有有效种子，5 个可预测性状的覆盖仍有限，论文 AUROC 与补充表验证尚未闭合。未修改正式网站，未新增融合模型或进行大规模调参。</p>
<p>交付包括完整原网络快照、逐基因状态表、严格映射审计、种子与边证据、冻结评价、可运行脚本及输入/输出 SHA256。运行命令和字段解释见 README.txt。</p>
<small>Material Passport：maizenet_v5_transfer；模式：run / reproducibility validation；状态：PARTIAL_REPRODUCTION_WITH_EXPLICIT_MISSING_ASSETS；计算已完成；文献评价与补充材料缺口保留。</small></html>'''
    (ROOT/'report.html').write_text(body,encoding='utf-8')
    print('REPORT',ROOT/'report.html')

if __name__=='__main__': main()
