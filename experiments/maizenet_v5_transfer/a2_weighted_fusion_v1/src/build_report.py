from pathlib import Path
import json
import html
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/'results'
NAME={'days_to_anthesis':'抽雄日数（DTA）','hundred_kernel_weight':'百粒重','kernel_development':'籽粒发育',
      'leaf_angle':'叶角','plant_height_mature':'成熟株高','seedling_survival_after_drought':'干旱复水后幼苗存活','tassel_branch_number':'雄穗分枝数'}

def read(p):return pd.read_csv(p,encoding='utf-8-sig',low_memory=False)
def pct(x):return 'NA' if pd.isna(x) else f'{float(x)*100:.3f}%'
def num(x):return 'NA' if pd.isna(x) else f'{float(x):.6f}'
def table(d):return '<div class="scroll">'+d.to_html(index=False,border=0,escape=True,na_rep='NA')+'</div>'

def positive_counts():
    d=read(RES/'heldout_gene_ranks_and_hits.csv');keys=['family','track','branch','method','policy','weight_A','weight_M']
    rows=[]
    for group,v in d.groupby(keys,dropna=False):
        r=dict(zip(keys,group));r['tested_trait_gene_pairs']=len(v[['trait','gene_id_v5']].drop_duplicates())
        for k in (50,100,500,1000):
            for kind in ('actual','definite','possible'):
                good=v[v[f'{kind}_hit@{k}'].eq(1)]
                r[f'distinct_{kind}_trait_gene_hits@{k}']=len(good[['trait','gene_id_v5']].drop_duplicates())
                r[f'{kind}_hit_occurrences@{k}']=len(good)
        rows.append(r)
    p=pd.DataFrame(rows);p.to_csv(RES/'macro_positive_counts.csv',index=False,encoding='utf-8-sig');return p

def main():
    macro=read(RES/'macro_summary.csv');traits=read(RES/'trait_summary.csv');audit=read(RES/'fold_audit.csv')
    paired=read(RES/'paired_pooled_fold_counts.csv');comp=read(RES/'complementarity_macro_summary.csv')
    robust=read(RES/'complementarity_tie_robust_summary.csv')
    verification=json.loads((ROOT/'audit/verification.json').read_text());positive=positive_counts()
    report_sections=[]
    cohorts=[('legacy_conditional_holdout','historical_full_evidence_retrieval','旧历史条件评价：3 性状 / 205 折'),
             ('source_grouped_7traits','historical_full_evidence_retrieval','来源分组完整证据检索：7 性状 / 32 折'),
             ('source_grouped_7traits','direct_answer_masked_prediction','直接答案屏蔽预测 S2_masked：7 性状 / 32 折')]
    for family,track,title in cohorts:
        m=macro[(macro.family==family)&(macro.track==track)].copy()
        c=comp[(comp.family==family)&(comp.track==track)].copy()
        r=robust[(robust.family==family)&(robust.track==track)].groupby('K')[['robust_A_only_positive_hits','robust_M_only_positive_hits']].mean().reset_index()
        c=c.merge(r,on='K')
        cs=c[['K','candidate_intersection','candidate_Jaccard','A_positive_hits','M_positive_hits','positive_hit_intersection','A_only_positive_hits','M_only_positive_hits','robust_M_only_positive_hits']].copy()
        cs.columns=['K','候选交集均数','候选Jaccard','A命中均数','MaizeNet命中均数','阳性共同命中均数','仅A阳性均数','仅MaizeNet阳性均数','并列稳健的仅MaizeNet阳性均数']
        for col in cs.columns[1:]:cs[col]=cs[col].map(lambda x:f'{x:.4f}')
        show=m[['method','policy','weight_A','weight_M','Recall@50_original','Recall@100_original','Recall@500_original','Recall@1000_original','MRR_original','active_evidence_coverage']].copy()
        show['权重']=show.weight_A.astype(int).astype(str)+':'+show.weight_M.astype(int).astype(str)
        show.loc[show.method.eq('cached_INM_RRF'),'权重']='原RRF 50:50'
        show=show.drop(columns=['weight_A','weight_M'])
        show=show[['method','policy','权重','Recall@50_original','Recall@100_original','Recall@500_original','Recall@1000_original','MRR_original','active_evidence_coverage']]
        for col in show:
            if col.startswith('Recall') or col=='active_evidence_coverage':show[col]=show[col].map(pct)
        show.MRR_original=show.MRR_original.map(num)
        show.columns=['方法','缺失策略','A:M权重','R@50','R@100','R@500','R@1000','MRR','实际证据覆盖率']
        # Primary paired counts for all four requested Recall cutoffs; no
        # per-trait post-hoc weight selection or statistically independent folds.
        pp=paired[(paired.family==family)&(paired.track==track)&paired.metric.str.startswith('Recall@')].copy()
        ps=pp[['policy','weight_A','weight_M','baseline','metric','improved','tied','decreased','unavailable']]
        ps=ps.rename(columns={'policy':'策略','weight_A':'A权重','weight_M':'M权重','baseline':'比较基线','metric':'指标','improved':'改善折','tied':'持平折','decreased':'下降折','unavailable':'不可评价折'})
        pc=positive[(positive.family==family)&(positive.track==track)]
        pc=pc[['method','policy','weight_A','weight_M','tested_trait_gene_pairs',*[f'distinct_actual_trait_gene_hits@{k}' for k in (50,100,500,1000)],'distinct_definite_trait_gene_hits@1000']].copy()
        pc.columns=['方法','策略','A权重','M权重','测试性状-基因对数','Top50不同阳性','Top100不同阳性','Top500不同阳性','Top1000不同阳性','Top1000确定不同阳性']
        ts=traits[(traits.family==family)&(traits.track==track)&traits.method.eq('weighted')&traits.policy.eq('missing_aware')].copy()
        ts=ts[['trait','folds','weight_A','weight_M','Recall@50_original','Recall@100_original','Recall@500_original','Recall@1000_original','MRR_original','M_evidence_coverage']]
        ts.trait=ts.trait.map(NAME)
        for col in ts:
            if col.startswith('Recall') or col=='M_evidence_coverage':ts[col]=ts[col].map(pct)
        ts.MRR_original=ts.MRR_original.map(num)
        ts.columns=['性状','折数','A权重','M权重','R@50','R@100','R@500','R@1000','MRR','MaizeNet直接证据覆盖率']
        report_sections.append(f'<h2>{title}</h2><h3>先看候选与阳性互补性</h3>{table(cs)}<p>以上为先在性状内平均折、再对性状等权的数量；因此命中均数可以是小数。逐折实际整数命中和基因ID均已保存。稳健独有命中要求该基因在 MaizeNet 的整个并列组均在 K 内，且在 A 的并列组中不可能进入 K。</p><h3>固定权重的宏平均表现</h3>{table(show)}<h3>不同阳性实际命中数</h3>{table(pc)}<p>不同阳性以“性状—基因”去重，表示至少一个测试折曾命中；不能把重复折的命中次数当作独立基因数量。确定命中不依赖字母序打破并列。</p><details><summary>展开全部改善 / 持平 / 下降折数</summary>{table(ps)}</details><details><summary>展开各性状全部固定权重（缺失感知）</summary>{table(ts)}</details>')
    countshow=audit.groupby(['family','trait']).agg(folds=('uid','size'),valid_M_seed_min=('effective_M_seeds','min'),valid_M_seed_max=('effective_M_seeds','max'),candidate_min=('candidate_count','min'),candidate_max=('candidate_count','max'),M_evidence_mean=('direct_evidence','mean'),no_network_mean=('no_network_coverage','mean'),no_connection_mean=('no_direct_connection','mean'),no_seed_mean=('no_valid_seed','mean')).reset_index()
    countshow.trait=countshow.trait.map(NAME)
    conclusion=(ROOT/'config/conclusion.txt').read_text(encoding='utf-8')
    body='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>A2 + MaizeNet 固定加权融合</title><style>
body{font-family:system-ui,"Microsoft YaHei",sans-serif;color:#19313a;background:#f5f8f9;max-width:1440px;margin:36px auto;padding:0 24px;line-height:1.7}h1,h2{color:#154d54}h2{margin-top:40px}h3{margin-top:24px}.card{padding:20px;background:white;border-left:5px solid #167e79}.warn{background:#fff7e7;border-color:#bb7c28}.scroll{overflow:auto;margin:16px 0;background:white;border:1px solid #d9e4e6}table{border-collapse:collapse;font-size:13px;min-width:100%}td,th{white-space:nowrap;padding:8px 10px;border-bottom:1px solid #dfE7e9;text-align:left}th{background:#e7eff1}code{font-family:Consolas,monospace}details{margin:18px 0}summary{cursor:pointer;font-weight:600}@media print{body{background:white;margin:0}details{display:block}.scroll{overflow:visible}td,th{white-space:normal;font-size:9px;padding:3px}}
</style><h1>A2＋MaizeNet：固定分数加权与缺失处理实验</h1><p>实验日期：2026-11-29（Asia/Shanghai）。目录：<code>D:\\cyq\\maizeGene\\experiments\\maizenet_v5_transfer\\a2_weighted_fusion_v1</code>。</p>'''
    body+=f'<div class="card"><b>最终判断：</b>{html.escape(conclusion)}</div>'
    body+='''<div class="card warn"><b>严格预测的直接证据结果：</b>34 条留出性状—基因记录中，MaizeNet 可评分阳性为 0：7 条缺少严格网络身份，27 条没有直接种子连接。90:10、70:30、50:50 缺失感知融合在全部四个 Recall 截点均为 0 折改善、32 折持平、0 折下降。宏平均 R@50/100/500/1000 保持为 0% / 0% / 17.857% / 22.619%；Top1000 实际命中保持 3 个不同性状—基因对。同折 S2_masked＋INM RRF 的 Top1000 为 4 个、宏平均 Recall 为 23.639%；三种加权相对它均为 0 改善、31 持平、1 下降。两者相对 RRF 的 R@500 有 2 折改善来自保留 S2 的已有命中，不是 MaizeNet 新增阳性证据。0:100 置零方案产生的期望命中来自未知候选的零分并列，其实际 Top1000 命中为 0。</div>'''
    body+='''<h2>范围与评价边界</h2><p>复用 237 个不同冻结划分及既有完整分数缓存：旧 kernel/TBN 各 100 折，DTA 5 折；来源分组另有 7 性状 32 折，后者分别运行完整证据检索和 S2_masked 直接答案屏蔽预测。两种来源的队列不合并成一个独立验证集。未重训模型、未重编码语义向量、未重建网络、未修改正式网站。</p>
<p>上一轮未保存全部 MaizeNet 逐折候选向量，本轮从同一个已冻结 native_graph.npz 和原划分中的同一训练种子恢复直接 LLS 和；200 折原 Recall/覆盖率逐项误差为 0。没有重新推断任何边。额外 37 折采用同一评分规则及各自冻结训练种子。所有分支使用相同候选、原始测试标签及种子输入名单；网络的有效种子受其严格编号映射/节点覆盖限制，逐折公开。</p>
<p>旧 A2 及完整证据 S2-A2 缓存含历史整卡/GO，只能已知知识找回。严格条件不使用任何 GO 分支，替代语义分支单独命名 S2_masked。其既有缓存统一屏蔽所有候选的旧整卡、GO、KEGG、别名、论文和性状结论，仅复用序列通用分子域及表达组织/阶段。现成严格 RRF 对照为 S2_masked＋INM；含 GO 的 A2＋INM 仅出现在检索表。</p>
<div class="card warn">这里的“严格”指直接答案屏蔽、来源分组的当前数据条件评价，并非时间外验证。MaizeNet 整合文件没有逐边文献账本，无法全面排除网络金标准/来源与标签的重合；表达信息也可能与网络共用测量。因此本实验能检验条件增量排序信息，不能单独证明生物学证据或来源完全独立。</div>
<h2>固定公式与缺失处理</h2><p>每个性状、每一折、每个分支各自对完整冻结候选中的有限分数作 <code>x′=(x−min)/(max−min)</code>。常数分支映射为 0 并标记，缺失保持 NaN；归一化不用测试标签。固定权重 A:M 为 <b>100:0、90:10、70:30、50:50、0:100</b>，新融合是实际数值 <code>F=aA′+mM′</code>，没有再使用排名或 RRF。</p>
<p><b>missing_aware：</b>MaizeNet 缺失时 F=A′，保留 A2 归一化后的原有分数及权重总量；原始 A2 数值在缓存中未改动。A 缺失而 M 可用时保留 M′，两者皆缺失则弃权。100:0 始终等于 A-only；0:100 在 M 缺失位置仍明确回退 A，不能叫纯 MaizeNet。</p>
<p><b>missing_zero：</b>不可用分支只在算术贡献中置 0，A 项维持权重 a；缺失仍在独立状态字段中保留，不解释为生物学功能阴性。0:100 会使未知网络位置形成算术零分并列，另报真实证据覆盖率；如果所有正权分支均无有效证据，则整折弃权。纯 MaizeNet 基线始终只对有直接证据的基因评分，缺失为 NA。</p>
<p>网络缺失分三类：<code>no_network_coverage</code>（包括不能建立严格原网络身份，不代表生物学上确定没有该基因）、<code>no_direct_connection</code>、<code>no_valid_seed</code>。本批实际折中无有效种子情况的数量如表所示；逻辑另用无种子反例验证，未虚构此类真实折。</p>'''
    body+=table(countshow)
    body+='''<h2>指标定义与公平对照</h2><p>主 Recall 使用原始冻结测试分母，缺失/不可映射测试仍在分母中；另存空间内条件分母。精确同分采用均匀随机打破并列的期望 Recall，MRR 是对全部留出基因取期望倒数排名的平均，缺失贡献为 0；使用调和数计算整个并列区间的精确期望，不用 1/平均名次近似。实际整数命中另按分数降序、V5 升序的固定排序计算，并保留确定/可能命中区间。</p>
<p>宏平均先对每个性状的各折平均，再让性状等权；一折叶角/株高与 14 折籽粒不会按折数隐式加权。配对变化使用相同折、同候选、同种子的缓存 RRF；原 RRF 参数为 0.5/0.5、k=60，新融合不沿用此算法。变化阈值为 1e−12，分别列出改善、持平、下降与 NA，不把重复折当独立实验做显著性检验。没有根据单性状选择权重。</p>'''
    body+=''.join(report_sections)
    body+=f'''<h2>验证与交付</h2><p>独立复核状态：<b>{verification['status']}</b>。逐项复核 {verification['verified_fold_method_rows']} 条折×方法结果、237 个候选哈希、归一化与加权算术、整数命中、精确同分 MRR、100:0 端点，以及 128 条旧 formal A-only/RRF 指标。原 MaizeNet 缺失分数仍为 NA，严格分支中不存在 GO。</p>
<p>输出：<code>macro_summary.csv</code>、<code>trait_summary.csv</code>、<code>fold_metrics.csv</code>、<code>macro_positive_counts.csv</code>、互补性/稳健并列互补性表、配对变化表、全部留出基因分数和排名、逐折原始与归一化分支向量、固定协议与输入 SHA256。每个候选的网络缺失类别保存在 cache 的 MaizeNet_state 数组中（0 直接证据、1 无严格网络覆盖、2 无直接连接、3 无有效种子）。</p>
<p>其他原规划性状缺少同等冻结输入或屏蔽评分，未强行引入不同端点。广义开花旧融合被原审计阻止，株高旧模型为其他算法；它们没有被伪装为本轮同协议旧 A2＋INM 基线。</p>
<small>Material Passport：a2_maizenet_weighted_fusion_v1；模式：run；验证：VERIFIED_ARITHMETIC_AND_FROZEN_PROTOCOL；解释：条件性排序评价；严格 A2：NA，已用独立命名 S2_masked 替代。</small></html>'''
    (ROOT/'report.html').write_text(body,encoding='utf-8');print('SAVED REPORT',ROOT/'report.html')

if __name__=='__main__':main()
