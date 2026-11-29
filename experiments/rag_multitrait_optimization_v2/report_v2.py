"""Render the Chinese report from the audited CSVs."""

from collections import Counter, defaultdict
from statistics import mean, median

from prepare_v2 import OUT, json_in, read, write

NEW='v03_source_grouped_exploratory'
OLD='historical_frozen_7'
CUTS=(50,100,500,1000)


def pct(x):
    return f'{float(x):.2%}'


def score_table(rows, stage, cohort, mode, space='frozen_full'):
    lines=['| 方法 | 阳性出现次数 | R@50 | R@100 | R@500 | R@1000 | MRR |',
           '| --- | ---: | ---: | ---: | ---: | ---: | ---: |']
    chosen=[r for r in rows if r['cohort']==cohort and r['mode']==mode and r['space']==space
            and r['stage']==stage and int(r['folds_evaluated'])]
    for r in chosen:
        parts=[r['method'],r['test_appearances'],*(pct(r[f'micro_R@{k}']) for k in CUTS),f'{float(r["micro_MRR"]):.4f}']
        lines.append('| '+' | '.join(parts)+' |')
    return '\n'.join(lines)


def head_leaders(rows, stage, mode):
    matches=[r for r in rows if r['cohort']==NEW and r['mode']==mode and r['space']=='frozen_full'
             and r['stage']==stage and int(r['folds_evaluated'])>0]
    found=[]
    for k in (50,100):
        metric=f'micro_R@{k}'
        m=max(float(r[metric]) for r in matches)
        winners='、'.join(r['method'] for r in matches if abs(float(r[metric])-m)<1e-12)
        found.append(f'R@{k} 为 {winners}（{pct(m)}）')
    return '；'.join(found)


def paired_query():
    lines=['| 查询 | 可比较折数 | 去掉无定义折后相对 Q0 的 R@50 差值 | R@100 差值 |',
           '| --- | ---: | ---: | ---: |']
    rows=read(OUT/'query_comparison.csv')
    for r in rows:
        if r['cohort']==NEW and r['mode']=='strict' and r['space']=='frozen_full':
            a,b=[100*float(r[f'Recall@{k}_paired_delta']) for k in (50,100)]
            lines.append(f'| {r["method"]} | {r["folds_evaluated"]} | {a:+.3f} 个百分点 | {b:+.3f} 个百分点 |')
    return '\n'.join(lines)


def subgroup_summary(eligible):
    tiers={r['trait']:r['evaluation_tier'] for r in eligible}
    groups=defaultdict(list)
    for r in read(OUT/'per_trait_metrics.csv'):
        if r['cohort'] != NEW:
            continue
        key=tuple(r[k] for k in ('mode','space','stage','method'))+(tiers[r['trait']],)
        groups[key].append(r)
    out=[]
    for key,rr in sorted(groups.items()):
        valid=[r for r in rr if int(r['folds_evaluated'])]
        test_n=sum(int(r['test_appearances']) for r in valid)
        stats={}
        for k in CUTS:
            stats[f'macro_R@{k}']=mean(float(r[f'Recall@{k}']) for r in valid) if valid else None
            stats[f'micro_R@{k}']=sum(float(r[f'expected_hits@{k}']) for r in valid)/test_n if test_n else None
            stats[f'definite_distinct@{k}']=sum(int(r[f'definite_distinct@{k}']) for r in valid) if valid else None
        out.append(dict(zip(('mode','space','stage','method','evaluation_tier'),key)) |
                   dict(traits_evaluated=len(valid),test_appearances=test_n,**stats))
    write('evaluation_tier_metrics.csv',out)


def model_coverage():
    path=OUT/'coverage_statistics.csv'
    rows=[r for r in read(path) if r['stage']!='model']
    grouped=defaultdict(list)
    for r in read(OUT/'per_fold_metrics.csv'):
        if r['stage']=='model' and r['status']=='COMPUTED':
            key=tuple(r[k] for k in ('trait','mode','method','cohort','space'))
            grouped[key].append(r)
    for (trait,mode,method,cohort,space),rr in sorted(grouped.items()):
        rows.append(dict(trait=trait,condition=mode,stage='model',method=method,cohort=cohort,space=space,
            evaluation_folds=len(rr),mean_candidate_n=mean(int(r['candidates']) for r in rr),
            mean_scored_n=mean(int(r['candidate_scores']) for r in rr),
            mean_candidate_score_coverage=mean(float(r['score_coverage']) for r in rr),
            mean_positive_score_coverage=mean(float(r['positive_score_coverage']) for r in rr)))
    write('coverage_statistics.csv',rows)


def main():
    rows=list(read(OUT/'macro_micro_metrics.csv'))
    eligible=list(read(OUT/'trait_eligibility.csv'))
    subgroup_summary(eligible)
    model_coverage()
    seeds=list(read(OUT/'trait_seed_statistics.csv'))
    folds=json_in(OUT/'frozen_protocol_folds.json')
    ntrait=len({f['trait'] for f in folds})
    statuses=Counter(r['cohort_status'] for r in eligible)
    single=sum(r['evaluation_tier']=='single_positive_semantic' for r in eligible)
    train_counts=sum(int(r['site_registry_approved_only'] or '0') for r in seeds)
    seed_loss=sum(int(r['exact_endpoint_pool_excluded_by_global_union'] or '0') for r in seeds)
    local_api=next(r for r in seeds if int(r['local_api_frozen_seed_count'])>0)
    receipts=json_in(OUT/'independent_verification.json')
    method=list(read(OUT/'model_comparison.csv'))
    by={(r['cohort'],r['mode'],r['space'],r['method']):r for r in method}
    paired=by[NEW,'strict','frozen_full','improved_semantic_INM_RRF']
    d='；'.join(f'R@{k} {paired[f"Recall@{k}_wins"]} 胜、{paired[f"Recall@{k}_ties"]} 平、{paired[f"Recall@{k}_losses"]} 负' for k in (50,100))
    late_paired=by[NEW,'strict','frozen_full','S11_semantic_INM_RRF']
    late_summary='；'.join(f'R@{k} {pct(late_paired[f"micro_R@{k}"])}（{late_paired[f"Recall@{k}_wins"]} 胜、{late_paired[f"Recall@{k}_ties"]} 平、{late_paired[f"Recall@{k}_losses"]} 负）'
                          for k in (50,100))
    hist=list(read(OUT/'prior_fusion_identical_metric_audit.csv'))
    hist_rank_changes=sum(int(r['positive_rank_bounds_changed'])>0 for r in hist)
    contrast=list(read(OUT/'full_retrieval_without_added_v3_assertions.csv'))
    removed=[r for r in contrast if r['cohort']==NEW and r['method']=='S7']
    removed_values='、'.join(pct(sum(float(r[f'expected_hits@{k}']) for r in removed)/sum(int(r['test_n']) for r in removed)) for k in (50,100))
    archives=defaultdict(list)
    for r in read(OUT/'prior_archived_baseline_by_fold.csv'):
        archives[r['method']].append(r)
    archived_result='；'.join(
        f'{name} 的 R@50、R@100 分别为 '+ '、'.join(pct(sum(float(r[f'expected_hits@{k}']) for r in rr)/sum(int(r['test_n']) for r in rr)) for k in (50,100))
        for name,rr in sorted(archives.items()))
    bias=list(read(OUT/'bias_analysis.csv'))
    anchor=[r for r in bias if r['condition']=='full' and r['stage']=='aggregation']
    bias_text='；'.join(f'{s} {median(float(r["rho_chunk_count"]) for r in anchor if r["method"]==s and r["rho_chunk_count"]!="NA"):+.3f}'
                        for s in ('Mean','Max','Background Correction','Source-balanced Pooling'))
    cardrho=next(r for r in bias if r['condition']=='full' and r['stage']=='chunk' and r['method']=='S0_original')
    bias_proxy=not cardrho['rho_card_evidence_id_count_proxy']=='NA'
    rank_corr=list(read(OUT/'cross_trait_rank_correlations.csv'))
    corr_text='；'.join(f'{q} {median(float(r["rank_spearman"]) for r in rank_corr if r["condition"]=="strict" and r["query"]==q):+.3f}'
                        for q in ('Q0','Q4'))
    costs={r['step']:r for r in read(OUT/'computational_cost.csv')}
    timing=costs['all_gene_semantic_retrieval']
    costs_text=(f'{costs["document_and_query_encoding"]["reused"]} 个历史向量复用，新增 {costs["document_and_query_encoding"]["units"]} 个向量。'
                f'新增编码耗时 {float(costs["document_and_query_encoding"]["seconds"]):.1f} 秒，向量缓存约 {int(costs["document_and_query_encoding"]["bytes"])/2**20:.1f} MiB。'
                f'每个性状在单一证据条件下计算全部语义对照的平均时间约 {float(timing["seconds"])/int(timing["units"]):.3f} 秒，'
                '未包含模型加载和编码。')
    if 'late_context_encoding' in costs:
        lc=costs['late_context_encoding']
        costs_text += f'S11 独立编码 {lc["units"]} 个去重的短卡片上下文，耗时 {float(lc["seconds"]):.1f} 秒，新增缓存约 {int(lc["bytes"])/2**20:.1f} MiB。'
    else:
        costs_text += 'S11 的 token 对齐小样本已通过，全规模评分未输出。'
    prior_genes=[r for r in read(OUT/'positive_rank_bounds.csv') if r['cohort']==NEW and r['mode']=='strict' and
                 r['space']=='frozen_full' and r['stage']=='model' and r['method']=='improved_semantic_INM_RRF' and
                 r['rank_max']!='NA' and int(r['rank_max'])<=100]
    hit_cases='；'.join(f'{t} {g}' for t,g in sorted({(r['trait'],r['gene_id_v5']) for r in prior_genes}))
    N=sum(int(r['strict_v5_labeled_genes']) for r in eligible)
    full_coverage=list(read(OUT/'corpus_text_coverage.csv'))
    masked_n=next(int(r['n']) for r in full_coverage if r['condition']=='strict' and r['scheme']=='S7')
    unresolved=list(read(OUT/'unresolved_explicit_functional_records.csv'))
    method_scope=f'固定代表方案 S7 用于融合，独立聚合实验也固定 S7；Q0 是当前端点名，历史冻结缓存里的原查询另行复算。'
    full_model=score_table(rows,'model',NEW,'full')
    report=f"""# MaizeGene 多性状 RAG 优化 V2

## 结论

本轮实际评价 **{ntrait} 个具体表型、{len(folds)} 折**。屏蔽直接目标证据后，S11 的语义切片头部得分最高。S7 在扩展队列上的头部收益来自边界并列期望命中，R@50 与 R@100 均没有确定命中。语义端能否改善最终排序，以下用同一网络与融合参数逐折核对。完整证据下的高找回应限于已知功能检索。

## 标签、种子与覆盖

- 盘点 {len(eligible)} 个规划或具备标签的表型范围，包含原规划 24 个性状和 {N} 条严格 v5 功能阳性关系。{statuses['COVERAGE_ONLY']} 个表型仅统计覆盖，{statuses['NA_INSEPARABLE_SOURCE_COMPONENTS']} 个多阳性表型的基因与论文相连，无法做来源隔离划分。另有 {len(unresolved)} 条未通过严格映射的原始功能证据记录，留在队列外。
- 评估保留原七性状的 32 折，扩展 142 折按基因、论文及重复实验分组固定。{single} 个单阳性表型只参与语义案例，不能产生训练型 GO 或 INM 方法。新队列是开发性评价，历史队列与新队列可重叠。
- 全局审核训练关系共 {train_counts} 条。历史测试并集排除了 {seed_loss} 条原端点候选关系。已冻结测试集照原规则隔离，扩展折仅用当折的可用种子。当前本地网站接口的排名登记只启用 {local_api['local_api_exact_trait_key']}，有 {local_api['local_api_frozen_seed_count']} 个冻结的 GWAS 来源种子。该数量与成熟株高的功能种子分别记录，线上配置没有检查。
- 历史全文向量覆盖 44,303 个基因。S7 屏蔽后仍可评分 {masked_n:,} 个。INM 严格 v5 共同空间为 {receipts['strict_INM_identity']:,} 个。历史折的原冻结空间本身就是 INM 共同空间减训练种子，扩展折的默认空间才是 44,303 个基因减训练种子。共同可评分空间另列。冻结分母保留映射或特征例外；另给条件分母，便于区分覆盖和排序。

## 屏蔽证据后的扩展队列

所有表均为同一队列相同方法口径的微平均。AUROC 和 AUPRC 标记为 NA，因为候选空间缺乏确证阴性。TopK 边界并列按均匀期望计算，确定命中另外计数。宏平均、逐性状结果和逐折分母保留在 CSV 中。

切片对照采用均值，S12 按预先固定的规则每个来源留下最相关的一项，再取前三个来源。S11 使用短卡片中核验过的 token 区间，对区间内向量做均值，并按区间汇总；完整证据中的旧卡片全文向量仍从存档复用。S6、S9、S10 共用有来源的紧凑片段；完整条件下各档案来源额外短片段有上限，旧全文原样保留。聚合与查询均固定 S7 作对照，未穷举所有组合和参数。

屏蔽条件下的切片头部最高值为 {head_leaders(rows,'chunk','strict')}。固定 S7 的聚合对照中，{head_leaders(rows,'aggregation','strict')}。

{score_table(rows,'chunk',NEW,'strict')}

{score_table(rows,'aggregation',NEW,'strict')}

{paired_query()}

严格条件下 Q2–Q4 的少量差异没有带来头部确定命中增加。严格共享空间内的跨性状成对排名相关系数中位数为 {corr_text}。两套路由覆盖的性状对不同，相关系数只作描述。

## INM 融合复算与已知功能检索

{score_table(rows,'model',NEW,'strict')}

固定 S7＋INM 相对于屏蔽 S0＋INM 的配对轮次为 {d}。其确定进入 Top100 的性状—基因为 {hit_cases or '无'}。补做 S11 的传递诊断时，仍以屏蔽 S0＋INM 为对照，原网络、种子与参数固定。{late_summary}。单独 INM 和融合均在同一 92 折上比较。原七性状的 32 折里，屏蔽 S0＋INM 与 S7＋INM 在 R@50、R@100 都为 0。GO 没有可核实的逐条历史来源隔离方案，严格模式的 GO 和 A2 记为 NA。

完整证据下的扩展队列如下。这里允许匹配已知功能陈述。

完整证据下，切片对照的头部最高值为 {head_leaders(rows,'chunk','full')}。聚合对照中，{head_leaders(rows,'aggregation','full')}。

{full_model}

V1 缓存的历史原查询在冻结空间上的结果为 {archived_result}。复算历史 96 个方案—折组合，语义变化确实传递到了 RRF；其中 {hist_rank_changes} 个组合改变至少一个留出阳性的排名区间，全部 96 个组合的四个 TopK Recall 相同。改变候选分数没有必然改变阳性是否跨过阈值。

{score_table(rows,'chunk',NEW,'full')}

对照移除新添加的 v0.3 功能与遗传关联声明，仍保留历史全文向量及原资料中的知识。S7 的 R@50、R@100 降至 {removed_values}。完整证据中显著高于旧卡片的结果包含证据补充以及切片两种效应。和 S0_mean 比较有助于控制语料，但 S0 历史切片及长度权重无法逐片恢复，原档案池化向量作为历史基线。{method_scope}

## 偏倚、成本与复核

- 完整证据下，S7 的各聚合方法与片段数量的 Spearman 中位数为 {bias_text}。同时记录旧卡片长度、PMID 标题数和证据 ID 数代理。文献标题数只反映档案中出现的标识，高度研究程度没有独立测量，不能据此作因果归因。
- 使用同一 EmbeddingGemma-300m GGUF。{costs_text}
- 屏蔽条件下统一移除旧卡片、GO、文献、显式功能或关联标签、同源说明和通路短句，使用可追溯的通用结构域签名与 B73 组织表达。命中 INM 来源冲突的折对相应分支弃权，组织表达在表达来源与标签重叠时也弃用。上游网络边的发表来源及模型预训练知识的逐条追溯仍不完整。这里的屏蔽评价用于开发，不能推断独立生物学验证表现。
- 独立校验 {receipts['status']}。历史输入哈希核对 {receipts['historical_inputs_hash_verified']} 份，{receipts['disjoint_split_candidate_hashes']} 折候选哈希与隔离规则通过。抽取 {receipts['sample_raw_score_recomputations']} 个原始评分实例重新计算同分区间、Recall 与 MRR。详见校验 JSON。
- 建议保留原网站排序和现有解释标记。S7 与较适合完整证据的 Top3 Mean 或 Max 可作为开发中的知识检索配置。新配置缺少稳定的跨性状头部增益，暂无证据支持替换功能预测默认排序。优先补充可溯源且匹配表型的独立功能标签，以及可按来源屏蔽的结构化 组织、时期和实验字段。

## 数据文件

- 性状与种子分别见 trait_eligibility.csv、trait_seed_statistics.csv。
- 三项优化与网络复算见 chunking_comparison.csv、aggregation_comparison.csv、query_comparison.csv、model_comparison.csv。
- 指标与候选覆盖见 per_trait_metrics.csv、macro_micro_metrics.csv、per_fold_metrics.csv、positive_rank_bounds.csv、coverage_statistics.csv。单阳性语义案例与不同分组层级另见 evaluation_tier_metrics.csv。
- 诊断见 prior_fusion_identical_metric_audit.csv、prior_archived_baseline_by_fold.csv、full_retrieval_without_added_v3_assertions.csv、bias_analysis.csv、cross_trait_rank_correlations.csv、computational_cost.csv、independent_verification.json。
"""
    (OUT/'rag_multitrait_optimization_report_zh.md').write_text(report,encoding='utf-8')
    print('REPORT',ntrait,'traits',len(folds),'folds','mask',masked_n,'positive cases',hit_cases,flush=True)


if __name__=='__main__':main()
