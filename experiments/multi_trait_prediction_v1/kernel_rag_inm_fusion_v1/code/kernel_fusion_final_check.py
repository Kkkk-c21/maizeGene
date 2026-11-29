from pathlib import Path
import sys,json,hashlib
import numpy as np
import pandas as pd
from scipy.stats import rankdata,spearmanr
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
O=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_rag_inm_fusion_v1')
W=Path(__file__).parent
def put(p,s):
    b=s if isinstance(s,bytes) else s.encode('utf-8')
    if p.exists():
        assert p.read_bytes()==b, 'Refuse overwrite: '+str(p)
    else:
        with p.open('xb') as h:h.write(b)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
x=pd.read_csv(O/'results/fusion_main_A50_N50_k60_zero_tied_all25229.csv',float_precision='round_trip')
assert len(x)==25229 and x.gene_id_v5.is_unique and x.gene_id_original.is_unique
assert x.mapping_status.eq('strict_reciprocal_one_to_one').all()
assert np.isfinite(x[['rag_a1_score','inm_network_score','fusion_score']]).all().all()
assert np.array_equal(x.fusion_rank,np.arange(1,25230))
assert list(x.gene_id_v5)==list(x.sort_values(['fusion_score','gene_id_v5'],ascending=[False,True]).gene_id_v5)
assert np.array_equal(x.rag_a1_rank_common,rankdata(-x.rag_a1_score))
assert np.array_equal(x.inm_network_rank,rankdata(-x.inm_network_score))
expected=.5/(60+x.rag_a1_rank_common)+.5/(60+x.inm_network_rank)
err=float(np.max(np.abs(expected-x.fusion_score)))
assert err<1e-17
assert x.loc[x.inm_zero_score_flag,'inm_network_rank'].eq(16049.5).all()
for k in [20,50,100,500,1000]:
    t=pd.read_csv(O/f'results/fusion_main_Top{k}.csv')
    assert len(t)==k and list(t.gene_id_v5)==list(x.head(k).gene_id_v5)
assert len(pd.read_csv(O/'results/RAG_only19074_no_fabricated_network_score.csv'))==19074
assert len(pd.read_csv(O/'results/INM_unresolved5675_not_force_mapped.csv'))==5675
hashes=json.loads((O/'audit/input_hashes.json').read_text(encoding='utf-8'))
assert all(sha(Path(p))==h for p,h in hashes.items())
out_hashes=json.loads((O/'audit/output_hashes.json').read_text(encoding='utf-8'))
assert all(sha(O/p)==h for p,h in out_hashes.items())
fr=rankdata(-x.fusion_score)
rows=[]
for label,col in [('A1','rag_a1_rank_common'),('N','inm_network_rank'),('NF','reference_NF_common_rank')]:
    r=x[col].to_numpy()
    rows.append({'reference':label,'ties':'average ranks for both routes and fusion','spearman_with_fusion':float(spearmanr(r,fr).statistic),'median_signed_rank_gain':float(np.median(r-fr)),'median_absolute_rank_change':float(np.median(np.abs(r-fr)))})
put(O/'audit/tie_aware_rank_change_summary.csv',pd.DataFrame(rows).to_csv(index=False))
coverage={c:{'all_common':int(x[c].sum()),'all_common_percent':float(100*x[c].mean()),'main_Top50':int(x.head(50)[c].sum())} for c in ['GO_available','domain_available','grain_expression_available']}
summary={'status':'PASS','rows':len(x),'duplicate_v5':int(x.gene_id_v5.duplicated().sum()),'duplicate_v4':int(x.gene_id_original.duplicated().sum()),'RRF_formula_max_abs_error':err,'all_input_hashes_unchanged':True,'all_original_output_hashes_match':True,'zero_tie_rank':16049.5,'exact_fusion_tie_groups':int((x.groupby('fusion_score').size()>1).sum()),'coverage':coverage,'rank_diagnostics_note':'Use tie_aware_rank_change_summary.csv for rank correlations; original rank_change_summary.csv uses display tie-breaking. This does not affect RRF or TopK memberships.','network_or_embedding_rerun':False,'Recall_validation_performed':False}
put(O/'audit/independent_final_checks.json',json.dumps(summary,ensure_ascii=False,indent=2))
put(O/'code/kernel_fusion_final_check.py',Path(__file__).read_bytes())
put(O/'logs/fusion_run.log',(W/'kernel_rag_inm_fusion_v1.log').read_bytes())
report='''# 籽粒发育 RAG A1 与 INM N 融合结果

完成25,229个严格映射共同候选的固定权重加权RRF排序。未重跑网络预测、Embedding或留出验证。NF仅用于结果比较，未参与融合。

公式：fusion_score = 0.5/(60+r_A1) + 0.5/(60+r_N)。两路均在25,229个共同候选内按原始分数计算平均名次，所有精确同分采用平均名次。18,360个N零分基因统一为16,049.5名，网络贡献相同。最终按融合分数降序、v5 ID升序输出唯一展示排名，ID不参与RRF。分数为融合排序分数，不是概率。

原A1全基因组排名、原N候选排名、共同集合相对名次均保留。原N历史字典序名次仅作历史元数据。19,074个RAG独有基因与5,675个未解决映射的INM基因分别保存，没有伪造分数或强制映射。62个已知种子均排除。

|主方案TopK|与A1共同集合TopK重合|与N共同集合TopK重合|与NF共同集合TopK重合|
|---|---:|---:|---:|
|20|10|10|0|
|50|25|25|1|
|100|52|47|6|
|500|259|256|101|

共同高排名区域：主方案Top20/50/100/500中，两路同时进入各自同一TopK者分别0/0/0/15个；两路同时位于固定Top500者分别2/3/7/15个。融合头部主要来自两路互补的高排名基因，不能解释成双重证据一致或性能提升。

固定权重0.25/0.75及0.75/0.25的Top50分别与主方案重合25个，Top20各重合10个，权重敏感性明显。未按已知阳性选择权重。将零分的网络贡献设为0且不重新归一化权重时，主方案Top20/50/100名单均不变，Top500重合498个。主方案零分基因进入Top50/100分别6/18个，来源是RAG排名支持，不表示存在正向一跳网络证据。

Top50的GO、结构域、籽粒表达覆盖分别41、40、49个；共同候选整体分别22,624、20,662、21,380个（89.7%、81.9%、84.7%）。表达覆盖集中仍明显；GO和结构域覆盖比例没有超过背景。Top50无自动论文提及基因，自动提及没有直接加分；既有基因卡片可能包含论文标题与已知功能，不能宣称完全移除了文献知识影响。FPKM缺失沿用缺失标记，表达上游来源独立性仍未确认。

Top20均有逐基因证据表及完整来源JSONL。GO/结构域名称、5个组织时期FPKM和缺失标记、既有种子邻居及度数因子均可追踪；20个基因的网络邻接贡献之和均与既有N分数一致。普通注释、表达、网络邻近性不是功能实验验证。

RAG与INM可能共同包含表达相关生物学信息，且原始基因卡片已有功能知识。避免使用NF只能减少显式GO/InterPro重复计分，不能证明两路证据独立。

rank_change_summary.csv保留展示名次诊断；相关性及整体名次变化以新增tie_aware_rank_change_summary.csv为准，使用平均名次消除字典序破并列影响。该补充不改变融合分数或TopK结果。

尚不能据本表开展严格45/17预测验证：本表排除了全部62种子，A1又可能包含留出基因已知功能。后续需重新构建逐轮仅45个种子的N分数，保留17个测试基因，并采用独立或时间截断/屏蔽后的功能、论文证据。实验输入和实现可复用，严格验证尚未完成。本轮不报告Recall或准确率提升。

完整结果：results/fusion_main_A50_N50_k60_zero_tied_all25229.csv。
固定方案和零分敏感性：sensitivity/fixed_scenarios_all25229.csv。
来源抽查：examples/Top20_source_backed_evidence.csv、Top20_full_evidence.jsonl。
配置、源码、运行日志、输入及输出哈希保存在对应config、code、logs、audit目录。
'''
put(O/'fusion_audit_summary_zh.md',report)
put(O/'audit/final_supplement_hashes.json',json.dumps({str(p.relative_to(O)):sha(p) for p in [O/'audit/tie_aware_rank_change_summary.csv',O/'audit/independent_final_checks.json',O/'code/kernel_fusion_final_check.py',O/'logs/fusion_run.log',O/'fusion_audit_summary_zh.md']},indent=2))
print(json.dumps(summary,ensure_ascii=False,indent=2))
