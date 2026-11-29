"""Add concise trait-level conclusions using the completed diagnostic CSV only."""
import csv,json
from pathlib import Path
from collections import defaultdict
from hashlib import file_digest
O=Path(__file__).resolve().parent
def read(name):
 with (O/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def main():
 rr=read('failure_gene_diagnosis.csv');summary=read('trait_failure_summary.csv')
 family=[r for r in rr if r['semantic_family']=='S11_cached_core']
 grouped=defaultdict(list)
 for r in family:grouped[r['group'],r['trait'],r['gene_id_v5']].append(r)
 def n(group,predicate):return sum(predicate(v) for (g,t,gene),v in grouped.items() if g==group)
 all_low={g:n(g,lambda vv:all(r['semantic_rank_min']=='NA' or int(r['semantic_rank_min'])>500 for r in vv)) for g in ('M0','M3')}
 zeros={g:n(g,lambda vv:all(r['network_zero_signal']=='True' for r in vv)) for g in ('M0','M3')}
 relations=len({(r['trait'],r['gene_id_v5']) for r in family})
 text=['','## 按性状的归因摘要','',
  '上文不同关系数量表示至少一折出现该情况。这里另统计所有留出折都低排或都没有网络信号，避免将跨轮次口径混用。',
  f'在{relations}条不同性状—基因关系中，M0有{all_low["M0"]}条在所有留出折均没有进入语义Top500，其中含缺少特征的关系；M3为{all_low["M3"]}条。始终网络零信号关系由{zeros["M0"]}条降至{zeros["M3"]}条。12条关系始终缺少INM覆盖。新增信息解决了特征空缺，但没有解决大部分语义低排。',
  '',
  '|性状|不同测试关系|M0→M3至少一折零网络信号|M3有正网络信号但曾排500后|M3语义所有留出折均未进500|',
  '|---|---:|---:|---:|---:|']
 index={(r['group'],r['trait']):r for r in summary if r['semantic_family']=='S11_cached_core'}
 for trait in sorted({r['trait'] for r in family}):
  a=index['M0',trait];b=index['M3',trait]
  low=sum(all(r['semantic_rank_min']=='NA' or int(r['semantic_rank_min'])>500 for r in vv) for (g,t,gene),vv in grouped.items() if g=='M3' and t==trait)
  text.append(f'|{trait}|{b["unique_test_genes"]}|{a["zero_network_signal_genes"]}→{b["zero_network_signal_genes"]}|{b["positive_network_signal_but_below500_genes"]}|{low}|')
 text+=['',
  'TBN的11条测试关系在M3均有可用网络信号，却都至少一折排在网络Top500之后；成熟株高的3条关系也呈现该情况。这支持“已有连接但排序靠后”，不能继续一概归因于没有连接。对分子机制是否匹配目标性状，现有缓存仍不足以判定。',
  '',
  '明确的融合拖累案例为宽口径花期。Zm00001eb054480在M0网络并列39—40名，融合89名；Zm00001eb216610在网络32名，融合87名。M3中两者分别融合到72名和62名，仍落在Top50外。这些是两条不同关系各一折的确定丢失。',
  '',
  '耐寒留出Zm00001eb352920的已有配对评分中，Zm00001eb141640、Zm00001eb239930、Zm00001eb341700从旧融合未评分状态进入新融合并列第3名起的组，超过真实阳性。真实阳性融合原分数略升，但相对名次仍可被新增竞争者压低。该案例证明覆盖扩展和候选竞争现象，不能证明这些未标注竞争者是假阳性。其余性状缺少逐折全候选配对分数，具体竞争者保留NA。',
  '',
  '综合判断是多个因素共同作用。可确认的问题包括网络覆盖缺口、原种子有效连接不足、已有信息但相对低排，以及少数融合丢失。缺少目标相关机制与Embedding区分不足目前无法分开定因。缓存数值及RRF核对未发现实现异常；这不代表所有未保存折都经过原始分数复算。']
 p=O/'failure_diagnosis_report_zh.md';content=p.read_text(encoding='utf-8')
 assert '## 按性状的归因摘要' not in content
 p.write_text(content+'\n'.join(text)+'\n',encoding='utf-8')
 v=O/'failure_diagnosis_verification.json';receipt=json.loads(v.read_text(encoding='utf-8'))
 with Path(__file__).open('rb') as f:digest=file_digest(f,'sha256').hexdigest()
 receipt.update(summary_refinement_source='failure_gene_diagnosis.csv; trait_failure_summary.csv',summary_refinement_sha256=digest,
  all_folds_semantic_below500_including_missing=all_low,all_folds_network_zero=zeros)
 v.write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
 print('REFINED',relations,all_low,zeros,flush=True)
if __name__=='__main__':main()
