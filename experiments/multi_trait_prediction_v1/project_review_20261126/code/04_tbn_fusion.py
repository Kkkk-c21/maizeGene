from common import *
from scipy.stats import rankdata,spearmanr
O=M/'tassel_branch_number_RAG_INM_fusion_v1';T=M/'tassel_branch_number_INM_v1';RA=M/'tassel_branch_number_RAG_v1'
for d in ['code','config','audit','results','sensitivity','logs']:(O/d).mkdir(exist_ok=True)
put(O/'code/run_tbn_fusion.py',Path(__file__).read_bytes())
if not (T/'results/TBN_candidates_strict_v5.csv').exists():
 put(O/'task_status.md','# 任务六：依赖阻塞\n\n原作者网络路线未完成，不计算融合，保留独立RAG结果。\n');raise SystemExit(0)
protocol={'method':'WeightedRRF','k':60,'main_weights':[.5,.5],'prespecified_sensitivity':[[.25,.75],[.5,.5],[.75,.25]],'ranks':'originalscores restricted tocommonv5candidateuniverse; exacttiesincludingallzeroSD useaverage rank','score':'wA/(60+r_A1_common)+wN/(60+r_SD_common)','zero_policy':'uniformaverage rank, no ID-induced network contribution differences','final_tie_rule':'fusion scoredescthenv5IDasc; ordinaldisplayrank only','network_route':'authorweightedshortestdistance sum1/0.01 only; neitherLRnorNF','candidate_exclusion':'all57knownpositive and63weakcontrol traininglabels excludedfromfinalnovelnetworkcandidates, allnetworklabeledscoredtable retainedseparately','no_validation_tuning':True,'validation':'staticA1knownknowledge only; cannotclaim45/17orTBN80/20holdoutRecall without targetanswerleakagecontrols'}
js(O/'config/predeclared_protocol.json',protocol)
a=pd.read_csv(RA/'results/TBN_RAG_A0_A1_all44303.csv',keep_default_na=False,float_precision='round_trip');n=pd.read_csv(T/'results/TBN_candidates_all_v4.csv',keep_default_na=False,float_precision='round_trip');assert len(a)==44303 and len(n)==30846 and a.gene_id_v5.is_unique and n.gene_id_v4.is_unique
mp=n[n.gene_id_v5_strict.ne('')].copy();bad=n[n.gene_id_v5_strict.eq('')].copy();assert mp.gene_id_v5_strict.is_unique and mp.mapping_status.eq('strict_reciprocal_one_to_one').all();assert not mp.is_known_positive.any() and not mp.is_author_control.any()
d=a.merge(mp,left_on='gene_id_v5',right_on='gene_id_v5_strict',validate='one_to_one').sort_values('gene_id_v5').reset_index(drop=True);names=d.gene_id_v5.to_numpy();assert len(d)==len(mp)==25177
A1=d.rag_score.to_numpy();N=d.original_network_score.to_numpy();rA=rankdata(-A1);rN=rankdata(-N);zero=N==0
assert np.isfinite(A1).all() and np.isfinite(N).all() and (N>=0).all()
def ranks(scores):
 ix=np.lexsort((names,-scores));out=np.empty(len(names),int);out[ix]=np.arange(1,len(names)+1);return out
ra=ranks(A1);rn=ranks(N);variants={};heads=[]
for label,wa,wn in [('A25_N75',.25,.75),('A50_N50',.5,.5),('A75_N25',.75,.25)]:
 score=wa/(60+rA)+wn/(60+rN);variants[label]={'score':score,'rank':ranks(score)}
main=variants['A50_N50'];out=pd.DataFrame({'gene_id_v5':names,'gene_id_v4':d.gene_id_v4,'rag_a1_score':A1,'rag_a1_rank_genome':d.rag_rank,'rag_a1_rank_common':rA,'original_network_score':N,'original_network_rank_v4_candidates':d.original_network_rank,'network_rank_common':rN,'network_zero_score_flag':zero,'fusion_score':main['score'],'fusion_rank':main['rank'],'mapping_status':d.mapping_status,'mapping_source':d.mapping_source,'method':'WeightedRRF_A1_authorSD_k60_A50_N50','evidence_coverage_flags':d.evidence_coverage_flags,'GO_available':d.GO_available,'domain_available':d.domain_available,'TBN_expression_available':d.TBN_expression_available,'automatic_paper_count':d.automatic_paper_count})
csv(O/'results/TBN_RAG_INM_fusion_all_common.csv',out.sort_values('fusion_rank'))
for k in [20,50,100,500,1000]:csv(O/f'results/TBN_fusion_Top{k}.csv',out.sort_values('fusion_rank').head(k))
csv(O/'results/TBN_RAG_only_no_network_score.csv',a[~a.gene_id_v5.isin(names)]);csv(O/'results/TBN_network_unresolved_mapping.csv',bad)
comparison=out[['gene_id_v5','rag_a1_rank_genome','rag_a1_rank_common','original_network_rank_v4_candidates','network_rank_common','fusion_rank']].copy();csv(O/'audit/rank_comparison.csv',comparison)
wide=pd.DataFrame({'gene_id_v5':names});sens=[];ov=[]
for label,z in variants.items():
 wide[label+'_score']=z['score'];wide[label+'_rank']=z['rank'];sens.append({'weights':label,'Top20_overlap_main':int(((z['rank']<=20)&(main['rank']<=20)).sum()),'Top50_overlap_main':int(((z['rank']<=50)&(main['rank']<=50)).sum()),'Top100_overlap_main':int(((z['rank']<=100)&(main['rank']<=100)).sum())})
 for k in [20,50,100,500]:
  mask=z['rank']<=k;heads.append({'weights':label,'K':k,'zero_network':int(zero[mask].sum()),'GO_available':int(d.loc[mask,'GO_available'].sum()),'domain_available':int(d.loc[mask,'domain_available'].sum()),'TBN_expression_available':0,'auto_paper_mentions_displayonly':int(d.loc[mask,'automatic_paper_count'].gt(0).sum())})
for k in [20,50,100,500]:
 f=main['rank']<=k;aa=ra<=k;nn=rn<=k;ov.append({'K':k,'RAG_vs_network':int((aa&nn).sum()),'fusion_vs_RAG':int((f&aa).sum()),'fusion_vs_network':int((f&nn).sum()),'fusion_in_both_route_TopK':int((f&aa&nn).sum())})
csv(O/'sensitivity/fixed_weight_sensitivity.csv',pd.DataFrame(sens));csv(O/'sensitivity/fixed_weights_scores_and_ranks.csv',wide);csv(O/'audit/TopK_intersections.csv',pd.DataFrame(ov));csv(O/'audit/evidence_coverage_heads.csv',pd.DataFrame(heads))
source=json.loads((RA/'audit/label_publication_literature_overlap.json').read_text(encoding='utf-8'));coverage={c:{'all_common':int(d[c].sum()),'all_common_fraction':float(d[c].mean()),'main_Top50':int(d.loc[main['rank']<=50,c].sum())} for c in ['GO_available','domain_available','TBN_expression_available']}
state={'state':'COMPLETE_EXPLORATORY_TBN_RAG_SD_FUSION','common_candidates':len(out),'RAG_only':len(a)-len(out),'unresolved_network':len(bad),'known120_excluded_from_final_novel_candidates':True,'zero_network_candidates':int(zero.sum()),'zero_network_tie_rank':float(rN[zero][0]) if zero.any() else None,'TopK_intersections':ov,'weight_sensitivity':sens,'coverage':coverage,'label_paper_in_RAG_Top1000':source['label_source_publication_in_retrieved_Top1000'],'independence':'unconfirmed; GO/cardknownfunctionalanswers, networkmultiomics andexpressioncanoverlap; directGO/Domain doubleinput avoided byusingSDonly','strict_fusion_prediction_validation_complete':False,'blocked_reason':'fixedcardvectorsandGO may containheldouttargetanswers; no perlabel primarysource cutoff; staticknownpositives excludedfromnovelcandidateuniverse','allowed_claim':'retrieval+networkexploratoryranking, noRecallimprovement orfunctionprobability'}
js(O/'results/fusion_summary.json',state);js(O/'audit/input_hashes.json',{str(p):sha(p) for p in [RA/'results/TBN_RAG_A0_A1_all44303.csv',T/'results/TBN_candidates_all_v4.csv',T/'audit/official_source_receipt.json']})
put(O/'task_status.md','# 任务六：融合与诊断完成，严格验证阻塞\n\n'+json.dumps(clean(state),ensure_ascii=False,indent=2)+'\n\n两路固定共同集合平均名次、等权RRF，未按阳性表现选择权重。RAG独有与未映射网络基因分表保存。标签来源论文与RAG文献检索重叠，单基因标签原始研究来源未齐，卡片及GO可能直接给出目标答案。因此不计算静态融合留出Recall/AP。\n')
print(json.dumps(clean(state),ensure_ascii=False,indent=2),flush=True)
