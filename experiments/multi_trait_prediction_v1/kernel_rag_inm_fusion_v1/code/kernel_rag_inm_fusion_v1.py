from pathlib import Path
from collections import defaultdict
import os,sys,json,hashlib,re
os.environ['OMP_NUM_THREADS']='4';os.environ['OPENBLAS_NUM_THREADS']='4'
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
import numpy as np,pandas as pd
from scipy import sparse
from scipy.stats import rankdata,spearmanr
P=Path(r'D:\cyq\maizeGene');R=P/'experiments/rag_gene_ranking_v1';K=P/'experiments/multi_trait_prediction_v1/kernel_development_INM_v1';O=P/'experiments/multi_trait_prediction_v1/kernel_rag_inm_fusion_v1'
for d in ['code','config','audit','results','sensitivity','examples','logs']:(O/d).mkdir(parents=True,exist_ok=True)
def put(p,s):
 b=s.encode('utf-8') if isinstance(s,str) else s
 if p.exists():
  if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
 else:
  with p.open('xb') as f:f.write(b)
def clean(x):
 if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
 if isinstance(x,(list,tuple,np.ndarray)):return [clean(v) for v in x]
 if isinstance(x,np.generic):x=x.item()
 if isinstance(x,float) and not np.isfinite(x):return None
 return x
def js(p,x):put(p,json.dumps(clean(x),ensure_ascii=False,indent=2,allow_nan=False))
def save(p,x):put(p,x.to_csv(index=False,float_format='%.17g'))
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
put(O/'code/kernel_rag_inm_fusion_v1.py',Path(__file__).read_bytes())
protocol={'algorithm':'Weighted Reciprocal Rank Fusion','k':60,'main_weights':{'RAG_A1':.5,'INM_N':.5},'fixed_sensitivity_weights':[[.25,.75],[.75,.25],[1.,0.],[0.,1.]],'universe':'25229strictmapped nonseedINMcandidates intersectexisting44303RAGgenes','ranks_used':'Bothroutes reranked INSIDE common25229 by their ORIGINAL scores; all exactscoreties receive 1-basedaverage rank. OriginalgenomeA1rank andoriginal30904Nlexicalrank preserved butnotusedinRRF','zero_main':'All18360Nzeros shareaverage rank(6870+25229)/2=16049.5, samewN/(60+16049.5) contribution','zero_sensitivity':'Nzero contributes0, unchangedweights andsamepositiveNmidranks; NO per-geneweight renormalization','formula':'wA/(60+rA_common)+wN/(60+rN_common); alternative multiplyNterm byI(N>0)','output_ties':'Fusion scoredescendingthenv5IDascending, integerdisplayrank. DisplayIDnever breaksnetworkties insideRRF','references':'A1,N,NF TopK allfilteredcommonuniverse, scoredesc/v5IDasc exactK. N/NForiginalranks separately retained. NFforauditONLY, neverinRRF','joint_high_region':'For eachK20/50/100/500 countfusionTopK inintersection(A1commonTopK,NcommonTopK); also fixedbothTop500region. No posthocbestthresholdselection','no_known62_weight_selection':True,'evidence_trace':'Afterrankingonly, useexistingseedlist/CSRrows todescribe20candidate-to-seededges andverify their SAVEDNscore; nofullnetworkpredictionrerun','validation_boundary':'Finalnonseedcandidateuniverseexcludesall62; NOT usable as45/17Recall. No Recall,accuracy,function-validationorindependenceclaim','source_overlap':'A1usesGO,InterPro/Pfam,grainexpressionandoldcardtext. NusesINMmultiomicsnetwork. AvoidNFexplicitannotationdoublecountingbuttranscriptome-relatedevidenceisnotassumedindependent; source/sampleoverlapunresolved','no_models_or_embeddings_rerun':True,'no_server_website_Neo4j_jxcgj_changes':True}
js(O/'config/predeclared_protocol.json',protocol)
ap=R/'rag_gene_ranking_v2/results/A0_A1_all44303.csv';ip=R/'evidence_enrichment_v2/id_alignment/unified_v5_identity_table_no_fusion.csv';npth=K/'final_MaizeMine_mapping_20261125_v1/tables/kernel_all_candidates_MaizeMine_final.csv';fp=K/'kernel_evidence_reranking_v2/recovered_run_20261125_v3/tables/kernel_candidates_all_evidence_reranking_v2.csv'
paths=[ap,ip,npth,fp,R/'rag_gene_ranking_v2/config/predeclared_protocol.json'];hashes={str(p):sha(p) for p in paths};js(O/'audit/input_hashes.json',hashes)
a=pd.read_csv(ap,keep_default_na=False,float_precision='round_trip');n=pd.read_csv(npth,keep_default_na=False,float_precision='round_trip');f=pd.read_csv(fp,keep_default_na=False,float_precision='round_trip');align=pd.read_csv(ip,keep_default_na=False,float_precision='round_trip')
assert len(a)==44303 and a.gene_id_v5.is_unique and len(n)==30904 and n.gene_id_original.is_unique
mapped=n[n.gene_id_b73v5.ne('')].copy();unresolved=n[n.gene_id_b73v5.eq('')].copy()
assert len(mapped)==25229 and mapped.gene_id_b73v5.is_unique and mapped.mapping_status.eq('strict_reciprocal_one_to_one').all() and not mapped.is_known_seed.any()
assert mapped.gene_id_b73v5.isin(set(a.gene_id_v5)).all() and len(unresolved)==5675
n['N_full_tie_rank']=rankdata(-n.association_score.to_numpy(float),method='average')
mapped=mapped.merge(n[['gene_id_original','N_full_tie_rank']],on='gene_id_original',validate='one_to_one')
mapped=mapped.rename(columns={'gene_id_b73v5':'gene_id_v5','association_score':'inm_network_score','rank_original_candidates':'inm_rank_original_lexical'})
d=a.merge(mapped,on='gene_id_v5',validate='one_to_one');assert len(d)==25229
d=d.merge(f[['gene_id_original','score_NF','rank_NF']],on='gene_id_original',validate='one_to_one')
check=align[align.INM_strict_mapped_present].set_index('gene_id_v5');assert set(check.index)==set(d.gene_id_v5)
assert np.allclose(d.inm_network_score,check.loc[d.gene_id_v5,'inm_original_N_score'].astype(float),rtol=0,atol=1e-15)
assert np.isfinite(d[['A1_score','inm_network_score','score_NF']].to_numpy(float)).all() and d.inm_network_score.ge(0).all()
d=d.sort_values('gene_id_v5').reset_index(drop=True);names=d.gene_id_v5.to_numpy();zero=d.inm_network_score.eq(0).to_numpy()
assert int(zero.sum())==18360 and int((~zero).sum())==6869
rA=rankdata(-d.A1_score.to_numpy(),method='average');rN=rankdata(-d.inm_network_score.to_numpy(),method='average');rNF=rankdata(-d.score_NF.to_numpy(),method='average')
assert np.all(rN[zero]==16049.5)
def ordinals(score):
 order=np.lexsort((names,-np.asarray(score)));rank=np.empty(len(score),int);rank[order]=np.arange(1,len(score)+1);return rank
refs={'A1':ordinals(d.A1_score),'N':ordinals(d.inm_network_score),'NF':ordinals(d.score_NF)}
weights=[('A50_N50',.5,.5),('A25_N75',.25,.75),('A75_N25',.75,.25),('A_only',1.,0.),('N_only',0.,1.)]
scheme={};components={}
for label,wa,wn in weights:
 for policy in ['zero_tied','zero_no_contribution']:
  ca=wa/(60+rA);cn=wn/(60+rN)
  if policy=='zero_no_contribution':cn=cn*(~zero)
  key=label+'__'+policy;score=ca+cn;scheme[key]={'score':score,'rank':ordinals(score),'weight_A':wa,'weight_N':wn,'zero_policy':policy};components[key]=(ca,cn)
mainkey='A50_N50__zero_tied';main=scheme[mainkey]
flags=[]
for row in d.itertuples(index=False):
 fl=[]
 if not row.GO_available:fl.append('GO_evidence_missing')
 if not row.domain_available:fl.append('InterPro_Pfam_evidence_missing')
 if not row.expression_available:fl.append('grain_expression_missing')
 elif row.observed_grain_tissues<5:fl.append('grain_expression_partial_timepoints')
 if row.expression_available:fl.append('expression_upstream_origin_unconfirmed')
 if row.inm_network_score==0:fl.append('no_positive_onehop_network_support')
 if row.automatic_paper_mentions_display_only>0:fl.append('paper_mentions_unreviewed_display_only')
 fl.append('not_independent_unknown_function_validation');flags.append(';'.join(fl))
out=pd.DataFrame({'gene_id_v5':names,'gene_id_original':d.gene_id_original,'rag_a1_score':d.A1_score,'rag_a1_rank':d.A1_rank,'rag_a1_rank_common':rA,'rag_a1_rank_common_display':refs['A1'],'inm_network_score':d.inm_network_score,'inm_network_rank':rN,'inm_network_rank_original_tie_aware':d.N_full_tie_rank,'inm_rank_original_lexical':d.inm_rank_original_lexical,'inm_network_rank_common_display':refs['N'],'inm_zero_score_flag':zero,'fusion_score':main['score'],'fusion_rank':main['rank'],'rag_rrf_contribution':components[mainkey][0],'inm_rrf_contribution':components[mainkey][1],'evidence_coverage_flags':flags,'mapping_status':d.mapping_status,'mapping_source':d.mapping_source,'reference_NF_original_rank':d.rank_NF,'reference_NF_common_rank':rNF,'reference_NF_score':d.score_NF,'GO_available':d.GO_available,'domain_available':d.domain_available,'grain_expression_available':d.expression_available,'grain_tissues_observed':d.observed_grain_tissues,'GO_query_match':d.GO_BM25.gt(0),'domain_query_match':d.domain_BM25.gt(0),'automatic_paper_mentions_display_only':d.automatic_paper_mentions_display_only})
assert np.isfinite(out.fusion_score).all() and out.gene_id_v5.is_unique and out.inm_network_rank[zero].nunique()==1
save(O/'results/fusion_main_A50_N50_k60_zero_tied_all25229.csv',out.sort_values('fusion_rank'))
for k in [20,50,100,500,1000]:save(O/'results'/f'fusion_main_Top{k}.csv',out.sort_values('fusion_rank').head(k))
save(O/'results/RAG_only19074_no_fabricated_network_score.csv',a[~a.gene_id_v5.isin(set(names))]);save(O/'results/INM_unresolved5675_not_force_mapped.csv',unresolved)
allfixed=pd.DataFrame({'gene_id_v5':names})
for key,s in scheme.items():
 allfixed[key+'_score']=s['score'];allfixed[key+'_rank']=s['rank']
 save(O/'sensitivity'/f'{key}_Top500.csv',out.assign(fusion_score=s['score'],fusion_rank=s['rank'],rag_rrf_contribution=components[key][0],inm_rrf_contribution=components[key][1],scenario=key).sort_values('fusion_rank').head(500))
save(O/'sensitivity/fixed_scenarios_all25229.csv',allfixed)

overlaps=[];joint=[];rankchanges=[];head=[];zero_effect=[];weightchanges=[]
for k in [20,50,100,500]:
 M=set(names[main['rank']<=k]);A=set(names[refs['A1']<=k]);N=set(names[refs['N']<=k]);F=set(names[refs['NF']<=k])
 overlaps.append({'K':k,'main_vs_A1_common':len(M&A),'main_vs_N_common':len(M&N),'main_vs_NF_common':len(M&F)})
 both=A&N;joint.append({'K':k,'in_both_route_TopK':len(M&both),'in_A1_TopK_only':len(M&(A-N)),'in_N_TopK_only':len(M&(N-A)),'in_neither_route_TopK':len(M-(A|N)),'in_both_route_fixedTop500':int(((main['rank']<=k)&(refs['A1']<=500)&(refs['N']<=500)).sum())})
for name,r in refs.items():
 delta=r-main['rank'];rankchanges.append({'reference_common':name,'median_signed_rank_gain':np.median(delta),'median_absolute_rank_change':np.median(np.abs(delta)),'spearman_with_main':spearmanr(r,main['rank']).statistic})
for key,s in scheme.items():
 for k in [20,50,100,500]:
  mask=s['rank']<=k;x=out[mask];head.append({'scenario':key,'K':k,'N_zero_genes':int(zero[mask].sum()),'GO_available':int(x.GO_available.sum()),'domain_available':int(x.domain_available.sum()),'grain_expression_available':int(x.grain_expression_available.sum()),'all5grain_tissues':int(x.grain_tissues_observed.eq(5).sum()),'unreviewed_paper_mention_genes':int(x.automatic_paper_mentions_display_only.gt(0).sum()),'mean_N_rrf_fraction':float(np.mean(components[key][1][mask]/np.maximum(s['score'][mask],1e-300)))})
for label,_,_ in weights:
 m=scheme[label+'__zero_tied'];z=scheme[label+'__zero_no_contribution']
 for k in [20,50,100,500]:zero_effect.append({'weights':label,'K':k,'TopK_overlap':len(set(names[m['rank']<=k])&set(names[z['rank']<=k])),'zero_in_tied_policy':int((zero&(m['rank']<=k)).sum()),'zero_in_no_contribution':int((zero&(z['rank']<=k)).sum())})
for policy in ['zero_tied','zero_no_contribution']:
 for label,_,_ in weights:
  s=scheme[label+'__'+policy];base_s=scheme['A50_N50__'+policy]
  weightchanges.append({'scenario':label+'__'+policy,'Top50_overlap_with_equal_weight':len(set(names[s['rank']<=50])&set(names[base_s['rank']<=50])),'Top20_overlap_with_equal_weight':len(set(names[s['rank']<=20])&set(names[base_s['rank']<=20]))})
save(O/'audit/main_TopK_overlap_A1_N_NF.csv',pd.DataFrame(overlaps));save(O/'audit/main_joint_high_rank_region.csv',pd.DataFrame(joint));save(O/'audit/rank_change_summary.csv',pd.DataFrame(rankchanges));save(O/'audit/scenario_head_coverage.csv',pd.DataFrame(head));save(O/'audit/zero_policy_sensitivity.csv',pd.DataFrame(zero_effect));save(O/'audit/weight_sensitivity.csv',pd.DataFrame(weightchanges))
save(O/'audit/per_gene_rank_changes.csv',out[['gene_id_v5','rag_a1_rank','rag_a1_rank_common','inm_rank_original_lexical','inm_network_rank','reference_NF_original_rank','reference_NF_common_rank','fusion_rank']])

# Evidence explanation AFTERscoresfrozen. Only20row-neighborhoodlookups, no networkrerun.
top=out.sort_values('fusion_rank').head(20);wanted=set(top.gene_id_v5);docs={}
docfile=R/'rag_gene_ranking_v2/evidence_text/gene_evidence_documents_all44303.jsonl'
with docfile.open(encoding='utf-8') as h:
 for line in h:
  m=re.match(r'\{"gene_id_v5":\s*"([^"]+)"',line)
  if m and m.group(1) in wanted:docs[m.group(1)]=json.loads(line)
  if len(docs)==20:break
assert len(docs)==20
v1=K/'candidate_ranking_20261125_v1';nodes=(v1/'cache/node_order.txt').read_text(encoding='utf-8').splitlines();ix={g:i for i,g in enumerate(nodes)}
seed=(K/'inputs/62kernel.txt').read_text(encoding='utf-8').splitlines();seedset=set(seed);assert not set(out.gene_id_original)&seedset
adj=sparse.load_npz(v1/'cache/full_binary_undirected_no_selfloops.npz')
saved_nodes=pd.read_csv(v1/'results/kernel_scores_all_network_nodes.csv',usecols=['gene_id_original','degree_no_selfloops']);degree=dict(zip(saved_nodes.gene_id_original,saved_nodes.degree_no_selfloops))
ex=[];full=[]
for row in top.to_dict('records'):
 g=row['gene_id_v5'];v4=row['gene_id_original'];i=ix[v4];neighbors=set(nodes[j] for j in adj.indices[adj.indptr[i]:adj.indptr[i+1]]);ss=sorted(neighbors&seedset)
 contributions=[{'seed_v4':s,'candidate_degree':int(degree[v4]),'seed_degree':int(degree[s]),'binary_edge':True,'N_component':float(1/(62*np.sqrt(degree[v4]*degree[s])))} for s in ss]
 assert abs(sum(x['N_component'] for x in contributions)-row['inm_network_score'])<1e-12
 doc=docs[g];go=[x for x in doc['GO_evidence'] if set(re.findall('[a-z]+',x['name'].lower()))&set(d.loc[d.gene_id_v5.eq(g),'GO_matched_query_terms'].iloc[0].split(';'))]
 doms=[x for x in doc['domain_evidence'] if set(re.findall('[a-z]+',x['annotation_name'].lower()))&set(d.loc[d.gene_id_v5.eq(g),'domain_matched_query_terms'].iloc[0].split(';'))]
 expr=' / '.join(f"{x['tissue_timepoint']}={x['FPKM']:g} FPKM" if x['FPKM'] is not None else f"{x['tissue_timepoint']}=NA" for x in doc['all5timepoints_with_missing'])
 record={**row,'GO_support':' | '.join(x['end_id']+' '+x['name'] for x in go[:5]),'domain_support':' | '.join(x['end_id']+' '+x['annotation_name'] for x in doms[:4]),'grain_FPKM':expr,'connected_known_seed_count':len(ss),'connected_known_seed_IDs':'|'.join(ss),'N_evidence_source':'Existing fullINMbinaryCSRedge; degree-normalizedneighbor relation, notfunctionalvalidation','RAG_evidence_sources':json.dumps(doc['source_paths'],ensure_ascii=False),'limits':'Observationalannotation/expression; upstreamv4expressionoriginunconfirmed; existingseed/annotationknowledge mayoverlap; noindependentvalidation'}
 ex.append(record);full.append({'fusion':row,'RAG_evidence_document':doc,'N_seed_neighbor_evidence':contributions})
save(O/'examples/Top20_source_backed_evidence.csv',pd.DataFrame(ex));put(O/'examples/Top20_full_evidence.jsonl','\n'.join(json.dumps(clean(x),ensure_ascii=False) for x in full)+'\n')
md=['# 主方案Top20真实证据追踪','','仅展示既有注释/表达/网络邻接支持，不认定为实验功能验证。FPKM缺失保持NA；网络零分没有伪造种子连接。','','|v5 / v4|共同集合A1 / N名次|N种子邻居数|GO检索支持（节选）|结构域支持（节选）|','|---|---|---:|---|---|']
for x in ex:md.append('|'+ '|'.join([x['gene_id_v5']+' / '+x['gene_id_original'],f"{x['rag_a1_rank_common']:g} / {x['inm_network_rank']:g}",str(x['connected_known_seed_count']),x['GO_support'][:170].replace('|',';') or '无直接查询词匹配',x['domain_support'][:140].replace('|',';') or '无直接查询词匹配'])+'|')
md+=['','逐基因FPKM五时点、完整种子邻居/度数/来源、两路RRF贡献及限制见同目录CSV/JSONL。']
put(O/'examples/Top20_evidence_display.md','\n'.join(md))
source_overlap={'RAG_A1':['Existinggene-cardembedding (GO,ortholog,sparseexpression,PMIDtitles)','GOallontologiesinclBPnames','InterPro/Pfamdescriptions','SekongrainFPKM5tissues/timepoints'], 'INM_N':['BinaryunionofChIA-PET,transcriptomecoexpression,translatomecotranslation,PPI'],'NF_excluded_from_fusion':True,'direct_GO_domain_reuse_in_N_formula':False,'biological_expression_overlap_possible':True,'same_sample_or_source_independence':'unconfirmed; no claim of statistical independence','known_knowledge_bias':'A1annotation/cardmaycontainknownkernelgeneconclusions; Nfinalseed62alreadyused; finaltableexcludes62andcannotserve45/17Recall','neural_embedding_index_or_network_rebuilt':False}
js(O/'audit/source_overlap_assessment.json',source_overlap)
state={'state':'COMPLETE_FIXED_WEIGHT_RRF_DIAGNOSTICS_ONLY','effective_candidates':len(out),'RAG_only':44303-len(out),'INM_unresolved':len(unresolved),'N_positive_candidates':int((~zero).sum()),'N_zero_candidates':int(zero.sum()),'N_zero_tie_rank_common':16049.5,'main_formula':'.5/(60+rA_common)+.5/(60+rN_common)','TopK_intersections':overlaps,'joint_high_region':joint,'main_head_coverage':[x for x in head if x['scenario']==mainkey],'weight_sensitivity':[x for x in weightchanges if x['scenario'].endswith('__zero_tied')],'zero_policy_main_sensitivity':[x for x in zero_effect if x['weights']=='A50_N50'],'all20network_trace_checks_match_saved_N':True,'INM_N_only_not_NF_used':True,'strict_prediction_validation_ready':'Implementationassetsareavailable,butNOTyetvalidated: mustrebuildperfold45/17scoresandcontrolheldoutfunctionalannotation/paperleakage. ThisfinalnonseedtablecannotestimateRecall.','no_Recall_accuracy_or_independence_claim':True}
js(O/'results/fusion_metadata.json',state)
assert all(sha(Path(p))==h for p,h in hashes.items())
report='# RAG A1 + INM N weightedRRF v1\n\n'+json.dumps(clean(state),ensure_ascii=False,indent=2)+'\n\nProtocol fixed before fusion: config/predeclared_protocol.json. BothRRFinputranksarecommon25229scoremidranks. All18360zerosshare16049.5; historicallexicalNrankisretainedONLYasmetadata. All exactpositive ties alsoaveraged. RRFoutputtiesusev5IDonlyfordisplay. SensitivityzeronocontributiondoesNOTrenormalizeweights.\n\nTopKcomparisonreferencesareallCOMMONuniverse, not44303RAGfullor30904Nfull. Originalrankssavedseparately. NFusedforauditonly. RAG-only19074retainownrawdatawithoutfabricatedNscore; unresolved5675keptwithoutmapping. Widefilecontainsall10prespecifiedweight/zeropolicyscoresanddisplayranks. No score tuning orknown62validation.\n\nEvidencecoveragebiasmustbeassessedfromscenario_head_coverage.csv; sourceindependenceunconfirmed. NavoidsdirectNFGO/InterProdoubleinputbutbiology/expression/curationoverlapremains. Top20CSV/JSONLcontainactualGO/domainnames,timepointFPKM,andcandidate-seedbinaryedgeswithdegreefactorsverifiedagainstsavedNfor20rowsONLY. No fullnetwork prediction rerun. The inputfullgenescardknowledgecancontainknownpositivefunctionalconclusions. Thisfinalcandidateuniverseexcludesall62seeds; NORecallclaim. Strictfuturevalidationneedsperfoldseed-onlyconstructionandindependent/temporallymaskedfunctional/literatureevidence.\n\nAlloldinputsverifiedhashunchanged; no embeddings,server,website,Neo4j,floweringorjxcgjchanges.\n'
put(O/'README.md',report);js(O/'audit/output_hashes.json',{str(p.relative_to(O)):sha(p) for p in O.rglob('*') if p.is_file() and p.name!='output_hashes.json' and 'logs' not in p.parts})
print(json.dumps(clean(state),ensure_ascii=False,indent=2),flush=True);print('COMPLETE',O,flush=True)
