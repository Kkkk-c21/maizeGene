from common import *
import os,time
os.environ['OMP_NUM_THREADS']='4';os.environ['OPENBLAS_NUM_THREADS']='4'
from scipy import sparse
from scipy.sparse.csgraph import shortest_path
from scipy.stats import rankdata
from sklearn.model_selection import StratifiedShuffleSplit,StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score,roc_auc_score
T=M/'tassel_branch_number_INM_v1';ML=T/'ml_comparison_v1'
for d in ['code','config','audit','results','validation','logs']:(ML/d).mkdir(exist_ok=True)
put(T/'code/run_tbn_network_lr.py',Path(__file__).read_bytes())
protocol={'seed':20261126,'outer_splits':100,'split':'StratifiedShuffleSplit test_size=.2 over author120 labels','labels':'57author positives/63author controls; control experimental exclusion ofTBN unconfirmed, weaknegative only','network':'reuse author30966x57 exact distance matrix and existingINMbinaryCSR; no reconstruction','SD_formula':'sum over TRAINpositive seeds [I(distance==1)+.01 I(distance==2)]; d0,d>=3,Inf sentinel30966 contribute0; no per-gene normalization','features_LR':['sameTRAINpositiveSD score','log1p(no-selfloop undirected degree)'],'LR':'L2 lbfgs max_iter1000, C in [.1,1,10], 3foldtrain-onlyCV meanAP on inner labeledholdout; eachinnerfold recomputesSD using INNERtrainingpositive seeds only; StandardScalerfit only innertraininglabels','outer_candidate_universe':'30966 minus ALL96 traininglabels; all24 outerholdouts retained; othergenes unlabeled, not true negatives','final_universe':'full30966 table flags all120authorlabels; novel30846 exclude57positive and63already-trainedweakcontrols; label-onlyscores retained separately','ranking':'score desc thenv4ID; Recall primary expected hit under random tie-breaking boundary; report displayedhit separately; AP sklearn threshold-groupedAP forknownpositive retrieval vs unlabeledbackground (not truegenomePR)','baselines':['seededrandom permutation','rawdegree tie-aware'],'selection':'report LRpaired vsSD; SD remains originalmethod and fusionB regardless exploratoryLR','no_RAG_evidence_used':True,'no_test_tuning':True}
js(T/'config/predeclared_network_LR_protocol.json',protocol)
x=pd.read_csv(T/'inputs/sd-slimiolow-57tbnposgenes.txt',sep='\t');nodes=x.Gene.to_numpy();ix={g:i for i,g in enumerate(nodes)}
lab=pd.read_csv(T/'inputs/tbn-traingene-57pos+63neg.txt',sep='\t',names=['label','gene_id_v4']);assert len(lab)==120 and lab.gene_id_v4.is_unique and lab.label.value_counts().to_dict()=={0:63,1:57}
cache=K/'candidate_ranking_20261125_v1';oldnodes=(cache/'cache/node_order.txt').read_text(encoding='utf-8').splitlines();assert set(nodes)==set(oldnodes) and lab.gene_id_v4.isin(ix).all()
A=sparse.load_npz(cache/'cache/full_binary_undirected_no_selfloops.npz');oldix={g:i for i,g in enumerate(oldnodes)};degrees0=np.diff(A.indptr);degree=degrees0[[oldix[g] for g in nodes]]
D=x.iloc[:,1:].to_numpy(np.int32);cols=list(x.columns[1:]);colix={g:i for i,g in enumerate(cols)};positive=set(lab[lab.label.eq(1)].gene_id_v4);assert set(cols)==positive and D.shape==(30966,57) and (D>=0).all()
for g in cols:assert D[ix[g],colix[g]]==0
# Three unweighted BFS checks, reusing graph; no full distance cache construction.
checkcols=[0,28,56];s=shortest_path(A,directed=False,unweighted=True,indices=[oldix[cols[j]] for j in checkcols]);s=np.where(np.isfinite(s),s,30966).astype(np.int32)
assert np.array_equal(s[:,[oldix[g] for g in nodes]].T,D[:,checkcols])
B1=(D==1).astype(np.int16);B2=(D==2).astype(np.int16)
def score(seedgenes):
 c=[colix[g] for g in seedgenes];return B1[:,c].sum(axis=1)+.01*B2[:,c].sum(axis=1)
original=pd.read_csv(T/'inputs/tbnresult_57pos_weight_1_0.01.txt',sep='\t',names=['gene','score','authorlabel']).set_index('gene').reindex(nodes)
allscore=score(sorted(positive));diff=float(np.max(np.abs(allscore-original.score.to_numpy())));assert diff<1e-12
js(T/'audit/author_method_reproduction.json',{'nodes':30966,'edges_no_selfloops':int(A.nnz//2),'positive57_covered':57,'control63_covered':63,'matrix_shape':list(D.shape),'distance_min':int(D.min()),'distance_max':int(D.max()),'author_output_max_abs_error':diff,'three_complete_source_BFS_columns_match':True,'source_code':'sd.pl lines20-36; selectTBNsd.pl positive-rowselection thenREADMEtranspose','paper_control_definition':'not verified experimentalnegative; useweakcontrol designation','independent_newholdout_vs_original':'100stratifiedholdouts are our supplement, not claimed authorprotocol'})
csv(T/'audit/label_network_coverage.csv',lab.assign(network_covered=True,degree_no_selfloops=[degree[ix[g]] for g in lab.gene_id_v4]))
li=np.array([ix[g] for g in lab.gene_id_v4]);y=lab.label.to_numpy();cv=StratifiedShuffleSplit(n_splits=100,test_size=.2,random_state=20261126);splits=list(cv.split(li,y));records=[];pergene=[];splitout=[];labeledmetrics=[];tuning=[]
Ks=[20,50,100,500,1000]
def evaluate(v,cand,testpos,repeat,method):
 vals=v[cand];ids=nodes[cand];labpos=np.isin(cand,testpos);n=int(labpos.sum());assert n==len(testpos)
 idx=np.lexsort((ids,-vals));drank=np.empty(len(cand),int);drank[idx]=np.arange(1,len(cand)+1)
 rec={'repeat':repeat,'method':method,'test_positive':n,'candidate_count':len(cand),'AP_known_positive_retrieval':float(average_precision_score(labpos,vals))}
 for k in Ks:
  threshold=np.sort(vals)[-k];greater=int((vals>threshold).sum());tie=int((vals==threshold).sum());p=(k-greater)/tie
  hit=float(((vals>threshold)&labpos).sum()+p*((vals==threshold)&labpos).sum());rec['Recall@'+str(k)]=hit/n;rec['display_hits@'+str(k)]=int(((drank<=k)&labpos).sum())
 records.append(rec)
 for j in np.flatnonzero(labpos):pergene.append({'repeat':repeat,'method':method,'gene_id_v4':ids[j],'score':float(vals[j]),'rank_display':int(drank[j]),'rank_min':int((vals>vals[j]).sum()+1),'rank_max':int((vals>=vals[j]).sum())})
def pipeline(c):return make_pipeline(StandardScaler(),LogisticRegression(C=c,penalty='l2',solver='lbfgs',max_iter=1000,random_state=20261126))
def features(seedgenes):return np.column_stack([score(seedgenes),np.log1p(degree)])
def chooseC(trainidx,seed_offset):
 best=None;bestv=-np.inf;rr=[]
 inner=list(StratifiedKFold(n_splits=3,shuffle=True,random_state=seed_offset).split(trainidx,y[trainidx]))
 # Inner features depend only on eachinnerTRAIN seed list, not wholeoutertrainingpositives.
 for c in [.1,1.,10.]:
  ap=[]
  for tr,va in inner:
   inn=trainidx[tr];val=trainidx[va];seedgenes=lab.iloc[inn][lab.iloc[inn].label.eq(1)].gene_id_v4.tolist();X=features(seedgenes);m=pipeline(c);m.fit(X[li[inn]],y[inn]);pred=m.predict_proba(X[li[val]])[:,1];ap.append(average_precision_score(y[val],pred))
  v=float(np.mean(ap));rr.append({'C':c,'inner_AP':v})
  if v>bestv:best=c;bestv=v
 return best,rr
for r,(tr,te) in enumerate(splits,1):
 trainpos=lab.iloc[tr][lab.iloc[tr].label.eq(1)].gene_id_v4.tolist();testpos=li[te][y[te]==1];assert set(tr).isdisjoint(te)
 cand=np.setdiff1d(np.arange(len(nodes)),li[tr]);assert set(li[te])<=set(cand)
 splitout.append({'repeat':r,'train_label_indices':tr.tolist(),'test_label_indices':te.tolist(),'train_positive_ids':trainpos,'test_positive_ids':nodes[testpos].tolist(),'train_control_ids':lab.iloc[tr][lab.iloc[tr].label.eq(0)].gene_id_v4.tolist(),'test_control_ids':lab.iloc[te][lab.iloc[te].label.eq(0)].gene_id_v4.tolist()})
 s=score(trainpos);evaluate(s,cand,testpos,r,'SD_author')
 c,cvres=chooseC(tr,20261126+r);X=features(trainpos);m=pipeline(c);m.fit(X[li[tr]],y[tr]);p=m.predict_proba(X)[:,1];evaluate(p,cand,testpos,r,'LR_L2')
 rand=np.random.default_rng(20261126+r).random(len(nodes));evaluate(rand,cand,testpos,r,'random');evaluate(degree,cand,testpos,r,'degree')
 tuning.extend({'repeat':r,'chosen_C':c,**z} for z in cvres)
 for name,v in [('SD_author',s),('LR_L2',p)]:
  labeledmetrics.append({'repeat':r,'method':name,'train_positive':int(y[tr].sum()),'train_control':int((y[tr]==0).sum()),'test_positive':int(y[te].sum()),'test_control':int((y[te]==0).sum()),'test_labeled_ROC_AUC':float(roc_auc_score(y[te],v[li[te]])),'test_labeled_AP':float(average_precision_score(y[te],v[li[te]])),'training_labeled_ROC_AUC_descriptive':float(roc_auc_score(y[tr],v[li[tr]]))})
 if r%20==0:print('TBN outer repeats',r,'/100 complete',flush=True)
metrics=pd.DataFrame(records);csv(T/'validation/per_repeat_metrics.csv',metrics);csv(T/'validation/test_positive_ranks.csv',pd.DataFrame(pergene));js(T/'validation/splits_100.json',splitout);csv(ML/'validation/inner_training_C_selection.csv',pd.DataFrame(tuning));csv(ML/'validation/labeled_evaluation_only.csv',pd.DataFrame(labeledmetrics))
summary=[]
for meth,g in metrics.groupby('method'):
 row={'method':meth,'repeats':100,'Top50_unique_display_recovered':len({z['gene_id_v4'] for z in pergene if z['method']==meth and z['rank_display']<=50})}
 for name in ['Recall@20','Recall@50','Recall@100','Recall@500','Recall@1000','AP_known_positive_retrieval']:
  row[name+'_mean']=g[name].mean();row[name+'_std']=g[name].std(ddof=1)
 summary.append(row)
csv(T/'validation/summary_metrics.csv',pd.DataFrame(summary));paired=[]
for metric in ['Recall@20','Recall@50','Recall@100','Recall@500','Recall@1000','AP_known_positive_retrieval']:
 a=metrics[metrics.method.eq('LR_L2')].set_index('repeat')[metric];b=metrics[metrics.method.eq('SD_author')].set_index('repeat')[metric];v=a-b;paired.append({'metric':metric,'LR_minus_SD_mean':v.mean(),'difference_std':v.std(ddof=1),'positive_difference_repeats':int((v>1e-12).sum()),'negative_difference_repeats':int((v< -1e-12).sum())})
csv(ML/'validation/LR_paired_vs_SD.csv',pd.DataFrame(paired))
# Final model only after evaluation finished. Labels are authorcontrols, not inventedgenome negatives.
C,finalcv=chooseC(np.arange(120),20261226);X=features(sorted(positive));m=pipeline(C);m.fit(X[li],y);pred=m.predict_proba(X)[:,1]
legacy=pd.read_csv(R/'corrected_identity_v1/audit/legacy_identity_lookup_used.csv',keep_default_na=False);accepted=legacy[legacy.input_term.str.fullmatch(r'Zm00001d\d{6}')];assert accepted.input_term.is_unique and accepted.gene_id_v5.is_unique
mp=dict(zip(accepted.input_term,accepted.gene_id_v5));full=pd.DataFrame({'gene_id_v4':nodes,'gene_id_v5_strict':[mp.get(g,'') for g in nodes],'original_network_score':allscore,'lr_score':pred,'degree_no_selfloops':degree,'is_known_positive':[g in positive for g in nodes],'is_author_control':[g in set(lab[lab.label.eq(0)].gene_id_v4) for g in nodes]})
full['mapping_status']=np.where(full.gene_id_v5_strict.ne(''),'strict_reciprocal_one_to_one','unresolved_no_forced_mapping');full['mapping_source']='MaizeMine raw globalreciprocal1to1 and MaizeGDBcross-source consistency, existing audited lookup';full['mapping_source_path']=str(K/'final_MaizeMine_mapping_20261125_v1/inputs/genes_to_alias_ids.csv');full['evidence_flags']='network_association_not_function_probability;LR_weakcontrols_not_true_negatives';full['is_candidate']=~(full.is_known_positive|full.is_author_control)
for col,name in [('original_network_score','original_network_rank'),('lr_score','lr_rank')]:
 order=np.lexsort((nodes,-full[col].to_numpy()));r=np.empty(len(nodes),int);r[order]=np.arange(1,len(nodes)+1);full[name+'_all_nodes']=r;full[name+'_tie_aware_all_nodes']=rankdata(-full[col]);full[name]=np.nan
 cand=full[full.is_candidate].sort_values([col,'gene_id_v4'],ascending=[False,True]);full.loc[cand.index,name]=np.arange(1,len(cand)+1)
csv(T/'results/TBN_all30966_network_and_LR.csv',full);cand=full[full.is_candidate].sort_values('original_network_rank');csv(T/'results/TBN_candidates_all_v4.csv',cand);mapped=cand[cand.gene_id_v5_strict.ne('')];csv(T/'results/TBN_candidates_strict_v5.csv',mapped);csv(T/'results/TBN_candidates_unresolved_mapping.csv',cand[cand.gene_id_v5_strict.eq('')]);csv(T/'results/TBN_author_labels_scored_not_novel_candidates.csv',full[~full.is_candidate])
for k in [20,50,100,500,1000]:csv(T/f'results/TBN_SD_Top{k}.csv',cand.head(k));csv(ML/f'results/TBN_LR_Top{k}.csv',full[full.is_candidate].sort_values('lr_rank').head(k))
js(ML/'config/final_LR_parameters.json',{'C':C,'inner_training_CV':finalcv,'features':protocol['features_LR'],'coefficients_standardized':m[-1].coef_.tolist(),'intercept':m[-1].intercept_.tolist(),'scaler_mean':m[0].mean_.tolist(),'scaler_scale':m[0].scale_.tolist(),'probability_definition':'P(authorpositive vs authorweakcontrol | two networkfeatures); NOT genomic functionprobability','final_labels':120})
state={'state':'COMPLETE_AUTHOR_SD_REPRODUCTION_PLUS_EXPLORATORY_LR','network_nodes':len(nodes),'positive':57,'weak_controls':63,'outer_repeats':100,'train_labels_each':96,'test_labels_each':24,'test_positive_counts':sorted(set(int(y[te].sum()) for _,te in splits)),'novel_candidates':len(cand),'strict_v5_candidates':len(mapped),'unresolved':len(cand)-len(mapped),'original_SD_author_match_max_error':diff,'summary':summary,'paired_LR_minus_SD':paired,'selected_network_for_fusion':'original_author_SD, notLR and noGO/domain','strictness':'network label-isolated100holdouts complete; reused57knownpositives exploratorysupplement, controls weak; not independentexternalvalidation','control_biological_definition':'author0 labels; experimentallyexcludedTBNfunction notverified'}
js(T/'results/run_summary.json',state);js(T/'audit/input_hashes.json',{str(p):sha(p) for p in [T/'inputs/sd-slimiolow-57tbnposgenes.txt',T/'inputs/tbn-traingene-57pos+63neg.txt',T/'inputs/tbnresult_57pos_weight_1_0.01.txt',cache/'cache/full_binary_undirected_no_selfloops.npz',R/'corrected_identity_v1/audit/legacy_identity_lookup_used.csv']})
put(T/'task_status.md','# 任务三、四：完成\n\n'+json.dumps(clean(state),ensure_ascii=False,indent=2)+'\n\n原作者距离与最终分数均复现；100轮及嵌套训练内LR参数选择是新增评价。严格隔离留出标签，但无外部独立验证。最终候选排除全部120已用于建模的标签；全网络表另保留它们并标记。AP为已知阳性对未标注背景的检索AP，不能当作真实全基因组Precision。\n');put(ML/'task_status.md','# LR对照完成\n\n同100组外层划分，训练内3折选C且重构内层种子特征。未标注背景不作为训练阴性。指标及过拟合诊断见validation。保留原作者SD作为融合网络路线。\n')
print(json.dumps(clean(state),ensure_ascii=False,indent=2),flush=True)
