from pathlib import Path
from collections import Counter,defaultdict
import os,sys,json,hashlib,re
os.environ['OMP_NUM_THREADS']='4';os.environ['OPENBLAS_NUM_THREADS']='4'
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
import numpy as np,pandas as pd,scipy
from scipy import sparse
from scipy.stats import rankdata
P=Path(r'D:\cyq\maizeGene');R=P/'experiments/rag_gene_ranking_v1';B=R/'corrected_identity_v1';E=R/'evidence_enrichment_v2';O=R/'rag_gene_ranking_v2'
for d in ['code','config','pilot20','evidence_text','indexes','results','audit','logs']:(O/d).mkdir(parents=True,exist_ok=True)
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
put(O/'code/rag_gene_ranking_v2.py',Path(__file__).read_bytes())
QUERY='maize kernel development and seed development'
EXPANDED='maize kernel seed development developmental developing embryo embryonic endosperm pericarp aleurone grain maturation dormancy'
protocol={'fixed_query':QUERY,'fixed_evidence_query_expansion':EXPANDED,'A0':'Existing compatibleEmbeddingGemma gene-card cosine only, no explicit literaturebonus; reuse cached originalscores','A1':'Hybrid semantic+independent lexicalBM25 evidence indexes+observed-expression numeric retrieval evidence. No newGemma genevectors; NOT falsely claimed as newneuralembedding','BM25':{'k1':1.2,'b':.75,'query_tf':'binary unique queryterms','tokenizer':'ASCII letters lowercased; fixed English function-word stoplist; numericFPKMnot interpreted by BM25'},'text_fields':['GOIDs/names','InterPro/PfamIDs andverbatimdescriptions','Observedgrain-tissue/timepoint/FPKM text'],'not_indexed':['sourcepaths/IDs','missingplaceholders','limitations','PMIDtitles','automaticliteraturementions'],'normalization':'Field scores -> averageascendingrank/(observedN+1); missingfieldneutral0.5; actualrawFPKMnever imputed. Cardcosine rankusesall44303','expression':'0.5*percentileBM25(observedgraintext)+0.5*mean5tissueFPKMpercentiles; eachobservedFPKMrankedwithinitsown tissue,missingnumericSCOREneutral0.5,missingFPKMstaysNA. Abundance,not tissue-specificity or causality','weights_fixed_before_pilot':{'card':.5,'GO':.2,'domain':.2,'expression':.1,'explicit_literature_bonus':0},'expression_limitations':'All104849originv4metadataabsent; nativev5IDschecked,upstreamoriginnotindependentlyconfirmed; preservewarningineachrecord','pilot':'Reuse prior20auditIDs,no known62selection. CheckgeneID,textsource,timepoint,value,NA,andtokenmatch; onlyafterpassbuildfullinvertedindexes','sorting':'scoredescendingthenoriginalv5IDascending,fixedK','interpretation':'Known-knowledge retrieval exploration; not independentunknown-functionprediction. ExistingcardvectorsstillimplicitlycontainPMIDtitletext; explicitliteraturebonusremoved,but cannot stripthoseexistingfeatureswithoutreembedding','no_adaptive_tuning':'Freezeprotocolbeforepilot/fullranking; known62readonlyAFTERranking fordescriptivecoverage,neverweightselection','no_INM_fusion':True}
js(O/'config/predeclared_protocol.json',protocol)
paths=[B/'results/rag_gene_ranking_all44303.csv',E/'evidence/gene_domain_entries_deduplicated.csv',E/'evidence/grain_expression_FPKM_wide_all44303.csv',E/'evidence/grain_expression_observed_FPKM_long.csv',E/'id_alignment/unified_v5_identity_table_no_fusion.csv',P/'data/maizegdb/core/nodes_go.csv',P/'data/maizegdb/relationships/edges_gene_go.csv']
hashes={str(p):sha(p) for p in paths};js(O/'audit/input_hashes.json',hashes)
base=pd.read_csv(paths[0],keep_default_na=False,float_precision='round_trip');ids=base.gene_id_v5.tolist();canon=set(ids);assert len(canon)==44303
go_nodes=pd.read_csv(paths[5],keep_default_na=False);go_edge=pd.read_csv(paths[6],keep_default_na=False);assert go_nodes.id.is_unique
go=go_edge.merge(go_nodes,left_on='end_id',right_on='id',how='left',validate='many_to_one',suffixes=('_edge','_node'),indicator=True);assert go['_merge'].eq('both').all() and go.start_id.isin(canon).all()
go=go.drop_duplicates(['start_id','end_id']).sort_values(['start_id','end_id'])
dom=pd.read_csv(paths[1],keep_default_na=False).sort_values(['gene_id_v5','end_id']);assert dom.gene_id_v5.isin(canon).all()
assert dom.transcript_id.str.replace(r'_T\d+$','',regex=True).eq(dom.gene_id_v5).all()
gx=pd.read_csv(paths[2],keep_default_na=False).set_index('gene_id_v5').reindex(ids)
cols=['embryo_20DAP_FPKM','embryo_38DAP_FPKM','endosperm_12DAP_FPKM','endosperm_crown_27DAP_FPKM','pericarp_aleurone_27DAP_FPKM']
names=['Embryo 20 DAP','Embryo 38 DAP','Endosperm 12 DAP','Endosperm Crown 27 DAP','Pericarp/Aleurone 27 DAP']
vals=gx[cols].apply(pd.to_numeric,errors='coerce');observed=vals.notna();assert observed.sum(axis=1).eq(gx.observed_grain_tissues.astype(int)).all()
glong=pd.read_csv(paths[3],keep_default_na=False);assert glong.unit.eq('FPKM').all() and glong.gene_id_v5.isin(canon).all()
gg=defaultdict(list);dg=defaultdict(list);eg=defaultdict(list)
for g,x in go.groupby('start_id',sort=False):gg[g]=x[['end_id','name','evidence_id','source_id_edge','dataset_release_id_edge']].to_dict('records')
for g,x in dom.groupby('gene_id_v5',sort=False):dg[g]=x[['end_id','annotation_name','signature_id','transcript_id','evidence_id','source_id_edge','dataset_release_id_edge']].to_dict('records')
for g,x in glong.groupby('gene_id_v5',sort=False):eg[g]=x[['end_id','tissue','timepoint_DAP','FPKM','unit','evidence_id','upstream_origin_status','source_id','dataset_release_id']].to_dict('records')
stop={'and','or','the','of','in','to','for','a','an','with','by'}
def tokens(s):return [x for x in re.findall(r'[a-z]+',s.lower()) if x not in stop]
qt=set(tokens(EXPANDED))
def document(g):
 gos=gg.get(g,[]);ds=dg.get(g,[]);es=eg.get(g,[]);values=vals.loc[g]
 full=[{'tissue_timepoint':name,'FPKM':None if pd.isna(values[col]) else float(values[col]),'unit':'FPKM','missing':bool(pd.isna(values[col]))} for col,name in zip(cols,names)]
 return {'gene_id_v5':g,'GO_search_text':' ; '.join(x['name'] for x in gos),'domain_search_text':' ; '.join(x['annotation_name'] for x in ds),'expression_search_text':' ; '.join(f"{name} {float(values[col]):g} FPKM" for col,name in zip(cols,names) if pd.notna(values[col])),'GO_evidence':gos,'domain_evidence':ds,'grain_expression_evidence':es,'all5timepoints_with_missing':full,'limits':['No upstreamoriginalv4metadataforgrainrecords; nativev5keysverified','Expressionabundanceisnotproof ofkerneldevelopmentfunction'],'source_paths':{'GO':str(paths[6]),'domain':str(paths[1]),'expression':str(paths[3])}}
def bm25(texts,folder=None):
 counters=[Counter(tokens(t)) for t in texts];vocab=sorted({t for c in counters for t in c});vi={t:i for i,t in enumerate(vocab)};rows=[];cc=[];vv=[]
 for i,c in enumerate(counters):
  for t,n in c.items():rows.append(i);cc.append(vi[t]);vv.append(n)
 X=sparse.csr_matrix((np.array(vv,float),(rows,cc)),shape=(len(texts),len(vocab)));length=np.array([sum(c.values()) for c in counters],float)
 df=(X>0).sum(axis=0).A1;score=np.zeros(len(texts));avg=length.mean();avg=avg if avg>0 else 1.
 for t in sorted(qt&set(vocab)):
  j=vi[t];tf=X[:,j].toarray().ravel();idf=np.log(1+(len(texts)-df[j]+.5)/(df[j]+.5));score+=idf*tf*2.2/(tf+1.2*(.25+.75*length/avg))
 if folder:
  sparse.save_npz(folder.with_suffix('.npz'),X);js(folder.with_suffix('.vocabulary.json'),{'vocabulary':vocab,'document_count':len(texts),'query':EXPANDED,'BM25_k1':1.2,'BM25_b':.75});np.save(folder.with_suffix('.lengths.npy'),length,allow_pickle=False)
 return score,[sorted(qt&set(c)) for c in counters]
def pct(values,mask):
 out=np.full(len(values),.5);out[mask]=rankdata(np.asarray(values)[mask],method='average')/(int(mask.sum())+1);return out

# Pilot gate precedes construction of full44303geneevidenceindexes.
pilotids=pd.read_csv(B/'examples/audit20_gene_card_and_paper_evidence.csv',usecols=['gene_id_v5']).gene_id_v5.tolist();pilotdocs=[document(g) for g in pilotids]
pilot=[]
for d in pilotdocs:
 g=d['gene_id_v5'];correct=g in canon and all(x['transcript_id'].split('_T')[0]==g for x in d['domain_evidence'])
 for c,e in zip(cols,d['all5timepoints_with_missing']):correct=correct and (e['missing']==pd.isna(vals.loc[g,c])) and (e['missing'] or e['FPKM']==float(vals.loc[g,c]))
 pilot.append({'gene_id_v5':g,'canonical_and_source_value_checks':bool(correct),'GO_records':len(d['GO_evidence']),'domain_records':len(d['domain_evidence']),'grain_observations':len(d['grain_expression_evidence']),'missingFPKMnotzero':True})
for field in ['GO','domain','expression']:
 s,_=bm25([d[field+'_search_text'] for d in pilotdocs]);assert np.isfinite(s).all()
 for i,r in enumerate(pilot):r[field+'_pilot_BM25']=float(s[i])
assert len(set(pilotids))==20 and all(r['canonical_and_source_value_checks'] for r in pilot)
js(O/'pilot20/identity_value_gate.json',{'passed':True,'n':20,'originalFPKMpreserved':True,'missingnotindexed_as_positiveevidence':True,'no_known62used':True})
save(O/'pilot20/pilot20_checks.csv',pd.DataFrame(pilot));put(O/'pilot20/pilot20_evidence_text.jsonl','\n'.join(json.dumps(clean(d),ensure_ascii=False) for d in pilotdocs)+'\n')
print('Pilot20 passed; now building independentBM25evidenceindexes, noGemmareembedding',flush=True)
docs=[document(g) for g in ids]
put(O/'evidence_text/gene_evidence_documents_all44303.jsonl','\n'.join(json.dumps(clean(d),ensure_ascii=False,separators=(',',':')) for d in docs)+'\n')
scores={};terms={};masks={}
for field in ['GO','domain','expression']:
 texts=[d[field+'_search_text'] for d in docs];scores[field],terms[field]=bm25(texts,O/'indexes'/field);masks[field]=np.array([bool(t) for t in texts]);print('Indexed',field,int(masks[field].sum()),'genes; querypositive',int((scores[field]>0).sum()),flush=True)
pcard=rankdata(base.gene_card_similarity.to_numpy(float),method='average')/(len(base)+1)
pgo=pct(scores['GO'],masks['GO']);pdom=pct(scores['domain'],masks['domain']);pexprtext=pct(scores['expression'],masks['expression'])
numeric=np.full((len(base),5),.5)
for j,c in enumerate(cols):
 mask=vals[c].notna().to_numpy();numeric[mask,j]=rankdata(vals.loc[mask,c].to_numpy(float),method='average')/(int(mask.sum())+1)
pexprvalue=numeric.mean(axis=1);pexpr=.5*pexprtext+.5*pexprvalue
out=base[['gene_id_v5','gene_card_similarity','gene_card_rank','evidence_count','evidence_sources','missing_evidence_flags']].copy();out=out.rename(columns={'gene_card_similarity':'A0_score','gene_card_rank':'A0_rank','evidence_count':'automatic_paper_mentions_display_only'})
out['card_percentile']=pcard
for field in scores:out[field+'_BM25']=scores[field];out[field+'_matched_query_terms']=[';'.join(t) for t in terms[field]];out[field+'_available']=masks[field]
out['GO_percentile']=pgo;out['domain_percentile']=pdom;out['expression_text_percentile']=pexprtext;out['expression_value_percentile']=pexprvalue;out['expression_component']=pexpr
out['observed_grain_tissues']=observed.sum(axis=1).to_numpy();out['missing_grain_tissues']=5-out.observed_grain_tissues
out['card_contribution']=.5*pcard;out['GO_contribution']=.2*pgo;out['domain_contribution']=.2*pdom;out['expression_contribution']=.1*pexpr
out['A1_score']=out[['card_contribution','GO_contribution','domain_contribution','expression_contribution']].sum(axis=1)
order=np.lexsort((out.gene_id_v5.to_numpy(),-out.A1_score.to_numpy()));rank=np.empty(len(out),int);rank[order]=np.arange(1,len(out)+1);out['A1_rank']=rank
out['literature_bonus']=0.;out['expression_origin_limitation']='upstreamv4metadataabsent; nativev5keyconfirmed; observationalabundanceonly';out['ranking_interpretation']='known_knowledge_hybrid_retrieval_not_unknown_function_prediction'
assert out.gene_id_v5.is_unique and len(out)==44303 and np.isfinite(out[['A0_score','A1_score']]).all().all()
save(O/'results/A0_A1_all44303.csv',out.sort_values('A1_rank'))
for method in ['A0','A1']:
 for k in [20,50,100,500,1000]:save(O/'results'/f'{method}_Top{k}.csv',out.sort_values(method+'_rank').head(k))

# Availabilitybias andheadcomposition audit, no adaptiveparameterchanges.
heads=[]
for method in ['A0','A1']:
 for k in [20,50,100,500]:
  x=out[out[method+'_rank']<=k];heads.append({'method':method,'K':k,'paper_mention_genes':int(x.automatic_paper_mentions_display_only.gt(0).sum()),'GO_available':int(x.GO_available.sum()),'domain_available':int(x.domain_available.sum()),'grain_expression_available':int(x.expression_available.sum()),'all5grain_tissues':int(x.observed_grain_tissues.eq(5).sum()),'GO_query_matches':int(x.GO_BM25.gt(0).sum()),'domain_query_matches':int(x.domain_BM25.gt(0).sum()),'expression_query_matches':int(x.expression_BM25.gt(0).sum())})
save(O/'audit/head_composition.csv',pd.DataFrame(heads))
groups=[]
for field in ['GO','domain','expression']:
 for available in [False,True]:
  x=out[out[field+'_available']==available];groups.append({'field':field,'available':available,'genes':len(x),'A0_median_rank':x.A0_rank.median(),'A1_median_rank':x.A1_rank.median(),'median_rank_gain':(x.A0_rank-x.A1_rank).median(),'A1_Top50':int(x.A1_rank.le(50).sum()),'A1_Top500':int(x.A1_rank.le(500).sum())})
save(O/'audit/missing_evidence_rank_strata.csv',pd.DataFrame(groups))
overlaps={str(k):len(set(out.loc[out.A0_rank<=k,'gene_id_v5'])&set(out.loc[out.A1_rank<=k,'gene_id_v5'])) for k in [20,50,100,500]}
common=pd.read_csv(paths[4],keep_default_na=False);common=common[common.INM_strict_mapped_present];assert len(common)==25229 and common.gene_id_v5.isin(set(out.gene_id_v5)).all()
save(O/'results/RAG_A0_A1_INM_common25229_identity_only.csv',common[['gene_id_v5','gene_id_original','mapping_status','mapping_source']].merge(out[['gene_id_v5','A0_score','A0_rank','A1_score','A1_rank']],on='gene_id_v5',validate='one_to_one'))
examples=out[out.gene_id_v5.isin(pilotids)];save(O/'pilot20/pilot20_full_index_contributions.csv',examples)
topdocs={g:docs[ids.index(g)] for g in out.nsmallest(20,'A1_rank').gene_id_v5}
put(O/'audit/A1_Top20_evidence_explanations.jsonl','\n'.join(json.dumps(clean({'scores':out[out.gene_id_v5.eq(g)].iloc[0].to_dict(),'evidence':d}),ensure_ascii=False) for g,d in topdocs.items())+'\n')

# Descriptive known62coverage occurs AFTERranking and is not used forselection.
seedfile=P/'experiments/multi_trait_prediction_v1/kernel_development_INM_v1/kernel_evidence_reranking_v2/recovered_run_20261125_v3/audit/seed_feature_links.csv'
seed=pd.read_csv(seedfile,keep_default_na=False).merge(out[['gene_id_v5','A0_rank','A1_rank']],left_on='gene_id_b73v5',right_on='gene_id_v5',how='left',validate='many_to_one');save(O/'audit/posthoc_known62_knowledge_coverage.csv',seed)
known={m:{str(k):int(pd.to_numeric(seed[m+'_rank'],errors='coerce').le(k).sum()) for k in [20,50,100,500]} for m in ['A0','A1']}
status={'state':'COMPLETE_FIXED_HYBRID_RETRIEVAL_NO_INM_FUSION','gene_count':len(out),'explicit_literature_bonus_removed':True,'full_newGemma_embeddings_generated':0,'independent_BM25_indexes_built':['GO','domain','expression'],'pilot20_passed':True,'evidence_coverage':{f:int(masks[f].sum()) for f in masks},'query_positive_evidence':{f:int((scores[f]>0).sum()) for f in scores},'InterPro_ID_genes':26805,'Pfam_only_genes':707,'grain_FPKM_observations':int(observed.sum().sum()),'grain_missing_cells':int((~observed).sum().sum()),'upstream_expression_origin_unconfirmed':True,'Top20_Top50_A0_A1_overlap':overlaps,'head_composition':heads,'common_INM_strict_IDs_retained':len(common),'posthoc_known62_NOT_prediction_Recall':known,'literature_text_still_implicit_in_oldcard_vectors':True,'no_fusion_score_or_ranking':True,'missing_score_policy':'neutral0.5, notFPKM0; groupbiasaudit required, availabilitynotprovenirrelevant','fusion_readiness':'TechnicalID/data readiness for exploratory experiment; independentpredictionvalidity andexpressionorigin remainunconfirmed; A1notdeclaredsuperior basedknown62'}
js(O/'results/retrieval_audit_summary.json',status)
assert all(sha(Path(p))==v for p,v in hashes.items())
report='# RAG gene ranking v2\n\n'+json.dumps(clean(status),ensure_ascii=False,indent=2)+'\n\nThis is actual retrieval integration, notCSV-only enrichment. ExistingA0scores reused. Source-richGO/domain/observedgraintexts are stored perv5gene and independently indexed byBM25. Sources/IDs/missingmarkers/limitations/PMIDs areNOT indexed; numericFPKM enters an additional within-tissuepercentile component. Gene-card neuralvectors are unchanged. Newindexcounts are sparselexicalpostings, NOT newEmbeddingGemmaembeddings. Pilot20passedbeforefullindexes.\n\nA1=.5Pcard+.2PGO+.2Pdomain+.1(.5Pexpressiontext+.5Pexpressionvalues). Percentilesareaverageascendingranks,missingfieldscore.5. ActualFPKMNAisnever0. Neutralmissingisaconvention,notproof ofnoavailabilitybias; inspectaudit/missing_evidence_rank_strata.csv. Expressionabundanceisnotkernel-specificityorfunction. Originalv4provenanceabsentfor104849records. NoLiteraturebonus, butoldcardvectorsretainembeddedPMIDtitletext. No claim thoseimplicitfeatureswereerased. Unreviewedpapermentionsdisplayonly. Allscores/ranks areknown-knowledgeretrieval, notindependentunknown-functionperformance. Fixedqueryexpansionandweightsfrozenbeforepilot; no62-basedtuning. CurrentA0baseline remainsvalidcomparison; A1isnotdeclaredoptimal.\n\nAll44303genesand25229strictINMcommonIDsretained. NoINMscoreusedintheRAGformula. CommonidentitytablecontainsRAGscoresonly,notfusion. Originalvectors/indexes/backend/oldrankingshashunchanged. NoLLMqueries,models,server,Neo4j,websiteorjxcgjoperations.\n'
put(O/'README.md',report);js(O/'audit/output_hashes.json',{str(p.relative_to(O)):sha(p) for p in O.rglob('*') if p.is_file() and p.name!='output_hashes.json'})
print(json.dumps(clean(status),ensure_ascii=False,indent=2),flush=True);print('MISSING_STRATA',json.dumps(clean(groups),ensure_ascii=False),flush=True);print('COMPLETE',O,flush=True)
