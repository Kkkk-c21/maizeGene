import os
os.environ['OMP_NUM_THREADS']='4';os.environ['OPENBLAS_NUM_THREADS']='4'
from pathlib import Path
import csv,json,pickle,ast,gzip,hashlib,collections,re,sys
import numpy as np
from scipy import sparse
from scipy.stats import rankdata,hypergeom
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'flowering_DTA_LOO_and_label_expansion_v1';G=M/'GO_functional_ranking_full_v1';H=M/'GO_A2_INM_fusion_validation_v1';F=M/'flowering_A2_INM_fusion_v1';K=M/'kernel_development_INM_v1';R=P/'experiments/rag_gene_ranking_v1'
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
def rd(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def load(p):return pickle.load(p.open('rb'))
def cw(p,rs):
 if p.exists():raise FileExistsError(p)
 rs=list(rs)
 with p.open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
def js(p,x):
 text=json.dumps(x,ensure_ascii=False,indent=2)
 if p.exists():
  if p.read_text(encoding='utf-8')!=text:raise FileExistsError('differentexistingcheckpoint '+str(p))
  return
 p.write_text(text,encoding='utf-8')
base=load(G/'cache/base.pkl');genes=base['genes'];gidx={g:i for i,g in enumerate(genes)};meta=load(G/'cache/BP_metadata.pkl');Pbp=sparse.load_npz(G/'cache/BP_propagated.npz');elig=np.flatnonzero(meta['eligible']);Pe=Pbp[:,elig].tocsr();freq=meta['freq'][elig];godeg=np.asarray(Pe.sum(axis=1)).ravel();IC=meta['IC'][elig]
# Reuse only existing pure enrichment and tied-ranking functions; do not import pipeline top-level execution.
source=ast.parse((G/'code/02_evaluate.py').read_text(encoding='utf-8-sig'));es={'np':np,'hypergeom':hypergeom,'gidx':gidx,'meta':meta,'Pe':Pe,'freq':freq,'elig':elig,'IC':IC,'degree':godeg,'genes':genes}
exec(compile(ast.Module(body=[x for x in source.body if isinstance(x,ast.FunctionDef) and x.name in {'bh','enrichment'}],type_ignores=[]),'audited_existing_GO_enrichment','exec'),es)
cs=ast.parse((G/'code/common.py').read_text(encoding='utf-8-sig'));rs={'np':np,'rankdata':rankdata};exec(compile(ast.Module(body=[x for x in cs.body if isinstance(x,ast.FunctionDef) and x.name in {'avg_rank','rr'}],type_ignores=[]),'existing_RRF_helpers','exec'),rs);avg=rs['avg_rank'];rr=rs['rr']
assert np.allclose(es['bh'](np.array([.01,.04,.03,.2])),[.04,.053333333333,.053333333333,.2])
proto=json.loads((O/'config/fixed_protocol.json').read_text(encoding='utf-8'));core=rd(O/'task_A/core_DTA5_frozen.csv');cby={x['gene_id_v5']:x for x in core};ref=[x['gene_id_v5'] for x in core];refcol={g:i for i,g in enumerate(ref)}
identity=rd(H/'audit/strict_common_identity.csv');mp={r['gene_id_original']:r['gene_id_v5'] for r in identity};assert len(mp)==25289
# Reuse established primary mapping; independently verify the already-approved official CCT9 fallback.
fwd=collections.defaultdict(set);rev=collections.defaultdict(set)
with (P/'data/maizegdb/supplementary/xref/B73v4_to_B73v5_official.tsv').open(encoding='utf-8-sig') as f:
 for line in f:
  row=line.rstrip('\r\n').split('\t')
  if len(row)!=2:continue
  for target in row[1].split(','):
   if target.strip().startswith('Zm00001eb'):fwd[row[0]].add(target.strip());rev[target.strip()].add(row[0])
addition=[]
for row in core:
 v4=row['original_gene_id'];v5=row['gene_id_v5']
 if v4 in mp:assert mp[v4]==v5
 else:
  assert row['strict_mapping_status']=='OFFICIAL_MAIZEGDB_RECIPROCAL_1TO1_ABSENT_RAW_MAIZEMINE';assert fwd[v4]=={v5} and rev[v5]=={v4};assert v5 not in mp.values();mp[v4]=v5;addition.append({'gene_id_v4':v4,'gene_id_v5':v5,'reason':'priorverifiedofficialreciprocal1to1; testmustremain','source':row['strict_mapping_source']})
assert len(mp)==len(set(mp.values()))==25290
nodes=(K/'candidate_ranking_20261125_v1/cache/node_order.txt').read_text(encoding='utf-8-sig').splitlines();ni={g:i for i,g in enumerate(nodes)};A=sparse.load_npz(K/'candidate_ranking_20261125_v1/cache/full_binary_undirected_no_selfloops.npz');assert A.shape==(30966,30966) and A.diagonal().sum()==0 and (A!=A.T).nnz==0 and set(np.unique(A.data))=={1}
ndeg=np.asarray(A.sum(axis=1)).ravel();inv=np.zeros(len(nodes));inv[ndeg>0]=1/np.sqrt(ndeg[ndeg>0]);v5list=sorted(mp.values());inverse={v:g for g,v in mp.items()};gfull=np.array([gidx[g] for g in v5list]);nfull=np.array([ni[inverse[g]] for g in v5list]);commonidx={g:i for i,g in enumerate(v5list)}
a0all=np.load(O/'task_A/A0_score_all44303.npy');BMA=np.load(O/'task_A/BP_BMA_all44303_by_DTA5.npy');assert BMA.shape==(44303,5)
js(O/'audit/candidate_identity_protocol_check.json',{'old_common':25289,'new_common':25290,'official_additions':addition,'each_fold_candidate_count':25286,'allmethods_same_candidate':True,'excluded':'only4trainingv5','network_nodes':len(nodes),'network_edges_undirected':int(A.nnz//2),'loops':0,'weighted_transfer_not_used':True})
old_identity_v4={x['gene_id_original'] for x in identity}
cw(O/'task_A/common_identity_all25290.csv',[{'gene_id_v4':inverse[v],'gene_id_v5':v,'source':'priorstrictcommon' if inverse[v] in old_identity_v4 else 'priorofficialCCT9fallback'} for v in v5list])
ks=[20,50,100,500];allcases=[];profiles=[];goevidence=[];connections=[];bmaev=[];heads=[]
for fold in proto['folds']:
 j=fold['fold'];test=fold['heldout_v5'];train=fold['train_v5'];train4=fold['train_v4'];test4=fold['heldout_v4'];assert len(train)==4 and test not in train and len(set(train))==4
 mask=np.array([g not in set(train) for g in v5list]);cand=np.flatnonzero(mask);cids=[v5list[i] for i in cand];cg=gfull[cand];cn=nfull[cand];assert len(cand)==25286 and test in cids;tl=cids.index(test);tg=gidx[test];tn=ni[test4]
 e,ep=es['enrichment'](train);cols=[refcol[g] for g in train if meta['present'][gidx[g]]];s=np.asarray(BMA[:,cols].mean(axis=1),dtype=float);assert len(cols)==4
 gfn=.5*rr(e[cg])+.5*rr(s[cg]);a0=a0all[cg];a2=.5/(60+avg(a0))+.5*rr(gfn)
 seeds=np.array([ni[g] for g in train4]);netall=inv*np.asarray(A[:,seeds]@inv[seeds]).ravel()/4;net=netall[cn];fusion=.5/(60+avg(a2))+.5/(60+avg(net));methods={'A0':a0,'GO-E':e[cg],'GO-S':s[cg],'A2':a2,'INM-N':net,'A2+INM-N':fusion};nr=.5/(60+avg(net));ar=.5/(60+avg(a2))
 assert all(np.isfinite(v).all() for v in methods.values());assert test4 not in train4
 nconn=[g for g in train4 if A[tn,ni[g]]>0];connections.append({'fold':j,'heldout_v4':test4,'heldout_v5':test,'symbol':fold['symbol'],'network_degree':int(ndeg[tn]),'training_seed_count':4,'direct_training_seed_connections':len(nconn),'connected_training_v4':'|'.join(nconn) or 'NA','connected_training_symbols':'|'.join(cby[mp[g]]['curated_symbol'] for g in nconn) or 'NA','INM_N_score':float(net[tl]),'all_known_5_preextracted_subgraph_used':False})
 profile=[]
 for h in ep['selected_local']:
  term=meta['terms'][elig[h]];idx=int(elig[h]);entry={'fold':j,'GO_ID':term,'GO_name':meta['names'][idx],'training_support':int(ep['support'][h]),'background_count':int(freq[h]),'N_background':int(meta['N_background']),'p':float(ep['p'][h]),'q':float(ep['q'][h]),'IC':float(IC[h]),'weight':float(ep['weights'][h]),'heldout_has_term':bool(Pbp[tg,idx]>0)};profile.append(entry);profiles.append(entry)
 js(O/f'task_A/per_fold/fold{j}_GO_E_profile.json',profile)
 for term in meta['terminal'][tg]:goevidence.append({'fold':j,'heldout_v5':test,'symbol':fold['symbol'],'GO_ID':meta['terms'][term],'GO_name':meta['names'][term],'IC':float(meta['IC'][term]),'is_selected_training_profile_term':term in set(ep['selected_indices']),'source':'existingBPmostspecificassertedGO; profilefitTRAINonly'})
 for tr in train:
  terms1=meta['terminal'][tg];terms2=meta['terminal'][gidx[tr]];pairs=[]
  for aa in terms1:
   for bb in terms2:
    common=meta['ancestors'][aa]&meta['ancestors'][bb]
    if common:
     mica=max(common,key=lambda z:meta['IC'][z]);pairs.append((float(meta['IC'][mica]),aa,bb,mica))
  if pairs:
   simmax,aa,bb,mica=max(pairs);bmaev.append({'fold':j,'heldout_v5':test,'train_v5':tr,'train_symbol':cby[tr]['curated_symbol'],'full_pair_BMA':float(BMA[tg,refcol[tr]]),'strongest_term_heldout':meta['terms'][aa],'strongest_term_train':meta['terms'][bb],'MICA_GO':meta['terms'][mica],'MICA_name':meta['names'][mica],'MICA_IC':simmax,'not_full_score_explanation':'maximumtermexample; geneBMA averages bothdirections acrossallterminalterms'})
 for method,z in methods.items():
  val=float(z[tl]);lo=int((z>val).sum())+1;hi=int((z>=val).sum());mid=(lo+hi)/2
  reason=[]
  if method=='GO-E' and ep['selected_terms']==0:reason.append('NO_VALID_GO_ENRICHMENT_ALL_ZERO; FDRandSupportUNCHANGED')
  elif method=='GO-E' and val==0:reason.append('no_overlap_with_significant_training_profile')
  if method=='INM-N':reason.append('direct_connections='+str(len(nconn))+'; degree_normalized_fullnetwork')
  if method in {'A0','A2','GO-S','A2+INM-N'}:reason.append('currentannotation_or_card_targetknowledge_possible; noleakfreeclaim')
  if method=='GO-S':reason.append('meanBMA_to4TRAINonly')
  if hi-lo>0:reason.append('TRUE_TIE_'+str(hi-lo+1)+'_GENES')
  rec={'fold':j,'heldout_symbol':fold['symbol'],'heldout_v4':test4,'heldout_v5':test,'method':method,'score':val,'rank_min':lo,'rank_max':hi,'rank_mid':mid,'tie_group_size':hi-lo+1,'candidate_count':len(cand),'training_seed_count':4,'test_denominator':1,'train_v4':'|'.join(train4),'train_v5':'|'.join(train),'GO_E_selected_terms':ep['selected_terms'],'GO_E_min_q':ep['minimum_q'],'GO_E_status':'VALID_SIGNAL' if ep['selected_terms'] else 'NO_VALID_ENRICHMENT_SIGNAL','GO_E_test_matching_selected_terms':sum(t['heldout_has_term'] for t in profile),'BP_terminal_count':len(meta['terminal'][tg]),'network_degree':int(ndeg[tn]),'direct_train_connections':len(nconn),'fusion_A2_contribution':float(ar[tl]) if method=='A2+INM-N' else 'NA','fusion_N_contribution':float(nr[tl]) if method=='A2+INM-N' else 'NA','direct_target_GO_ids':cby[test]['explicit_timing_transition_GO_ids'],'broad_flower_GO_ids':cby[test]['broad_flower_process_GO_ids'],'reason':';'.join(reason)}
  for k in ks:
   prob=float(np.clip((k-lo+1)/(hi-lo+1),0,1));rec['Top'+str(k)]='GUARANTEED' if hi<=k else 'OUT' if lo>k else 'BOUNDARY_TIE_EXPECTATION';rec['expected_inclusion@'+str(k)]=prob
  allcases.append(rec)
  for ii in np.argsort(-z,kind='stable')[:20]:
   v=float(z[ii]);rl=int((z>v).sum())+1;rh=int((z>=v).sum());heads.append({'fold':j,'method':method,'gene_id_v5':cids[ii],'score':v,'rank_min':rl,'rank_max':rh,'tie_group_size':rh-rl+1,'display_limit':'20rowsrepresentation_only; noIDtieperformance; alltiesretainedinfullscorefile'})
 with gzip.open(O/f'task_A/per_fold/fold{j}_all25286_scores.csv.gz','wt',encoding='utf-8',newline='') as h:
  w=csv.writer(h);w.writerow(['gene_id_v5','gene_id_v4',*methods,'fusion_A2_contribution','fusion_N_contribution'])
  for ii,g in enumerate(cids):w.writerow([g,inverse[g],*[format(float(z[ii]),'.17g') for z in methods.values()],format(float(ar[ii]),'.17g'),format(float(nr[ii]),'.17g')])
 print('FOLD',j,fold['symbol'],'GOEterms',ep['selected_terms'],'minq',ep['minimum_q'],'directconn',len(nconn),'ranks',{r['method']:[r['rank_min'],r['rank_max']] for r in allcases if r['fold']==j},flush=True)
cw(O/'task_A/heldout_gene_ranks_5folds.csv',allcases);cw(O/'task_A/heldout_network_connections.csv',connections);cw(O/'task_A/heldout_GO_annotation.csv',goevidence);cw(O/'task_A/GO_S_matching_evidence.csv',bmaev);cw(O/'task_A/top20_representation_per_case.csv',heads)
# Source text screening for exactly5 core genes, without reembedding or keyword masking.
st=ast.parse((R/'corrected_identity_v1/code/rag_gene_ranking_v1_run.py').read_text(encoding='utf-8-sig'));scope={'json':json};exec(compile(ast.Module(body=[x for x in st.body if isinstance(x,ast.FunctionDef) and x.name=='existing_documents'],type_ignores=[]),'existing_card_reader','exec'),scope)
cardpath=Path(r'D:\cyq\1\plant-kg-audit-baseline-20260812\PlantKG-data\maizegdb\embeddings\graphrag_index.json');cards=[];pat=re.compile(r'flower|anthesis|photoperiod|pollen|silk|reproductive.phase',re.I)
for doc in scope['existing_documents'](cardpath):
 g=doc.get('geneId')
 if g in cby:
  text=doc.get('text','');lines=[x for x in text.splitlines() if pat.search(x)];cards.append({'gene_id_v5':g,'symbol':cby[g]['curated_symbol'],'target_related_text_found':bool(lines),'target_related_lines':'\n'.join(lines) or 'NA','PMID_titles_in_text':'PMID:' in text,'source':str(cardpath),'source_text':text,'interpretation':'lexicalpotentialrisk_notautomatedfunctionalvalidation; sourcefromprioraudit; no perrowtextvectorcryptographicreceipt'})
 if len(cards)==5:break
assert len(cards)==5;cw(O/'task_A/core5_card_and_GO_leakage.csv',cards)
summary={'status':'COMPLETE_CASE_STUDY_ONLY','folds':5,'methods':list(methods),'candidate_count_each':25286,'N_common':25290,'GO_E_valid_rounds':sum(any(x['fold']==j and x['GO_E_selected_terms']>0 for x in allcases) for j in range(1,6)),'no100rounds':True,'no_model_training':True,'no_final_fullseed_ranking':True,'website_model_not_selected':True,'allpositive_sources_unchanged':True};js(O/'task_A/task_status.json',summary);print('TASK_A_COMPLETE',flush=True)
