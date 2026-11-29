from common import *
from functools import lru_cache
from collections import Counter
import scipy,platform,os
obo=D/'ontology/go-basic.obo';genes=sorted(x['gene_id'] for x in rd(P/'data/maizegdb/core/nodes_gene.csv'));assert len(genes)==len(set(genes))==44303
paths=[obo,P/'data/maizegdb/core/nodes_gene.csv',P/'data/maizegdb/relationships/edges_gene_go.csv',P/'data/maizegdb/core/nodes_go.csv',P/'data/maizegdb/core/nodes_evidence.csv',I/'positive_evidence_registry.csv',M/'kernel_development_INM_v1/candidate_ranking_20261125_v1/validation/splits_100.json',M/'tassel_branch_number_INM_v1/validation/splits_100.json',P/'experiments/rag_gene_ranking_v1/rag_gene_ranking_v2/results/A0_A1_all44303.csv',M/'tassel_branch_number_RAG_v1/results/TBN_RAG_A0_A1_all44303.csv']
cw(O/'audit/input_hashes_before.csv',[{'path':str(p),'bytes':p.stat().st_size,'sha256':sha(p)} for p in paths]);js(O/'audit/environment.json',{'python':sys.version,'executable':sys.executable,'numpy':np.__version__,'scipy':scipy.__version__,'platform':platform.platform(),'CPU_only':True})
terms={};version='NA';cur=None
with obo.open(encoding='utf-8-sig') as f:
 for raw in f:
  line=raw.strip()
  if line.startswith('data-version:'):version=line.split(': ',1)[1]
  if line=='[Term]':cur={'alt':[],'parents':[],'replaced':[],'obsolete':False};continue
  if line.startswith('['):cur=None;continue
  if cur is None or ': ' not in line:continue
  k,v=line.split(': ',1)
  if k=='id':cur['id']=v;terms[v]=cur
  elif k in ['name','namespace']:cur[k]=v
  elif k=='alt_id':cur['alt'].append(v)
  elif k=='is_a':cur['parents'].append((v.split()[0],'is_a'))
  elif k=='relationship' and v.startswith('part_of '):cur['parents'].append((v.split()[1],'part_of'))
  elif k=='is_obsolete':cur['obsolete']=v=='true'
  elif k=='replaced_by':cur['replaced'].append(v.split()[0])
alias={a:t for t,x in terms.items() for a in x['alt']}
@lru_cache(None)
def resolve(t,trail=()):
 if t in trail:return None
 q=alias.get(t,t);x=terms.get(q)
 if not x:return None
 if x['obsolete']:
  if len(x['replaced'])!=1:return None
  return resolve(x['replaced'][0],trail+(t,))
 return q
parents={}
for t,x in terms.items():
 if x['obsolete']:continue
 parents[t]=set()
 for p,rel in x['parents']:
  q=resolve(p)
  if q and terms[q].get('namespace')==x.get('namespace'):parents[t].add(q)
visiting=set()
@lru_cache(None)
def ancestors(t):
 if t in visiting:raise ValueError('Ontology cycle '+t)
 visiting.add(t);out={t}
 for p in parents.get(t,[]):out.update(ancestors(p))
 visiting.remove(t);return frozenset(out)
raw=rd(P/'data/maizegdb/relationships/edges_gene_go.csv');gidx={g:i for i,g in enumerate(genes)};assert set(x['start_id'] for x in raw)<=set(genes)
ann=[set() for _ in genes];audit=[];stat=Counter();missing_qualifier=0;changes=[]
for x in raw:
 qualifier=x.get('qualifier',x.get('annotation_qualifier','NA'));notflag='NOT' in qualifier.upper().replace('|',' ').split()
 if qualifier=='NA':missing_qualifier+=1
 if notflag:stat['NOT_filtered']+=1;continue
 t=resolve(x['end_id'])
 if t is None:stat['unresolved_or_ambiguous_obsolete']+=1;audit.append({'original_GO_ID':x['end_id'],'status':'EXCLUDED_UNRESOLVED_OR_AMBIGUOUS_OBSOLETE'});continue
 if t!=x['end_id']:changes.append({'original_GO_ID':x['end_id'],'canonical_GO_ID':t,'status':'ALT_OR_SINGLE_REPLACEMENT'})
 ann[gidx[x['start_id']]].add(t);stat['accepted_input_rows']+=1
cw(O/'audit/GO_ID_resolution.csv',changes or [{'original_GO_ID':'NA','canonical_GO_ID':'NA','status':'NO_CHANGED_IDS'}]);cw(O/'audit/GO_excluded_IDs.csv',audit or [{'original_GO_ID':'NA','status':'NONE'}])
reg=rd(I/'positive_evidence_registry.csv');refids=sorted({x['gene_id_v5'] for x in reg if x['strict_v5_mapping']=='YES'});assert len(refids)==113
mapping={r['original_gene_id']:r['gene_id_v5'] for r in reg if r['strict_v5_mapping']=='YES'};positives={t:[r for r in reg if r['trait']==t] for t in ['kernel','TBN']}
fixed=[]
for trait,path in [('kernel',paths[6]),('TBN',paths[7])]:
 folds=json.loads(path.read_text(encoding='utf-8-sig'));assert len(folds)==100
 for f in folds:
  tr=f['train_ids'] if trait=='kernel' else f['train_positive_ids'];te=f['test_ids'] if trait=='kernel' else f['test_positive_ids'];allpos={x['original_gene_id'] for x in positives[trait]};assert set(tr).isdisjoint(te) and set(tr)|set(te)==allpos
  if trait=='kernel':assert len(tr)==45 and len(te)==17
  else:assert len(tr)==46 and len(te)==11
  train=[mapping[x] for x in tr if x in mapping];test=[mapping[x] for x in te if x in mapping];assert set(train).isdisjoint(test)
  fixed.append({'trait':trait,'repeat':f['repeat'],'train_original_ids':tr,'test_original_ids':te,'train_v5':train,'test_v5':test,'unmapped_train_original':[x for x in tr if x not in mapping],'unmapped_test_original':[x for x in te if x not in mapping],'original_test_denominator':len(te),'mapped_test_denominator':len(test),'candidate_count':44303-len(train)})
js(O/'config/fixed_splits_with_mapping.json',fixed)
targetroots={'kernel':['GO:0048316','GO:0009793','GO:0009960','GO:0010431','GO:0080050','GO:2000014','GO:2000034'],'TBN':[]};targetflags={t:[] for t in targetroots};coverage=[]
for branch,ns in BRANCHES.items():
 direct=[[t for t in sorted(a) if terms[t].get('namespace')==ns] for a in ann]
 # BMA uses most-specific asserted terms; propagated terms only for IC/enrichment.
 terminal=[]
 for ts in direct:
  redundant=set()
  for t in ts:redundant.update(ancestors(t)-{t})
  terminal.append([t for t in ts if t not in redundant])
 used=sorted(set().union(*(set(ancestors(t)) for ts in terminal for t in ts)));ti={t:i for i,t in enumerate(used)}
 aa=[set().union(*(ancestors(t) for t in ts)) if ts else set() for ts in terminal];r=[];c=[];dr=[];dc=[]
 for i,ts in enumerate(aa):
  r.extend([i]*len(ts));c.extend(ti[t] for t in ts)
 for i,ts in enumerate(terminal):dr.extend([i]*len(ts));dc.extend(ti[t] for t in ts)
 prop=sparse.csr_matrix((np.ones(len(r),dtype=np.float32),(r,c)),shape=(len(genes),len(used)));directmat=sparse.csr_matrix((np.ones(len(dr),dtype=np.float32),(dr,dc)),shape=prop.shape)
 present=np.asarray(prop.getnnz(axis=1)>0);freq=np.asarray(prop.sum(axis=0)).ravel();N=int(present.sum());ic=-np.log(freq/N) if N else np.zeros(len(used));eligible=(freq>=5)&(freq<=.20*N)&(ic>0)
 data={'branch':branch,'terms':used,'names':[terms[t]['name'] for t in used],'terminal':[[ti[t] for t in ts] for ts in terminal],'ancestors':[set(ti[a] for a in ancestors(t)) for t in used],'IC':ic,'freq':freq,'N_background':N,'present':present,'eligible':eligible,'gene_annotation_count':np.asarray(directmat.getnnz(axis=1))}
 sparse.save_npz(O/f'cache/{branch}_propagated.npz',prop);sparse.save_npz(O/f'cache/{branch}_terminal.npz',directmat);dump(O/f'cache/{branch}_metadata.pkl',data)
 for trait,rr in targetroots.items():
  if branch=='BP':targetflags[trait]=[bool(set(rr)&a) for a in aa]
 coverage.append({'branch':branch,'gene_universe':44303,'raw_input_gene_coverage_total':30337,'genes_with_valid_annotation':N,'genes_without_branch':44303-N,'unique_propagated_terms':len(used),'propagated_gene_term_pairs':int(prop.nnz),'terminal_gene_term_pairs':int(directmat.nnz),'GO_E_fixed_eligible_terms':int(eligible.sum()),'OBO_version':version,'annotation_release':'source-reported20260719 v5 graph','qualifier_field':'ABSENT_UPSTREAM_NOT_COMPLETELY_AUDITABLE','per_annotation_GO_evidence_code':'NA; core evidence_code is source label not EXP/IEA'})
 print('PREPARED',branch,N,len(used),'eligible',eligible.sum(),flush=True)
dump(O/'cache/base.pkl',{'genes':genes,'refids':refids,'mapping':mapping,'registry':reg,'targetflags':targetflags,'all_direct_annotation_counts':[len(a) for a in ann]});cw(O/'go_coverage_summary.csv',coverage)
protocol={'version':'GO_functional_ranking_full_v1_fixed_before_evaluation','seed':20261126,'folds':'reuse exact existing100 JSON; no new random splits','OBO':str(obo),'OBO_version':version,'relations':['is_a','part_of same namespace only'],'NOT':'filter explicitNOT if present; processedsource qualifier absent, residual uncertainty disclosed','GO_ID':'alt_id canonicalized; obsolete only unique replaced_by chain; ambiguous/consider excluded','branches':'BP main; MF/CC semantic supplemental, never tune BP weights','IC':'ln(N_branch_annotated / global_propagated_term_gene_count); no trait labels','GO_E':{'background':'fixed branch-annotated global genes','test':'one-sided hypergeom sf; BH over fixedeligibleBPterms','FDR':.05,'global_min_gene_frequency':5,'global_max_gene_frequency_fraction':.20,'minimum_training_support':2,'weight':'-log10(q)*IC','gene_score':'cosine(binary propagatedeligible GO vector, selected weighted training profile); normalize all eligible annotation counts','no_selected_terms':'all score0; no fabricated signal'},'GO_S':{'term':'Resnik MICAmaxIC','gene':'BMA over most-specific assertedterms, ancestors for IC/MICA only','profile':'arithmetic mean gene-to-gene BMA across BP-annotated TRAINpositives only','cache':'label-independent gene-to-fixed113reference similarities; fold only TRAIN columns selected','no_annotated_training_seeds':'allzero; flag no usable profile'},'RRF':{'k':60,'GO_Function':'.5 RRF(GO_E)+.5 RRF(GO_S)','A2':'.5 RRF(A0)+.5 RRF(GO_Function)','A1_diagnostic':'.5 RRF(A1)+.5 RRF(GO_Function)','ranks':'average tied ranks; zero/missing GO signal contributes0; displayIDs never create RRF evidence'},'evaluation':{'candidate':'all44303 minus mappedTRAINpositive only; weakcontrols not trained/removed','main_denominator':'mapped TEST positives per fold; explicit unmappedNA rows','secondary':'coverage-limited hit/originalTEST denominator also reported, never silent deletion','Recall':'expected hits under uniformly random boundary tie order','AP':'exact expected rankingAP under uniformly random within-tie permutations; threshold-groupedAP supplemental','unique_top50':'main unambiguous whole tie block within50; possible/display counts separate','stats':'mean, sampleSD, paired difference empirical quantiles; no independent-round pvalues'},'direct_GO_roots':targetroots,'direct_GO':'kernel explicit roots and is_a/part_of descendants; no exact TBN GO term in auditedOBO, broadinflorescence retained as indirect','final':'allavailablemappedpositives only after evaluation; all44303 table; TopK candidatefiles exclude knownmappedseeds','memory_cap_temp_bytes':536870912,'cache_gene_pair_shape':'44303x113 perbranch, never44303square','scope':'conditional held-out known-gene recovery under current annotation; not leak-free prediction'}
js(O/'config/fixed_protocol.json',protocol);js(O/'audit/annotation_limitations.json',{'raw_edges':len(raw),'raw_gene_coverage':30337,'input_rows_missing_qualifier':missing_qualifier,'NOT_rows_identifiable_and_filtered':stat['NOT_filtered'],'unresolved_obsolete_rows':stat['unresolved_or_ambiguous_obsolete'],'annotation_evidence_codes_missing':True,'no_EXP_only_or_time_independence_claim':True})
print('PREPARATION_OK',len(fixed),'folds',flush=True)
