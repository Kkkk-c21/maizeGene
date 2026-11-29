from pathlib import Path
import sys,csv,json,hashlib,statistics,math
from io import StringIO
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';I=M/'independent_benchmark_preparation_v1';O=M/'known_knowledge_retrieval_benchmark_v1'
def read(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def put(p,b):
 p=Path(p);b=b.encode('utf-8') if isinstance(b,str) else b;p.parent.mkdir(parents=True,exist_ok=True)
 if p.exists():
  if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
 else:p.write_bytes(b)
def js(p,x):put(p,json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False))
def csvout(p,a):
 a=list(a);s=StringIO(newline='');w=csv.DictWriter(s,fieldnames=list(a[0]));w.writeheader();w.writerows(a);put(p,s.getvalue())
def q(a,f):
 z=sorted(a);idx=(len(z)-1)*f;lo=math.floor(idx);hi=math.ceil(idx);return z[lo]+(z[hi]-z[lo])*(idx-lo)
paths={'kernel':P/'experiments/rag_gene_ranking_v1/rag_gene_ranking_v2/results/A0_A1_all44303.csv','TBN':M/'tassel_branch_number_RAG_v1/results/TBN_RAG_A0_A1_all44303.csv'}
up=json.loads((I/'audit/final_independent_validation.json').read_text());assert up['status']=='PASS'
previous=json.loads((I/'audit/output_hashes.json').read_text());assert sha(I/'positive_evidence_registry.csv')==previous['positive_evidence_registry.csv']
registry=read(I/'positive_evidence_registry.csv');assert len(registry)==119
inputs=list(paths.values())+[I/'positive_evidence_registry.csv',I/'audit/final_independent_validation.json',I/'audit/output_hashes.json',M/'historical_issue_resolution_v1/01_cleaned_summary.csv',M/'historical_issue_resolution_v1/02_kernel_id_audit.csv',M/'historical_issue_resolution_v1/02_tbn_id_audit.csv']
csvout(O/'audit/input_hashes_before.csv',[{'path':str(p),'bytes':p.stat().st_size,'sha256':sha(p)} for p in inputs])
config={'task':'known-knowledge retrieval only; no unknown-function accuracy','fixed_K':[20,50,100,500,1000],'positive_denominators':{'kernel':60,'TBN':53},'original_positive_counts':{'kernel':62,'TBN':57},'Hit_at_K_definition':'number of distinct mapped positive v5 IDs intersecting the first K original stored ranks; count, not hit-rate probability','Recall_at_K_definition':'Hit_at_K_count / fixed_strict_mapped_positive_count','Hit_any_at_K_definition':'1 if at least one known positive in TopK, else0; not main metric','candidate_universe':'original44303 for each trait/method; no seed removal','tie_rule':'reuse original score descending, v5 ascending ordinal ranks; verify ordering and K-boundary ties, do not silently change historical ranks','no_function_verified_significance_testing':True,'no_network_or_fusion_Recall':True,'stratum_no_direct_name':'not detected in current direct-target screen; never treated as proven leak-free'}
js(O/'audit/fixed_evaluation_protocol.json',config)
bench=[];positive=[];strat=[];changes=[];summary={};identity=[]
for t,p in paths.items():
 data=read(p); byid={x['gene_id_v5']:x for x in data};assert len(data)==len(byid)==44303
 pos=[x for x in registry if x['trait']==t];mapped=[x for x in pos if x['strict_v5_mapping']=='YES'];ids={x['gene_id_v5'] for x in mapped};assert len(ids)==len(mapped)==config['positive_denominators'][t]
 missing=ids-set(byid);assert not missing
 for x in pos:identity.append({'record_id':x['record_id'],'trait':t,'original_gene_id':x['original_gene_id'],'gene_id_v5':x['gene_id_v5'],'strict_mapping':x['strict_v5_mapping'],'present_in_ranking':x['gene_id_v5'] in byid,'exclusion_reason':'not_excluded' if x['strict_v5_mapping']=='YES' else x['mapping_reason']})
 method_summary={}
 for method in ['A0','A1']:
  scorekey='A0_score' if t=='kernel' and method=='A0' else ('card_similarity' if method=='A0' else 'A1_score');rankkey=method+'_rank'
  ranked=sorted(data,key=lambda x:int(x[rankkey]));assert [int(x[rankkey]) for x in ranked]==list(range(1,44304))
  assert all(math.isfinite(float(x[scorekey])) for x in data)
  assert all(float(x[scorekey])>=float(y[scorekey]) and (float(x[scorekey])!=float(y[scorekey]) or x['gene_id_v5']<y['gene_id_v5']) for x,y in zip(ranked,ranked[1:]))
  ranks=[int(byid[x['gene_id_v5']][rankkey]) for x in mapped]
  groups={'ALL_MAPPED':mapped,'DIRECT_TARGET_TEXT':[x for x in mapped if x['target_knowledge_risk_state']=='DIRECT_TARGET_KNOWLEDGE_PRESENT'],'NO_DIRECT_TARGET_TEXT_DETECTED':[x for x in mapped if x['target_knowledge_risk_state']!='DIRECT_TARGET_KNOWLEDGE_PRESENT'],'POTENTIAL_SOURCE_ONLY':[x for x in mapped if x['target_knowledge_risk_state']=='POTENTIAL_SOURCE_KNOWLEDGE'],'UNRESOLVED_NOT_PROVEN_SAFE':[x for x in mapped if x['target_knowledge_risk_state']=='UNRESOLVED_NOT_PROVEN_SAFE'],'VERIFIED_TARGET_FUNCTION_STRICT_V5':[x for x in mapped if x['single_gene_target_function_verified']=='YES']}
  mh=[]
  for k in config['fixed_K']:
   top={x['gene_id_v5'] for x in ranked[:k]};hitids=top&ids; boundary=float(ranked[k-1][scorekey]);eq=[int(x[rankkey]) for x in ranked if float(x[scorekey])==boundary];assert not(min(eq)<=k<max(eq))
   b={'trait':t,'method':method,'K':k,'candidate_universe':44303,'original_positive_count':len(pos),'strict_mapped_denominator':len(mapped),'unmapped_positive_count':len(pos)-len(mapped),'mapped_missing_from_ranking':len(missing),'Hit_at_K_count':len(hitids),'Hit_any_at_K':int(bool(hitids)),'Recall_at_K':len(hitids)/len(mapped),'positive_rank_min':min(ranks),'positive_rank_Q25':q(ranks,.25),'positive_rank_median':statistics.median(ranks),'positive_rank_mean':statistics.mean(ranks),'positive_rank_Q75':q(ranks,.75),'positive_rank_max':max(ranks),'K_boundary_tie_group_size':len(eq),'tie_policy':'original_score_desc_v5_asc_ordinal','metric_scope':'known_knowledge_retrieval_not_unknown_function_accuracy'};bench.append(b);mh.append(b)
   for g,records in groups.items():
    gids={x['gene_id_v5'] for x in records};n=len(gids);rr=[int(byid[x][rankkey]) for x in gids]
    strat.append({'trait':t,'method':method,'stratum':g,'K':k,'stratum_positive_denominator':n,'Hit_at_K_count':len(top&gids),'Recall_at_K_within_stratum':len(top&gids)/n if n else 'NA','positive_rank_median':statistics.median(rr) if rr else 'NA','Hit_share_among_all_hits':len(top&gids)/len(hitids) if hitids else 'NA','direct_knowledge_interpretation':'NO_DIRECT group not certified safe; strata are descriptive not randomized/causal','functional_sample_warning':'3kernel+2TBN only; no significance inference' if g=='VERIFIED_TARGET_FUNCTION_STRICT_V5' else 'NA'})
  for x in pos:
   found=x['gene_id_v5'] in byid;z=byid.get(x['gene_id_v5'],{});base={'record_id':x['record_id'],'trait':t,'method':method,'original_gene_id':x['original_gene_id'],'gene_symbol':x['gene_symbol'],'gene_id_v5':x['gene_id_v5'],'strict_v5_mapping':x['strict_v5_mapping'],'included_in_fixed_denominator':found,'omission_reason':'NA' if found else x['mapping_reason'],'retrieval_score':z.get(scorekey,'NA'),'retrieval_rank':z.get(rankkey,'NA'),'A1_minus_A0_rank':int(z['A1_rank'])-int(z['A0_rank']) if found else 'NA','target_knowledge_risk_state':x['target_knowledge_risk_state'],'card_broad_target_context':x['card_broad_target_context'],'card_target_PMID_title_context':x['card_target_PMID_title_context'],'GO_target_record_text':x['GO_target_record_text'],'candidate_original_PMID_in_card':x['candidate_original_PMID_in_card'],'candidate_original_paper_in_literature_index':x['candidate_original_paper_in_literature_index'],'evidence_class':x['evidence_class'],'single_gene_target_function_verified':x['single_gene_target_function_verified'],'primary_PMID':x['candidate_original_paper_PMID'],'primary_DOI':x['candidate_original_paper_DOI']}
   for k in config['fixed_K']:base['hit_Top'+str(k)]=(int(z[rankkey])<=k) if found else 'NA'
   positive.append(base)
  method_summary[method]=mh
 for k in config['fixed_K']:
  a={x for x in ids if int(byid[x]['A0_rank'])<=k};b={x for x in ids if int(byid[x]['A1_rank'])<=k};gained=b-a;lost=a-b
  changes.append({'trait':t,'K':k,'A0_hits':len(a),'A1_hits':len(b),'net_hit_change':len(b)-len(a),'newly_found_count':len(gained),'no_longer_found_count':len(lost),'shared_found_count':len(a&b),'newly_found_v5_IDs':';'.join(sorted(gained)) or 'NA','lost_v5_IDs':';'.join(sorted(lost)) or 'NA','newly_found_direct_target_text_count':sum(x['gene_id_v5'] in gained and x['target_knowledge_risk_state']=='DIRECT_TARGET_KNOWLEDGE_PRESENT' for x in mapped),'lost_direct_target_text_count':sum(x['gene_id_v5'] in lost and x['target_knowledge_risk_state']=='DIRECT_TARGET_KNOWLEDGE_PRESENT' for x in mapped)})
 summary[t]={'original':len(pos),'mapped':len(mapped),'unmapped':len(pos)-len(mapped),'mapped_omitted':len(missing),'methods':method_summary,'verified_functional_mapped':sum(x['single_gene_target_function_verified']=='YES' for x in mapped),'observed_direct_target_text':len(groups['DIRECT_TARGET_TEXT'])}
csvout(O/'retrieval_benchmark.csv',bench);csvout(O/'retrieval_positive_ranks.csv',positive);csvout(O/'retrieval_leakage_stratification.csv',strat);csvout(O/'retrieval_change_by_K.csv',changes);csvout(O/'audit/fixed_positive_identity_check.csv',identity);js(O/'audit/retrieval_summary.json',summary)
print('BENCHMARK_COMPLETE',len(bench),len(positive),len(strat),flush=True)
for x in changes:print(x['trait'],x['K'],x['A0_hits'],x['A1_hits'],'gained',x['newly_found_count'],'lost',x['no_longer_found_count'],flush=True)
