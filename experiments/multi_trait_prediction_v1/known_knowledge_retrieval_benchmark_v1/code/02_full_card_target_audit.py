from pathlib import Path
import csv,json,re,statistics,hashlib,sys
from io import StringIO
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';O=M/'known_knowledge_retrieval_benchmark_v1';I=M/'independent_benchmark_preparation_v1'
def rd(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def dump(p,x):
 with p.open('x',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(x[0]));w.writeheader();w.writerows(x)
def js(p,x):
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2,allow_nan=False)
# This is a new, disclosed evidence diagnostic, never a change of ranking rule.
patterns={'kernel':r'(seed|embryo|endosperm|kernel).{0,35}(develop|matur|fill)|(develop|matur|fill).{0,35}(seed|embryo|endosperm|kernel)','TBN':r'\btassel\s+branch(?:ing\b|\s+number\b)'}
js(O/'audit/full_card_target_text_rule.json',{'scope':'all retained PMID title references of fixed positive IDs, plus prior GO direct target records','patterns':patterns,'TBN_branch_angle_alone_excluded':True,'unreviewed_citation_not_promoted_to_functional_validation':True,'not_a_rank_tuning_step':True,'reason':'priorregistry precise original-paper title check did not cover other papers in the same card'})
reg=rd(I/'positive_evidence_registry.csv');ref=P/'experiments/rag_gene_ranking_v1/evidence_enrichment_v2/evidence/gene_card_PMID_references_unreviewed.csv'
refbytes=ref.read_bytes();js(O/'audit/additional_source_hashes.json',{str(ref):hashlib.sha256(refbytes).hexdigest()})
byv={r['gene_id_v5']:r for r in reg if r['strict_v5_mapping']=='YES'};matches={r['record_id']:[] for r in reg}
for a in rd(ref):
 r=byv.get(a['gene_id_v5'])
 if r and re.search(patterns[r['trait']],a['card_reference_text'],re.I):matches[r['record_id']].append({'pmid':a['pmid'],'title':a['card_reference_text'],'source':'retained indexed card bibliography; gene-paper functional relation unreviewed'})
flags={r['record_id']:r['target_knowledge_risk_state']=='DIRECT_TARGET_KNOWLEDGE_PRESENT' or bool(matches[r['record_id']]) for r in reg}
positive=rd(O/'retrieval_positive_ranks.csv');oldpositive=(O/'retrieval_positive_ranks.csv').read_bytes();oldstrat=(O/'retrieval_leakage_stratification.csv').read_bytes()
for name,b in [('positive_ranks_before_fullcard_audit.csv',oldpositive),('leakage_strata_before_fullcard_audit.csv',oldstrat)]:
 with (O/'audit'/name).open('xb') as f:f.write(b)
for a in positive:
 a['benchmark_observed_direct_target_text']='YES' if flags[a['record_id']] else 'NOT_DETECTED_NOT_SAFE'
 a['matched_target_PMID_title_records']=json.dumps(matches[a['record_id']],ensure_ascii=False)
 a['current_direct_text_basis']='prior source/GO target text plus full-card target title diagnostic; not functional truth adjudication'
strat=[];summary={}
for t in ['kernel','TBN']:
 relevant=[r for r in reg if r['trait']==t and r['strict_v5_mapping']=='YES'];direct=[r for r in relevant if flags[r['record_id']]]
 summary[t]={'mapped_denominator':len(relevant),'prior_direct_target_count':sum(r['target_knowledge_risk_state']=='DIRECT_TARGET_KNOWLEDGE_PRESENT' for r in relevant),'fullcard_audit_direct_target_count':len(direct),'fullcard_title_only_matching_genes':sum(bool(matches[r['record_id']]) for r in relevant),'no_direct_detected_not_proven_safe':len(relevant)-len(direct)}
 for method in ['A0','A1']:
  pr={a['record_id']:a for a in positive if a['trait']==t and a['method']==method}
  groups={'ALL_MAPPED':relevant,'DIRECT_TARGET_TEXT':direct,'NO_DIRECT_TARGET_TEXT_DETECTED':[r for r in relevant if not flags[r['record_id']]],'POTENTIAL_SOURCE_ONLY':[r for r in relevant if not flags[r['record_id']] and r['target_knowledge_risk_state']=='POTENTIAL_SOURCE_KNOWLEDGE'],'UNRESOLVED_NOT_PROVEN_SAFE':[r for r in relevant if not flags[r['record_id']] and r['target_knowledge_risk_state']=='UNRESOLVED_NOT_PROVEN_SAFE'],'VERIFIED_TARGET_FUNCTION_STRICT_V5':[r for r in relevant if r['single_gene_target_function_verified']=='YES']}
  for k in [20,50,100,500,1000]:
   total=sum(int(pr[r['record_id']]['retrieval_rank'])<=k for r in relevant)
   for g,rs in groups.items():
    ranks=[int(pr[r['record_id']]['retrieval_rank']) for r in rs];hit=sum(x<=k for x in ranks);n=len(rs)
    strat.append({'trait':t,'method':method,'stratum':g,'K':k,'stratum_positive_denominator':n,'Hit_at_K_count':hit,'Recall_at_K_within_stratum':hit/n if n else 'NA','positive_rank_median':statistics.median(ranks) if ranks else 'NA','Hit_share_among_all_hits':hit/total if total else 'NA','direct_knowledge_interpretation':'full-card title + prior GO/source diagnostic; not counterfactual causal reliance; no-direct is not certified safe','functional_sample_warning':'3kernel+2TBN only; no significance inference' if g=='VERIFIED_TARGET_FUNCTION_STRICT_V5' else 'NA'})
# Authorized finalization only of files created in this new directory this turn.
for name,rs in [('retrieval_positive_ranks.csv',positive),('retrieval_leakage_stratification.csv',strat)]:
 with (O/name).open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
js(O/'audit/full_card_direct_target_summary.json',summary)
print(json.dumps(summary,ensure_ascii=False),flush=True)
