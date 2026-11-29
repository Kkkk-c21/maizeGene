from pathlib import Path
import os, json, hashlib, sys, platform, shutil
from collections import defaultdict
os.environ['OMP_NUM_THREADS']='1'
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import numpy as np
import pandas as pd
import scipy
from scipy import sparse
from scipy.stats import rankdata

PROJECT=Path(r'D:\cyq\maizeGene')
BASE=PROJECT/'experiments/multi_trait_prediction_v1/kernel_development_INM_v1'
OLD=BASE/'candidate_ranking_20261125_v1'
MAP=BASE/'final_MaizeMine_mapping_20261125_v1'
OUT=BASE/'kernel_evidence_reranking_v2/recovered_run_20261125_v3'
for d in ['audit','code','validation','tables','logs']:(OUT/d).mkdir(parents=True,exist_ok=True)
def put(p,s):
    b=s.encode('utf-8') if isinstance(s,str) else s
    if p.exists():
        if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
    else:
        with p.open('xb') as f:f.write(b)
def save(df,p):put(p,df.to_csv(index=False,float_format='%.17g'))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
put(OUT/'code/kernel_evidence_reranking_v2.py',Path(__file__).read_bytes())
config={
 'seed':20261125,'splits':'Reuse exact v1 100 saved45/17 splits; test IDs only used in evaluation',
 'network':'Final all62 scores reused unchanged; fold neighbor features reconstructed from cached full binary graph using45 training IDs only; no propagation rerun',
 'expression':'Five prespecified developing grain tissues: embryo20/38DAP,endosperm12DAP,crown27DAP,pericarp/aleurone27DAP; exclude germination. Median log1pFPKM grain minus nongrain median; require>=3 grain and>=5 nongrain observed values; omitted cells remain missing',
 'expression_final_adoption_allowed':False,
 'expression_adoption_block':'Local source ledger identifies Sekon/Walley atlas but exact sample-level nonoverlap with INM is unverified; NE/NEF exploratory only',
 'function':'Deduplicated InterPro IDs and GO MF/CC only (crosschecked raw ontology and relationship). No GO BP, term names, descriptions, known-trait annotation, GWAS or target labels. TF-IDF weights and centroid fit on45 training genes only; missing features excluded from centroid, never negative labels. This strengthens prior global-unlabeled-IDF protocol before any evaluation',
 'normalization':'Within evaluation candidate universe, midrank percentile rank/(n+1); E/F ranked only over observed genes; missing neutral0.5; fixed equal-weight arithmetic mean of N,E,F blocks',
 'schemes':{'N':['N'],'NE':['N','E'],'NF':['N','F'],'NEF':['N','E','F']},
 'adoption_rule_before_evaluation':{'eligible':['NF'],'requires':['mean Recall@500 improvement>=0.02 absolute','paired Recall@500 wins>=60/100','mean AP>=N','mean Recall@1000>=N-0.005'],'if_fail':'Retain original v1 network ranking'},
 'interpretation':'Network/function association scores and relative expression, never probabilities. Repeated splits overlap, internal method assessment only; annotation provenance cannot establish fully time-stamped prospective validation',
 'ties':'Metrics expected Recall over exact boundary ties; AP grouped tie-aware. Export score descending, original v4ID ascending, fixedK without expanding ties',
 'annotation_overlap':'GO and InterPro combined into one F block, not independent votes; correlated annotation IDs may remain. No expression inferred from annotation or network',
 'no_optimization':'No solver/model/weight search; all sources and feature definitions fixed before evaluation'}
put(OUT/'audit/predeclared_protocol.json',json.dumps(config,indent=2))
inputs=[OLD/'cache/full_binary_undirected_no_selfloops.npz',OLD/'cache/node_order.txt',OLD/'validation/splits_100.json',OLD/'validation/per_repeat_metrics.csv',MAP/'tables/kernel_all_candidates_MaizeMine_final.csv',MAP/'inputs/genes_to_alias_ids.csv',PROJECT/'data/maizegdb/supplementary/xref/B73v4_to_B73v5_official.tsv',PROJECT/'data/maizegdb/supplementary/expression/edges_gene_expression.csv',PROJECT/'data/maizegdb/supplementary/evidence/nodes_evidence.source.csv',PROJECT/'data/maizegdb/relationships/edges_gene_domain.csv',PROJECT/'data/maizegdb/relationships/edges_gene_go.csv',PROJECT/'data/maizegdb/supplementary/go/B73_v5_GO.out',BASE/'inputs/62kernel.txt']
hashes={str(p):sha(p) for p in inputs}
put(OUT/'audit/input_hashes.json',json.dumps(hashes,indent=2))
names=np.array((OLD/'cache/node_order.txt').read_text().splitlines());n=len(names);ix={g:i for i,g in enumerate(names)}
known=(BASE/'inputs/62kernel.txt').read_text().splitlines();ki=np.array([ix[g] for g in known])
splits=json.loads((OLD/'validation/splits_100.json').read_text())
alltab=pd.read_csv(MAP/'tables/kernel_all_candidates_MaizeMine_final.csv',float_precision='round_trip',keep_default_na=False)
assert len(alltab)==30904 and alltab.gene_id_original.is_unique and not set(known)&set(alltab.gene_id_original)
vmap=dict(zip(alltab.gene_id_original,alltab.gene_id_b73v5))
# Reuse both accepted candidate mapping and already checked62 seed feature links.
seedmap=pd.read_csv(BASE/'kernel_evidence_reranking_v2/completed_attempt2/audit/seed_feature_links.csv',keep_default_na=False)
assert set(seedmap.gene_id_original)==set(known)
vmap.update(dict(zip(seedmap.gene_id_original,seedmap.gene_id_b73v5)))
save(seedmap,OUT/'audit/seed_feature_links.csv')
v5=np.array([vmap.get(g,'') for g in names]);inverse={v:g for g,v in vmap.items() if v}
assert len(inverse)==int((v5!='').sum())
vindex={v:i for i,v in enumerate(v5) if v}

# Native expression keys are explicit v5 IDs. Optional ledger original-v4 metadata
# is present only in the older full-width rows; six-field records omit it.
expr=pd.read_csv(PROJECT/'data/maizegdb/supplementary/expression/edges_gene_expression.csv')
schema=pd.read_csv(PROJECT/'data/maizegdb/supplementary/expression/nodes_expression.csv')
tissues=sorted(schema.id.unique());assert len(tissues)==23
assert set(expr.end_id)<=set(tissues)
ev=[]
for ch in pd.read_csv(PROJECT/'data/maizegdb/supplementary/evidence/nodes_evidence.source.csv',usecols=['id','source_id','original_record_id','original_payload_uri','note'],dtype=str,chunksize=100000,keep_default_na=False):
    ev.append(ch[ch.source_id=='maizegdb_sekon'])
ev=pd.concat(ev,ignore_index=True);assert ev.id.is_unique
expr=expr.merge(ev[['id','original_record_id']],left_on='evidence_id',right_on='id',how='left',validate='many_to_one',indicator=True)
assert expr['_merge'].eq('both').all(), 'An expression evidence ID is absent from the ledger'
inuniverse=expr.start_id.isin(vindex)
has_original=expr.original_record_id.fillna('').ne('')
consistent=expr.start_id.map(inverse).eq(expr.original_record_id)
expr_bad=expr[inuniverse & has_original & ~consistent]
save(expr_bad,OUT/'audit/expression_explicit_ID_conflicts.csv')
assert expr_bad.empty, 'An explicitly reported original-v4 ID contradicts the strict mapping; do not discard or loosen matching'
expr=expr[inuniverse].copy()
expr['original_v4_provenance_status']=np.where(expr.original_record_id.fillna('').ne(''),'explicit_original_ID_confirmed','optional_original_ID_absent_native_v5_key_used')
save(expr[['start_id','end_id','evidence_id','original_record_id','original_v4_provenance_status']],OUT/'audit/expression_link_provenance.csv')
assert not expr.duplicated(['start_id','end_id']).any()
assert np.isfinite(expr.value).all() and (expr.value>=0).all()
em=expr.pivot(index='start_id',columns='end_id',values='value').reindex(index=v5,columns=tissues).to_numpy()
# pivot column order is lexicographic; match explicitly rather than rely on order.
grain=['EXPR:Embryo 20 DAP','EXPR:Embryo 38 DAP','EXPR:Endosperm 12 DAP','EXPR:Endosperm Crown 27 DAP','EXPR:Pericarp/Aleurone 27 DAP']
non=[t for t in tissues if t not in grain and 'Germinatin' not in t]
assert set(grain)<=set(tissues) and len(non)==17
gcols=[tissues.index(t) for t in grain];bcols=[tissues.index(t) for t in non]
countg=np.isfinite(em[:,gcols]).sum(axis=1);countb=np.isfinite(em[:,bcols]).sum(axis=1)
ecover=(countg>=3)&(countb>=5)
E=np.full(n,np.nan)
E[ecover]=np.nanmedian(np.log1p(em[ecover][:,gcols]),axis=1)-np.nanmedian(np.log1p(em[ecover][:,bcols]),axis=1)

# F uses annotation identifiers, never names or labels; BP and unknown aspect are excluded.
dom=pd.read_csv(PROJECT/'data/maizegdb/relationships/edges_gene_domain.csv',usecols=['start_id','end_id']).drop_duplicates()
go=pd.read_csv(PROJECT/'data/maizegdb/relationships/edges_gene_go.csv',usecols=['start_id','end_id']).drop_duplicates()
rg=pd.read_csv(PROJECT/'data/maizegdb/supplementary/go/B73_v5_GO.out',sep='\t',usecols=['qpid','ontology','goid'],dtype=str)
rg=rg[rg.ontology.isin(['MF','CC'])].copy();rg['start_id']=rg.qpid.str.replace(r'_P\d+$','',regex=True);rg['end_id']='GO:'+rg.goid.str.zfill(7)
safe=go.merge(rg[['start_id','end_id']].drop_duplicates(),on=['start_id','end_id'],how='inner',validate='one_to_one')
pairs=pd.concat([dom.assign(feature='DOMAIN:'+dom.end_id),safe.assign(feature='GO_MFCC:'+safe.end_id)],ignore_index=True)
pairs=pairs[pairs.start_id.isin(vindex)].drop_duplicates(['start_id','feature'])
terms=sorted(pairs.feature.unique());ti={t:i for i,t in enumerate(terms)}
X=sparse.csr_matrix((np.ones(len(pairs)),(pairs.start_id.map(vindex),pairs.feature.map(ti))),shape=(n,len(terms)))
fcover=np.diff(X.indptr)>0
def functional(train):
    # IDF and target profile are fit to training rows only, without test annotations.
    df=np.asarray((X[train]>0).sum(axis=0)).ravel();idf=np.log((1+len(train))/(1+df))+1
    weighted=X.multiply(idf).tocsr();norm=np.sqrt(weighted.multiply(weighted).sum(axis=1)).A1
    inv=np.zeros(n);inv[fcover]=1/norm[fcover];weighted=sparse.diags(inv).dot(weighted).tocsr()
    centroid=np.asarray(weighted[train].sum(axis=0)).ravel();cn=np.linalg.norm(centroid)
    out=np.full(n,np.nan)
    if cn>0:out[fcover]=weighted.dot(centroid/cn)[fcover]
    return out
def percent(values):
    m=np.isfinite(values);out=np.full(len(values),.5)
    if m.any():out[m]=rankdata(values[m],method='average')/(int(m.sum())+1)
    return out
def schemes(net,e,f):
    pn,pe,pf=percent(net),percent(e),percent(f)
    return {'N':pn,'NE':(pn+pe)/2,'NF':(pn+pf)/2,'NEF':(pn+pe+pf)/3}
def evaluate(scores,ids,test):
    y=np.isin(ids,test).astype(int);assert y.sum()==17 and np.isfinite(scores).all()
    order=np.lexsort((names[ids],-scores));s=scores[order];y=y[order];cum=y.cumsum()
    ends=np.r_[np.flatnonzero(s[1:]!=s[:-1]),len(s)-1];hits=np.diff(np.r_[0,cum[ends]])
    res={'AP':float(np.sum(hits/17*cum[ends]/(ends+1)))}
    for k in [100,500,1000]:
        cut=s[k-1];lo=np.searchsorted(-s,-cut,'left');hi=np.searchsorted(-s,-cut,'right');above=int(cum[lo-1]) if lo else 0
        res[f'Recall@{k}']=(above+(k-lo)*(cum[hi-1]-above)/(hi-lo))/17
    return res
coverage=pd.DataFrame({'gene_id_original':names,'gene_id_b73v5':v5,'is_known_seed':np.isin(np.arange(n),ki),'expression_observed_grain_tissues':countg,'expression_observed_background_tissues':countb,'expression_available':ecover,'expression_score':E,'function_available':fcover,'functional_feature_count':np.diff(X.indptr)})
save(coverage,OUT/'audit/evidence_coverage_all_nodes.csv')
availability={
 'network_nodes':n,'nonseed_candidates':len(alltab),'seed_v5_feature_links':int((v5[ki]!='').sum()),
 'expression_source':'https://download.maizegdb.org/GeneFunction_and_Expression/Sekon_expression_atlas/',
 'expression_source_claim':'Local evidence ledger: Sekon expression atlas (Walley et al.); citation and individual sample linkage unverified, therefore not independently certified and excluded from final adoption',
 'expression_unit':'FPKM as recorded in source evidence note; positive-only table, missing never imputed0',
 'expression_grain_tissues':grain,'expression_background_tissues':non,'expression_explicit_ID_conflicts':len(expr_bad),'expression_optional_original_v4_missing_rows':int(expr.original_record_id.fillna('').eq('').sum()),
 'expression_eligible_nodes':int(ecover.sum()),'expression_eligible_seeds':int(ecover[ki].sum()),
 'function_eligible_nodes':int(fcover.sum()),'function_eligible_seeds':int(fcover[ki].sum()),
 'domain_unique_pairs_all_v5':len(dom),'safe_GO_MFCC_pairs_all_v5':len(safe),'GO_pairs_excluded_from_F':len(go)-len(safe),'function_columns':len(terms),
 'GO_raw_source':'local B73_v5_GO.out ARGOT annotations; MF/CC pairs must also occur in local gene-GO relationship','domain_source':'MaizeGDB B73v5 InterProScan IDs',
 'seed_target_annotation_exposure':'No trait names/BP/text used. Gene-level sequence annotations are retained for heldouts, without their target labels. Seed selection may still induce retrospective annotation/curation bias; no dated external validation available.'}
put(OUT/'audit/evidence_availability.json',json.dumps(availability,indent=2))
print('Evidence audit completed',json.dumps({k:v for k,v in availability.items() if k.endswith(('nodes','seeds','links','rows','columns'))}),flush=True)
A=sparse.load_npz(OLD/'cache/full_binary_undirected_no_selfloops.npz')
assert A.shape==(n,n) and not A.diagonal().any()
degree=A.sum(axis=1).A1;invroot=np.zeros(n);invroot[degree>0]=1/np.sqrt(degree[degree>0])
oldmetrics=pd.read_csv(OLD/'validation/per_repeat_metrics.csv');rows=[]
for s in splits:
    tr=np.array(s['train_indices']);te=np.array(s['test_indices']);assert not set(tr)&set(te)
    ids=np.flatnonzero(~np.isin(np.arange(n),tr))
    net=invroot*A[:,tr].dot(invroot[tr])/45
    fs=functional(tr)
    scores=schemes(net[ids],E[ids],fs[ids])
    for method,z in scores.items():rows.append({'repeat':s['repeat'],'method':method,**evaluate(z,ids,te)})
    oldrow=oldmetrics[(oldmetrics.repeat==s['repeat'])&(oldmetrics.method=='Degree_normalized_neighbor')].iloc[0]
    for metric in ['AP','Recall@100','Recall@500','Recall@1000']:assert abs(rows[-4][metric]-oldrow[metric])<1e-12,(s['repeat'],metric)
    if s['repeat']%25==0:print('Fold evaluation',s['repeat'],'/100; v1 baseline agreement passed',flush=True)
metrics=pd.DataFrame(rows);save(metrics,OUT/'validation/per_repeat_metrics.csv')
summary=metrics.groupby('method')[['Recall@100','Recall@500','Recall@1000','AP']].agg(['mean','std'])
summary.columns=['_'.join(c) for c in summary.columns];summary=summary.reset_index();save(summary,OUT/'validation/summary_metrics.csv')
save(oldmetrics[oldmetrics.method.isin(['Random_ranking','Degree_ranking','Degree_matched_Degree_normalized_neighbor'])],OUT/'validation/reused_v1_baseline_metrics.csv')
means=metrics.groupby('method')[['Recall@100','Recall@500','Recall@1000','AP']].mean()
piv=metrics.pivot(index='repeat',columns='method',values='Recall@500')
decisions=[]
for m in ['NE','NF','NEF']:
    delta=piv[m]-piv.N
    tests={'R500_gain_ge_.02':bool(delta.mean()>=.02),'R500_win_fraction_ge_.60':bool((delta>1e-12).mean()>=.60),'AP_noninferior':bool(means.loc[m,'AP']>=means.loc['N','AP']),'R1000_noninferior':bool(means.loc[m,'Recall@1000']>=means.loc['N','Recall@1000']-.005)}
    decisions.append({'method':m,'eligible_for_adoption':m=='NF','mean_R500_gain':float(delta.mean()),'R500_win_fraction':float((delta>1e-12).mean()),'passes_performance_gate':all(tests.values()),**tests})
eligible=[r for r in decisions if r['eligible_for_adoption'] and r['passes_performance_gate']]
selected=eligible[0]['method'] if eligible else 'N'
decision={'selected_scheme':selected,'retained_v1_ranking':selected=='N','comparisons':decisions,'expression_schemes_exploratory_only':True,'independent_external_validation':False}
put(OUT/'validation/method_selection.json',json.dumps(decision,indent=2))

# Final network scores/ranks are read unchanged; only auxiliary evidence is newly calculated.
idx=np.array([ix[g] for g in alltab.gene_id_original]);net=alltab.association_score.to_numpy(float)
f=functional(ki)[idx];e=E[idx];ss=schemes(net,e,f)
out=alltab[['gene_id_original','gene_id_b73v5','mapping_status','mapping_source','association_score','rank_original_candidates','is_known_seed']].copy()
out=out.rename(columns={'association_score':'network_score','rank_original_candidates':'original_rank'})
out['expression_score']=e;out['function_score']=f
out['network_percentile']=percent(net);out['expression_percentile']=percent(e);out['function_percentile']=percent(f)
out['expression_available']=np.isfinite(e);out['function_available']=np.isfinite(f)
out['expression_grain_tissues_observed']=countg[idx];out['expression_background_tissues_observed']=countb[idx]
out['functional_feature_count']=np.diff(X.indptr)[idx]
out['network_source']='GSE199932_lowconf; cached v1 degree-normalized-neighbor all62 scores'
out['expression_source']=availability['expression_source'];out['expression_evidence_status']='exploratory_sample_independence_unverified'
out['function_source']='MaizeGDB B73v5 InterProScan + raw-crosschecked GO MF/CC IDs; no BP or descriptions'
for method,z in ss.items():
    out['score_'+method]=z;order=np.lexsort((out.gene_id_original.to_numpy(),-z));ranks=np.empty(len(out),int);ranks[order]=np.arange(1,len(out)+1);out['rank_'+method]=ranks
out['fusion_rank_NF']=out.rank_NF;out['selected_scheme']=selected;out['selected_score']=ss[selected];out['final_rank']=out['rank_'+selected]
out['score_type']='relative_association_not_probability';out['is_zero_network_score']=net==0
assert out.gene_id_original.is_unique and not out.is_known_seed.any() and np.isfinite(out.selected_score).all()
assert np.array_equal(out.rank_N.to_numpy(),out.original_rank.to_numpy())
out=out.sort_values('final_rank');save(out,OUT/'tables/kernel_candidates_all_evidence_reranking_v2.csv')
accepted=out[out.gene_id_b73v5.ne('')].copy();assert accepted.gene_id_b73v5.is_unique and len(accepted)==25229
accepted['rank_within_v5_subset']=np.arange(1,len(accepted)+1)
save(accepted,OUT/'tables/MaizeGene_kernel_candidates_v5_evidence_v2.csv')
for k in [100,500,1000]:
    save(accepted.head(k),OUT/'tables'/f'MaizeGene_kernel_Top{k}_v5_evidence_v2.csv')
    save(out.head(k),OUT/'tables'/f'kernel_Top{k}_all_original_ids_evidence_v2.csv')
save(out[out.gene_id_b73v5.eq('')],OUT/'tables/kernel_mapping_unresolved_v2.csv')
summarytext=summary.to_markdown(index=False) if False else summary.to_csv(index=False)
report=f'''# Kernel evidence reranking v2

Reused30904 nonseed candidates and original network scores, existing full graph and exact100 splits. No propagation, original model or old1000-fold experiment rerun. Only45-training-seed neighbor features were reconstructed for leakage-safe evaluation; baseline metrics matched saved v1 in every fold to1e-12. Final N scores and original ranks are unchanged.

Evidence availability: {json.dumps(availability,ensure_ascii=False,indent=2)}

Protocol and leakage controls: see audit/predeclared_protocol.json. Expression is exploratory because source/sample independence and source citation are not fully verified. Missing expression is not0. All expression evidence IDs match the ledger; existing native-v5 keys link exactly to reused strict mapping. Optional original-v4 metadata is not required when absent and is recorded as unverified. Explicit original-ID conflicts cause a stop, never silent deletion. Global tissue schema is23; individual genes may have fewer observed tissues. GO BP/unknown aspect and descriptions excluded; domain+MF/CC identifiers are one correlated functional block. Both functional IDF and centroid use only45 training seeds; test trait labels never enter features. The fixed annotation vocabulary is label-free. Current annotations lack time-stamped provenance, so absolute absence of retrospective curation bias cannot be certified. Test genes without auxiliary features remain in17-gene denominator. Unlabeled background is not a verified negative set; AP is retrieval AP, not biological precision.

Metric mean and SD (Recall fractions):
```
{summarytext}
```
Selection: {json.dumps(decision,ensure_ascii=False,indent=2)}

Selected scheme **{selected}**. Final candidate count30904; strict accepted v5 candidates{len(accepted)}. Nonzero original N candidates{int((net>0).sum())}; v5 nonzero N candidates{int((accepted.network_score>0).sum())}. All zero-N candidates retained and flagged. Missing E/F is neutral0.5 in fixed equal-percentile fusion; observations with0 similarity are not missing. No test-based weight tuning. Equal-block means are heuristic association scores, not calibrated probabilities. Correlated annotation redundancy and informative missingness are limitations.

Export ties: score descending, original ID ascending; fixedK. TopK_v5 files rank the mapped subset and may differ from the original-universe TopK. All seed62 genes excluded from final tables. rank_N is original network order; rank_NE/NF/NEF are exploratory comparisons; final_rank follows selected_scheme. Repeated splits share genes/training sets and provide internal comparative evidence, not100 independent tests or external causal validation. Original v1 random/degree/matched controls copied without rerunning. No website/server/Neo4j/jxcgj/flowering changes.
'''
put(OUT/'validation_summary.md',report)
put(OUT/'audit/environment.json',json.dumps({'python':sys.version,'executable':sys.executable,'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'platform':platform.platform(),'CPU_only':True},indent=2))
assert all(sha(Path(p))==h for p,h in hashes.items())
put(OUT/'audit/output_hashes.json',json.dumps({str(p.relative_to(OUT)):sha(p) for p in OUT.rglob('*') if p.is_file() and 'logs' not in p.parts},indent=2))
print(summary.to_string(index=False),flush=True);print(json.dumps(decision),flush=True)
print('COMPLETE candidates',len(out),'v5',len(accepted),'output',OUT,flush=True)
