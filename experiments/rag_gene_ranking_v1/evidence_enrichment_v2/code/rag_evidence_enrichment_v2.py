from pathlib import Path
from collections import Counter,defaultdict
import sys,json,hashlib,re,ast
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
import numpy as np,pandas as pd
P=Path(r'D:\cyq\maizeGene');R=P/'experiments/rag_gene_ranking_v1';BASE=R/'corrected_identity_v1';O=R/'evidence_enrichment_v2'
for d in ['code','audit','evidence','scores_audit','id_alignment','examples']:(O/d).mkdir(parents=True,exist_ok=True)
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
put(O/'code/rag_evidence_enrichment_v2.py',Path(__file__).read_bytes())
baseline_path=BASE/'results/rag_gene_ranking_all44303.csv';baseline_hash=sha(baseline_path)
b=pd.read_csv(baseline_path,keep_default_na=False,float_precision='round_trip');ids=b.gene_id_v5.tolist();canon=set(ids);assert len(canon)==44303
domain_node=P/'data/maizegdb/core/nodes_protein_domain.csv';domain_edge=P/'data/maizegdb/relationships/edges_gene_domain.csv'
expression_file=P/'data/maizegdb/supplementary/expression/edges_gene_expression.csv';expression_nodes=P/'data/maizegdb/supplementary/expression/nodes_expression.csv'
inmroot=P/'experiments/multi_trait_prediction_v1/kernel_development_INM_v1'
inm_file=inmroot/'final_MaizeMine_mapping_20261125_v1/tables/kernel_all_candidates_MaizeMine_final.csv'
nf_file=inmroot/'kernel_evidence_reranking_v2/recovered_run_20261125_v3/tables/kernel_candidates_all_evidence_reranking_v2.csv'
source_index=Path(r'D:\cyq\1\plant-kg-audit-baseline-20260812\PlantKG-data\maizegdb\embeddings\graphrag_index.json')
inputs=[baseline_path,domain_node,domain_edge,expression_file,expression_nodes,inm_file,nf_file,source_index,BASE/'retrieval/gene_paper_links_attributable.csv',P/'backend/gene_literature_curated.json']
hashes={str(f):sha(f) for f in inputs};js(O/'audit/input_hashes.json',hashes)

# Source-node descriptions are recorded verbatim, not inferred protein functions.
dn=pd.read_csv(domain_node,keep_default_na=False);de=pd.read_csv(domain_edge,keep_default_na=False)
assert dn.id.is_unique
dom=de.merge(dn,left_on='end_id',right_on='id',how='left',validate='many_to_one',suffixes=('_edge','_node'),indicator=True)
assert dom['_merge'].eq('both').all() and dom.start_id.isin(canon).all()
assert dom.transcript_id.str.replace(r'_T\d+$','',regex=True).eq(dom.start_id).all()
dom=dom.drop(columns='_merge');dom['gene_id_v5']=dom.start_id
dom['has_InterPro_ID']=dom.end_id.str.fullmatch(r'IPR\d{6}');dom['interpro_id']=dom.end_id.where(dom.has_InterPro_ID,'')
dom['annotation_name']=dom['name'];dom['protein_domain_description']=dom['name']
dom['description_provenance']='verbatim existing ProteinDomain.name; no inferred function'
dom['annotation_type']=np.where(dom.has_InterPro_ID,'InterPro_integrated_entry','Pfam_signature_without_InterPro_ID')
dom['included_in_existing_gene_embedding']=False
save(O/'evidence/gene_protein_domain_records.csv',dom)
gd=dom.drop_duplicates(['gene_id_v5','end_id']);save(O/'evidence/gene_domain_entries_deduplicated.csv',gd)
domain_genes=set(dom.gene_id_v5);ipr_genes=set(dom.loc[dom.has_InterPro_ID,'gene_id_v5'])
print('Domain supplementation complete',len(domain_genes),'InterPro',len(ipr_genes),flush=True)

# Exact five developing-grain tissue/timepoint IDs; sparse unreported cells stayNaN.
tissues={'EXPR:Embryo 20 DAP':('Embryo',20,'embryo_20DAP_FPKM'),'EXPR:Embryo 38 DAP':('Embryo',38,'embryo_38DAP_FPKM'),'EXPR:Endosperm 12 DAP':('Endosperm',12,'endosperm_12DAP_FPKM'),'EXPR:Endosperm Crown 27 DAP':('Endosperm Crown',27,'endosperm_crown_27DAP_FPKM'),'EXPR:Pericarp/Aleurone 27 DAP':('Pericarp/Aleurone',27,'pericarp_aleurone_27DAP_FPKM')}
en=pd.read_csv(expression_nodes,keep_default_na=False);ex=pd.read_csv(expression_file,keep_default_na=False)
assert en.id.nunique()==23 and set(tissues)<=set(en.id) and ex.end_id.isin(en.id).all()
assert not ex.duplicated(['start_id','end_id']).any()
grain=ex[ex.end_id.isin(tissues)].copy();grain['FPKM']=pd.to_numeric(grain.value,errors='raise')
assert grain.start_id.isin(canon).all() and np.isfinite(grain.FPKM).all() and grain.FPKM.ge(0).all()
grain['gene_id_v5']=grain.start_id;grain['tissue']=grain.end_id.map(lambda x:tissues[x][0]);grain['timepoint_DAP']=grain.end_id.map(lambda x:tissues[x][1]);grain['unit']='FPKM'
grain['native_v5_key_status']='exact_current_B73v5_ID'
ledger=P/'data/maizegdb/supplementary/evidence/nodes_evidence.source.csv';meta=[];needed=set(grain.evidence_id)
for ch in pd.read_csv(ledger,usecols=['id','original_record_id','original_payload_uri','note'],dtype=str,keep_default_na=False,chunksize=100000):meta.append(ch[ch.id.isin(needed)])
meta=pd.concat(meta,ignore_index=True).fillna('');assert meta.id.is_unique
grain=grain.merge(meta,left_on='evidence_id',right_on='id',how='left',validate='many_to_one',indicator=True)
assert grain['_merge'].eq('both').all();grain=grain.drop(columns='_merge').fillna({'original_record_id':'','original_payload_uri':'','note':''})
legacy=pd.read_csv(BASE/'audit/legacy_identity_lookup_used.csv',keep_default_na=False);lm=dict(zip(legacy.input_term,legacy.gene_id_v5))
origin=grain.original_record_id.map(lm);has=grain.original_record_id.ne('')
grain['upstream_origin_status']=np.select([~has,has&origin.isna(),has&origin.eq(grain.gene_id_v5)],['optional_original_ID_absent','original_ID_mapping_unresolved','strict_original_ID_confirmed'],default='original_ID_conflict_needs_review')
grain['unit_provenance']='FPKM recorded in source expression ledger/atlas; individual six-field ledger rows may omit source metadata'
save(O/'evidence/grain_expression_observed_FPKM_long.csv',grain)
wide=grain.pivot(index='gene_id_v5',columns='end_id',values='FPKM').reindex(index=ids,columns=list(tissues));wide.columns=[tissues[t][2] for t in tissues]
observed=wide.notna().sum(axis=1);expr_genes=set(wide.index[observed>0]);wide['observed_grain_tissues']=observed;wide['missing_grain_tissues']=5-observed
save(O/'evidence/grain_expression_FPKM_wide_all44303.csv',wide.reset_index())
tissue_stats=[{'tissue_ID':t,'tissue':v[0],'DAP':v[1],'unit':'FPKM','observed_genes':int(grain.end_id.eq(t).sum()),'missing_genes':44303-int(grain.end_id.eq(t).sum())} for t,v in tissues.items()]
save(O/'evidence/grain_expression_coverage_by_tissue.csv',pd.DataFrame(tissue_stats))
print('Grain expression complete',len(expr_genes),'genes',len(grain),'observations',flush=True)

# Preserve all prior literal links as unreviewed. Text cues NEVER upgrade evidence.
links=pd.read_csv(BASE/'retrieval/gene_paper_links_attributable.csv',keep_default_na=False)
links['review_status']='unreviewed';links['reviewed_functional_association']=False;links['reviewed_experimental_validation']=False
def cue(text):
 if re.search(r'overexpress|knock.?out|loss.of.function|CRISPR|complementation|mutant|frame.?shift',text,re.I):return 'experiment_wording_candidate_requires_review'
 if re.search(r'regulat|control|associat|affect|required|interact',text,re.I):return 'functional_wording_candidate_requires_review'
 return 'ordinary_mention_no_function_inference'
links['textual_cue_only']=links.source_snippet.map(cue);links['trusted_evidence_class']='automatic_mention_only'
save(O/'evidence/literature_links_review_state.csv',links)
curated=json.loads((P/'backend/gene_literature_curated.json').read_text(encoding='utf-8-sig'));reviewed=sum(len(c.get('verified_evidence',[])) for c in curated.values());assert reviewed==0
paper_meta=pd.read_csv(P/'embeddings/literature-full-v1/faiss/papers_index.csv',dtype=str,keep_default_na=False)
pmid_rows=defaultdict(list)
for row in paper_meta.to_dict('records'):
 if row['pmid']:pmid_rows[row['pmid']].append(row)
# Reuse existing pure streaming reader; no execution of old ranking/inference code.
tree=ast.parse((R/'code/rag_gene_ranking_v1_run.py').read_text(encoding='utf-8-sig'));defs=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name=='existing_documents'];assert len(defs)==1
exec(compile(ast.Module(body=defs,type_ignores=[]),'existing_card_stream_reader','exec'),globals())
refs=[];id_order=[]
for doc in existing_documents(source_index):
 g=doc['geneId'];id_order.append(g)
 for line in doc['text'].splitlines():
  if not line.startswith('PubMed literature includes:'):continue
  seen=set()
  for match in re.finditer(r'PMID:(\d+)\s*(.*?)(?=;\s*PMID:|$)',line):
   pmid=match.group(1)
   if pmid in seen:continue
   seen.add(pmid);records=pmid_rows.get(pmid,[])
   refs.append({'gene_id_v5':g,'pmid':pmid,'card_reference_text':match.group(2).strip(),'present_in_literature_index':bool(records),'index_record_count':len(records),'literature_index_record_keys':'|'.join(r['source_record_key'] for r in records),'association_class':'gene_card_bibliographic_reference_only_not_functional_evidence','review_status':'unreviewed'})
assert set(id_order)==canon and len(id_order)==44303
refs=pd.DataFrame(refs);save(O/'evidence/gene_card_PMID_references_unreviewed.csv',refs)
pmid_summary=refs.groupby('pmid').agg(gene_cards=('gene_id_v5','nunique'),title_sample=('card_reference_text','first'),present_in_index=('present_in_literature_index','first')).sort_values(['gene_cards','pmid'],ascending=[False,True]).reset_index()
save(O/'evidence/common_PMID_references_by_gene_count.csv',pmid_summary)
refgenes=set(refs.gene_id_v5);refindexgenes=set(refs.loc[refs.present_in_literature_index,'gene_id_v5'])
print('Literature provenance audit complete; no evidence upgrades',flush=True)

# Diagnostic only: compare existing RAG rank with existing card-only rank.
sc=b[['gene_id_v5','gene_card_similarity','literature_relevance','evidence_count','rag_score','rag_rank','gene_card_rank']].copy()
sc['has_attributable_paper']=sc.evidence_count.gt(0);sc['weighted_card']=.8*np.maximum(sc.gene_card_similarity,0);sc['weighted_literature']=.2*sc.literature_relevance
assert np.allclose(sc.weighted_card+sc.weighted_literature,sc.rag_score,atol=1e-12,rtol=0)
sc['rank_gain_relative_to_existing_card_rank']=sc.gene_card_rank-sc.rag_rank
save(O/'scores_audit/existing_rank_literature_zero_effect.csv',sc)
stats=[]
for label,x in [('all44303',sc),('paper_attributed89',sc[sc.has_attributable_paper]),('no_paper',sc[~sc.has_attributable_paper])]:
 for col in ['gene_card_similarity','literature_relevance','weighted_card','weighted_literature','rag_score','rank_gain_relative_to_existing_card_rank']:
  z=x[col];stats.append({'group':label,'variable':col,'n':len(z),'min':z.min(),'p25':z.quantile(.25),'median':z.median(),'mean':z.mean(),'p75':z.quantile(.75),'max':z.max(),'std':z.std()})
save(O/'scores_audit/actual_score_ranges_and_rank_effect.csv',pd.DataFrame(stats))
heads=[]
for k in [20,50,100,500,1000]:
 r=sc[sc.rag_rank<=k];c=sc[sc.gene_card_rank<=k]
 heads.append({'K':k,'RAG_TopK_paper_genes':int(r.has_attributable_paper.sum()),'card_TopK_paper_genes':int(c.has_attributable_paper.sum()),'RAG_vs_card_TopK_overlap':len(set(r.gene_id_v5)&set(c.gene_id_v5))})
save(O/'scores_audit/existing_TopK_paper_coverage.csv',pd.DataFrame(heads))
paper_group=sc[sc.has_attributable_paper];nopaper=sc[~sc.has_attributable_paper]
score_audit={'normalization':'Query/document vectors L2-normalized, then cosine; raw cosine scores NOT percentile/minmax/zscore normalized. Negative cosine clipped0 in fixed score (actual cardnegative count0).','weights':[.8,.2],'missing_literature_zero_semantics':'No attributable paper in fixedTop1000, NOT negative biology; numerically gives no literature bonus','paper_gene_rank_gain_median':paper_group.rank_gain_relative_to_existing_card_rank.median(),'paper_gene_rank_gain_mean':paper_group.rank_gain_relative_to_existing_card_rank.mean(),'no_paper_rank_loss_median':(-nopaper.rank_gain_relative_to_existing_card_rank).median(),'no_paper_rank_loss_max':(-nopaper.rank_gain_relative_to_existing_card_rank).max(),'mean_literature_bonus_for_paper_genes':paper_group.weighted_literature.mean(),'weighted_card_std':sc.weighted_card.std(),'mean_bonus_to_card_std_ratio':paper_group.weighted_literature.mean()/sc.weighted_card.std(),'TopK':heads,'no_weight_tuning_or_new_prediction_rank':True}
js(O/'scores_audit/score_diagnosis.json',score_audit)

# Align existing accepted identities; do not reconstruct ambiguous mappings or fuse scores.
inm=pd.read_csv(inm_file,keep_default_na=False,float_precision='round_trip');mapped=inm[inm.gene_id_b73v5.ne('')].copy();unresolved=inm[inm.gene_id_b73v5.eq('')].copy()
assert len(inm)==30904 and mapped.gene_id_b73v5.is_unique
nf=pd.read_csv(nf_file,keep_default_na=False,float_precision='round_trip');mapped=mapped.merge(nf[['gene_id_original','rank_NF','score_NF']],on='gene_id_original',validate='one_to_one')
mapped_set=set(mapped.gene_id_b73v5);common=canon&mapped_set;rag_only=canon-mapped_set;inm_only=mapped_set-canon
align=mapped[['gene_id_original','gene_id_b73v5','association_score','rank_original_candidates','mapping_status','mapping_source','rank_NF','score_NF']].rename(columns={'gene_id_b73v5':'gene_id_v5','association_score':'inm_original_N_score','rank_original_candidates':'inm_original_N_rank','rank_NF':'inm_existing_NF_rank','score_NF':'inm_existing_NF_score'})
unified=pd.DataFrame({'gene_id_v5':sorted(canon|mapped_set)}).merge(align,on='gene_id_v5',how='left',validate='one_to_one').merge(b[['gene_id_v5','rag_score','rag_rank']].rename(columns={'rag_score':'existing_rag_score','rag_rank':'existing_rag_rank'}),on='gene_id_v5',how='left',validate='one_to_one')
unified['RAG_present']=unified.gene_id_v5.isin(canon);unified['INM_strict_mapped_present']=unified.gene_id_v5.isin(mapped_set)
save(O/'id_alignment/unified_v5_identity_table_no_fusion.csv',unified)
save(O/'id_alignment/RAG_INM_strict_intersection.csv',unified[unified.gene_id_v5.isin(common)])
save(O/'id_alignment/RAG_only.csv',unified[unified.gene_id_v5.isin(rag_only)]);save(O/'id_alignment/INM_strict_only.csv',unified[unified.gene_id_v5.isin(inm_only)]);save(O/'id_alignment/INM_original_candidates_mapping_unresolved.csv',unresolved)

# Append evidence availability to a new catalog; preserve original scores/ranks verbatim.
catalog=b.copy();dg=gd.groupby('gene_id_v5').size();ig=gd[gd.has_InterPro_ID].groupby('gene_id_v5').size();rg=refs.groupby('gene_id_v5').size()
catalog['structured_domain_entries']=catalog.gene_id_v5.map(dg).fillna(0).astype(int);catalog['structured_InterPro_entries']=catalog.gene_id_v5.map(ig).fillna(0).astype(int)
catalog['grain_tissues_observed']=catalog.gene_id_v5.map(observed).astype(int);catalog['grain_tissues_missing']=5-catalog.grain_tissues_observed
catalog['card_PMID_reference_count']=catalog.gene_id_v5.map(rg).fillna(0).astype(int);catalog['new_structured_evidence_encoded_in_old_vectors']=False
save(O/'evidence/gene_evidence_catalog_all44303_baseline_rank_unchanged.csv',catalog)
examples=pd.read_csv(BASE/'examples/audit20_gene_card_and_paper_evidence.csv',keep_default_na=False);example_rows=[];md=['# 20基因新增证据与ID来源抽查','','同前一阶段20例；没有重新选择已知阳性。FPKM空缺写NA，不补0。文献类型均保留未审校标记。','','|v5基因|InterPro／Pfam条目|籽粒5时点FPKM（胚20/38、胚乳12、胚乳冠27、果皮糊粉27）|自动论文数|ID核对|','|---|---|---|---:|---|']
for g in examples.gene_id_v5:
 d=gd[gd.gene_id_v5.eq(g)];e=grain[grain.gene_id_v5.eq(g)];ls=links[links.gene_id_v5.eq(g)];vals=[wide.loc[g,t[2]] for t in tissues.values()]
 row={'gene_id_v5':g,'canonical_ID_confirmed':g in canon,'domain_transcript_gene_ID_confirmed':bool(d.transcript_id.str.replace(r'_T\d+$','',regex=True).eq(g).all()),'domain_IDs':'|'.join(d.end_id),'domain_names':'|'.join(d.annotation_name),'expression_unit':'FPKM','expression_tissue_IDs':'|'.join(e.end_id),'expression_upstream_origin_statuses':'|'.join(sorted(set(e.upstream_origin_status))),'attributable_automatic_papers':len(ls),'reviewed_functional_associations':0,'reviewed_experiments':0,'domain_source':str(domain_edge),'expression_source':str(expression_file),'literature_source':str(BASE/'retrieval/gene_paper_links_attributable.csv')}
 row.update({t[2]:wide.loc[g,t[2]] for t in tissues.values()});example_rows.append(row)
 md.append('|'+ '|'.join([g,'; '.join((d.end_id+' '+d.annotation_name).head(2)).replace('|','/'),' / '.join('NA' if pd.isna(v) else f'{v:g}' for v in vals),str(len(ls)),'v5与关系端点一致'])+'|')
save(O/'examples/audit20_enriched_evidence_sources.csv',pd.DataFrame(example_rows));put(O/'examples/audit20_enriched_evidence.md','\n'.join(md))
assert all(x['canonical_ID_confirmed'] and x['domain_transcript_gene_ID_confirmed'] for x in example_rows)
coverage={'RAG_genes':44303,'domain_or_family_genes':len(domain_genes),'InterPro_ID_genes':len(ipr_genes),'Pfam_only_no_InterPro_ID_genes':len(domain_genes-ipr_genes),'gene_domain_unique_pairs':len(gd),'domain_transcript_records':len(dom),'grain_expression_any_gene':len(expr_genes),'grain_expression_all5_gene':int(observed.eq(5).sum()),'grain_observations':len(grain),'grain_missing_cells':int(wide.iloc[:,:5].isna().sum().sum()),'reported_zero_FPKM_cells':int(grain.FPKM.eq(0).sum()),'tissue_coverage':tissue_stats,'expression_origin_status_counts':grain.upstream_origin_status.value_counts().to_dict(),'indexed_GO_text_genes':30337,'indexed_expression_any_tissue_text_genes':30485,'indexed_InterPro_text_genes':0,'card_PMID_reference_genes':len(refgenes),'card_PMID_gene_pairs':len(refs),'card_PMID_reference_genes_with_publication_in_index':len(refindexgenes),'current_query_automatic_paper_genes':links.gene_id_v5.nunique(),'current_query_automatic_gene_paper_links':len(links),'text_cues_NOT_reviewed_evidence':links.textual_cue_only.value_counts().to_dict(),'reviewed_functional_association_genes':0,'reviewed_experimental_validation_genes':0,'InterPro_not_newly_encoded':True,'fusion_IDs':{'strict_intersection':len(common),'RAG_only':len(rag_only),'INM_strict_only':len(inm_only),'INM_original_unresolved':len(unresolved),'intersection_nonzero_original_N_score':int(mapped[mapped.gene_id_b73v5.isin(common)].association_score.gt(0).sum()),'intersection_zero_original_N_score':int(mapped[mapped.gene_id_b73v5.isin(common)].association_score.eq(0).sum()),'unresolved_status_counts':unresolved.mapping_status.value_counts().to_dict()},'no_fusion_ranking_computed':True,'baseline_rank_unchanged':True}
js(O/'coverage_summary.json',coverage)
assert sha(baseline_path)==baseline_hash and all(sha(Path(p))==h for p,h in hashes.items())
report='# RAG evidence enrichment v2\n\n'+json.dumps(clean(coverage),ensure_ascii=False,indent=2)+'\n\nScore diagnosis:\n'+json.dumps(clean(score_audit),ensure_ascii=False,indent=2)+'\n\nDescriptions are verbatim existing annotation names, not inferred biochemical mechanisms; nonintegratedPfam records do not receive inventedInterProIDs. Grain expression covers5available developing-grain tissue/timepoints in the23tissue atlas. Missing FPKM staysNaN; nativev5keys checked, optional upstreamv4metadata explicitly marked absent/unresolved/conflict. TimepointDAPandFPKM preserved. Expression-unit provenance comes from source atlas ledger, not aTPMconversion.\n\nGene-cardPMIDreferences are bibliography, not proof of gene-specific function. Many references are shared among numerousgenes; commonreference table retained. Existing99literalpaperlinks remain unreviewed; experiment/function keywords are review-priority cues only, not evidence upgrades. No new paper search,embedding,inference,LLMreview,weightfit,or62-positive-basedtuning. No statement of reviewed functional/experimental evidence beyond existing curatedrecords (0).\n\nScoreaudit uses only existing card/rag ranks, no alternatepredictionrank. Fixed0.8/0.2weights are on rawcosines, not calibratedrelativeevidence strengths; no-paper0isabsenceofretrieval andgivesasystematicbonusonlyto89attributedgenes.\n\nUnifiedIDs useexistingstrictMaizeMineacceptedmapping only. ZerooriginalonehopNscoresareexplicitlydistinguished fromnonzero; existingNFrank retained asmetadata, not recalculated. No force-mapping of5675unresolvedcandidates; RAG-only IDs kept. No fusedscore/rank created.\n\nAllpreviousinputhashesunchanged. BaselineRAGvectorsandrankings unchanged; newlystructuredInterPro/grain data were NOT encoded into oldvectors.20exampleIDsreuseprioraudit,notknown62selection. Seeexamples/,scores_audit/,evidence/,id_alignment/.\n'
put(O/'README.md',report);js(O/'audit/output_hashes.json',{str(p.relative_to(O)):sha(p) for p in O.rglob('*') if p.is_file() and p.name!='output_hashes.json'})
print(json.dumps(clean(coverage),ensure_ascii=False,indent=2),flush=True);print('SCORE_DIAGNOSIS',json.dumps(clean(score_audit),ensure_ascii=False),flush=True);print('COMMON_REFERENCES',pmid_summary.head(5).to_json(orient='records',force_ascii=False),flush=True);print('COMPLETE',O,flush=True)
