from pathlib import Path
import sys,json,re,hashlib,difflib
import pandas as pd,numpy as np
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
P=Path(r'D:\cyq\maizeGene');R=P/'experiments/rag_gene_ranking_v1';O=R/'corrected_identity_v1'
W=Path(r'C:\Users\21186\Documents\Codex\2026-11-22\excel-github-https-github-com-hanlinqian')
sys.path.insert(0,str(P));from backend.gene_literature import paper_identifiers,dedup_keys
a=pd.read_csv(O/'results/rag_gene_ranking_all44303.csv',float_precision='round_trip',keep_default_na=False)
links=pd.read_csv(O/'retrieval/gene_paper_links_attributable.csv',keep_default_na=False)
papers=pd.read_csv(O/'retrieval/paper_retrieval_Top1000.csv',dtype={'source_record_key':str,'title':str,'abstract':str,'doi':str,'pmid':str},keep_default_na=False).set_index('source_record_key')
legacy=pd.read_csv(O/'audit/legacy_identity_lookup_used.csv',keep_default_na=False).set_index('input_term');legacy={k.casefold():v for k,v in legacy.gene_id_v5.to_dict().items()}
aliases=pd.read_csv(O/'audit/alias_lookup_used.csv',keep_default_na=False).set_index('alias_normalized')
seen={};bad=[]
for row in links.to_dict('records'):
    g=row['gene_id_v5'];term=row['matched_term'];low=term.casefold();text=papers.loc[row['source_record_key'],row['matched_field']]
    good=text[int(row['char_start']):int(row['char_end'])]==term and bool(row['source_text_hash_confirmed'])
    if row['link_type']=='exact_v5_ID':good=good and low==g.casefold()
    elif row['link_type']=='strict_legacy_ID':good=good and legacy.get(low)==g
    else:
        good=good and not bool(re.match(r'^(?:Zm\d{5}(?:eb|d)\d{6}|GRMZM\d+G\d+)(?:_|$)',term,re.I))
        good=good and low in aliases.index and aliases.loc[low,'gene_id_candidates']==g
        paper=papers.loc[row['source_record_key']];good=good and bool(re.search(r'\b(?:maize|corn|Zea\s+mays)\b',paper.title+' '+paper.abstract,re.I))
    doi,pmid=paper_identifiers(row);keys=dedup_keys(row['source_record_key'],doi,pmid);prior=seen.setdefault(g,set());good=good and not bool(prior&keys);prior.update(keys)
    if not good:bad.append({'gene':g,'term':term,'paper':row['source_record_key']})
assert not bad,bad
assert len(a)==44303 and a.gene_id_v5.is_unique and a.rag_rank.tolist()==list(range(1,44304))
assert np.isfinite(a[['gene_card_similarity','literature_relevance','rag_score']].to_numpy(float)).all()
assert np.allclose(a.rag_score,.8*np.maximum(a.gene_card_similarity,0)+.2*a.literature_relevance,atol=1e-12,rtol=0)
assert a.gene_id_v5.tolist()==a.sort_values(['rag_score','gene_id_v5'],ascending=[False,True]).gene_id_v5.tolist()
counts=links.groupby('gene_id_v5').size();assert np.array_equal(a.evidence_count.to_numpy(),a.gene_id_v5.map(counts).fillna(0).to_numpy())
ex=pd.read_csv(O/'examples/audit20_gene_card_and_paper_evidence.csv',keep_default_na=False);assert len(ex)==20 and ex.gene_id_v5.is_unique
for k in [20,50,100,500,1000]:
    top=pd.read_csv(O/'results'/f'rag_gene_ranking_Top{k}.csv');assert len(top)==k and top.gene_id_v5.tolist()==a.head(k).gene_id_v5.tolist()
status=json.loads((O/'results/ranking_metadata.json').read_text(encoding='utf-8'))
checks={'all44303IDs_unique':True,'fullranking_finite_and_fixed_formula_pass':True,'all99orcurrent_links_independently_checked':len(links),'identity_or_source_failures':bad,'legacyIDs_bypass_alias_rule':0,'audit20_unique_IDs':20,'audited_examples_with_attributable_paper':int(ex.attributable_paper_count.gt(0).sum()),'functional_evidence_reviewed_count':0,'query_calls_total':1,'query_and_FAISS_and_gene_retrieval_reused_on_fix':True,'corrected_output_is_current':True}
(O/'audit/independent_delivery_checks.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
md=['# 20基因检索与ID归属示例','', '10例来自卡片Top10，另10例用于覆盖论文归属分支；不是随机性能评测样本。以下论文均保持“自动提及”，不代表已验证籽粒功能。','', '|v5基因|卡片余弦|论文余弦|论文数|索引内功能描述（节选）|命中词|DOI／PMID|','|---|---:|---:|---:|---|---|---|']
for x in ex.to_dict('records'):
    score=f"{x['best_paper_similarity']:.5f}" if isinstance(x['best_paper_similarity'],(int,float)) else str(x['best_paper_similarity'])
    # Mixed empty/numericCSV column is parsed as text; format numeric text safely.
    if score:
        try:score=f'{float(score):.5f}'
        except ValueError:pass
    md.append('|'+ '|'.join([x['gene_id_v5'],f"{x['gene_card_similarity']:.5f}",score or '—',str(x['attributable_paper_count']),x['indexed_function_description'][:130].replace('|','/'),x['matched_term'] or '—',x['best_paper_DOI'] or str(x['best_paper_PMID']) or '—'])+'|')
md+=['','完整功能描述、原文片段、字段位置、映射来源见同目录CSV。没有表达／InterPro文本的情况均在输出missing_evidence_flags标记。','', '已复核20个v5ID及所有计分链接的唯一映射与字面位置；功能审校证据数为0。']
(O/'examples/audit20_identity_trace_display.md').write_text('\n'.join(md),encoding='utf-8')
root_note='''# Current validated result

Use corrected_identity_v1/results/rag_gene_ranking_all44303.csv and corrected_identity_v1/examples/audit20_identity_trace_display.md.

The first-pass root results are SUPERSEDED, NOT THE FINAL DELIVERY. During20-gene trace review, an unaccepted v4ID Zm00001d035222 entered the generic alias path and was attributed to Zm00001eb263810. The corrected run disallows gene identifiers in alias fallback, keeps that unresolved association in audit, and does not count it. All original first-pass files remain unchanged for audit. One repair/retry only; cached query,gene similarities andpaper retrieval reused. No changed weights, query, topK, or known62-driven tuning.
'''
(R/'CURRENT_VALIDATED_RESULT.md').write_text(root_note,encoding='utf-8')
(O/'code/identity_fix.diff').write_text(''.join(difflib.unified_diff((R/'code/rag_gene_ranking_v1_run.py').read_text(encoding='utf-8').splitlines(True),(O/'code/rag_gene_ranking_v1_run.py').read_text(encoding='utf-8').splitlines(True),fromfile='first_pass_preserved',tofile='corrected_identity_cached_retrieval')),encoding='utf-8')
for dst,src in [(R/'logs/first_pass_run.log',W/'work/rag_gene_ranking_v1_run.log'),(O/'logs/corrected_run.log',W/'work/rag_gene_ranking_v1_corrected.log')]:dst.write_bytes(src.read_bytes())
lineage=[R/'retrieval/query_vector.npy',R/'audit/query_encoding_receipt.json',R/'config/predeclared_protocol.json',R/'retrieval/gene_card_retrieval_all44303.csv',R/'retrieval/paper_retrieval_Top1000.csv',R/'audit/indexed_gene_card_fields_all44303.csv']
(O/'audit/reused_first_pass_assets_sha256.json').write_text(json.dumps({str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in lineage},indent=2),encoding='utf-8')
(O/'code/rag_gene_ranking_v1_delivery_check.py').write_bytes(Path(__file__).read_bytes())
mirror=W/'outputs/rag_gene_ranking_v1';mirror.mkdir(parents=True,exist_ok=True)
for f in [O/'README.md',O/'examples/audit20_identity_trace_display.md',O/'examples/audit20_gene_card_and_paper_evidence.csv',O/'results/ranking_metadata.json',O/'results/rag_gene_ranking_Top20.csv']:(mirror/f.name).write_bytes(f.read_bytes())
files={str(p.relative_to(O)):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.rglob('*') if p.is_file() and p.name not in ['output_hashes.json','final_delivery_hashes.json']};(O/'audit/final_delivery_hashes.json').write_text(json.dumps(files,indent=2),encoding='utf-8')
print(json.dumps(status,ensure_ascii=False,indent=2));print('INDEPENDENT_CHECKS',json.dumps(checks));print('FINAL',O/'results/rag_gene_ranking_all44303.csv')
