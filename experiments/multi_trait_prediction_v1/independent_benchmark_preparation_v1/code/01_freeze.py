from registry_io import *
import urllib.request,xml.etree.ElementTree as ET
assert json.loads((H/'audit/final_independent_validation.json').read_text(encoding='utf-8'))['status']=='PASS'
oldmanifest=json.loads((H/'audit/output_hashes.json').read_text(encoding='utf-8'));assert all(sha(H/p)==h for p,h in oldmanifest.items())
inputmanifest=json.loads((H/'audit/input_hashes_before.json').read_text(encoding='utf-8'));cachemanifest=json.loads((H/'audit/04_cache_input_hashes_before.json').read_text(encoding='utf-8'));assert all(sha(p)==h for p,h in {**inputmanifest,**cachemanifest}.items())
paths={H/'issue_resolution_summary.md',H/'issue_resolution_summary.csv',H/'01_cleaned_summary.csv',H/'01_quality_validation.json',H/'audit/final_independent_validation.json',H/'02_kernel_id_audit.csv',H/'02_tbn_id_audit.csv',H/'03_coverage_bias.csv',H/'03_ablation_summary.md',H/'04_positive_gene_diagnostics.csv',H/'audit/output_hashes.json',K/'final_MaizeMine_mapping_20261125_v1/tables/kernel_all_candidates_MaizeMine_final.csv',K/'candidate_ranking_20261125_v1/cache/full_binary_undirected_no_selfloops.npz',K/'candidate_ranking_20261125_v1/cache/node_order.txt',K/'inputs/62kernel.txt',K/'inputs/GSE199932_edge-slimio-lowconf.txt.gz',M/'tassel_branch_number_INM_v1/inputs/tbn-traingene-57pos+63neg.txt',M/'tassel_branch_number_INM_v1/audit/official_source_receipt.json',M/'kernel_rag_inm_fusion_v1/results/fusion_main_A50_N50_k60_zero_tied_all25229.csv',R/'rag_gene_ranking_v2/results/A0_A1_all44303.csv',M/'tassel_branch_number_RAG_v1/results/TBN_RAG_A0_A1_all44303.csv',M/'tassel_branch_number_RAG_INM_fusion_v1/results/TBN_RAG_INM_fusion_all_common.csv',P/'embeddings/maize-gene-emb-768-full/maize_gene_emb.npy',P/'embeddings/maize-gene-emb-768-full/manifest.json',P/'embeddings/literature-full-v1/faiss/index.faiss',P/'embeddings/literature-full-v1/faiss/manifest.json'}
paths.update(Path(p) for p in inputmanifest);paths.update(Path(p) for p in cachemanifest)
manifest=[{'absolute_path':str(p),'bytes':p.stat().st_size,'sha256':sha(p),'frozen_role':'historical_baseline_readonly'} for p in sorted(paths)];write(O/'baseline_freeze_manifest.csv',manifest)
js(O/'audit/01_baseline_freeze_validation.json',{'status':'PASS','previous_independent_validation':'PASS','historical_output_manifest_all_match':True,'previous129_monitored_inputs_all_match':True,'frozen_key_files':len(manifest),'new_models_or_retrieval_runs':False})
# One bounded official OAarticleXML request to obtain SupplementaryData11 link, no retries/downloadofdatabases.
url='https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10460418/fullTextXML';dst=O/'references/TBN_QTG_Miner_author_article.xml'
try:
 if dst.exists():b=dst.read_bytes()
 else:
  req=urllib.request.Request(url,headers={'User-Agent':'MaizeGene-evidence-audit/1.0'})
  with urllib.request.urlopen(req,timeout=30) as f:b=f.read(2000001)
  assert len(b)<=2000000 and ET.fromstring(b).tag.endswith('article');put(dst,b)
 root=ET.fromstring(b);assets=[]
 for elem in root.iter():
  if elem.tag.endswith('supplementary-material'):
   text=' '.join(elem.itertext());links=[v for n in elem.iter() for k,v in n.attrib.items() if k.endswith('href')];assets.append({'id':elem.attrib.get('id',''),'text':text,'links':links})
 js(O/'references/TBN_supplementary_asset_links.json',assets);js(O/'references/TBN_article_receipt.json',{'status':'SUCCESS','url':url,'bytes':len(b),'sha256':sha(dst),'attempts':1})
 print('ARTICLE_XML_OK',len(b),'ASSETS',json.dumps(assets,ensure_ascii=False)[:9000],flush=True)
except Exception as e:
 js(O/'references/TBN_article_receipt.json',{'status':'BLOCKED','url':url,'attempts':1,'error':str(e),'fallback':'localexplicitcitations only; no inventedgeneprovenance'});print('ARTICLE_XML_BLOCKED',repr(e),flush=True)
print('BASELINE_FROZEN',len(manifest),flush=True)
