"""Validate and reuse the published SD implementation, matrix and historical scores."""
import csv,json,re,sys,hashlib,urllib.request,xml.etree.ElementTree as ET
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.stats import rankdata
P=Path(r'D:\cyq\maizeGene');E=P/'experiments';H=E/'multi_trait_prediction_v1';O=Path(__file__).resolve().parents[1]
T=H/'tassel_branch_number_INM_v1';PREV=E/'maizenetome_function_prediction_reproduction_v1';V2=E/'rag_multitrait_optimization_v2'
NET=H/'kernel_development_INM_v1/candidate_ranking_20261125_v1/cache'
COMMIT='a1ba9a2a0668c56d477d295c660b4a66ef64da57'
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def read(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(name,rows):
 rows=list(rows);fields=list(dict.fromkeys(k for r in rows for k in r))
 with (O/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fields);w.writeheader()
  for r in rows:w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else 'NA' if v is None else v for k,v in r.items()})
def js(name,x):(O/name).write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def main():
 manifest=[]
 def reg(path,role,url=''):
  path=Path(path);manifest.append(dict(path=str(path),role=role,url=url,bytes=path.stat().st_size,sha256=sha(path)))
 expected={'README.md':'b9b2e8011a120f5b34aa458fe13ecf6282e5e74e','sd.pl':'f53d4cfae5c4822ffe09c64a8bdbad52df3c7d07','selectTBNsd.pl':'70207dc80245789b267a73f4709ce3e6a08a8c15','sd-slimiolow-57tbnposgenes.txt':'c40f77ffb80e8239980d793d8a00e33817e1c7b7','tbn-traingene-57pos+63neg.txt':'2b330096a7933f6c42b6bde09e16a7feaf4f5857','tbnresult_57pos_weight_1_0.01.txt':'ebd6edea502737b1d35993abf1f479c57eae6ea0'}
 for name,digest in expected.items():
  path=T/('original_code' if name.endswith('.pl') or name=='README.md' else 'inputs')/name
  b=path.read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==digest,(name,'Git blob mismatch')
  reg(path,'author original exact blob '+digest,'https://raw.githubusercontent.com/hanlinqian/TBNnetwork/'+COMMIT+'/'+name)
 for path,role in [(T/'audit/author_method_reproduction.json','prior exact reproduction'),(T/'results/TBN_all30966_network_and_LR.csv','historical all-node SD scores'),(NET/'node_order.txt','original graph node order'),(NET/'full_binary_undirected_no_selfloops.npz','original undirected unweighted full lowconf topology'),(PREV/'cache/strict_identity.json','latest three-source strict mapping'),(PREV/'cache/functional_knowledge.json','frozen functional knowledge and aliases'),(PREV/'integration_api.py','previous seed lookup API'),(E/'maize_multitrait_v0_3/gene_registry.csv','full44303 and B73v5 coordinates'),(V2/'frozen_protocol_folds.json','174 frozen folds'),(V2/'per_fold_metrics.csv','historical baseline metrics'),(V2/'positive_rank_bounds.csv','historical baseline rank bounds'),(E/'rag_chunking_ablation_v1/formal_evaluation_v1/fixed_branches.py','actual historical INM algorithm/version'),(P/'collaboration/MaizeGene_24Traits_Prediction_Base_v1/data/id_mapping/strict_common_identity_25289.csv','historical candidate universe and identity')]:reg(path,role)
 with (T/'inputs/sd-slimiolow-57tbnposgenes.txt').open(encoding='utf-8-sig',newline='') as f:
  reader=csv.reader(f,delimiter='\t');columns=next(reader)[1:];rr=list(reader)
 nodes=[r[0] for r in rr];d=np.asarray([r[1:] for r in rr],dtype=np.int32)
 assert d.shape==(30966,57) and len(set(nodes))==30966
 assert (NET/'node_order.txt').read_text(encoding='utf-8-sig').splitlines()==nodes
 with (T/'inputs/tbn-traingene-57pos+63neg.txt').open(encoding='utf-8-sig') as f:labels={r[1]:int(r[0]) for r in csv.reader(f,delimiter='\t')}
 assert Counter(labels.values())=={1:57,0:63} and set(columns)=={g for g,y in labels.items() if y==1}
 n1=(d==1).sum(axis=1);n2=(d==2).sum(axis=1);q=100*n1+n2;score=q/100
 with (T/'inputs/tbnresult_57pos_weight_1_0.01.txt').open(encoding='utf-8-sig') as f:author={r[0]:(float(r[1]),r[2]) for r in csv.reader(f,delimiter='\t')}
 hist={r['gene_id_v4']:float(r['original_network_score']) for r in read(T/'results/TBN_all30966_network_and_LR.csv')}
 assert set(author)==set(hist)==set(nodes)
 lo=rankdata(-q,method='min').astype(int);hi=rankdata(-q,method='max').astype(int);checks=[]
 for i,g in enumerate(nodes):
  a,y=author[g];error=abs(score[i]-a);he=abs(score[i]-hist[g]);assert error<1e-12 and he<1e-12
  assert int(round(a*100))==int(q[i])
  checks.append(dict(original_row=i+1,original_gene_id=g,N1=int(n1[i]),N2=int(n2[i]),score=float(score[i]),author_score=a,historical_score=hist[g],author_abs_error=error,historical_abs_error=he,rank_min=int(lo[i]),rank_max=int(hi[i]),author_label=y,verification='MATCH'))
 save('original_score_verification.csv',checks)
 for j,g in enumerate(columns):
  path=O/'cache'/f'distance_{g}.npy'
  if not path.exists():np.save(path,np.minimum(d[:,j],3).astype(np.uint8))
 js('sources/original_verification.json',{'status':'EXACT_PUBLISHED_SCORE_MATCH','rows':len(nodes),'distance_columns':57,'positive':57,'weak_control':63,'source_commit':COMMIT,'max_author_error':max(r['author_abs_error'] for r in checks),'max_historical_error':max(r['historical_abs_error'] for r in checks),'tie_rule':'exact integer hundredths100*N1+N2; no ordering within score tie','prior_graph_BFS_check':'three complete columns matched in prior author_method_reproduction.json; same graph/node order reused'})
 # Fetch only the paper, not a new literature collection; failure is nonblocking.
 url='https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10460418/fullTextXML';xml=O/'sources/QTG_Miner_article.xml'
 try:
  if not xml.exists():
   with urllib.request.urlopen(url,timeout=25) as response:xml.write_bytes(response.read())
  root=ET.parse(xml).getroot();reg(xml,'QTG-Miner full paper',url)
  text='\n'.join(' '.join(x.itertext()) for x in root.iter() if x.tag in ('title','p'))
  (O/'sources/QTG_Miner_article_text.txt').write_text(text,encoding='utf-8')
  snippets=[line for line in text.splitlines() if any(k in line.lower() for k in ['0.01','training','80%','auc','negative genes','layer distance',' sd '])]
  (O/'sources/author_evaluation_excerpts.txt').write_text('\n\n'.join(snippets),encoding='utf-8')
  js('sources/paper_access.json',{'status':'FOUND','url':url,'bytes':xml.stat().st_size})
 except Exception as exc:js('sources/paper_access.json',{'status':'BLOCKED','url':url,'error':repr(exc)})
 save('source_manifest.csv',manifest)
 for r in manifest:assert sha(r['path'])==r['sha256']
 print('PREPARED: author and historical30966 scores identical; max error',max(r['author_abs_error'] for r in checks),flush=True)
if __name__=='__main__':main()
