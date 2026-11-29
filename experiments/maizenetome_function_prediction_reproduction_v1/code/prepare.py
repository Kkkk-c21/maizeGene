"""Restore author inputs, audit sources and build sparse read-only adapters."""
import csv,json,sys,re,gzip,logging,urllib.request,hashlib,time,importlib.util
from pathlib import Path
from array import array
from collections import Counter,defaultdict
import numpy as np
P=Path(r'D:\cyq\maizeGene');O=Path(__file__).resolve().parents[1];E=P/'experiments';H=E/'multi_trait_prediction_v1'
OLD=E/'maizenetome_v5_transfer';S=OLD/'source_snapshots';F=H/'flowering_reproduction';V=E/'maize_multitrait_v0_3'
COMMIT='4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb'
GIT='https://raw.githubusercontent.com/hanlinqian/IntegrativeNetworkMap/'+COMMIT+'/'
GEO='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE199nnn/GSE199932/suppl/'
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def read(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(name,rows):
 rows=list(rows);fields=list(dict.fromkeys(k for r in rows for k in r))
 with (O/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fields);w.writeheader()
  for row in rows:w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else 'NA' if v is None else v for k,v in row.items()})
def js(name,data):(O/name).write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def normalize(s):return re.sub(r'[^a-z0-9\u4e00-\u9fff]+',' ',s.casefold()).strip()

def main():
 manifest=[]
 def reg(p,kind,url='',version='NA',note=''):
  p=Path(p);r=dict(path=str(p),kind=kind,url=url,version=version,exists=p.exists(),notes=note)
  if p.exists() and p.is_file():r.update(bytes=p.stat().st_size,sha256=sha(p))
  manifest.append(r);return p
 tree=json.loads((O/'sources/repository_tree.json').read_text(encoding='utf-8'))
 # Recover exact line endings using the Git blob hash; never guess scientific data.
 for x in tree['tree']:
  p=O/'sources'/Path(x['path']).name
  if x['type']!='blob' or not p.exists():continue
  data=p.read_bytes();opts=[data,data[:-1],data.replace(b'\r\n',b'\n'),data.replace(b'\r\n',b'\n').replace(b'\n',b'\r\n')]
  opts+=[a[:-1] for a in opts]+[a[:-2] for a in opts]
  match=next((a for a in opts if hashlib.sha1(b'blob '+str(len(a)).encode()+b'\0'+a).hexdigest()==x['sha']),None)
  if match is None:raise ValueError('Cannot recover exact author bytes: '+str(p))
  if data!=match:p.write_bytes(match)
  reg(p,'author code/module',GIT+x['path'],COMMIT,'Exact Git blob SHA '+x['sha'])
 reg(O/'sources/repository_tree.json','author full public tree','https://api.github.com/repos/hanlinqian/IntegrativeNetworkMap/git/trees/INM?recursive=1',COMMIT)
 for p,kind,url in [(S/'publisher_cdn_probe.pdf','MaizeNetome supplement','https://ars.els-cdn.com/content/image/1-s2.0-S1674205223002186-mmc1.pdf'),
  (S/'wayback_help.html','website help','https://web.archive.org/web/20240917211510/http://minteractome.ncpgr.cn/help.php'),
  (S/'wayback_qtg_form.html','QTG form','https://web.archive.org/web/20240917230600/http://minteractome.ncpgr.cn/qtgfinder.php'),
  (OLD/'author_public_records.json','published result tables','https://doi.org/10.1016/j.molp.2023.08.002'),
  (OLD/'source_manifest.csv','prior source audit',''),(OLD/'independent_verification.json','prior validation',''),
  (OLD/'audit_transfer.py','prior three-source ID audit code',''),
  (F/'full_prediction_20261123/publication/publisher_article_text.txt','NG article','https://doi.org/10.1038/s41588-022-01262-1'),
  (F/'full_prediction_20261123/publication/si_pdf_text.txt','NG supplementary methods','https://doi.org/10.1038/s41588-022-01262-1'),
  (V/'gene_trait_functional_labels.csv','frozen functional knowledge export',''),(V/'trait_registry.csv','phenotype registry',''),
  (V/'gene_registry.csv','B73 v5 registry','https://maizegdb.org/'),
  (H/'kernel_development_INM_v1/original_section4/code/net-direct.pl','original direct extraction',GIT+'Section4/code/net-direct.pl'),
  (H/'kernel_development_INM_v1/original_section4/analysis.md','original Section4 protocol',GIT+'Section4/analysis.md'),
  (H/'kernel_development_INM_v1/reproduction_20261125_v1/reproduction_metrics.json','reused Section4 reproduction',''),
  (H/'kernel_development_INM_v1/reproduction_20261125_v1/evaluation_summary.csv','reused Section4 evaluation',''),
  (E/'inm_full_reproduction_review_v1/summary.md','reused Section5 audit',''),
  (P/'backend/main.py','existing gene/RAG API; read only',''),(P/'backend/gene_literature.py','existing literature association API',''),
  (P/'backend/api_v1_prediction.py','existing frozen trait/GO API; read only',''),
  (P/'backend/api_v1_graph.py','existing graph API; read only','')]:reg(p,kind,url)
 # Supplement is already local; use bundled pure-Python parser, no install.
 bundled=Path(r'C:\Program Files\WindowsApps\OpenAI.CodexPrimaryRuntime.v26-1123-915-0_26.1123.915.0_x64__3k8sg7r9htsxt\dependencies\python\Lib\site-packages')
 sys.path.append(str(bundled));from pypdf import PdfReader
 logging.getLogger('pypdf').setLevel(logging.ERROR)
 pdf=PdfReader(S/'publisher_cdn_probe.pdf');pages=[p.extract_text() for p in pdf.pages]
 (O/'sources/maizenetome_supplement_text.txt').write_text('\n\n'.join(f'PAGE {i+1}\n{p}' for i,p in enumerate(pages)),encoding='utf-8')
 s1=[]
 for page in range(4,8):
  for a,b,ppi,ribo,chia,trans in re.findall(r'(Zm00001d\d{6}),(Zm00001d\d{6})\s+(No Evidence|[12])\s+(No Evidence|[12])\s+(No Evidence|[12])\s+(No Evidence|[12])',pages[page]):
   s1.append(dict(source=a,target=b,interactome=ppi,cotranslation=ribo,chia_pet=chia,coexpression=trans,pdf_page=page+1))
 assert s1 and len(s1)==len({tuple(sorted([r['source'],r['target']])) for r in s1})
 save('sources/pathway_table_s1.csv',s1);print('Restored Pathway S1 rows',len(s1),flush=True)
 # Reuse the previous rigorous official forward/reverse + MaizeMine identity audit.
 spec=importlib.util.spec_from_file_location('prior_identity',OLD/'audit_transfer.py');prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
 registry={r['gene_id_v5'] for r in read(V/'gene_registry.csv')};identity=prior.Identity(registry)
 for key in ['agpv4_to_b73v5','b73v5_to_agpv4','maizemine_raw']:
  path,url=prior.INPUTS[key];reg(path,key,url)
 js('cache/strict_identity.json',{'v4_to_v5':identity.strict,'rule':'intersection official forward/reverse and MaizeMine; globally reciprocal one-to-one; canonical v5 registry','count':len(identity.strict)})
 # Only the missing low-confidence interactome is downloaded; other layers reused.
 low=O/'sources/edge-proteome-lowconf.txt';url=GIT+'Section0/data/edge-proteome-lowconf.txt';download_status=[]
 if not low.exists():
  try:
   req=urllib.request.Request(url,headers={'User-Agent':'MaizeGene-reproduction/1.0'})
   with urllib.request.urlopen(req,timeout=45) as response,low.with_suffix('.partial').open('wb') as f:
    while True:
     b=response.read(1024*1024)
     if not b:break
     f.write(b)
   data=low.with_suffix('.partial').read_bytes();expected=next(x for x in tree['tree'] if x['path']=='Section0/data/edge-proteome-lowconf.txt')
   assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==expected['sha']
   low.with_suffix('.partial').rename(low);download_status.append({'url':url,'status':'DOWNLOADED_GIT_BLOB_VERIFIED'})
  except Exception as exc:download_status.append({'url':url,'status':'BLOCKED','error':repr(exc)})
 js('sources/download_status.json',download_status)
 networks={
 'slimio_lowconf':(H/'kernel_development_INM_v1/inputs/GSE199932_edge-slimio-lowconf.txt.gz','slimio-lowconf','low','GSE199932_edge-slimio-lowconf.txt.gz'),
 'slimio_highconf':(F/'full_prediction_20261123/inputs/GSE199932_edge-slimio-highconf.txt.gz','slimio-highconf','high','GSE199932_edge-slimio-highconf.txt.gz'),
 'slimcoexpression':(S/'geo_slim_coexpression.txt.gz','slimcoexpression','replicate-intersection','GSE199932_edge-slimcoexpression.txt.gz'),
 'cotranslation':(S/'geo_cotranslation.txt.gz','cotranslation','replicate-intersection','GSE199932_edge-cotranslation.txt.gz'),
 'interactome_highconf':(F/'reference_sources/edge-proteome-highconf.txt','proteome-highconf','high','Section0/data/edge-proteome-highconf.txt'),
 'interactome_lowconf':(low,'proteome-lowconf','low','Section0/data/edge-proteome-lowconf.txt'),
 'coexpression_nc':(None,'coexpressionwithncrna','not confirmed','GSE199932_edge-coexpressionwithncrna.txt.gz'),
 'integrative_nc_highconf':(None,'iowithncrna-highconf','high','GSE199932_edge-iowithncrna-highconf.txt.gz'),
 'integrative_nc_lowconf':(None,'iowithncrna-lowconf','low','GSE199932_edge-iowithncrna-lowconf.txt.gz'),
 'chia_pet':(None,None,'not confirmed','NA separate original genomic layer file')}
 config={};inventory=[]
 for name,(path,base,confidence,source) in networks.items():
  module=O/'sources'/f'module-{base}.txt' if base else None
  mr=[set(line.split()) for line in module.read_text(encoding='utf-8').splitlines() if line.strip()] if module and module.exists() else []
  mn=set().union(*mr) if mr else set();meta={'source_path':str(path) if path else None,'confidence':confidence,'module':str(module.relative_to(O)) if module and module.exists() else None}
  url=GIT+source if source.startswith('Section') else GEO+source if source.startswith('GSE') else 'NG article genomic layer reference'
  if not path or not path.exists():
   inventory.append(dict(network=name,network_type=base or 'genomic',source=url,path='NA',confidence=confidence,node_count='NA',edge_records='NA',strict_v5_count='NA',strict_v5_fraction='NA',weight_field='NA',weight_meaning='NA',genome_version='AGPv4 + noncoding elements where applicable',website_modules='direct/module/pathway/QTG subject to layer',status='MODULE_MEMBERSHIP_ONLY' if mr else 'BLOCKED_MISSING_EDGE_FILE',precomputed_modules=len(mr),module_member_nodes=len(mn)))
   config[name]=meta;continue
  reg(path,'original network',url,COMMIT if source.startswith('Section') else 'GSE199932 public archive')
  digest=sha(path);npz=O/'cache'/f'{name}.npz';statp=O/'cache'/f'{name}_stats.json'
  if npz.exists() and statp.exists() and json.loads(statp.read_text(encoding='utf-8'))['source_sha256']==digest:stats=json.loads(statp.read_text(encoding='utf-8'))
  else:
   print('Indexing original layer',name,flush=True);idx={};uu=array('I');vv=array('I');ww=array('d');header=None
   op=gzip.open if path.suffix=='.gz' else open
   with op(path,'rt',encoding='utf-8-sig') as f:
    header=f.readline().rstrip().split('\t')
    wi=next(i for i,c in enumerate(header) if c.lower() in ('weight','totalweight-sum'))
    for line in f:
     ss=line.rstrip().split('\t')
     if len(ss)!=len(header):raise ValueError((name,'unexpected fields',len(ss),len(header)))
     a,b=ss[:2];w=float(ss[wi]);assert np.isfinite(w)
     if 'direction' in header:assert ss[header.index('direction')]=='undirected'
     if a not in idx:idx[a]=len(idx)
     if b not in idx:idx[b]=len(idx)
     uu.append(idx[a]);vv.append(idx[b]);ww.append(w)
   u=np.asarray(uu,dtype=np.int32);v=np.asarray(vv,dtype=np.int32);w=np.asarray(ww,dtype=np.float64);nodes=np.array(list(idx))
   keys=np.minimum(u,v).astype(np.uint64)*len(idx)+np.maximum(u,v)
   duplicates=len(keys)-len(np.unique(keys));strict=sum(g in identity.strict for g in idx)
   stats=dict(source_sha256=digest,nodes=len(idx),edge_records=len(u),duplicate_undirected_rows=duplicates,self_loops=int((u==v).sum()),strict_v5_nodes=strict,header=header,weight_field=header[wi],weight_min=float(w.min()),weight_max=float(w.max()),module_member_nodes=len(mn),module_nodes_equal_network=mn==set(idx))
   np.savez_compressed(npz,u=u,v=v,w=w,nodes=nodes);js(str(statp.relative_to(O)),stats)
  meta['cache']=str(npz.relative_to(O));config[name]=meta
  inventory.append(dict(network=name,network_type=base,source=url,path=str(path),confidence=confidence,node_count=stats['nodes'],edge_records=stats['edge_records'],duplicate_undirected_rows=stats['duplicate_undirected_rows'],self_loops=stats['self_loops'],strict_v5_count=stats['strict_v5_nodes'],strict_v5_fraction=stats['strict_v5_nodes']/stats['nodes'],weight_field=stats.get('weight_field',stats['header'][-1]),weight_meaning='sum of omics layer weights; not distance or probability' if 'slimio' in name else 'original relationship strength; not used as traversal length',genome_version='AGPv4 original identifiers retained',website_modules='direct/module; partial pathway; QTG BLOCKED normalization',status='REUSABLE_NATIVE_NETWORK',precomputed_modules=len(mr),module_nodes_equal_network=stats['module_nodes_equal_network']))
 save('network_inventory.csv',inventory);js('network_config.json',config)
 # Preserve label admission and exact endpoints; broad flowering is ambiguous.
 labels=[];aliases=defaultdict(set);tr={r['trait_id']:r for r in read(V/'trait_registry.csv')}
 for row in read(V/'gene_trait_functional_labels.csv'):
  g=row['gene_id_v5'];native=identity.by_v5.get(g)
  if not native:continue
  labels.append(dict(trait_id=row['trait_id'],gene_id_v5=g,gene_id_v4=native,approved=row['approved_training_global']=='True',dois=sorted(set(s.lower().rstrip('.') for s in re.findall(r'10\.\d+/[^;|\s]+',row['doi']))),source_evidence_ids=row['evidence_ids'],admission='reuse frozen v0.3, no new functional assertion'))
  t=tr.get(row['trait_id'],{})
  for a in [row['trait_id'],t.get('trait_name_en',''),t.get('trait_name_zh','')]+t.get('synonyms','').split('|'):
   if a and a!='NA':aliases[normalize(a)].add(row['trait_id'])
 for a,tid in [('kernel development','kernel_development'),('籽粒发育','kernel_development'),('tbn','tassel_branch_number'),('雄穗分枝数','tassel_branch_number'),('dta','days_to_anthesis'),('散粉期','days_to_anthesis'),('散粉期 DTA','days_to_anthesis')]:aliases[normalize(a)].add(tid)
 for a in ['花期','flowering time']:
  aliases[normalize(a)].update({'days_to_anthesis','days_to_silking','days_to_pollen_shed','flowering_protocol:floral_transition_proxy'})
 js('cache/functional_knowledge.json',{'labels':labels,'aliases':{k:sorted(v) for k,v in aliases.items()},'source':'frozen KG functional export; semantic hit alone never admits a seed','note':'approved_global flags are historical conservative quarantine; website/live RAG not called'})
 for r in manifest:
  if r.get('sha256'):assert sha(r['path'])==r['sha256']
 save('source_manifest.csv',manifest)
 print('PREPARED',json.dumps({'sources':len(manifest),'strict_global_v4v5':len(identity.strict),'functional_rows':len(labels),'network_layers':len(inventory),'ready_networks':sum(x['status']=='REUSABLE_NATIVE_NETWORK' for x in inventory)}),flush=True)
if __name__=='__main__':main()
