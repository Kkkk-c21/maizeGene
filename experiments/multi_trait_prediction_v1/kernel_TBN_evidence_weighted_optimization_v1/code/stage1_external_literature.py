import sys,json,csv,re,urllib.request,urllib.parse,time,hashlib,concurrent.futures,xml.etree.ElementTree as ET
from pathlib import Path
sys.dont_write_bytecode=True;P=Path(r'D:\cyq\maizeGene');O=P/'experiments/multi_trait_prediction_v1/kernel_TBN_evidence_weighted_optimization_v1'
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def cw(p,rs,fields=None):
 rs=list(rs);assert not p.exists(),p
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields or list(rs[0]));w.writeheader();w.writerows(rs)
def js(p,x):
 assert not p.exists(),p;p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def normdoi(x):return re.sub(r'^(https?://(dx\.)?doi.org/|doi:\s*)','',x.lower().strip()).rstrip('.')
def normtitle(x):return re.sub('[^a-z0-9]','',re.sub('<[^>]+>','',x).lower())
local=rd(O/'tables/library_identity_catalogue.csv');bydoi={normdoi(x['doi']):x['publication_key'] for x in local if x['doi']!='NA'};bypmid={x['pmid']:x['publication_key'] for x in local if x['pmid']!='NA'};bytitle={normtitle(x['title']):x['publication_key'] for x in local}
queries=[
 ('kernel','target_function','(maize OR "Zea mays") AND ("kernel development" OR "endosperm development" OR "embryo development") AND (mutant OR CRISPR OR complementation)'),
 ('kernel','grain_filling','(maize OR "Zea mays") AND ("grain filling" OR "endosperm filling" OR "defective kernel")'),
 ('kernel','genetic','(maize OR "Zea mays") AND (kernel OR endosperm OR seed) AND ("fine mapping" OR GWAS OR "natural variation")'),
 ('TBN','target_function','(maize OR "Zea mays") AND ("tassel branch number" OR "tassel branching") AND (mutant OR CRISPR OR overexpression)'),
 ('TBN','architecture','(maize OR "Zea mays") AND ("tassel architecture" OR "branch meristem" OR "inflorescence architecture")'),
 ('TBN','genetic','(maize OR "Zea mays") AND ("tassel branch number" OR "tassel branching") AND (GWAS OR QTL OR "fine mapping")'),
 ('kernel','selected_primary','DOI:10.1038/s41477-026-02238-3 OR DOI:10.1111/nph.19949 OR DOI:10.1016/j.cj.2024.12.002 OR TITLE:"ZmABI19" OR TITLE:"ZmGRAS11"'),
 ('TBN','selected_primary','TITLE:"UNBRANCHED3 Expression" OR TITLE:"Transcription factor binding divergence drives" OR TITLE:"Natural variation in maize architecture is mediated"')]
def fetch(url,maxbytes=6000000):
 errors=[]
 for attempt in range(2):
  try:
   req=urllib.request.Request(url,headers={'User-Agent':'MaizeGene-research-evidence-audit/1.0'})
   with urllib.request.urlopen(req,timeout=25) as f:data=f.read(maxbytes+1)
   if len(data)>maxbytes:raise ValueError('Resource exceeds bounded evidence download size')
   return data,errors
  except Exception as e:errors.append(type(e).__name__+': '+str(e))
 return None,errors
def search(job):
 trait,tag,q=job;url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+urllib.parse.urlencode({'query':q,'format':'json','resultType':'core','pageSize':100,'sort':'RELEVANCE'})
 data,errors=fetch(url)
 if data is None:return job,url,None,errors
 return job,url,json.loads(data),errors
receipts=[];allrows=[];candidate_meta={};dups=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
 for job,url,data,errors in pool.map(search,queries):
  trait,tag,q=job;receipt={'trait':trait,'query_tag':tag,'query':q,'URL':url,'errors':errors,'status':'FAILED_AFTER_TWO_ATTEMPTS' if data is None else 'SUCCESS','retrieval_date':'2026-11-27'}
  if data is None:receipts.append(receipt);continue
  results=data.get('resultList',{}).get('result',[]);receipt.update(hit_count_reported=data.get('hitCount'),records_retrieved=len(results),pagination='first100 per predefined query; discovery not systematic-review completeness');receipts.append(receipt)
  for x in results:
   d=normdoi(x.get('doi',''));pm=str(x.get('pmid',''));title=x.get('title','');key=('DOI:'+d) if d else ('PMID:'+pm if pm else 'TITLE:'+normtitle(title));match=bydoi.get(d) if d else None;basis='DOI' if match else ''
   if not match and pm:match=bypmid.get(pm);basis='PMID' if match else ''
   if not match:match=bytitle.get(normtitle(title));basis='NORMALIZED_TITLE' if match else ''
   row=dict(trait=trait,query_tag=tag,publication_key=key,doi=d or 'NA',pmid=pm or 'NA',pmcid=x.get('pmcid','NA'),title=title,authors=x.get('authorString','NA'),year=x.get('pubYear','NA'),first_publication_date=x.get('firstPublicationDate','NA'),abstract=x.get('abstractText','NA'),is_open_access=x.get('isOpenAccess','NA'),source='EuropePMC_search_official_core',source_URL=url,in_existing_library=bool(match),existing_publication_key=match or 'NA',dedup_basis=basis or 'NO_MATCH',status='EXTERNAL_DISCOVERY_NOT_FUNCTIONAL_ADMISSION')
   allrows.append(row);dups.append(dict(external_key=key,doi=d or 'NA',pmid=pm or 'NA',title=title,existing_key=match or 'NA',match=bool(match),basis=basis or 'NO_MATCH',cross_query_duplicate=False))
   if key not in candidate_meta:candidate_meta[key]=(row,x)
cw(O/'external_literature_search_results.csv',allrows)
seen=set()
for d in dups:
 d['cross_query_duplicate']=d['external_key'] in seen;seen.add(d['external_key'])
cw(O/'literature_duplicate_audit.csv',dups)
increment=[]
for row,x in candidate_meta.values():
 if not row['in_existing_library']:increment.append(dict(row,increment_status='CANDIDATE_METADATA_NOT_MERGED',license_status='OA_flag_only; inspect fulltext rights before onward redistribution'))
cw(O/'literature_increment_candidates.csv',increment,fields=list(allrows[0])+['increment_status','license_status'])
js(O/'references/external_search_receipts.json',receipts)
# Diverse, predefined primary candidates: fulltext is downloaded only through official OA API.
patterns=['ZmMYB127','ZmABI19','ZmGRAS11','biosynthesis of storage reserves and auxin','ZmADT2','UNBRANCHED3 Expression','Transcription factor binding divergence drives','Natural variation in maize architecture is mediated']
selected=[]
for pattern in patterns:
 options=[(row,x) for row,x in candidate_meta.values() if pattern.lower() in row['title'].lower()]
 if options:
  options.sort(key=lambda z:(z[0]['is_open_access']!='Y',z[0]['doi']));selected.append((pattern,*options[0]))
fullreceipts=[];paragraphs=[];supp=[]
for pattern,row,x in selected:
 pmc=row['pmcid'];receipt=dict(pattern=pattern,publication_key=row['publication_key'],doi=row['doi'],pmid=row['pmid'],pmcid=pmc,title=row['title'],status='ABSTRACT_ONLY',attempt_errors=[])
 if pmc!='NA' and row['is_open_access']=='Y':
  url=f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML';data,errs=fetch(url);receipt.update(URL=url,attempt_errors=errs)
  if data:
   try:
    root=ET.fromstring(data);file=O/'literature_increment'/(pmc+'_fullText.xml');file.write_bytes(data);receipt.update(status='OA_PRIMARY_XML_RETRIEVED',file=str(file),sha256=hashlib.sha256(data).hexdigest(),licenses=' '.join(''.join(t.itertext()) for t in root.findall('.//license')))
    for i,para in enumerate(root.findall('.//body//p')):
     text=' '.join(''.join(para.itertext()).split())
     if re.search(r'kernel|endosperm|tassel|branch|Zm00001|GRMZM|gene model',text,re.I):paragraphs.append(dict(publication_key=row['publication_key'],doi=row['doi'],pmcid=pmc,paragraph_index=i,text=text,local_xml=str(file),source_URL=url))
    for e in root.findall('.//supplementary-material'):
     text=' '.join(''.join(e.itertext()).split());links=[z.attrib.get('{http://www.w3.org/1999/xlink}href','') for z in e.iter() if z.attrib.get('{http://www.w3.org/1999/xlink}href')];supp.append(dict(doi=row['doi'],pmcid=pmc,description=text,hrefs='|'.join(links),status='OFFICIAL_LINK_DISCOVERED_NOT_DOWNLOADED; never retry known failed TBN Data11'))
   except Exception as exc:receipt.update(status='XML_PARSE_FAILED_STOP',parse_error=str(exc))
  else:receipt['status']='DOWNLOAD_FAILED_AFTER_TWO_ATTEMPTS'
 fullreceipts.append(receipt)
js(O/'references/selected_primary_fulltext_receipts.json',fullreceipts)
cw(O/'references/primary_target_paragraphs.csv',paragraphs,fields=['publication_key','doi','pmcid','paragraph_index','text','local_xml','source_URL'])
cw(O/'references/supplementary_links_to_review.csv',supp,fields=['doi','pmcid','description','hrefs','status'])
js(O/'audit/external_search_summary.json',dict(unique_external_publications=len(candidate_meta),records=len(allrows),missing_from_existing_library=len(increment),primary_fulltexts_retrieved=sum(r['status']=='OA_PRIMARY_XML_RETRIEVED' for r in fullreceipts),selected_primary_candidates=len(fullreceipts),queries=len(queries),failed_queries=sum(r['status']!='SUCCESS' for r in receipts),not_formal_library_update=True,TBN_failed_Data11_not_retried=True))
print('EXTERNAL_COMPLETE',len(allrows),len(candidate_meta),'increment',len(increment),'OAfull',sum(r['status']=='OA_PRIMARY_XML_RETRIEVED' for r in fullreceipts),flush=True)
