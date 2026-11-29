from registry_io import *
import urllib.request,urllib.parse,xml.etree.ElementTree as ET
# Exactly10genes selectedfromsourceavailability andidentity, not retrieval/prediction ranks.
kids=['Zm00001d015912','Zm00001d052450','Zm00001d002098','Zm00001d003543','Zm00001d011478'];tids=['Zm00001d020430','Zm00001d022193','Zm00001d031451','Zm00001d044069','Zm00001d008700']
km=[z for z in read(O/'tables/kernel_cited_paper_metadata_local.csv') if z['gene_id_v4'] in kids];tm=read(O/'tables/TBN_pilot_primary_metadata_local.csv');pilot=km+[z for z in tm if z['gene_id_v4'] in tids];assert len(pilot)==10 and len({z['pmid'] for z in pilot})==10
write(O/'tables/pilot10_source_frozen.csv',[{k:r[k] for k in ['trait','gene_id_v4','symbol','pmid','doi','year','title']} for r in pilot])
# MinimalcorrectionofXMLreferenceparsing: sourceusesmixed-citation+ext-link, notrewriteoflocalpaperscan.
root=ET.parse(O/'references/TBN_QTG_Miner_author_article.xml').getroot();refs=[]
for r in root.findall('.//ref'):
 text=' '.join(r.itertext());doi=next((v for n in r.iter() if n.tag=='ext-link' and n.attrib.get('ext-link-type')=='doi' for k,v in n.attrib.items() if k.endswith('href')),'')
 refs.append({'ref_id':r.attrib.get('id',''),'doi':doi or 'NA','raw_reference':text})
write(O/'tables/TBN_main_article_references_parsed.csv',refs)
bydoi={r['doi'].lower():r for r in refs}
write(O/'tables/TBN_pilot_primary_with_author_citation.csv',[{**r,'cited_reference':bydoi[r['doi'].lower()]['raw_reference'],'author_ref_id':bydoi[r['doi'].lower()]['ref_id']} for r in tm]);assert len(bydoi)>50
pmids=[r['pmid'] for r in pilot];query='SRC:MED AND ('+' OR '.join('EXT_ID:'+p for p in pmids)+')';url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+urllib.parse.urlencode({'query':query,'format':'json','resultType':'core','pageSize':'10'})
p=O/'references/pilot10_official_publication_metadata.json'
try:
 if p.exists():data=json.loads(p.read_text(encoding='utf-8'))
 else:
  with urllib.request.urlopen(url,timeout=30) as h:b=h.read(2000001)
  assert len(b)<2000000;data=json.loads(b);put(p,b)
 result=data['resultList']['result'];assert {z['id'] for z in result}==set(pmids)
 js(O/'references/pilot10_metadata_receipt.json',{'status':'SUCCESS','url':url,'records':len(result),'attempts':1,'sha256':sha(p)})
 for z in result:
  print('PUB_META',z['id'],z.get('pubYear'),z.get('firstPublicationDate'),z.get('pmcid'),z.get('isOpenAccess'),flush=True)
  if z['id'] not in {r['pmid'] for r in tm} or not z.get('pmcid') or z.get('isOpenAccess')!='Y':continue
  u='https://www.ebi.ac.uk/europepmc/webservices/rest/'+z['pmcid']+'/fullTextXML';dst=O/'references'/('primary_'+z['id']+'.xml')
  try:
   if dst.exists():bb=dst.read_bytes()
   else:
    with urllib.request.urlopen(u,timeout=30) as h:bb=h.read(1500001)
    assert len(bb)<1500000 and ET.fromstring(bb).tag.endswith('article');put(dst,bb)
   js(O/'references'/('primary_'+z['id']+'_receipt.json'),{'status':'SUCCESS','url':u,'bytes':len(bb),'sha256':sha(dst),'attempts':1});print('FULLPRIMARY',z['id'],len(bb),flush=True)
  except Exception as ex:
   js(O/'references'/('primary_'+z['id']+'_receipt.json'),{'status':'BLOCKED','url':u,'error':repr(ex),'attempts':1});print('FULLPRIMARY_BLOCKED',z['id'],repr(ex),flush=True)
except Exception as ex:
 js(O/'references/pilot10_metadata_receipt.json',{'status':'BLOCKED','url':url,'attempts':1,'error':repr(ex),'publicationfields_fallback':'localexactDOImetadata; globalearliestreport remainsNA'});print('PUB_METADATA_BLOCKED',repr(ex),flush=True)
