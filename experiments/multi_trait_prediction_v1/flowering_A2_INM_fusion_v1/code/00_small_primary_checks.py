from pathlib import Path
import sys,json,urllib.request,urllib.parse,hashlib,xml.etree.ElementTree as ET
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
O=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\flowering_A2_INM_fusion_v1');receipts=[]
requests=[('limited_primary_metadata','https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+urllib.parse.urlencode({'query':'SRC:MED AND (EXT_ID:12226496 OR EXT_ID:23336247 OR EXT_ID:17181778)','resultType':'core','format':'json','pageSize':3}),250000),('elm1_primary_fulltext','https://www.ebi.ac.uk/europepmc/webservices/rest/PMC166549/fullTextXML',1500000)]
for name,url,limit in requests:
 try:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'MaizeGene-stage1-label-audit/1.0'}),timeout=20) as f:b=f.read(limit+1)
  assert len(b)<=limit
  if name.endswith('metadata'):a=json.loads(b);assert a['hitCount']==3;ext='json'
  else:assert ET.fromstring(b).tag.endswith('article');ext='xml'
  p=O/'references'/(name+'.'+ext);assert not p.exists();p.write_bytes(b);receipts.append({'source':name,'url':url,'status':'SUCCESS','bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'attempt':'bounded alternative after initial web probe; no further retry'})
  if ext=='xml':
   root=ET.fromstring(b);excerpts=[]
   for x in root.iter('p'):
    s=' '.join(x.itertext())
    if any(t in s.lower() for t in ['anthesis','flowering time','days to flower','tasseling','tasselling']):excerpts.append(s)
   (O/'references/elm1_endpoint_excerpt.json').write_text(json.dumps(excerpts,ensure_ascii=False,indent=2),encoding='utf-8');print('ELM1_ENDPOINT',json.dumps(excerpts,ensure_ascii=False)[:6500],flush=True)
 except Exception as e:receipts.append({'source':name,'url':url,'status':'BLOCKED_STOP','error':repr(e),'next_attempt':'STOP after failed alternative if any'})
(O/'references/limited_primary_check_receipts.json').write_text(json.dumps(receipts,ensure_ascii=False,indent=2),encoding='utf-8');print('PRIMARY_CHECKS',json.dumps(receipts,ensure_ascii=False),flush=True)
