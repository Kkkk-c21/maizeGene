from pathlib import Path
import urllib.request,json,sys,hashlib
sys.stdout.reconfigure(encoding='utf-8',errors='backslashreplace')
O=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\historical_data_feasibility_v1');(O/'references').mkdir(exist_ok=True)
requests=[('GEO_series_metadata','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199932&targ=self&form=text&view=brief','txt'),('Zenodo_release_metadata','https://zenodo.org/api/records/7263543','json')]
receipts=[]
for name,url,ext in requests:
 try:
  req=urllib.request.Request(url,headers={'User-Agent':'MaizeGene-readonly-history-audit/1.0'})
  with urllib.request.urlopen(req,timeout=20) as h:b=h.read(750001)
  assert len(b)<=750000
  if name.startswith('GEO'):assert b'!Series_' in b
  else:assert isinstance(json.loads(b).get('metadata'),dict)
  dest=O/'references'/(name+'.'+ext)
  if dest.exists():assert dest.read_bytes()==b
  else:dest.write_bytes(b)
  receipts.append({'resource':name,'url':url,'attempt_number_including_web_probe':2,'status':'SUCCESS','bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()})
 except Exception as e:receipts.append({'resource':name,'url':url,'attempt_number_including_web_probe':2,'status':'BLOCKED_STOP','error':repr(e)})
p=O/'references/bounded_official_metadata_receipts.json';assert not p.exists();p.write_text(json.dumps(receipts,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps(receipts,ensure_ascii=False),flush=True)
