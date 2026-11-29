"""Bounded source-table recovery; never retry the old failed publisher URL."""
import urllib.request,zipfile,json
from pathlib import Path
O=Path(__file__).resolve().parents[1];S=O/'sources'
names=[f'41467_2023_41022_MOESM{i}_ESM.xlsx' for i in [4,14,26]];events=[]
def get(url,path,maxbytes=50*1024*1024):
 try:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'MaizeGene-reproduction/1.0'}),timeout=25) as f:
   if int(f.headers.get('Content-Length',0))>maxbytes:raise ValueError('Over transfer budget')
   data=f.read(maxbytes+1)
   if len(data)>maxbytes:raise ValueError('Over transfer budget')
  path.write_bytes(data);events.append({'url':url,'path':str(path),'bytes':len(data),'status':'RETRIEVED'});return True
 except Exception as exc:events.append({'url':url,'status':'FAILED','error':repr(exc)});return False
archive=S/'europepmc_supplementary.zip'
if archive.exists() or get('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10460418/supplementaryFiles',archive):
 try:
  with zipfile.ZipFile(archive) as z:
   (S/'supplementary_file_index.json').write_text(json.dumps([{'name':x.filename,'bytes':x.file_size} for x in z.infolist()],indent=2),encoding='utf-8')
   for name in names:
    hits=[n for n in z.namelist() if n.endswith(name)]
    if len(hits)==1:(S/name).write_bytes(z.read(hits[0]));events.append({'path':name,'status':'EXTRACTED_FROM_EUROPEPMC_ARCHIVE'})
 except Exception as exc:events.append({'status':'ARCHIVE_UNUSABLE','error':repr(exc)})
for name in names:
 target=S/name
 if target.exists() and zipfile.is_zipfile(target):continue
 for base in ['https://pmc.ncbi.nlm.nih.gov/articles/PMC10460418/bin/','https://europepmc.org/articles/PMC10460418/bin/']:
  trial=S/(name+'.download')
  if get(base+name,trial,10*1024*1024) and zipfile.is_zipfile(trial):trial.replace(target);break
 events.append({'path':name,'status':'FOUND_XLSX' if target.exists() and zipfile.is_zipfile(target) else 'BLOCKED_NO_VALID_XLSX'})
(S/'retrieval_log.json').write_text(json.dumps(events,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(events,ensure_ascii=False),flush=True)
