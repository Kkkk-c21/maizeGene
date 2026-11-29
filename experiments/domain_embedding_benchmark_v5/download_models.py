"""Download the two exact official models at immutable HF revisions."""
import json,subprocess
from pathlib import Path
from hashlib import file_digest
from urllib.parse import quote
O=Path(__file__).resolve().parent
REPOS={'M1':'recobo/agri-sentence-transformer','M2':'FremyCompany/BioLORD-2023'}
def fetch(url,path):
 if path.exists():return
 part=path.with_name(path.name+'.part');path.parent.mkdir(parents=True,exist_ok=True)
 args=['curl.exe','-L','--fail','--connect-timeout','20','--max-time','900','--retry','1','--retry-delay','2','-o',str(part)]
 if part.exists() and part.stat().st_size:args+=['-C','-']
 with (O/'logs/download.log').open('ab') as f:
  subprocess.run(args+[url],stdout=f,stderr=f,check=True,creationflags=subprocess.CREATE_NO_WINDOW)
 part.replace(path)
def main():
 receipt={}
 for tag,repo in REPOS.items():
  root=O/'models'/tag;root.mkdir(exist_ok=True)
  meta=root/'hf_repository.json';fetch(f'https://huggingface.co/api/models/{repo}?blobs=true',meta)
  data=json.loads(meta.read_text(encoding='utf-8'));revision=data['sha']
  rows=data['siblings'];names={x['rfilename'] for x in rows}
  print(tag,revision,'files',[(x['rfilename'],x.get('size')) for x in rows],flush=True)
  safes={n for n in names if n.endswith('.safetensors') and '/' not in n}
  weights=safes or {n for n in names if n.endswith('.bin') and '/' not in n}
  selected={n for n in names if '/' not in n and n.endswith(('.json','.txt','.md','.model'))}|weights
  selected|={n for n in names if n.startswith(('1_','2_','3_')) and n.endswith(('.json','.safetensors','.bin'))}
  selected={n for n in selected if not n.endswith(('optimizer.bin','training_args.bin')) and ' copy.' not in n}
  records=[]
  for n in sorted(selected):
   path=root/n;url=f'https://huggingface.co/{repo}/resolve/{revision}/{quote(n, safe="/")}';fetch(url,path)
   with path.open('rb') as f:sha=file_digest(f,'sha256').hexdigest()
   remote=next(x for x in rows if x['rfilename']==n).get('lfs',{}).get('sha256')
   if remote:assert sha==remote,(repo,n,'LFS integrity mismatch')
   records.append(dict(file=n,bytes=path.stat().st_size,sha256=sha,lfs_sha256=remote,source=url))
   print(tag,n,path.stat().st_size,'PASS',flush=True)
  receipt[tag]=dict(repo=repo,revision=revision,files=records,gated=data.get('gated'),license=data.get('cardData',{}).get('license'))
  (O/'model_download_receipts.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
if __name__=='__main__':main()
