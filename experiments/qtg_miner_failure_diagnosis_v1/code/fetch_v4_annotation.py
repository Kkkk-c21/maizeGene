"""Obtain the exact AGPv4 release36 coordinate reference required by the paper."""
import urllib.request,gzip,re,csv,json,hashlib
from pathlib import Path
O=Path(__file__).resolve().parents[1];p=O/'sources/Zea_mays.AGPv4.36.gff3.gz';url='https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-36/gff3/zea_mays/Zea_mays.AGPv4.36.gff3.gz'
try:
 if not p.exists():
  with urllib.request.urlopen(url,timeout=40) as r,p.with_suffix('.partial').open('wb') as f:
   count=0
   while True:
    b=r.read(1048576)
    if not b:break
    count+=len(b)
    if count>30*1024*1024:raise ValueError('Over30MiB annotation budget')
    f.write(b)
  p.with_suffix('.partial').rename(p)
 rows=[];headers=[]
 with gzip.open(p,'rt') as f:
  for line in f:
   if line.startswith('#'):
    if len(headers)<30:headers.append(line.strip())
    continue
   a=line.rstrip().split('\t')
   if len(a)==9 and a[2]=='gene':
    g=re.search(r'(?:^|;)ID=gene:(Zm00001d\d{6})(?:;|$)',a[8])
    if g:rows.append(dict(gene_id_v4=g[1],chromosome=a[0],start=int(a[3]),end=int(a[4]),strand=a[6],assembly='AGPv4',annotation_release='Ensembl Plants36'))
 assert rows and len(rows)==len({r['gene_id_v4'] for r in rows})
 # AGPv4's chr1 length and B73V4 contig labels provide in-file assembly checks;
 # the GFF does not place an assembly-name header before its many sequence lines.
 assert any('1 1 307041717' in h for h in headers) and any('B73V4_ctg' in h for h in headers)
 with (O/'sources/agpv4_gene_coordinates.csv').open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
 receipt={'status':'FOUND_VALIDATED_GZIP','url':url,'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'gene_count':len(rows),'headers':headers,'coordinates':'GFF3 one-based inclusive'}
except Exception as exc:receipt={'status':'BLOCKED','url':url,'error':repr(exc)}
(O/'sources/agpv4_annotation_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps(receipt,ensure_ascii=False),flush=True)
