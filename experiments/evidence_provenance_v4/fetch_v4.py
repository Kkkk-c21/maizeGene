"""Checkpointed raw downloads; HTTP range resume and saved response metadata."""
from pathlib import Path
from hashlib import file_digest
import gzip,json,subprocess,time
from urllib.parse import urlencode
O=Path(__file__).resolve().parent
SOURCES=[
('interpro2go','https://current.geneontology.org/ontology/external2go/interpro2go'),
('GO_REF_0000002.html','https://geneontology.org/GO_REF/0000002'),
('MAIZE-uniprot.gaf.gz','https://current.geneontology.org/annotations/gaf/MAIZE-uniprot.gaf.gz'),
('MAIZE-uniprot.gpi.gz','https://current.geneontology.org/annotations/gpi/MAIZE-uniprot.gpi.gz'),
('quickgo_pilot.json','https://www.ebi.ac.uk/QuickGO/services/annotation/search?taxonId=4577&limit=2'),
('uniprot_pilot.tsv','https://rest.uniprot.org/uniprotkb/search?'+urlencode(dict(query='organism_id:4577',format='tsv',size=2,fields='accession,gene_names,xref_ensemblplants,xref_refseq,xref_geneid'))),
('gamer_raw_description.txt','https://download.maizegdb.org/GeneFunction_and_Expression/Maize-GAMER/B73_RefGen_v4/b.raw_gaf/_raw_gaf_desc.txt'),
('gamer_Interproscan5.gaf.gz','https://download.maizegdb.org/GeneFunction_and_Expression/Maize-GAMER/B73_RefGen_v4/b.raw_gaf/maize.B73.AGPv4.Interproscan5.gaf.gz'),
('ncbi_gene2go_readme.txt','https://ftp.ncbi.nlm.nih.gov/gene/DATA/README'),
]
def main():
 receipts=json.loads((O/'download_receipts.json').read_text(encoding='utf-8')) if (O/'download_receipts.json').exists() else {}
 for name,url in SOURCES:
  final=O/'raw'/name;part=O/'raw'/(name+'.part');log=O/'logs'/(name+'.download.log')
  if final.exists() and receipts.get(name,{}).get('status')=='PASS':continue
  for attempt in range(2):
   cmd=['curl.exe','-L','--fail','--connect-timeout','15','--max-time','180','--retry','0','-H','Accept: application/json' if name.endswith('.json') else 'Accept: */*','-D',str(O/'raw'/(name+'.headers')),'-o',str(part)]
   if part.exists() and part.stat().st_size:cmd+=['-C','-']
   started=time.perf_counter()
   with log.open('ab') as stream:r=subprocess.run(cmd+[url],stdout=stream,stderr=stream,creationflags=subprocess.CREATE_NO_WINDOW)
   result=dict(url=url,exit_code=r.returncode,attempt=attempt+1,seconds=time.perf_counter()-started,status='FAILED')
   if r.returncode==0:
    try:
     if name.endswith('.gz'):
      with gzip.open(part,'rt',encoding='utf-8') as f:
       head=[next(f) for _ in range(2)]
       for line in f:pass
      assert head[0].startswith('!')
     elif name.endswith('.json'):json.loads(part.read_text(encoding='utf-8'))
     else:assert part.stat().st_size>30
     part.replace(final)
     with final.open('rb') as f:result['sha256']=file_digest(f,'sha256').hexdigest()
     result.update(status='PASS',bytes=final.stat().st_size)
    except (ValueError,EOFError,AssertionError,OSError,StopIteration) as e:result['error']=repr(e)
   receipts[name]=result
   (O/'download_receipts.json').write_text(json.dumps(receipts,indent=2),encoding='utf-8')
   print(name,result,flush=True)
   if result['status']=='PASS':break
if __name__=='__main__':main()
