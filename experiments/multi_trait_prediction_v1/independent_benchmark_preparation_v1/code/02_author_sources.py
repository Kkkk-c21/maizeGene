from registry_io import *
import urllib.request,zipfile,io,xml.etree.ElementTree as ET
import pandas as pd
F=M/'flowering_reproduction/full_prediction_20261123/publication'
d=pd.read_excel(F/'41588_2022_1262_MOESM3_ESM.xlsx',sheet_name='Supplementary Table 8',header=1,keep_default_na=False);print('INM_TABLE8_COLS',d.columns.tolist(),len(d),flush=True)
write(O/'tables/kernel_author_Table8_raw.csv',d.to_dict('records'));ks={r['original_ID'] for r in read(H/'02_kernel_id_audit.csv')};assert ks<=set(d.V4_ID)
links=json.loads((O/'references/TBN_supplementary_asset_links.json').read_text(encoding='utf-8'));a=next(z for z in links if z['text']=='Supplementary Data 11');fn=a['links'][0];url='https://static-content.springer-cdn.com/esm/art%3A10.1038%2Fs41467-023-41022-1/MediaObjects/'+fn;dst=O/'references'/fn
try:
 if dst.exists():b=dst.read_bytes()
 else:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'MaizeGene-evidence-audit/1.0'}),timeout=30) as h:b=h.read(2000001)
  assert len(b)<=2000000 and b[:2]==b'PK';assert zipfile.ZipFile(io.BytesIO(b)).testzip() is None;put(dst,b)
 js(O/'references/TBN_Data11_receipt.json',{'status':'SUCCESS','url':url,'filename_from_article_XML':fn,'bytes':len(b),'sha256':sha(dst),'attempts':1})
 x=pd.ExcelFile(dst);print('TBN_SHEETS',x.sheet_names,flush=True)
 for name in x.sheet_names:
  z=pd.read_excel(x,sheet_name=name,header=None,keep_default_na=False);print('TBN_RAW',name,z.shape,flush=True);print(z.head(10).to_string(index=False,header=False),flush=True)
except Exception as e:
 js(O/'references/TBN_Data11_receipt.json',{'status':'BLOCKED','url':url,'attempts':1,'error':repr(e)});print('TBN_SUPPLEMENT_BLOCKED',repr(e),flush=True)
# INMsourcecitedpaper metadata matchingusingexactnormalizedtitleswithinreference, not genesymbolguesses.
refs=[{'gene_id':r['V4_ID'],'symbol':r['Gene symbol'],'reference':html.unescape(r['Reference']),'refnorm':norm(r['Reference'])} for r in d.to_dict('records') if r['V4_ID'] in ks]
L=P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0';matches=[]
with (L/'papers_master.csv').open(encoding='utf-8-sig',newline='') as f:
 for paper in csv.DictReader(f):
  title=norm(paper['title'])
  if len(title)<35:continue
  genes=[r for r in refs if title in r['refnorm']]
  if not genes:continue
  for gene in genes:matches.append({'trait':'kernel','gene_id_v4':gene['gene_id'],'symbol':gene['symbol'],'cited_reference':gene['reference'],'pmid':paper['pmid'] or 'NA','doi':paper['doi'] or 'NA','year':paper['year'] or 'NA','title':paper['title'],'abstract':paper['abstract'],'source_record_key':paper['source_record_key'],'source_match':'exact_normalized_papertitle_containedin_authors_Table8_reference'})
write(O/'tables/kernel_cited_paper_metadata_local.csv',matches);print('KERNEL_LOCAL_REFERENCE_MATCHES',len(matches),'GENES',len({r['gene_id_v4'] for r in matches}),flush=True)
# Extractnetworkprovenance paragraphs verbatimfromlocalauthor text into local audit references.
text=(F/'publisher_article_text.txt').read_text(encoding='utf-8-sig');lines=text.splitlines();selected=[]
for i,line in enumerate(lines):
 if (line.strip() in ['Plant materials','PPIs','Construction of an integrative omics database','Data availability']) or 'Thirty-one tissues or stages' in line or 'protein interactions were submitted' in line or 'yeast two-hybrid' in line.lower():
  selected.append({'line_1based':i+1,'text':'\n'.join(lines[max(0,i-1):min(len(lines),i+3)])})
js(O/'references/INM_network_source_excerpts.json',selected)
