from registry_io import *
import xml.etree.ElementTree as ET
root=ET.parse(O/'references/TBN_QTG_Miner_author_article.xml').getroot();references=[]
for r in root.findall('.//ref'):
 citation=r.find('element-citation')
 if citation is None:continue
 title=' '.join(citation.findtext('article-title','').split());year=citation.findtext('year','');doi=next((x.text for x in citation.findall('pub-id') if x.attrib.get('pub-id-type')=='doi'),'')
 references.append({'ref_id':r.attrib.get('id'),'title':title,'year':year,'doi':doi,'raw':' '.join(r.itertext())})
write(O/'tables/TBN_main_article_references.csv',references)
selected=[('Zm00001d020430','ra1','10.1038/nature03892'),('Zm00001d022193','ra3','10.1038/nature04725'),('Zm00001d031451','ub2','10.1073/pnas.1407401112'),('Zm00001d044069','spi1','10.1073/pnas.0805596105'),('Zm00001d008700','vt2','10.1105/tpc.110.075267')]
refbydoi={z['doi'].lower():z for z in references if z['doi']};print('REF_DOIS_FOUND',len(refbydoi),flush=True)
metadata=[];L=P/'maize_literature/01_数据/02_清洗数据/delivery_v1_0'
with (L/'papers_master.csv').open(encoding='utf-8-sig',newline='') as h:
 for paper in csv.DictReader(h):
  doi=paper['doi'].strip().lower().removeprefix('https://doi.org/')
  matches=[z for z in selected if doi==z[2].lower()]
  for gid,sym,d in matches:metadata.append({'trait':'TBN','gene_id_v4':gid,'symbol':sym,'cited_reference':refbydoi.get(d.lower(),{}).get('raw','NA'),'pmid':paper['pmid'] or 'NA','doi':d,'year':paper['year'] or 'NA','title':paper['title'],'abstract':paper['abstract'],'source_record_key':paper['source_record_key'],'source_match':'exactDOI inauthor_articlebibliography + officialv5symbol/aliases + explicitgeneinprimaryabstract'})
write(O/'tables/TBN_pilot_primary_metadata_local.csv',metadata)
for z in metadata:print('PRIMARY',z['gene_id_v4'],z['symbol'],z['pmid'],z['year'],z['title'],z['abstract'],flush=True)
print('PRIMARY_LOCAL_COUNT',len(metadata),flush=True)
