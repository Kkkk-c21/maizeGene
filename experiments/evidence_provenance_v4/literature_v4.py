"""Recover local PMID/DOI/abstract metadata without generating mechanism claims."""
import csv,json,re,sys
from pathlib import Path
from collections import Counter,defaultdict
O=Path(__file__).resolve().parent;V=O.parent/'rag_multitrait_optimization_v2'
sys.path.insert(0,str(V))
from prepare_v2 import read,sha
from prepare_v4 import save,js
def main():
 csv.field_size_limit(16000000)
 paper=O.parents[1]/'maize_literature/01_数据/02_清洗数据/maize_papers_cleaned_v1.csv'
 before=sha(paper);wanted=set();links=defaultdict(set)
 for r in read(O/'annotation_evidence.csv'):
  for p in re.findall(r'PMID:(\d+)',r['Reference']):wanted.add(p)
 for line in (V/'gene_chunk_recipes.jsonl').open(encoding='utf-8'):
  r=json.loads(line)
  for x in r['extra']:
   if x['source']=='literature':
    for p in re.findall(r'PMID:(\d+)',x['text']):wanted.add(p);links[p].add(r['gene'])
 found={};n=0;abstracts=doi=both=0
 for i,r in enumerate(read(paper),2):
  n+=1;abstracts+=bool(r['abstract'].strip());doi+=bool(r['doi'].strip());both+=bool(r['doi'].strip() and r['pmid'].strip())
  pmid=r['pmid'].strip()
  if pmid in wanted:
   candidate=dict(pmid=pmid,doi=r['doi'],title=r['title'],abstract=r['abstract'],publication_year=r['year'],
     source=r['source'],record_id=r['record_id'],source_file=str(paper),source_line=i,
     evidence_status='METADATA_ONLY_GENE_SPECIFIC_MECHANISM_NOT_YET_REVIEWED')
   if pmid not in found or len(candidate['abstract'])>len(found[pmid]['abstract']):found[pmid]=candidate
 save('local_literature_metadata.csv',list(found.values()))
 save('mechanism_evidence_candidates.csv',[dict(gene_id_v5=g,pmid=p,doi=found[p]['doi'] if p in found else 'NA',
       abstract_available=bool(found[p]['abstract'].strip()) if p in found else False,
       admission_status='NOT_ADMITTED_PENDING_GENE_MECHANISM_REVIEW',
       reason='PMID and DOI enable source isolation but abstract must establish exact gene, experimental mechanism and phenotype scope') for p,gs in links.items() for g in sorted(gs)])
 save('annotation_reference_metadata.csv',[dict(pmid=p,local_found=p in found,doi=found[p]['doi'] if p in found else 'NA',
    publication_year=found[p]['publication_year'] if p in found else 'NA',is_first_functional_discovery='NA') for p in sorted(wanted)])
 save('auxiliary_source_routes.csv',[
  dict(type='literature',source='Europe PMC',route='https://www.ebi.ac.uk/europepmc/webservices/rest/search',local=str(paper),gap='Exact gene-mechanism-experiment curation; publication metadata alone is insufficient'),
  dict(type='ortholog',source='Ensembl Plants Compara',route='https://rest.ensembl.org/homology/id/zea_mays/{gene_id}',local='V2 archived gene cards',gap='Mapped ortholog plus original species functional experiment and publication derivation'),
  dict(type='pathway',source='KEGG REST',route='https://rest.kegg.jp/get/zma:{gene_id}',local='kegg_full_gene_pathway_v5.csv and _kegg_raw_cache.json',gap='Per-assignment derivation and original gene-specific functional reference'),
  dict(type='NCBI_GO',source='NCBI Gene',route='https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz',local='raw/ncbi_gene2go_readme.txt',gap='All-species bulk file not additionally downloaded; official GPI already provides RefSeq crossrefs'),
  dict(type='QuickGO',source='EMBL-EBI',route='https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch?taxonId=4577',local='raw/quickgo_pilot.json',gap='Taxon query includes descendant taxa; downloaded GAF with exact taxon filter used'),
 ])
 assert sha(paper)==before
 inputs=list(read(O/'input_manifest.csv'));inputs.append(dict(path=str(paper),bytes=paper.stat().st_size,sha256=before));save('input_manifest.csv',inputs)
 result=dict(records=n,with_abstract=abstracts,with_doi=doi,with_doi_and_pmid=both,requested_pmids=len(wanted),matched_pmids=len(found),
    matched_with_abstract=sum(bool(r['abstract'].strip()) for r in found.values()),gene_paper_pairs=sum(len(gs) for gs in links.values()),
    metadata_does_not_establish_mechanism=True,new_E2_admitted=0)
 js('literature_metadata_receipt.json',result);print(result,flush=True)
if __name__=='__main__':main()
