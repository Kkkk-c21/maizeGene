"""Preserve full GAF fields, map official GPI cross-references and freeze a limited E1."""
import csv,gzip,json,re,sys
from collections import Counter,defaultdict
from pathlib import Path
from datetime import datetime
O=Path(__file__).resolve().parent;V=O.parent/'rag_multitrait_optimization_v2'
sys.path.insert(0,str(V))
from prepare_v2 import read,sha,old,json_in
ROOT=Path(r'D:\cyq\1\plant-kg-audit-baseline-20260812\PlantKG-data')
LOCAL=ROOT/'maizegdb/raw'
FIELDS=('DB','DB_Object_ID','DB_Object_Symbol','Qualifier','GO_ID','Reference','Evidence_Code','With_From','Aspect','DB_Object_Name','DB_Object_Synonym','DB_Object_Type','Taxon','Date','Assigned_By','Annotation_Extension','Gene_Product_Form_ID')
def save(name,rr):
 rr=list(rr);cols=list(dict.fromkeys(k for r in rr for k in r))
 with (O/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,cols);w.writeheader();w.writerows({k:'NA' if v is None else v for k,v in r.items()} for r in rr)
def js(n,v):(O/n).write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf-8')
def gaf(path):
 with gzip.open(path,'rt',encoding='utf-8') as f:
  for i,l in enumerate(f,1):
   if l.startswith('!'):continue
   ss=l.rstrip('\n\r').split('\t');assert len(ss)==17,(path,i,len(ss))
   yield dict(zip(FIELDS,ss))|dict(raw_file=str(path),raw_line=i)
def main():
 genes=set((old.EMB/'maize_gene_ids.txt').read_text(encoding='utf-8-sig').splitlines())
 paths=[LOCAL/'Zm-B73-REFERENCE-NAM-5.0-GMs-GOTerms.csv.gz',LOCAL/'maize-gamer-v4/maize.B73.AGPv4.aggregate.gaf.gz']
 fields=[]
 with gzip.open(paths[0],'rt',encoding='utf-8') as f:
  reader=csv.DictReader(f);header=reader.fieldnames;raw_old={(r['gene_model'],go) for r in reader for go in re.findall(r'GO:\d{7}',r['obo_terms'])}
 fields.append(dict(file=str(paths[0]),columns='|'.join(header),reference_present=False,qualifier_present=False,evidence_present=False,conclusion='MISSING_IN_ORIGINAL_DOWNLOAD_NOT_ONLY_CLEANING'))
 mapping={};map_rows=[]
 gpi=O/'raw/MAIZE-uniprot.gpi.gz'
 with gzip.open(gpi,'rt',encoding='utf-8') as f:
  for i,l in enumerate(f,1):
   if l.startswith('!'):continue
   ss=l.rstrip('\r\n').split('\t');assert len(ss)==11
   links=set(re.findall(r'Zm00001eb\d{6}(?:_T\d+)?',ss[9]))
   gs={x.split('_')[0] for x in links};valid=gs&genes
   status='STRICT_OFFICIAL_GPI_EXACT_V5_GENE' if len(gs)==len(valid)==1 else 'ONE_TO_MANY' if len(gs)>1 else 'UNMAPPED_OR_OUTSIDE44303'
   p=ss[0].split(':',1)[-1];mapping[p]=next(iter(valid)) if status.startswith('STRICT') else None
   map_rows.append(dict(protein_id=p,gene_id_v5=mapping[p],mapping_status=status,official_transcripts='|'.join(sorted(links)),raw_crossrefs=ss[9],raw_line=i,source=str(gpi)))
 save('strict_id_mapping.csv',map_rows)
 # Preserve all official annotations, including failed mappings and negative qualifiers.
 official=list(gaf(O/'raw/MAIZE-uniprot.gaf.gz'))
 assert len(official)>2
 for r in official[:2]:
  assert '4577' in r['Taxon'] and r['GO_ID'].startswith('GO:') and r['Reference'] and r['Evidence_Code']
 names={r['id']:r['name'] for r in read(O.parents[1]/'data/maizegdb/core/nodes_go.csv')}
 # Names and namespaces come from the exact local GO ontology already used in V2.
 obo=ROOT/'ontology/go-basic.obo';term={};cur={}
 for line in obo.read_text(encoding='utf-8-sig').splitlines():
  if line=='[Term]':cur={};continue
  if line.startswith('id: GO:'):cur['id']=line[4:];term[cur['id']]=cur
  if line.startswith('name: '):cur['name']=line[6:]
  if line.startswith('namespace: '):cur['namespace']=line[11:]
  if line=='is_obsolete: true':cur['obsolete']=True
 rule_pairs=set()
 for line in (O/'raw/interpro2go').read_text(encoding='utf-8').splitlines():
  if line.startswith('!'):continue
  hit=re.search(r'InterPro:(IPR\d+).*?(GO:\d{7})',line)
  if hit:rule_pairs.add(hit.groups())
 assert len(rule_pairs)>1000
 accepted=defaultdict(set);counts=Counter();mapped_pairs=set();allmapped=set();rows=[]
 for number,r in enumerate(official,1):
  g=mapping.get(r['DB_Object_ID']);t=term.get(r['GO_ID'],{})
  r.update(annotation_id=f'GOA:{number}',gene_id_v5=g,GO_name=t.get('name',names.get(r['GO_ID'],'NA')),
     mapping_status='STRICT_OFFICIAL_GPI_EXACT_V5_GENE' if g else 'UNMAPPED_OR_AMBIGUOUS',date_role='annotation_date_not_discovery_date',
     evidence_category='EXPERIMENTAL' if r['Evidence_Code'] in ('EXP','IDA','IPI','IMP','IGI','IEP','HTP','HDA','HMP','HGI','HEP') else 'ELECTRONIC' if r['Evidence_Code']=='IEA' else 'INFERRED_OR_AUTHOR_STATEMENT',
     E1_admission='NOT_ADMITTED',admission_reason='Outside limited auditable sequence-to-molecular-function branch')
  counts[r['Evidence_Code']]+=1
  if g:allmapped.add(g);mapped_pairs.add((g,r['GO_ID']))
  qualify=(g and 'NOT' not in r['Qualifier'].split('|') and r['Aspect']=='F' and t.get('namespace')=='molecular_function'
    and r['Taxon']=='taxon:4577' and any((ipr,r['GO_ID']) in rule_pairs for ipr in re.findall(r'IPR\d+',r['With_From']))
    and not t.get('obsolete',False) and r['GO_ID']!='GO:0003674' and r['Reference']=='GO_REF:0000002'
    and r['Evidence_Code']=='IEA' and r['Assigned_By']=='InterPro' and re.fullmatch(r'InterPro:IPR\d+(?:\|InterPro:IPR\d+)*',r['With_From']))
  if qualify:
   r.update(E1_admission='ADMITTED_CONDITIONAL_SEQUENCE_RULE',admission_reason='Official GO_REF:0000002 InterProScan sequence match; molecular function only, no target phenotype assertion or gene-paper transfer. Development evaluation, not historical-time or complete rule-curation isolation.')
   accepted[g].add(r['GO_ID'])
  try:datetime.strptime(r['Date'],'%Y%m%d');r['date_valid']=True
  except ValueError:r['date_valid']=False
  rows.append(r)
 save('annotation_evidence.csv',rows)
 old_rows=list(gaf(paths[1]));bad=0
 for r in old_rows:
  try:datetime.strptime(r['Date'],'%Y%m%d')
  except ValueError:bad+=1
 fields.append(dict(file=str(paths[1]),columns='|'.join(FIELDS),reference_present=True,qualifier_present=True,evidence_present=True,records=len(old_rows),invalid_dates=bad,placeholder_reference=sum(r['Reference']=='MG:0000' for r in old_rows),conclusion='FIELDS_PRESENT_BUT_DERIVATION_PLACEHOLDER_NOT_RECOVERED_FROM_AGGREGATE'))
 save('local_field_recovery_audit.csv',fields)
 # Freeze one extra source span per gene, matching the V2 compact-source cap.
 # GO lexical order is fixed without phenotype/rank information.
 selected={g:sorted(ts)[0] for g,ts in accepted.items()}
 extra={g:dict(go_id=t,text=f'Gene Ontology molecular function: {term[t]["name"]}.',relation_text=f'This maize gene has a sequence-inferred molecular function: {term[t]["name"]}.') for g,t in selected.items()}
 js('admitted_GO_texts.json',extra)
 folds=json_in(V/'frozen_protocol_folds.json');labels=list(read(O.parent/'maize_multitrait_v0_3/gene_trait_functional_labels.csv'))
 save('positive_GO_coverage.csv',[dict(trait=f['trait'],cohort=f['cohort'],fold=f['fold'],test_n=f['original_n'],
   mapped_test=len(f['test']),test_with_official_GO=sum(g in allmapped for g in f['test']),test_with_admitted_GO=sum(g in extra for g in f['test']),
   source_isolation_scope='sequence-based MF, no target phenotype or test publication transfer',temporal_evaluation='NA') for f in folds])
 save('annotation_comparison.csv',[dict(old_gene_GO_pairs=len(raw_old),official_mapped_gene_GO_pairs=len(mapped_pairs),
   pair_overlap=len(raw_old&mapped_pairs),new_pairs=len(mapped_pairs-raw_old),old_pairs_with_new_source_provenance=len(raw_old&mapped_pairs),
   restoration_note='same pair gains independent source record; not proof of original annotation lineage',
   mapped_genes=len(allmapped),admitted_GO_genes=len(extra),admitted_raw_records=sum(r['E1_admission'].startswith('ADMITTED') for r in rows),**counts)])
 paths += [gpi,O/'raw/MAIZE-uniprot.gaf.gz',O/'raw/interpro2go',O/'raw/GO_REF_0000002.html',O.parents[1]/'data/maizegdb/core/nodes_go.csv',obo,V/'frozen_protocol_folds.json',V/'gene_chunk_recipes.jsonl',V/'vectors.npy',V/'S11_context_vectors.npy',V/'per_fold_metrics.csv']
 save('input_manifest.csv',[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in paths])
 receipts=json_in(O/'download_receipts.json')
 save('data_source_manifest.csv',[dict(file=str(O/'raw'/n),**r) for n,r in receipts.items()]+[dict(file=str(p),status='LOCAL_REUSED',sha256=sha(p)) for p in paths[:2]])
 js('protocol.json',dict(stage='READY_E1',groups={'E0':'exact V2 baseline','E1':'E0 plus auditable InterPro-derived molecular GO','E2':'NA no reviewed independent gene-mechanism evidence','E3':'NA ortholog function original experiments not verified','E4':'NA KEGG per-assignment derivation unresolved','E5':'identical admitted union to E1','E6':'V2 full knowledge retrieval control'},
  field_policy='all GAF fields raw preserved',GO_ref='https://geneontology.org/GO_REF/0000002',annotation_date_is_not_discovery=True,
  scope='conditional developmental source-screened prediction, no temporal independence claim',source_cap=1,selection='GO lexical ID, fixed before scores',
  admitted_genes=len(extra),full_GO_rows=len(rows),mapping='explicit official GPI transcript crossref -> parent v5, all ambiguous protein mappings excluded',
  preserved='V2 query, masked baseline, folds, mean pooling, INM-N/TBN-SD and RRF 0.5/0.5 k60'))
 print('OFFICIAL_ROWS',len(rows),'MAPPED_GENES',len(allmapped),'ADMITTED_GENES',len(extra),'EVIDENCE',counts,flush=True)
if __name__=='__main__':main()
