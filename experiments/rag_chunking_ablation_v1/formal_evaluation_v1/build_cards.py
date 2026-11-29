"""Build a source-addressable, answer-masked corpus for the frozen benchmark."""

from collections import Counter, defaultdict
import csv
from hashlib import file_digest, sha256
import json
from pathlib import Path
import re
import sys

import numpy as np

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent))
import prepare_ablation as old

SCHEMES = ('S0', 'S2', 'S4', 'S5')
PHENOTYPE_QUERIES = {
    'hundred_kernel_weight': 'maize hundred kernel weight; grain mass per 100 mature kernels',
    'leaf_angle': 'maize mature leaf angle; leaf blade inclination relative to the stem',
    'plant_height_mature': 'maize mature plant height; height from the soil surface to the tassel tip',
    'seedling_survival_after_drought': 'maize seedling survival after drought stress and rewatering',
}
FEATURES = old.EXP/'maize_trait_kg_v0_2/multiomics_ranking_v1/gene_multiomics_features'
EXPR = FEATURES/'expression_blocks.npz'
INDEX = FEATURES/'gene_index_coverage.csv'
DICT = FEATURES/'feature_dictionary.csv'
DOMAIN = old.RAG/'evidence_enrichment_v2/evidence/gene_domain_entries_deduplicated.csv'
SOURCES = {'expression': 'GSE199932|10.1038/s41588-022-01262-1',
           'domain': 'MaizeGDB|Zm00001eb.1 InterProScan|sequence-derived generic signatures only'}
EXPRESSION_PUBLICATIONS = {'10.1038/s41588-022-01262-1'}
NETWORK_PUBLICATIONS = EXPRESSION_PUBLICATIONS | {'10.1038/s41467-019-10602-5'}
NETWORK_PMIDS = {'31201335'}  # Peng et al. ChIA–PET source in the INM Methods
# Generic biochemical structures only. The right-hand strings, rather than original names, become tokens.
DOMAIN_VOCAB = (
    (r'protein kinase|serine.threonine kinase|tyrosine kinase', 'Protein kinase catalytic domain'),
    (r'phosphatase', 'Phosphate hydrolysis enzyme domain'),
    (r'zinc.finger|zinc finger', 'Zinc finger domain'),
    (r'basic helix.loop.helix|\bbhlh\b', 'Basic helix-loop-helix DNA-binding domain'),
    (r'homeodomain|homeobox', 'Homeobox DNA-binding domain'),
    (r'\bmyb\b|sant domain', 'MYB-like DNA-binding domain'),
    (r'\bwrky\b', 'WRKY DNA-binding domain'),
    (r'\bbzip\b|leucine zipper', 'Basic leucine zipper DNA-binding domain'),
    (r'\bap2\b|\berf\b', 'AP2 DNA-binding domain'),
    (r'mads.box|mads domain', 'MADS-box DNA-binding domain'),
    (r'\bnac domain|nam domain', 'NAM family DNA-binding domain'),
    (r'rna.recognition motif|rna.binding|kh domain', 'RNA-binding domain'),
    (r'helicase', 'Nucleotide-dependent helicase domain'),
    (r'abc transporter|abc transport|major facilitator|ion channel|transmembrane transporter', 'Membrane transport domain'),
    (r'ubiquitin|\bf.box\b|cullin', 'Ubiquitin pathway domain'),
    (r'cytochrome p450|peroxidase|oxidoreductase|dehydrogenase', 'Oxidoreductase enzyme domain'),
    (r'glycosyltransferase|glycosyl transferase', 'Glycosyl transferase domain'),
    (r'glycoside hydrolase|glycosyl hydrolase', 'Glycoside hydrolase domain'),
    (r'methyltransferase', 'Methyl transferase domain'),
    (r'acyltransferase|acetyltransferase', 'Acyl transferase domain'),
    (r'lipase|esterase', 'Ester hydrolysis domain'),
    (r'protease|peptidase', 'Protein cleavage enzyme domain'),
    (r'pentatricopeptide|tetratricopeptide|armadillo repeat|ankyrin repeat|wd40', 'Repeat scaffold domain'),
    (r'heat shock protein|chaperon', 'Protein folding chaperone domain'),
    (r'dna polymerase|nuclease|chromatin remod', 'Nucleic acid processing domain'),
    (r'tubulin|actin|microtubule', 'Cytoskeletal protein domain'),
    (r'lectin|carbohydrate.binding', 'Carbohydrate-binding domain'),
    (r'\batpase\b|\bgtpase\b', 'Nucleotide hydrolysis domain'),
)


def read_csv(path):
    yield from old.read_csv(path)


def write_csv(name, records):
    with (OUT/name).open('w',encoding='utf-8-sig',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(records[0]));writer.writeheader();writer.writerows(records)


def write_json(name, payload):
    (OUT/name).write_text(json.dumps(payload,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')


def sha(path):
    with path.open('rb') as handle:
        return file_digest(handle,'sha256').hexdigest()


def frozen():
    manifests={}
    groups=defaultdict(list)
    path=old.BENCH/'benchmark_splits.csv'
    labels={r['label_id']:r for r in read_csv(old.BENCH/'benchmark_labels.csv')}
    for row in read_csv(path):
        if not row['benchmark_id'].startswith('S:'):
            continue
        key=(row['benchmark_id'],row['split_id'])
        if row['row_type']=='candidate_manifest':
            manifests[key]=row
        elif row['row_type']=='label_assignment':
            groups[key].append(row)
    common={r['gene_id_v5']:r['gene_id_original'] for r in read_csv(old.COMMON)}
    assert len(manifests)==32 and len(common)==25289
    folds=[]
    for key,m in sorted(manifests.items()):
        bucket=groups[key]; train=[r for r in bucket if r['assignment']=='train']; test=[r for r in bucket if r['assignment'].startswith('test')]
        tr={r['gene_id_v5'] for r in train}; te=[r['gene_id_v5'] for r in test if r['assignment']=='test']
        components={labels[r['label_id']]['source_component_id'] for r in test}
        refs=[r for r in labels.values() if r['source_component_id'] in components and r['evidence_layer']=='functional']
        refs.extend(labels[r['label_id']] for r in test)
        pubs=sorted({p.rstrip('.').lower() for r in refs for p in re.findall(r'10\.\d+/[^\s;|,]+',r['doi'])})
        assert len(tr)==len(train) and len(te)==len(set(te)) and tr.isdisjoint(te)
        assert {r['source_component_id'] for r in train}.isdisjoint({r['source_component_id'] for r in test})
        assert {r['gene_id_v5'] for r in refs if r['gene_id_v5'].startswith('Zm00001eb')}.isdisjoint(tr)
        candidate=sorted(common.keys()-tr)
        assert len(candidate)==float(m['candidate_count']) and set(te)<=set(candidate)
        assert sha256('\n'.join(candidate).encode()).hexdigest()==m['candidate_ids_sha256_sorted_lf']
        assert len(test)==float(m['original_test_count']) and len(te)==float(m['scorable_test_count'])
        pmids=sorted({p for r in refs for p in re.findall(r'\b\d{5,10}\b',r['pmid'])})
        folds.append(dict(benchmark_id=key[0],trait=m['trait_id'],split=key[1],train=sorted(tr),test=te,
             original_test_n=len(test),test_original_ids=[r['original_gene_id'] for r in test],
             candidate_count=len(candidate),candidate_hash=m['candidate_ids_sha256_sorted_lf'],heldout_publications=pubs,
             heldout_PMIDs=pmids,heldout_components=sorted(components),
             mask_expression_source=bool(EXPRESSION_PUBLICATIONS.intersection(pubs)),
             known_network_publication_overlap=bool(NETWORK_PUBLICATIONS.intersection(pubs) or NETWORK_PMIDS.intersection(pmids)),
             heldout_source_resolvable=bool(pubs or pmids)))
    return folds, common


def sources(genes):
    signature=[(re.compile(query,re.I),phrase) for query,phrase in DOMAIN_VOCAB]
    domains=defaultdict(dict)
    for r in read_csv(DOMAIN):
        gene=r['gene_id_v5']
        if gene not in genes or r['evidence_id']!='EVIDENCE:55213ee5f5ceb2db' or not re.fullmatch(r'PF\d{5}',r['signature_id']):
            continue
        for i,(rule,_) in enumerate(signature):
            if rule.search(r['annotation_name']):
                domains[gene].setdefault(i,set()).add(r['signature_id']+'|'+r['domain_id'])
    order=[r['gene_id_v5'] for r in read_csv(INDEX)]
    sample=[r['feature_name'] for r in read_csv(DICT) if r['block']=='transcriptome']
    with np.load(EXPR,allow_pickle=False) as bundle:
        raw=bundle['transcriptome_tpm']
    assert raw.shape==(len(order),len(sample))==(44303,26)
    atlas={}
    for i,gene in enumerate(order):
        if gene not in genes:
            continue
        vals=raw[i]
        # Ties are broken by source sample position. Only reported positive TPM values provide facts.
        candidates=[j for j in np.argsort(-np.nan_to_num(vals,nan=-np.inf),kind='stable') if np.isfinite(vals[j]) and vals[j]>0]
        atlas[gene]=[(sample[j],float(vals[j])) for j in candidates[:2]]
    return domains,atlas


def strategy(function, tissue):
    atoms=function+tissue
    whole='\n'.join(atoms)
    assert len(whole)<=1100  # every masked S0 card is an original-size single chunk
    arms={'S0':[whole], 'S2':function+['\n'.join(tissue)], 'S4':['\n'.join(function)]+tissue, 'S5':[whole]+atoms}
    return {method:list(dict.fromkeys(v for v in pieces if v)) for method,pieces in arms.items()}


def build():
    folds,common=frozen()
    domains,atlas=sources(common)
    cards=[]; vocabulary=set(); variants=defaultdict(set)
    for gene in sorted(common):
        ids=sorted(domains.get(gene,{}))[:2]
        f=[DOMAIN_VOCAB[j][1]+'.' for j in ids]
        measurements=atlas.get(gene,[])
        t=[f'Reference B73 expression among highest observed samples: {re.sub(r"^\d+-", "", name)}.' for name,_ in measurements]
        sliced=strategy(f,t)
        fallback=strategy(f,[])
        for method,pieces in sliced.items():
            vocabulary.update(pieces);variants[method].update(pieces)
        if any(fold['mask_expression_source'] for fold in folds):
            vocabulary.update(text for pieces in fallback.values() for text in pieces)
        cards.append(dict(gene_id_v5=gene,domain_facts=[dict(text=phrase,source_id='domain',signature_ids=sorted(domains[gene][j])) for j,phrase in zip(ids,f)],
                          expression_facts=[dict(text=phrase,source_id='expression',sample=name,tpm=value) for phrase,(name,value) in zip(t,measurements)],
                          variants=sliced,variants_without_expression=fallback))
    with (OUT/'source_maskable_gene_cards.jsonl').open('w',encoding='utf-8',newline='\n') as handle:
        for card in cards:
            handle.write(json.dumps(card,ensure_ascii=False)+'\n')
    write_json('frozen_folds.json',folds)
    write_json('encoding_texts.json',sorted(vocabulary))
    write_json('protocol.json',dict(schemes=SCHEMES,aggregation='unweighted mean of per-chunk cosine; S0 screened card has one chunk, no boundaries inferred',
               full_retrieval_context='legacy complete pooled vector is one extra shared chunk for all arms; intact card, GO-E/GO-S and source refs kept only in retrieval',
               strict_removed=['legacy pooled vector and full card prose','PMID and DOI text','native gene symbols and aliases','all GO','all KEGG','all trait and intervention conclusions'],
               strict_sources=SOURCES, strict_expression='up to two largest reported positive measurements after deterministic ties, encode actual tissue/stage labels; TPM retained as provenance only',
               strict_domain='up to two closed-vocabulary generic molecular families per gene, PFam InterProScan only; no direct domain names',
               domain_rules=DOMAIN_VOCAB, new_query_phrases=PHENOTYPE_QUERIES, fixed_RRF={'k':60,'weights':[.5,.5]},
               candidate_rule='original frozen candidate set, no gene dropped for absent evidence. Matched finite support separately reported',
               network_source_overlap_check=dict(doi=sorted(NETWORK_PUBLICATIONS),pmid=sorted(NETWORK_PMIDS)),
               GO_in_strict='always NA; no GO in strict cards or fusion'))
    paths=[old.BENCH/'benchmark_splits.csv',old.BENCH/'benchmark_labels.csv',old.COMMON,DOMAIN,EXPR,INDEX,DICT,
           old.EMB/'maize_gene_emb.npy',old.EMB/'maize_gene_ids.txt',old.EMB/'manifest.json',*old.QUERIES.values()]
    write_csv('card_source_manifest.csv',[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in paths])
    print('SOURCE_MASKED_CARDS',len(cards),'folds',len(folds),'unique_chunk_texts',len(vocabulary),
          'unique_by_arm', {k:len(v) for k,v in variants.items()},'folds_masking_INM_source',sum(f['mask_expression_source'] for f in folds),flush=True)


if __name__=='__main__':
    build()
