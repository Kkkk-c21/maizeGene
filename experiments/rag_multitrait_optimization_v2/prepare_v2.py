"""Freeze source-grouped evaluation and build provenance-carrying chunk recipes."""

from collections import Counter, defaultdict
import csv
from hashlib import file_digest, sha256
import json
from pathlib import Path
import re
import sys

import numpy as np

OUT=Path(__file__).resolve().parent
EXP=OUT.parent
PRIOR=EXP/'rag_chunking_ablation_v1/formal_evaluation_v1'
V3=EXP/'maize_multitrait_v0_3'
sys.path.insert(0,str(PRIOR))
import build_cards as bc
old=bc.old

STRATEGIES=('S0_original','S0_mean','S2','S6','S7','S8','S9','S10','S12')
AGGREGATIONS=('Mean','Max','Top3 Mean','Softmax Pooling','Background Correction','Source-balanced Pooling')
QKEYS=('Q0','Q1','Q2','Q3','Q4')
STRICT_BANNED=('GO','literature','experimental_label','genetic_association','equivalence_orthology','pathway','symbol','historical_parent')
STATIC_DERIVED='fixed endpoint context from the exact trait name and registered definition, no gene mechanism'
WORD_CONTEXT=(
 (r'anthesis|flower|silk|tassel|pollen|anther|male fert|male ster', 'reproductive transition; floral organ development', 'reproductive meristem; tassel and ear development'),
 (r'kernel|endosperm|aleurone|embryo|grain.*(?:oil|protein|starch)', 'seed development; storage reserve accumulation', 'developing embryo and endosperm; grain filling'),
 (r'leaf|photosynth', 'leaf development and leaf physiology', 'vegetative leaf blade and sheath'),
 (r'root|phosphor|potassium|nitrogen','root growth and nutrient transport','root system during vegetative growth'),
 (r'drought|water use|rewater','water-deficit response and recovery','seedling or vegetative growth during water deficit and recovery'),
 (r'heat|cold|chill|salt','environmental stress response and acclimation','seedlings exposed to the specified environmental stress'),
 (r'plant height|internode|shoot|stalk|stem','shoot growth and internode elongation','vegetative stem and elongating internodes'),
 (r'ear|grain yield','reproductive organ development','developing ear and reproductive stages'),
)
FULL_VOCAB_CAP=180


def read(path):
    yield from bc.read_csv(path)


def sha(p):
    with p.open('rb') as f:return file_digest(f,'sha256').hexdigest()


def json_out(name, obj):
    (OUT/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')


def json_in(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def write(name, rows):
    cols=list(dict.fromkeys(k for row in rows for k in row))
    with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader()
        w.writerows({k:('NA' if v is None else v) for k,v in row.items()} for row in rows)


def valid(s):
    return s not in ('','NA','nan','None')


def refs(r):
    return ({'doi:'+s.lower().rstrip('.') for s in re.findall(r'10\.\d+/[^\s;|,]+',r['doi'])} |
            {'pmid:'+s for s in re.findall(r'\b\d{5,10}\b',r['pmid'])})


def components(labels):
    parent=list(range(len(labels)));owner={}
    def find(x):
        while parent[x]!=x:
            parent[x]=parent[parent[x]];x=parent[x]
        return x
    for i,r in enumerate(labels):
        ids=refs(r)|{'gene:'+r['gene_id_v5']}|{'obs:'+x for x in re.split(r';|\|',r['source_groups']) if valid(x)}
        for tag in ids:
            if tag in owner:parent[find(i)]=find(owner[tag])
            else:owner[tag]=i
    return list({p:sorted(x['gene_id_v5'] for i,x in enumerate(labels) if find(i)==p) for p in sorted({find(i) for i in range(len(labels))})}.values())


def query_spec(r):
    n=r['trait_name_en']
    if not valid(n): return {}
    base='maize '+n
    d=r['phenotype_definition']
    out={'Q0':[base]}
    if valid(d) and not d.startswith(('保持原始','Measurement definition remains','Measure as reported')):
        out['Q1']=[base+'; '+d]
    for pattern,process,tissue in WORD_CONTEXT:
        if re.search(pattern,n,re.I):
            out['Q2']=[base+'; '+process];out['Q3']=[base+'; '+tissue]
            out['Q4']=[base+'; '+x for x in dict.fromkeys(process.split('; ')+tissue.split('; '))]
            break
    return out


def freeze(genes, common, traits, labels):
    subsets=defaultdict(list)
    for r in labels:
        assert r['gene_id_v5'] in genes and r['label_type']=='direct_maize_functional_positive'
        subsets[r['trait_id']].append(r)
    public=list(read(old.BENCH/'benchmark_splits.csv'))
    union={r['gene_id_v5'] for r in public if r['assignment'] in ('test','test_omitted_mapping','query_positive')}
    published=defaultdict(list)
    for r in json_in(PRIOR/'frozen_folds.json'):
        published[r['trait']].append(dict(trait=r['trait'],cohort='historical_frozen_7',fold=r['split'],train=r['train'],test=r['test'],
            original_n=r['original_test_n'],base='historical_inm_common',candidate_hash=r['candidate_hash'],
            masking_status='prior_source_grouped_GO_removed',mask_expr=r['mask_expression_source'],inm_source_overlap=r['known_network_publication_overlap']))
    assert sum(map(len,published.values()))==32
    full_ids=set(subsets)|{r['trait_id'] for r in traits.values() if r['planned_24']=='True'}|set(published)
    eligibility=[];stats=[];folds=[]
    for trait in sorted(full_ids):
        rr=subsets[trait];by={r['gene_id_v5']:r for r in rr};assert len(by)==len(rr)
        approved={r['gene_id_v5'] for r in rr if r['approved_training_global']=='True'}
        provisional={r['gene_id_v5'] for r in rr if r['prior_exact_endpoint_train_candidate']=='True'}
        blocks=components(rr);n=len(rr)
        group_name=('coverage_only' if n==0 else 'single_positive_semantic' if n==1 else 'group_leave_one_out' if n<=4 else 'repeated_group_holdout' if n<=9 else 'group_cross_validation')
        candidate_folds=[]
        if n==1:
            candidate_folds=[('semantic_only_01',blocks[0])]
        elif n>=2 and len(blocks)>=2:
            if n<=4:
                groups=[[(f'loo_{i:02d}',b) for i,b in enumerate(blocks,1)]]
            else:
                k=min(len(blocks),2 if n<=9 else 5); repeats=4 if n<=9 else 1
                groups=[];seen=set()
                for rep in range(repeats):
                    buckets=[[] for _ in range(k)]
                    for b in sorted(blocks,key=lambda x:(-len(x),sha256(f'V2|{trait}|{rep}|{x}'.encode()).hexdigest())):
                        j=min(range(k),key=lambda num:(len(buckets[num]),num));buckets[j].extend(b)
                    new=[]
                    for i,b in enumerate(buckets,1):
                        key=tuple(sorted(b))
                        if key and key not in seen:seen.add(key);new.append((f'block_{rep+1:02d}_{i:02d}',list(key)))
                    groups.append(new)
            candidate_folds=[x for g in groups for x in g]
        new=[]
        for fold,test in candidate_folds:
            train=sorted(by.keys()-set(test)); papers_test=set().union(*(refs(by[g]) for g in test));papers_train=set().union(*(refs(by[g]) for g in train))
            assert set(train).isdisjoint(test) and papers_test.isdisjoint(papers_train)
            # A direct answer is absent from strict texts. An exact INM study overlap with a held-out label gates its network arm.
            conflict='doi:10.1038/s41588-022-01262-1' in papers_test or 'doi:10.1038/s41467-019-10602-5' in papers_test or 'pmid:31201335' in papers_test
            new.append(dict(trait=trait,cohort='v03_source_grouped_exploratory',fold=fold,train=train,test=sorted(test),original_n=len(test),
               base='all44303',candidate_hash=sha256('\n'.join(sorted(genes-set(train))).encode()).hexdigest(),
               masking_status='no_direct_GO_or_label_features',mask_expr='doi:10.1038/s41588-022-01262-1' in papers_test,
               inm_source_overlap=conflict,source_keys=sorted(papers_test)))
        ss=published[trait]+new;folds+=ss
        sources=set().union(*(refs(r) for r in rr)); row=traits[trait]
        eligibility.append(dict(trait=trait,english=row['trait_name_en'],chinese=row['trait_name_zh'],planned_24=row['planned_24'], known_direct_v03=n,
            strict_v5_labeled_genes=n,doi_count=sum(x.startswith('doi:') for x in sources),pmid_count=sum(x.startswith('pmid:') for x in sources),
            grouped_gene_publication_components=len(blocks),label_genes_in_LEGACY_text=n,label_genes_in_INM=len(by.keys()&common),historical_folds=len(published[trait]),
            new_folds=len(new),evaluation_tier=group_name,cohort_status='EVALUABLE' if ss else 'COVERAGE_ONLY' if not n else 'NA_INSEPARABLE_SOURCE_COMPONENTS',
            independent_novel_validation=False))
        stats.append(dict(trait=trait,complete_functional_library=n,site_registry_approved_only=len(approved),site_registry_approved_in_INM=len(approved&common),
           site_registry_approval_scope='current data registry; deployed seed config not inspected', prior_exact_endpoint_candidates=len(provisional),
           v03_current_exact_functional_pool_in_INM=len(by.keys()&common),known_positive_in_legacy_global_test_union=len(by.keys()&union),
           exact_endpoint_pool_excluded_by_global_union=len(provisional&union),
           provisional_gap_due_to_nonunion_rules=len(provisional-approved-union),
           fold_train_min=min((len(f['train']) for f in ss),default=None),fold_train_max=max((len(f['train']) for f in ss),default=None),
           fold_train_INM_min=min((len(set(f['train'])&common) for f in ss),default=None),fold_train_INM_max=max((len(set(f['train'])&common) for f in ss),default=None)))
    write('trait_eligibility.csv',eligibility);write('trait_seed_statistics.csv',stats)
    json_out('frozen_protocol_folds.json',folds)
    q={trait:query_spec(traits[trait]) for trait in sorted(full_ids)}
    json_out('query_provenance.json',dict(rule=STATIC_DERIVED,source=str(V3/'trait_registry.csv'),rules=WORD_CONTEXT,queries=q))
    return folds,q


def content(doc):
    f=old.find_sections(doc['text']); cards=defaultdict(list)
    for line in f['go']:
        cards['GO'].extend(t.strip('. ') for t in re.split(r';\s+(?=GO:)',line) if t.startswith('GO:'))
    for line in doc['text'].splitlines():
        if line.startswith('Known orthologs from Ensembl Plants include:'):
            cards['equivalence_orthology'] += [x.strip(' .') for x in line.split(':',1)[1].split(';') if re.search(r'Oryza sativa|Triticum',x)]
        if line.startswith('Associated KEGG pathways include:'):
            cards['pathway']+=re.findall(r'path:zma\d{5}',line)
        if line.startswith('PubMed literature includes:'):
            cards['literature']+=re.findall(r'(PMID:\d+\s+.*?)(?=;\s*PMID:\d+|$)',line)
    return cards


def corpus(genes, folds, queries, labels, traits):
    assert sha(old.EMB/'maize_gene_emb.npy')==next(r['sha256'] for r in read(PRIOR/'card_source_manifest.csv') if r['path'].endswith('maize_gene_emb.npy'))
    ids=(old.EMB/'maize_gene_ids.txt').read_text(encoding='utf-8-sig').splitlines(); assert set(ids)==genes
    prior_cards={x['gene_id_v5']:x for x in (json.loads(line) for line in (PRIOR/'source_maskable_gene_cards.jsonl').open(encoding='utf-8'))}
    extra=genes-set(prior_cards);domains,atlas=bc.sources(extra)
    context_count=defaultdict(Counter); card_extra={};features={}
    for row,doc in enumerate(old.existing_documents(old.INDEX)):
        assert doc['geneId']==ids[row]
        ext=content(doc);card_extra[ids[row]]=ext
        for src,facts in ext.items(): context_count[src].update(set(facts))
        features[ids[row]]=dict(length=len(doc['text']),PMIDs=len(set(re.findall(r'PMID:(\d+)',doc['text']))),evidence_ids=len(doc.get('evidenceIds',[])))
    assert len(card_extra)==44303
    keep={src:{v for v,count in sorted(freq.items(),key=lambda a:(-a[1],a[0]))[:FULL_VOCAB_CAP]} for src,freq in context_count.items()}
    title={r['pathway_id']:r['name'] for r in read(old.KEGG)}
    curated=defaultdict(list)
    for r in labels:
        name=traits[r['trait_id']]['trait_name_en']
        curated[r['gene_id_v5']].append((f'Maize functional intervention evidence for {name}.',r['trait_id'],r['evidence_ids'],sorted(refs(r))))
    assoc=defaultdict(list)
    for r in read(V3/'gene_trait_genetic_labels.csv'):
        g,t=r['gene_id_v5'],r['trait_id']
        if g not in genes or t not in traits or r['mapping_status']!='strict_from_audited_source' or len(assoc[g])>=1:continue
        if not valid(traits[t]['trait_name_en']):continue
        assoc[g].append((f'Maize genetic association with {traits[t]["trait_name_en"]}.',t,r['evidence_id'],r['source_id']))
    chunks=set(); counts=Counter(); sources=Counter(); cfile=OUT/'gene_chunk_recipes.jsonl'
    with cfile.open('w',encoding='utf-8',newline='\n') as handle:
        for row,gene in enumerate(ids):
            if gene in prior_cards:
                f=prior_cards[gene]['domain_facts'];t=prior_cards[gene]['expression_facts']
            else:
                js=sorted(domains.get(gene,{}))[:2]
                f=[dict(text=bc.DOMAIN_VOCAB[j][1]+'.',source_id='domain',signature_ids=sorted(domains[gene][j])) for j in js]
                t=[dict(text='Reference B73 expression among highest observed samples: '+re.sub(r'^\d+-','',name)+'.',source_id='expression',sample=name,tpm=value) for name,value in atlas.get(gene,[])]
            fs=[x['text'] for x in f];ts=[x['text'] for x in t];assert not set(fs)&set(ts)
            prior=bc.strategy(fs,ts); assert all(len(text)<=1100 for x in prior.values() for text in x)
            supportive=[]
            for src,facts in card_extra[gene].items():
                for value in sorted(set(facts)&keep[src],key=lambda v:(-context_count[src][v],v))[:1]:
                    text=title.get(value,value) if src=='pathway' else value
                    supportive.append(dict(source=src,text=text,locator=f'legacy_doc_row={row}; {value}'))
            supportive+= [dict(source='experimental_label',text=x[0],locator='|'.join((x[1],x[2],';'.join(x[3])))) for x in sorted(curated[gene])]
            supportive += [dict(source='genetic_association',text=x[0],locator='|'.join(x[1:])) for x in assoc[gene]]
            atoms=[dict(source='domain',text=x['text'],locator='|'.join(x['signature_ids'])) for x in f]
            atoms += [dict(source='expression',text=x['text'],locator=x['sample']) for x in t]
            for x in atoms+supportive:sources[x['source']]+=1
            recipe={'gene':gene,'row':row,'strict':atoms,'extra':supportive,'card_stats':features[gene]}
            handle.write(json.dumps(recipe,ensure_ascii=False)+'\n')
            for mode in ('strict','full'):
                for scheme, items in arms(recipe,mode).items():
                    for text,src in items:
                        if text!='@LEGACY': chunks.add(text)
                    counts[mode,scheme]+=int(bool(items))
    for variants in queries.values():
        for q in variants.values():chunks.update(q)
    assert all(len(x)<=1100 for x in chunks)
    json_out('encoding_vocabulary.json',sorted(chunks))
    json_out('protocol.json',dict(chunks=STRATEGIES,aggregations=AGGREGATIONS,query=QKEYS,anchor='S7 selected a priori for pooling and query ablations',
       pooling=dict(slice='Mean',aggregate='S7 Q0',query='S7 Mean',softmax_temperature=.1,top_k=3,background='count-stratified unlabeled candidate background, unsupervised mean centering',S12='highest similarity fragment per source, then top three sources using cached vectors'),
       source_vocabulary_cap=FULL_VOCAB_CAP,full_extra_terminal_facts_max_per_source=1,masked_source_exclusions=STRICT_BANNED,
       input_scope='all 44303 B73 v5; previous frozen candidate hashes unchanged, new groups frozen before any query score',
       network='prior INM-N or TBN-SD; unchanged k=60 reciprocal rank fusion; 0.5/0.5',no_MaizeNet=True,source_fact_counts=dict(sources)))
    write('corpus_text_coverage.csv',[dict(condition=m,scheme=a,n=n,denominator=44303) for (m,a),n in sorted(counts.items())])
    print('GENES',len(ids),'FOLDS',len(folds),'TRAITS',len({f['trait'] for f in folds}),'VOCAB',len(chunks),'SOURCE_FACTS',dict(sources),flush=True)


def arms(row, condition, mask_expr=False):
    strict=[(x['text'],x['source']) for x in row['strict'] if not(mask_expr and x['source']=='expression')]
    full=condition=='full'
    extras=list(dict.fromkeys((x['text'],x['source']) for x in row['extra'])) if full else []
    base=bc.strategy([t for t,s in strict if s=='domain'],[t for t,s in strict if s=='expression'])
    parent=base['S0'][0] if base['S0'] else ''
    ctx=[('@LEGACY','legacy')] if full else []
    obs=dict.fromkeys(s for _,s in strict+extras)
    joined=[]
    for src in obs:
        ts=[t for t,s in strict+extras if s==src]
        # Avoid re-encoding a large paper bundle. Full literature is represented by its matched archived text span and shared archived vector.
        if src in ('domain','expression'):
            joined.append(('\n'.join(ts),src))
        else:
            joined.extend((t,src) for t in ts)
    seq=[(t,'biochemistry' if s=='domain' else 'observational' if s=='expression' else s) for t,s in joined]
    return {
      'S0_original':ctx if full else ([(parent,'parent')] if parent else []),
      'S0_mean':ctx+([(parent,'parent')] if parent else [])+extras,
      'S2':ctx+[(t,'function' if not t.startswith('Reference') else 'expression') for t in base['S2']]+extras,
      'S6':ctx+joined,
      'S7':ctx+[(('This maize gene has a sequence-derived protein signature: ' if s=='domain' else 'This maize gene has a measured tissue-expression association: ')+t,s) for t,s in strict]+extras,
      'S8':ctx+[('Zea mays B73. '+t,s) for t,s in strict]+extras,
      'S9':ctx+([(parent,'parent')] if parent else [])+strict+extras,
      'S10':ctx+seq,
      'S12':ctx+strict+extras,
    }


def main():
    trait_rows=list(read(V3/'trait_registry.csv'));traits={r['trait_id']:r for r in trait_rows}
    labels=list(read(V3/'gene_trait_functional_labels.csv'));assert len(labels)==189
    ids=set((old.EMB/'maize_gene_ids.txt').read_text(encoding='utf-8-sig').splitlines());common={r['gene_id_v5'] for r in read(old.COMMON)}
    folds,queries=freeze(ids,common,traits,labels)
    corpus(ids,folds,queries,labels,traits)
    inputs=[V3/'trait_registry.csv',V3/'gene_trait_functional_labels.csv',V3/'gene_trait_genetic_labels.csv',old.INDEX,old.COMMON,old.KEGG,
            old.EMB/'maize_gene_ids.txt',old.EMB/'maize_gene_emb.npy',PRIOR/'frozen_folds.json',PRIOR/'source_maskable_gene_cards.jsonl',
            PRIOR/'encoding_texts.json', PRIOR/'chunk_vectors.npy',PRIOR/'encoder_completed.json',
            bc.DOMAIN,bc.EXPR,bc.DICT,bc.INDEX,old.BENCH/'benchmark_splits.csv',
            old.EXP/'maize_trait_kg_v0_2/two_stage_ranking_v1/two_stage_comparison.csv',old.EXP/'maize_trait_kg_v0_2/unified_model_evaluation_v1/grouped_benchmark_comparison.csv']
    write('input_manifest.csv',[dict(path=str(p),size=p.stat().st_size,sha256=sha(p)) for p in inputs])


if __name__=='__main__':main()
