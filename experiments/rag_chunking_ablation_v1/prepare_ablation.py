"""Recover historical text and rankings, check leakage, and freeze a technical pilot."""

import base64
from collections import Counter, defaultdict
import csv
from hashlib import sha256, file_digest
import json
from pathlib import Path
import re
from statistics import mean

import numpy as np
from scipy.stats import rankdata


OUT = Path(__file__).resolve().parent
PROJECT = OUT.parents[1]
EXP = PROJECT / 'experiments'
H = EXP / 'multi_trait_prediction_v1'
RAG = EXP / 'rag_gene_ranking_v1'
GO = H / 'GO_functional_ranking_full_v1'
FUSION = H / 'GO_A2_INM_fusion_validation_v1'
DTA = H / 'flowering_DTA_LOO_and_label_expansion_v1'
BENCH = EXP / 'maize_trait_kg_v0_2/unified_benchmark_v1'
PLANTKG = Path(r'D:\cyq\1\plant-kg-audit-baseline-20260812')
INDEX = PLANTKG / 'PlantKG-data/maizegdb/embeddings/graphrag_index.json'
EMB = PROJECT / 'embeddings/maize-gene-emb-768-full'
KERNEL_CSV = RAG / 'rag_gene_ranking_v2/results/A0_A1_all44303.csv'
TBN_CSV = H / 'tassel_branch_number_RAG_v1/results/TBN_RAG_A0_A1_all44303.csv'
COMMON = FUSION / 'audit/strict_common_identity.csv'
OBO = PLANTKG / 'PlantKG-data/ontology/go-basic.obo'
KEGG = PLANTKG / 'PlantKG-data/Zea_mays/assembly-mapping/b73-v1-v5/transcript-detail-20260904/kegg_full_pathway_meta_v5.csv'
CUTS = (50, 100, 500, 1000)
CARD_LENGTH_CUTS = (1000, 1650, 2200)
SCHEMES = ('S1', 'S2', 'S3', 'S4', 'S5', 'S5_same_evidence_joined')
FAMILIES = {'kernel': 'kernel_development', 'TBN': 'tassel_branch_number'}
QUERIES = {
    'kernel_development': RAG / 'retrieval/query_vector.npy',
    'tassel_branch_number': H / 'tassel_branch_number_RAG_v1/retrieval/query_vector.npy',
    'days_to_anthesis': DTA / 'task_A/query_vector.npy',
}
TARGET_PATTERNS = {
    'kernel_development': r'\b(?:seed|kernel|endosperm|embryo) (?:development|formation|maturation)\b|\bdefective kernel\b',
    'tassel_branch_number': r'\btassel branch(?:ing| number|es)\b|\b(?:reduced|increased) tassel branching\b',
    'days_to_anthesis': r'\b(?:flowering time|days to anthesis|floral transition|photoperiodic flowering)\b',
    'plant_height_mature': r'\b(?:mature plant height|plant height|dwarf(?:ism| phenotype))\b',
    'leaf_angle': r'\b(?:leaf angle|leaf inclination|leaf erectness)\b',
    'hundred_kernel_weight': r'\b(?:(?:100|hundred)[ -](?:kernel|grain)[ -]weight)\b',
    'seedling_survival_after_drought': r'\b(?:seedling survival|drought survival|survival after (?:drought|rewatering))\b',
}


def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f)


def write_csv(name, records):
    with (OUT / name).open('w', encoding='utf-8-sig', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def write_json(name, value):
    (OUT / name).write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False), encoding='utf-8')


def read_json(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def existing_documents(path):
    """Incrementally decode the documents array as in historical rag_gene_ranking_v1_run.py."""
    decoder = json.JSONDecoder()
    with path.open(encoding='utf-8-sig') as handle:
        buffer = handle.read(65536)
        marker = buffer.index('"documents"')
        pos = buffer.index('[', marker) + 1
        while True:
            while pos < len(buffer) and buffer[pos] in ' \t\r\n,':
                pos += 1
            if pos < len(buffer) and buffer[pos] == ']':
                return
            try:
                doc, end = decoder.raw_decode(buffer, pos)
            except json.JSONDecodeError:
                tail = handle.read(65536)
                if not tail:
                    raise
                buffer, pos = buffer[pos:] + tail, 0
                continue
            yield doc
            pos = end


def find_sections(card):
    fields = dict(function=[], go=[], pathway=[], expression=[], literature=[])
    prefixes = {
        'Functional evidence indicates:': 'function',
        'Associated GO terms include:': 'go',
        'Associated KEGG pathways include:': 'pathway',
        'PubMed literature includes:': 'literature',
    }
    for line in card.splitlines():
        for prefix, field in prefixes.items():
            if line.startswith(prefix):
                fields[field].append(line[len(prefix):].strip())
                break
        if line.startswith('Expression atlas (') and ' includes:' in line:
            fields['expression'].append(line.split(' includes:', 1)[1].strip())
    return fields


def chunks(fields, bp_ids, pathway_names):
    def clean(texts):
        return list(dict.fromkeys(x.strip(' .;') for x in texts if x.strip(' .;')))

    function = [x for x in fields['function'] if x.lower() not in {'unavailable', 'unknown', 'no annotation'}]
    function_atoms = clean(x for item in function for x in re.split(r';\s+|(?<=[.!?])\s+(?=[A-Z])', re.sub(r'^GO-supported functional annotation:\s*', '', item)))
    path_ids = re.findall(r'path:zma\d{5}', ' '.join(fields['pathway']))
    paths = [f'KEGG pathway {p} {pathway_names.get(p, "")}' for p in path_ids]
    mechanisms = clean([x for x in function_atoms if re.search(r'\b(?:regulat\w+|signali?ling|signal transduction|pathway|biosynth\w+|transport\w*|cataly\w+|phosphorylat\w+)\b', x, re.I)] + paths)
    process = [x for line in fields['go'] for x in re.split(r';\s+(?=GO:)', line)
               if x.split(' ', 1)[0] in bp_ids]
    expression = [f'Expression in {x}' for line in fields['expression'] for x in line.split('; ') if 'FPKM' in x]
    joined_function = [' '.join(function)] if function else []
    multi = clean(joined_function + function_atoms + mechanisms + process + expression)
    raw = clean(function_atoms + mechanisms + process + expression)
    return dict(S1=joined_function, S2=function_atoms, S3=mechanisms, S4=clean(process + expression),
                S5=multi, S5_same_evidence_joined=['\n'.join(multi)] if multi else [],
                same_evidence_distinct_atomic_sources=raw)


def read_evaluation():
    splits = list(read_csv(BENCH / 'benchmark_splits.csv'))
    manifests = [r for r in splits if r['benchmark_id'].startswith('S:') and r['row_type'] == 'candidate_manifest']
    assignments = [r for r in splits if r['benchmark_id'].startswith('S:') and r['assignment'] == 'test']
    labels = {r['label_id']: r for r in read_csv(BENCH / 'benchmark_labels.csv')}
    exposed_source_pmid = defaultdict(set)
    groups = defaultdict(set)
    assert len(manifests) == 32
    for row in assignments:
        k = row['trait_id'], row['gene_id_v5']
        groups[k].add(row['split_id'])
        label = labels[row['label_id']]
        exposed_source_pmid[k].update(re.findall(r'\b\d{5,9}\b', label['pmid']))
    dta = list(read_csv(DTA / 'task_A/heldout_gene_ranks_5folds.csv'))
    folds = read_json(GO / 'config/fixed_splits_with_mapping.json')
    assert len(folds) == 200
    all_test = {r['gene_id_v5'] for r in splits if r['assignment'] in ('test','query_positive')}
    all_test.update(r['heldout_v5'] for r in dta)
    for row in folds:
        trait = FAMILIES[row['trait']]
        for gene in row['test_v5']:
            groups[trait, gene].add('historical_100_rounds')
            all_test.add(gene)
    for row in dta:
        groups['days_to_anthesis', row['heldout_v5']].add('historical_DTA_LOO')
    return groups, exposed_source_pmid, all_test, manifests, dta, folds


def some_numbers(n):
    return int(float(n))


def baseline_recall(folds, dta):
    identity = [r['gene_id_v5'] for r in read_csv(COMMON)]
    assert len(identity) == len(set(identity)) == 25289
    ix = {g: i for i, g in enumerate(identity)}
    static = {}
    for trait, file, field in [('kernel', KERNEL_CSV, 'A0_score'), ('TBN', TBN_CSV, 'card_similarity')]:
        values = {r['gene_id_v5']: float(r[field]) for r in read_csv(file)}
        static[trait] = np.array([values[g] for g in identity])
    history = {(r['trait'], int(r['repeat']), r['method']): r for r in read_csv(FUSION / 'fusion_per_round.csv')}
    metrics = []
    for f in folds:
        trait, round_id = f['trait'], f['repeat']
        path = FUSION / f'per_round/{trait}_{round_id:03d}_common_scores.npz'
        with np.load(path, allow_pickle=False) as cache:
            cand = cache['candidate_common_indices']
            local = {i: j for j, i in enumerate(cand)}
            assert all(ix.get(g, -1) not in local for g in f['train_v5'])
            test = [local[ix[g]] for g in f['test_v5']]
            assert len(test) == len(set(test)) == f['mapped_test_denominator']
            a2, inm = cache['A2'], cache['INM']
            fused = .5 / (60 + rankdata(-a2)) + .5 / (60 + rankdata(-inm))
            assert np.allclose(fused, cache['A2_INM'], rtol=0, atol=1e-15)
            for name, score in [('A0', static[trait][cand]), ('A2', a2), ('A2+INM', fused)]:
                mins, maxs = (rankdata(-score, method=method)[test] for method in ('min', 'max'))
                vals = {f'Recall@{k}': float(np.clip((k-mins+1)/(maxs-mins+1), 0, 1).mean()) for k in CUTS}
                if name != 'A0':
                    assert all(abs(float(history[trait, round_id, name][metric]) - value) < 1e-13 for metric, value in vals.items())
                metrics.append(dict(trait=FAMILIES[trait], protocol='historical_shared_100_rounds', split_id=round_id,
                                    strategy='S0_archive', branch=name, candidates=len(cand), original_test=f['original_test_denominator'],
                                    scored_test=len(test), source_file=str(path), **vals))
    for r in dta:
        if r['method'] not in {'A0', 'A2', 'A2+INM-N'}:
            continue
        lo, hi = int(r['rank_min']), int(r['rank_max'])
        metrics.append(dict(trait='days_to_anthesis', protocol='historical_5_DTA_LOO_cases', split_id=r['fold'],
                            strategy='S0_archive', branch=r['method'].replace('+INM-N','+INM'), candidates=r['candidate_count'],
                            original_test=1, scored_test=1, source_file=str(DTA / 'task_A/heldout_gene_ranks_5folds.csv'),
                            **{f'Recall@{k}': min(1., max(0., (k-lo+1)/(hi-lo+1))) for k in CUTS}))
    write_csv('historical_recall_per_split.csv', metrics)
    result = []
    for trait, proto, branch in sorted({(r['trait'], r['protocol'], r['branch']) for r in metrics}):
        selection = [r for r in metrics if (r['trait'],r['protocol'],r['branch']) == (trait,proto,branch)]
        result.append(dict(trait=trait, protocol=proto, strategy='S0_archive', branch=branch, n_splits=len(selection),
                           candidate_min=min(int(r['candidates']) for r in selection), candidate_max=max(int(r['candidates']) for r in selection),
                           mapped_test_min=min(r['scored_test'] for r in selection), mapped_test_max=max(r['scored_test'] for r in selection),
                           positive_coverage=sum(r['scored_test'] for r in selection)/sum(r['original_test'] for r in selection),
                           evaluation_scope='conditional_retrieval_current_knowledge',
                           **{f'Recall@{k}': mean(r[f'Recall@{k}'] for r in selection) for k in CUTS}))
    assert len(result) == 9, result
    write_csv('historical_recall_s0.csv', result)


def prepare():
    ids = (EMB / 'maize_gene_ids.txt').read_text(encoding='utf-8-sig').splitlines()
    vectors = np.load(EMB / 'maize_gene_emb.npy', mmap_mode='r', allow_pickle=False)
    assert vectors.shape == (44303, 768) and len(set(ids)) == 44303
    bp = set()
    for stanza in OBO.read_text(encoding='utf-8-sig').split('[Term]')[1:]:
        stanza = stanza.split('\n[',1)[0]
        if '\nnamespace: biological_process\n' in stanza and '\nis_obsolete: true\n' not in stanza:
            bp.update(re.findall(r'(?m)^(?:id|alt_id): (GO:\d+)$',stanza))
    assert len(bp) > 10000, 'GO BP column not identified'
    names = {r['pathway_id']: r['name'] for r in read_csv(KEGG)}
    groups, labels_pmid, all_test, manifests, dta, folds = read_evaluation()
    test_by_gene = defaultdict(set)
    for trait, gene in groups:
        test_by_gene[gene].add(trait)
    target = {trait: re.compile(p, re.I) for trait, p in TARGET_PATTERNS.items()}
    go_confirmed = {}
    for row in read_csv(FUSION / 'evaluation/positive_per_round.csv'):
        if row['mapping_status']=='STRICT_1TO1':
            go_confirmed[FAMILIES[row['trait']], row['gene_id_v5']] = row['direct_target_GO'] == 'True'
    for r in dta:
        go_confirmed['days_to_anthesis',r['heldout_v5']] = r['explicit_target_GO_ids_current_obo'] not in ('','NA')
    aligned = 0
    bins, coverage, unique, corpus_counts = defaultdict(list), defaultdict(Counter), defaultdict(set), Counter()
    audit = []
    for i, doc in enumerate(existing_documents(INDEX)):
        gene = doc['geneId']
        assert gene == ids[i]
        vec = np.frombuffer(base64.b64decode(doc['embedding'], validate=True), dtype='<f4')
        assert np.array_equal(vec, vectors[i])
        aligned += 1
        text = doc['text']
        fields = find_sections(text)
        corpus_counts.update(key for key, vals in fields.items() if vals)
        if len(text)>1100:
            corpus_counts['cards_over_1100_chars'] += 1
        arms = chunks(fields, bp, names)
        for scheme in SCHEMES:
            pieces = arms[scheme]
            coverage[scheme][len(pieces)] += 1
            unique[scheme].update(sha256(t.encode()).digest() for t in pieces)
        for trait in sorted(test_by_gene.get(gene, ())):
            regex = target[trait]
            flags = {f'card_{key}_endpoint_phrase': any(regex.search(t) for t in fields[key]) if key != 'expression' else False for key in fields}
            pmids = set(re.findall(r'PMID:(\d+)', ' '.join(fields['literature']))) & labels_pmid[trait,gene]
            audit.append(dict(trait=trait, gene_id_v5=gene, evidence_scopes='|'.join(sorted(groups[trait,gene])),
                              historical_curated_direct_GO_flag=go_confirmed.get((trait,gene),'NA'),
                              n_frozen_label_source_PMIDs=len(labels_pmid[trait,gene]),
                              card_mentions_frozen_label_source_pmid='|'.join(sorted(pmids)),
                              flags_are_screen_for_manual_adjudication=True, **flags,
                              **{f'{scheme}_text_chunks_n':len(arms[scheme]) for scheme in SCHEMES}))
        if gene not in all_test:
            bin_name = sum(len(text)>cut for cut in CARD_LENGTH_CUTS)
            order = sha256(f'rag-chunks-v1|{gene}'.encode()).hexdigest()
            selected = bins[bin_name]
            if len(selected)<8 or order < selected[-1][0]:
                selected.append((order, dict(gene_id_v5=gene, embedding_row=i, card_chars=len(text), length_stratum=bin_name,
                                             text_sha256=sha256(text.encode()).hexdigest(), chunks={a: arms[a] for a in SCHEMES})))
                selected.sort(key=lambda x:x[0])
                del selected[8:]
    assert aligned == 44303 and len(audit) == len({(r['trait'], r['gene_id_v5']) for r in audit}) == len(groups)
    write_csv('test_evidence_screen.csv', audit)
    coverage_rows = [dict(strategy='S0_archive', universe=aligned, genes_with_chunks=aligned, coverage=1.0,
                     zero_chunks=0, one_chunk='NA', two_or_three='NA', four_or_more='NA', total_slots='NA',
                     unique_texts='NA', deduplicated_float32_bytes=vectors.nbytes)]
    coverage_rows += [dict(strategy=a, universe=aligned,
              genes_with_chunks=aligned-coverage[a][0], coverage=(aligned-coverage[a][0])/aligned,
              zero_chunks=coverage[a][0], one_chunk=coverage[a][1],
              two_or_three=coverage[a][2]+coverage[a][3], four_or_more=sum(v for k,v in coverage[a].items() if k>=4),
              total_slots=sum(k*v for k,v in coverage[a].items()), unique_texts=len(unique[a]),
              deduplicated_float32_bytes=len(unique[a])*768*4) for a in SCHEMES]
    write_csv('chunk_coverage_and_workload.csv', coverage_rows)
    elig = []
    for trait in TARGET_PATTERNS:
        evid = [r for r in audit if r['trait']==trait]
        ms = [m for m in manifests if m['trait_id']==trait]
        for branch in ('semantic','A2','A2+INM'):
            for scheme in ('S0','S1','S2','S3','S4','S5'):
                elig.append(dict(trait=trait, branch=branch, strategy=scheme, status='BLOCKED_STRICT_PREDICTION',
                    source_group_folds=len(ms), frozen_original_test_appearances=sum(some_numbers(m['original_test_count']) for m in ms),
                    frozen_scorable_test_appearances=sum(some_numbers(m['scorable_test_count']) for m in ms),
                    audited_distinct_positive_ids=len(evid), direct_GO_flag_true=sum(r['historical_curated_direct_GO_flag'] is True for r in evid),
                    direct_GO_flag_unavailable=sum(r['historical_curated_direct_GO_flag']=='NA' for r in evid),
                    card_target_function_hits=sum(r['card_function_endpoint_phrase'] for r in evid), card_target_GO_hits=sum(r['card_go_endpoint_phrase'] for r in evid),
                    card_target_title_hits=sum(r['card_literature_endpoint_phrase'] for r in evid),
                    same_label_source_PMID_hits=sum(bool(r['card_mentions_frozen_label_source_pmid']) for r in evid),
                    label_source_PMID_available_genes=sum(r['n_frozen_label_source_PMIDs']>0 for r in evid),
                    audited_positive_ids_with_slice_text=sum(scheme=='S0' or r[f'{scheme}_text_chunks_n']>0 for r in evid),
                    reason=('The original historical vectors embed current knowledge and cannot be unpooled' if scheme=='S0' else
                            'No source-isolated candidate text for these splits; recutting does not remove evidence'),
                    unchanged_GO_branch_limit='NA' if branch=='semantic' else 'historical GO caches lack test-target/source-filtered profile and candidate annotations',
                    **{f'Recall@{k}':'NA' for k in CUTS}))
    write_csv('strict_prediction_eligibility.csv', elig)
    pilot = [row for b in sorted(bins) for _,row in bins[b]]
    assert len(pilot) == 32 and not {r['gene_id_v5'] for r in pilot} & all_test
    write_json('pilot_plan_and_chunks.json', dict(sample_seed='rag-chunks-v1', sample_size=32, selection='eight lowest SHA256 values per original card length stratum; excludes all mapped frozen test genes in project benchmark and DTA LOO; no label outcomes used', strata_chars=CARD_LENGTH_CUTS, query_paths={k:str(v) for k,v in QUERIES.items()}, methods=list(SCHEMES), pilot=pilot))
    baseline_recall(folds, dta)
    inputs = [INDEX, EMB/'maize_gene_emb.npy',EMB/'maize_gene_ids.txt',EMB/'manifest.json',OBO,KEGG,COMMON,KERNEL_CSV,TBN_CSV,
              GO/'config/fixed_splits_with_mapping.json',FUSION/'fusion_per_round.csv',FUSION/'evaluation/positive_per_round.csv',
              DTA/'task_A/heldout_gene_ranks_5folds.csv',BENCH/'benchmark_splits.csv',BENCH/'benchmark_labels.csv',*QUERIES.values()]
    manifest = []
    for path in inputs:
        with path.open('rb') as f:
            manifest.append(dict(path=str(path), bytes=path.stat().st_size, sha256=file_digest(f,'sha256').hexdigest()))
    write_csv('source_manifest.csv',manifest)
    write_json('preparation_receipt.json',dict(vector_rows_exactly_equal=aligned, historical_card_section_counts=dict(corpus_counts),
               test_gene_trait_records=len(audit), source_group_splits=len(manifests), test_union_ids_excluded_from_pilot=len(all_test),
               frozen_full_corpus_embeddings_reused=44303, full_corpus_reencoding=False))
    print('Verified cards and vectors:',aligned,'test-gene/trait rows:',len(audit),'source-grouped splits:',len(manifests),'pilot:',len(pilot),flush=True)


if __name__=='__main__':
    prepare()
