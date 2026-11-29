"""Audit MaizeNetome source records and migrate identifiers without changing scores."""

from collections import Counter, defaultdict
import csv
import gzip
from hashlib import file_digest
import json
from pathlib import Path
import re

OUT = Path(__file__).resolve().parent
PROJECT = OUT.parents[1]
ASSETS = PROJECT / 'collaboration/MaizeGene_24Traits_Prediction_Base_v1/data'
HISTORY = PROJECT / 'experiments/multi_trait_prediction_v1'
V03 = PROJECT / 'experiments/maize_multitrait_v0_3'
V02 = PROJECT / 'experiments/maize_trait_kg_v0_2'
SNAPSHOTS = OUT / 'source_snapshots'
GEO = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE199nnn/GSE199932/suppl/'
XREF = 'https://download.maizegdb.org/Pan-genes/B73_gene_xref/'
PAPER = 'https://doi.org/10.1016/j.molp.2023.08.002'
PDF = 'https://ars.els-cdn.com/content/image/1-s2.0-S1674205223002186-mmc1.pdf'
FORM = 'https://web.archive.org/web/20240917230600/http://minteractome.ncpgr.cn/qtgfinder.php'
SCREENSHOT = 'https://web.archive.org/web/20231028211216/http://minteractome.ncpgr.cn/img/pic2/qtg_2.png'
V4 = re.compile(r'Zm00001d\d{6}\Z', re.I)
V5 = re.compile(r'Zm00001eb\d{6}\Z', re.I)
PH = 'maizenetome_author_plant_height'
FT = 'maizenetome_author_flowering_time'

INPUTS = {
    'agpv4_to_b73v5': (PROJECT / 'data/maizegdb/supplementary/xref/B73v4_to_B73v5_official.tsv', XREF + 'B73v4_to_B73v5.tsv'),
    'b73v5_to_agpv4': (SNAPSHOTS / 'official_reverse.tsv', XREF + 'B73v5_to_B73v4.tsv'),
    'maizemine_raw': (ASSETS / 'id_mapping/MaizeMine_raw_genes_to_alias_ids.csv', 'https://maizemine.maizegdb.org/maizemine/'),
    'prior_strict_reference': (ASSETS / 'id_mapping/strict_common_identity_25289.csv', ''),
    'v5_gene_registry': (V03 / 'gene_registry.csv', 'https://maizegdb.org/'),
    'traits': (V03 / 'trait_registry.csv', ''),
    'functional_labels': (V03 / 'gene_trait_functional_labels.csv', ''),
    'genetic_labels': (V03 / 'gene_trait_genetic_labels.csv', ''),
    'cubic_intervals': (V02 / 'cubic_qtl_registry.csv', 'https://doi.org/10.1186/s13059-020-1930-x'),
    'cubic_candidates': (V02 / 'cubic_qtl_gene_mapping.csv', 'https://doi.org/10.6084/m9.figshare.12220367'),
    'author_tables_and_form': (OUT / 'author_public_records.json', PAPER),
    'author_paper_supplement': (SNAPSHOTS / 'publisher_cdn_probe.pdf', PDF),
    'author_archived_form': (SNAPSHOTS / 'wayback_qtg_form.html', FORM),
    'author_archived_output': (SNAPSHOTS / 'wayback_qtg_output.png', SCREENSHOT),
    'lowconf_local_node_order': (ASSETS / 'inm/node_order.txt', ''),
    'lowconf_prior_processing': (ASSETS / 'inm/network_processing_audit.json', ''),
    'inm_flowering_history': (HISTORY / 'flowering_reproduction/full_prediction_20261123/results/predresult_raw_five_models.csv', 'https://doi.org/10.1038/s41588-022-01262-1'),
    'tbn_history': (HISTORY / 'tassel_branch_number_INM_v1/results/TBN_all30966_network_and_LR.csv', 'https://doi.org/10.1038/s41467-023-41022-1'),
}
LAYERS = {
    'Slim_Integrative_Omics_Low_confidence': (ASSETS / 'inm/GSE199932_edge-slimio-lowconf.txt.gz', 'GSE199932_edge-slimio-lowconf.txt.gz'),
    'Co-translation_Network': (SNAPSHOTS / 'geo_cotranslation.txt.gz', 'GSE199932_edge-cotranslation.txt.gz'),
    'Slim_Co-expression_Network': (SNAPSHOTS / 'geo_slim_coexpression.txt.gz', 'GSE199932_edge-slimcoexpression.txt.gz'),
}
INPUTS.update({layer: (path, GEO + name) for layer, (path, name) in LAYERS.items()})


def csv_in(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        yield from csv.DictReader(handle)


def rows(key):
    return csv_in(INPUTS[key][0])


def csv_out(name, records):
    with (OUT / name).open('w', encoding='utf-8-sig', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def input_manifest():
    records = []
    for key, (path, url) in INPUTS.items():
        with path.open('rb') as handle:
            digest = file_digest(handle, 'sha256').hexdigest()
        records.append(dict(source_id=key, path=str(path), url=url, bytes=path.stat().st_size, sha256=digest))
    return records


def gene_id(raw, pattern):
    raw = raw.strip()
    return 'Zm' + raw[2:].lower() if pattern.fullmatch(raw) else ''


def xref_pairs(path, reverse=False):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        for src, dest in csv.reader(handle, delimiter='\t'):
            for member in dest.split(','):
                raw4, raw5 = (member, src) if reverse else (src, member)
                v4, v5 = gene_id(raw4, V4), gene_id(raw5, V5)
                if v4 and v5:
                    yield v4, v5


def mine_pairs(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        for v5, release, v4, alias_release in csv.reader(handle):
            if release == 'B73 Zm00001eb.1' and alias_release == 'AGPv4_Zm00001d.2':
                assert V4.fullmatch(v4) and V5.fullmatch(v5), (v4, v5)
                yield v4, v5


class Identity:
    def __init__(self, registry):
        self.registry = registry
        self.forward = set(xref_pairs(INPUTS['agpv4_to_b73v5'][0]))
        self.reverse = set(xref_pairs(INPUTS['b73v5_to_agpv4'][0], reverse=True))
        self.maizemine = set(mine_pairs(INPUTS['maizemine_raw'][0]))
        self.official_by_v4 = defaultdict(set)
        self.mine_by_v4 = defaultdict(set)
        self.possible_by_v4 = defaultdict(set)
        self.possible_by_v5 = defaultdict(set)
        for v4, v5 in self.forward | self.reverse:
            self.official_by_v4[v4].add(v5)
        for v4, v5 in self.maizemine:
            self.mine_by_v4[v4].add(v5)
        for v4, v5 in self.forward | self.reverse | self.maizemine:
            self.possible_by_v4[v4].add(v5)
            self.possible_by_v5[v5].add(v4)
        self.strict = {
            v4: v5 for v4, v5 in self.forward & self.reverse & self.maizemine
            if len(self.possible_by_v4[v4]) == len(self.possible_by_v5[v5]) == 1 and v5 in registry
        }
        self.by_v5 = {v5: v4 for v4, v5 in self.strict.items()}
        assert len(self.strict) == len(self.by_v5)

    def audit(self, raw):
        v4 = gene_id(raw, V4)
        targets = self.possible_by_v4.get(v4, set())
        inbound = max((len(self.possible_by_v5[target]) for target in targets), default=0)
        if not v4:
            cardinality, status = 'not_canonical_AGPv4', 'outside_mapping_namespace'
        elif not targets:
            cardinality, status = 'unmapped', 'no_official_or_maizemine_target'
        elif len(targets) > 1:
            cardinality = 'many_to_many' if inbound > 1 else 'one_to_many'
            status = 'ambiguous_no_transfer'
        elif inbound > 1:
            cardinality, status = 'many_to_one', 'ambiguous_no_transfer'
        else:
            cardinality = 'one_to_one'
            status = 'strict_three_source_reciprocal' if v4 in self.strict else 'one_to_one_unconfirmed_no_transfer'
        return dict(gene_id_v4=v4, gene_id_v5_strict=self.strict.get(v4, ''), mapping_cardinality=cardinality,
                    mapping_status=status, combined_candidate_count=len(targets), max_reverse_candidate_count=inbound,
                    official_v5_candidates='|'.join(sorted(self.official_by_v4.get(v4, ()))),
                    maizemine_v5_candidates='|'.join(sorted(self.mine_by_v4.get(v4, ()))))


def graph_nodes(path):
    nodes = set()
    self_loops = edge_count = 0
    directions = Counter()
    with gzip.open(path, 'rt', encoding='utf-8') as handle:
        columns = next(handle).split()
        assert columns[:2] in (['id1', 'id2'], ['fromNode', 'toNode']), columns
        direction_index = columns.index('direction') if 'direction' in columns else None
        for line in handle:
            fields = line.split()
            assert len(fields) == len(columns), (path, line[:180])
            left, right = fields[:2]
            nodes.update((left, right))
            self_loops += left == right
            edge_count += 1
            if direction_index is not None:
                directions[fields[direction_index]] += 1
    return nodes, edge_count, self_loops, directions


def audit_networks(identity, form):
    records, summary, coverage = [], [], {}
    for layer, (path, _) in LAYERS.items():
        nodes, edges, loops, directions = graph_nodes(path)
        if layer == 'Slim_Integrative_Omics_Low_confidence':
            local_nodes = set(INPUTS['lowconf_local_node_order'][0].read_text().splitlines())
            prior = json.loads(INPUTS['lowconf_prior_processing'][0].read_text())
            assert nodes == local_nodes and edges == prior['source_edge_records'] and loops == prior['self_loops_removed']
        layer_records = [dict(layer=layer, node_id_source=node, **identity.audit(node)) for node in sorted(nodes)]
        status = Counter(r['mapping_status'] for r in layer_records)
        card = Counter(r['mapping_cardinality'] for r in layer_records)
        strict_ids = {r['gene_id_v5_strict'] for r in layer_records if r['gene_id_v5_strict']}
        strict_v4s = {r['gene_id_v4'] for r in layer_records if r['gene_id_v5_strict']}
        coverage[layer] = (nodes, strict_ids)
        assert len(strict_ids) == status['strict_three_source_reciprocal'] == len(strict_v4s)
        summary.append(dict(network_layer=layer, source_node_count=len(nodes), v4_gene_nodes=sum(bool(r['gene_id_v4']) for r in layer_records),
                            raw_edge_records=edges, self_loop_records=loops, direction_field=json.dumps(directions) if directions else '',
                            strict_v5=len(strict_ids), strict_share_of_layer_nodes=len(strict_ids) / len(nodes),
                            strict_share_of_B73v5_reference=len(strict_ids) / len(identity.registry), b73v5_reference_n=len(identity.registry),
                            one_to_one=card['one_to_one'], one_to_one_unconfirmed=status['one_to_one_unconfirmed_no_transfer'],
                            one_to_many=card['one_to_many'], many_to_one=card['many_to_one'], many_to_many=card['many_to_many'],
                            unmapped=card['unmapped'], not_AGPv4_gene=card['not_canonical_AGPv4'],
                            qph7_related_input_n=len(form['deg']), qph7_related_nodes_n=len(nodes.intersection(form['deg'])),
                            qph7_related_strict_v5_n=len(strict_v4s.intersection(form['deg'])),
                            qph7_causal_gene_in_layer='Zm00001d020874' in nodes, help_figure_reported_related_hits=140 if layer == 'Slim_Co-expression_Network' else '',
                            file_path=str(path)))
        records.extend(layer_records)
    csv_out('network_node_v5_mapping.csv', records)
    csv_out('v5_mapping_summary.csv', summary)
    return coverage, summary


def author_archives(author, identity, coverage):
    names = {x['gene_id_v4']: x for x in author['table_s2']}
    scopes = {'Plant Height': PH, 'Flowering Time': FT}
    seeds = [dict(trait_id=scopes[entry['author_trait']], role='author_benchmark_gene',
                  author_symbol=entry['author_symbol'], case_id='', pdf_page=entry['pdf_page'], source_url=PDF,
                  in_local_slim_lowconf=entry['gene_id_v4'] in coverage['Slim_Integrative_Omics_Low_confidence'][0],
                  **identity.audit(entry['gene_id_v4'])) for entry in author['table_s2']]
    seeds.extend(dict(trait_id=PH, role='qph7_form_related_gene_not_function_label', author_symbol='',
                      case_id='qph7', pdf_page='', source_url=FORM,
                      in_local_slim_lowconf=gene in coverage['Slim_Integrative_Omics_Low_confidence'][0],
                      **identity.audit(gene)) for gene in author['form_example']['deg'])
    csv_out('author_gene_v5_mapping.csv', seeds)
    archive = []
    for entries, table, case in [(author['table_s3'], 'S3', 'author_benchmark'), (author['table_s4'], 'S4', 'qph7')]:
        for row in entries:
            gene = row['gene_id_v4']
            archive.append(dict(trait_id=scopes[names[gene]['author_trait']], case_id=case,
                                network_layer=row['network_layer'], interval_agpv4=row.get('interval_agpv4', ''),
                                published_rank=row.get('published_rank', ''), published_candidate_count=row.get('published_candidate_count', ''),
                                published_rank_pct=row.get('published_rank_pct', ''), published_score='',
                                case_related_inputs_n='', case_related_hits_reported='',
                                source_record=f"Table {table}, PDF p.{row['pdf_page']}", source_url=PDF,
                                result_status='published_rank_transcribed_not_recomputed', **identity.audit(gene)))
    # The help figure contains one visible full-precision score, read independently of Tables S3/S4.
    archive.append(dict(trait_id=PH, case_id='qph7', network_layer='Slim_Co-expression_Network',
                        interval_agpv4='7:128190000-138120000', published_rank='', published_candidate_count='',
                        published_rank_pct='', published_score='0.6052183186171212', case_related_inputs_n=251,
                        case_related_hits_reported=140, source_record='Help section 3.1; screenshot qtg_2.png, first visible row',
                        source_url=SCREENSHOT, result_status='author_website_score_transcribed_not_recomputed',
                        **identity.audit('Zm00001d020851')))
    csv_out('author_results_v4_v5.csv', archive)
    return seeds, archive


def audit_traits(identity, networks, seeds):
    registry = {r['trait_id']: r for r in rows('traits')}
    assert len(registry) == sum(1 for _ in rows('traits'))
    direct = defaultdict(set)
    approved = defaultdict(set)
    for row in rows('functional_labels'):
        trait, v5 = row['trait_id'], row['gene_id_v5']
        assert v5 in identity.registry
        direct[trait].add(v5)
        if row['approved_training_global'] == 'True':
            approved[trait].add(v5)
    genetics, atlas_native, genetic_sources = defaultdict(set), defaultdict(set), defaultdict(set)
    for row in rows('genetic_labels'):
        trait, v5 = row['trait_id'], row['gene_id_v5']
        if v5 in identity.registry:
            if row['mapping_status'] == 'strict_from_audited_source':
                genetics[trait].add(v5)
                genetic_sources[trait].add(row['source_id'])
            elif row['mapping_status'] == 'native_v5_position_or_reported_gene_candidate':
                atlas_native[trait].add(v5)
                genetic_sources[trait].add(row['source_id'])
    qtls, groups, candidates = defaultdict(set), defaultdict(set), defaultdict(set)
    for row in rows('cubic_intervals'):
        trait = row['trait_id']
        assert 'AGPv3' in row['assembly']
        qtls[trait].add(row['qtl_id'])
        groups[trait].add(row['evaluation_group_id'])
    for row in rows('cubic_candidates'):
        if row['mapping_status'] == 'strict_reciprocal' and row['gene_id_v5'] in identity.registry:
            candidates[row['trait_id']].add(row['gene_id_v5'])
    low = networks['Slim_Integrative_Omics_Low_confidence'][1]
    all_layer_v5 = set.union(*(v5s for _, v5s in networks.values()))
    report = []
    trait_ids = set(direct) | set(qtls) | set(genetics) | set(atlas_native) | {r['trait_id'] for r in registry.values()
                if any(r[k] == 'True' for k in ['planned_24', 'historical_25'])}
    for trait in sorted(trait_ids | {PH, FT}):
        info = registry.get(trait, {})
        author_seeds = [s for s in seeds if s['trait_id'] == trait and s['role'] == 'author_benchmark_gene']
        author_scope = {PH: 'Plant height (author benchmark scope)', FT: 'Flowering time (author benchmark scope)'}.get(trait, '')
        v4_intervals = 2 if trait == PH else 0
        status = 'author_archived_results_available' if author_scope else 'local_seed_and_CUBIC_gene_sets' if approved[trait] & all_layer_v5 and candidates[trait] else 'partial_inputs_only'
        report.append(dict(trait_id=trait, trait_name_en=info.get('trait_name_en', author_scope), trait_name_zh=info.get('trait_name_zh', ''),
                           phenotype_definition=info.get('phenotype_definition', 'Author scope; see S2 evidence descriptions'),
                           source_node_kind=info.get('node_kind', 'author_benchmark_scope'), direct_v5_function_labels_n=len(direct[trait]),
                           frozen_v03_approved_function_seeds_n=len(approved[trait]), strict_AGPv4_function_seeds_n=len(approved[trait] & identity.by_v5.keys()),
                           approved_seeds_in_lowconf_n=len(approved[trait] & low), approved_seeds_in_any_audited_layer_n=len(approved[trait] & all_layer_v5),
                           author_benchmark_genes_n=len(author_seeds), author_benchmark_genes_strict_v5_n=sum(bool(x['gene_id_v5_strict']) for x in author_seeds),
                           direct_author_v4_interval_examples_n=v4_intervals, CUBIC_AGPv3_intervals_n=len(qtls[trait]),
                           CUBIC_overlap_groups_n=len(groups[trait]), CUBIC_strict_v5_interval_genes_n=len(candidates[trait]),
                           CUBIC_strict_interval_genes_in_lowconf_n=len(candidates[trait] & low), v03_strict_v5_genetic_candidate_genes_n=len(genetics[trait]),
                           v03_native_v5_reported_marker_linked_genes_n=len(atlas_native[trait]),
                           v03_genetic_source_ids='|'.join(sorted(genetic_sources[trait])),
                           status=status, original_scoring_can_run=False, whole_genome_author_mode_verified=False))
    csv_out('trait_availability.csv', report)
    return report


def legacy_results(identity):
    records, summary = [], {}
    for key, original, legacy_v5, columns, method in [
        ('inm_flowering_history', 'Gene', None, ('nnpredresult', 'baggingpredresult', 'lrpredresult', 'svmpredresult', 'xgbpredresult'), 'INM Section5 five-model reproduction'),
        ('tbn_history', 'gene_id_v4', 'gene_id_v5_strict', ('original_network_score', 'lr_score', 'original_network_rank_all_nodes', 'lr_rank_all_nodes'), 'QTG-Miner TBN historical reproduction')]:
        seen = set()
        counts = Counter()
        for row in rows(key):
            gene = row[original]
            assert gene not in seen
            seen.add(gene)
            record = identity.audit(gene)
            counts['input'] += 1
            old_id = row[legacy_v5] if legacy_v5 else ''
            if legacy_v5 and old_id and record['gene_id_v5_strict'] and old_id != record['gene_id_v5_strict']:
                counts['conflicting_legacy_v5'] += 1
                continue
            if record['gene_id_v5_strict']:
                counts['mapped'] += 1
                records.append(dict(source_id=key, method=method, gene_id_v4=gene, gene_id_v5=record['gene_id_v5_strict'],
                                    original_scores_and_ranks_json=json.dumps({col: row[col] for col in columns}),
                                    source_path=str(INPUTS[key][0]), result_status='historical_reference_not_MaizeNetome_QTG_score'))
        summary[key] = dict(counts)
    csv_out('historical_reference_scores_v5.csv', records)
    return summary


def main():
    manifest = input_manifest()
    registry = {row['gene_id_v5'] for row in rows('v5_gene_registry')}
    assert len(registry) == 44303 and all(V5.fullmatch(gene) for gene in registry)
    identity = Identity(registry)
    author = json.loads(INPUTS['author_tables_and_form'][0].read_text(encoding='utf-8'))
    coverage, network_summary = audit_networks(identity, author['form_example'])
    seeds, archive = author_archives(author, identity, coverage)
    csv_out('local_functional_seed_mapping.csv', [dict(trait_id=r['trait_id'], original_gene_ids=r['original_gene_ids'],
          gene_id_v5=r['gene_id_v5'], strict_gene_id_v4=identity.by_v5.get(r['gene_id_v5'], ''),
          approved_training_global=r['approved_training_global'],
          in_any_audited_layer=any(r['gene_id_v5'] in v5s for _, v5s in coverage.values()),
          source_evidence_ids=r['evidence_ids']) for r in rows('functional_labels')])
    traits = audit_traits(identity, coverage, seeds)
    legacy = legacy_results(identity)
    prior = {r['gene_id_original']: r['gene_id_v5'] for r in rows('prior_strict_reference')}
    assert len(prior) == len(set(prior.values()))
    low = coverage['Slim_Integrative_Omics_Low_confidence'][0]
    new_low = {gene: identity.strict[gene] for gene in low & identity.strict.keys()}
    assert manifest == input_manifest(), 'An input fingerprint changed during audit'
    csv_out('source_manifest.csv', manifest)
    summary = dict(check='PASS', source_fingerprints_before_after_equal=True, source_files_n=len(manifest),
                   canonical_v5_reference_count=len(registry), global_identity_pairs_n=len(identity.strict),
                   lowconf_previous_pairs_n=len(prior), lowconf_both_same_n=len(set(prior.items()) & set(new_low.items())),
                   lowconf_new_only_n=len(new_low.keys() - prior.keys()), lowconf_prior_no_longer_strict_n=len(prior.keys() - new_low.keys()),
                   audited_layer_union_strict_v5_n=len(set.union(*(v5s for _, v5s in coverage.values()))),
                   qph7_251_form_input_genes_strict_mapped_n=sum(bool(s['gene_id_v5_strict']) for s in seeds if s['case_id']),
                   author_archive_rows=len(archive), author_archive_strict_v5_rows=sum(bool(r['gene_id_v5_strict']) for r in archive),
                   author_archive_strict_v5_numeric_score_rows=sum(bool(r['gene_id_v5_strict'] and r['published_score']) for r in archive),
                   traits=Counter(x['status'] for x in traits), runnable_traits=0, legacy_prediction_rows=legacy,
                   network_layer_summary=network_summary)
    (OUT / 'validation_summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
