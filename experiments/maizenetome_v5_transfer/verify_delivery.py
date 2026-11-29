"""Check exported rows, source fingerprints, and the public qPH7 reference case."""

from collections import Counter
import csv
from decimal import Decimal
import gzip
from hashlib import file_digest
import json
from pathlib import Path

from audit_transfer import Identity, INPUTS, OUT, rows
from query_qtg_v5 import lookup


def read_table(name):
    with (OUT / name).open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle))


def check():
    manifest = read_table('source_manifest.csv')
    for row in manifest:
        path = Path(row['path'])
        assert path.stat().st_size == int(row['bytes'])
        with path.open('rb') as stream:
            assert file_digest(stream, 'sha256').hexdigest() == row['sha256']
    identity = Identity({r['gene_id_v5'] for r in rows('v5_gene_registry')})
    exported = read_table('network_node_v5_mapping.csv')
    assert len({(r['layer'], r['node_id_source']) for r in exported}) == len(exported)
    strict = [r for r in exported if r['gene_id_v5_strict']]
    assert len({(r['layer'], r['gene_id_v5_strict']) for r in strict}) == len(strict)
    for row in strict:
        pair = row['gene_id_v4'], row['gene_id_v5_strict']
        assert pair in identity.forward and pair in identity.reverse and pair in identity.maizemine
        assert len(identity.possible_by_v4[pair[0]]) == len(identity.possible_by_v5[pair[1]]) == 1
    assert all(bool(r['gene_id_v5_strict']) == (r['mapping_status'] == 'strict_three_source_reciprocal') for r in exported)
    prior = {r['gene_id_original']: r['gene_id_v5'] for r in rows('prior_strict_reference')}
    excluded = []
    for v4 in sorted(prior.keys() - identity.strict.keys()):
        pair = v4, prior[v4]
        excluded.append(dict(previous_v5=prior[v4], previously_reported_pair_in_official_forward=pair in identity.forward,
                             previously_reported_pair_in_official_reverse=pair in identity.reverse,
                             previously_reported_pair_in_maizemine=pair in identity.maizemine, **identity.audit(v4)))
    with (OUT / 'prior_network_mapping_exclusions.csv').open('w', encoding='utf-8-sig', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(excluded[0]))
        writer.writeheader()
        writer.writerows(excluded)
    author = json.loads((OUT / 'author_public_records.json').read_text(encoding='utf-8'))
    related = set(author['form_example']['deg'])
    # Manually transcribed from the archived author help screenshot, first visible row.
    expected_direct = set('Zm00001d' + suffix for suffix in '''002119 010948 012738 023810 026426 028840
        033859 035476 042843 043489 045507 047673'''.split())
    focal = 'Zm00001d020851'
    observed, covered_related = set(), set()
    graph = INPUTS['Slim_Co-expression_Network'][0]
    with gzip.open(graph, 'rt', encoding='utf-8') as handle:
        next(handle)
        for line in handle:
            left, right, *_ = line.split()
            if left in related:
                covered_related.add(left)
            if right in related:
                covered_related.add(right)
            if left == focal and right in related:
                observed.add(right)
            if right == focal and left in related:
                observed.add(left)
    assert observed == expected_direct and len(covered_related) == 140
    screen = lookup('maizenetome_author_plant_height', identity.strict[focal], 'qph7',
                    'Slim_Co-expression_Network', '7:128190000-138120000')
    assert screen['computed_score'] is None and screen['ready_for_public_website'] is False
    assert len(screen['archived_results']) == 1
    assert screen['archived_results'][0]['published_score'] == '0.6052183186171212'
    target = lookup('maizenetome_author_plant_height', identity.strict['Zm00001d020874'], 'qph7',
                    'Co-translation_Network', '7:128190000-138120000')['archived_results']
    assert len(target) == 1 and target[0]['published_rank'] == 4 and target[0]['published_candidate_count'] == 209
    unknown = lookup('nonexistent_trait', identity.strict[focal])
    assert unknown['archived_results'] == [] and unknown['trait_status'] == 'trait_not_in_audit'
    assert all(r['original_scoring_can_run'] == 'False' for r in read_table('trait_availability.csv'))
    deficits = Counter(r['mapping_cardinality'] for r in excluded)
    s3_counts = Counter(r['network_layer'] for r in author['table_s3'] if Decimal(r['published_rank_pct']) <= 30)
    result = {'status': 'PASS', 'source_hashes_rechecked': len(manifest), 'unique_network_nodes_by_layer_rows': len(exported),
              'unambiguous_pairs_by_layer_rows': len(strict), 'prior_lowconf_exclusion_reasons': dict(deficits),
              'qph7_slim_example_related_hits': len(covered_related), 'qph7_screenshot_candidate_direct_reference_hits': len(observed),
              'qph7_screenshot_candidate_direct_reference_ids': sorted(observed), 's3_published_ranks_at_most_30_pct_n': dict(s3_counts),
              's3_denominator_per_layer': 55, 'interface_cases_checked': 3}
    (OUT / 'independent_verification.json').write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding='utf-8')
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == '__main__':
    check()
