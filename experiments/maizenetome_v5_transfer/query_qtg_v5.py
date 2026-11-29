"""Read-only V5 interface for archived author results. Live scoring is unavailable."""

import argparse
import csv
import json
from pathlib import Path
import re


DATA_DIR = Path(__file__).resolve().parent
GENE_V5 = re.compile(r'Zm00001eb\d{6}\Z')


def lookup(trait_id, gene_id_v5, case_id=None, network_layer=None, interval_agpv4=None):
    """Look up a strict V5 ID while keeping original V4 case coordinates unchanged."""
    if not GENE_V5.fullmatch(gene_id_v5):
        raise ValueError('Expected a canonical B73 Zm00001eb gene ID')
    with (DATA_DIR / 'trait_availability.csv').open(encoding='utf-8-sig', newline='') as handle:
        trait_status = next((r['status'] for r in csv.DictReader(handle) if r['trait_id'] == trait_id), None)
    filters = {'trait_id': trait_id, 'gene_id_v5_strict': gene_id_v5, 'case_id': case_id,
               'network_layer': network_layer, 'interval_agpv4': interval_agpv4}
    results = []
    with (DATA_DIR / 'author_results_v4_v5.csv').open(encoding='utf-8-sig', newline='') as handle:
        for row in csv.DictReader(handle):
            if any(value is not None and row[key] != value for key, value in filters.items()):
                continue
            results.append({
                'source_gene_id_v4': row['gene_id_v4'], 'case_id': row['case_id'], 'network_layer': row['network_layer'],
                'source_interval_agpv4': row['interval_agpv4'] or None,
                'published_score': row['published_score'] or None,
                'published_rank': int(row['published_rank']) if row['published_rank'] else None,
                'published_candidate_count': int(row['published_candidate_count']) if row['published_candidate_count'] else None,
                'published_rank_pct': row['published_rank_pct'] or None,
                'source_record': row['source_record'], 'source_url': row['source_url'], 'status': row['result_status'],
            })
    return {'trait_id': trait_id, 'gene_id_v5': gene_id_v5, 'trait_status': trait_status or 'trait_not_in_audit',
            'live_scoring_status': 'blocked_missing_author_scoring_implementation', 'computed_score': None,
            'archived_results': results, 'ready_for_public_website': False}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('trait_id')
    parser.add_argument('gene_id_v5')
    parser.add_argument('--case-id')
    parser.add_argument('--network-layer')
    parser.add_argument('--interval-agpv4')
    args = parser.parse_args()
    try:
        print(json.dumps(lookup(**vars(args)), indent=2))
    except ValueError as exc:
        parser.error(str(exc))
