"""Import an already verified SD delivery; never computes any network score.

Use the sqlite_import_rows.py adapter delivered with the external production
data. No ranks, thresholds, candidate rows or SD parameters are recomputed.
Existing target and .building files are never overwritten.
"""
import argparse
import hashlib
import importlib.util
from itertools import islice
import json
from pathlib import Path
import sqlite3


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--db', type=Path, required=True)
    parser.add_argument('--release', default='sd_721_20261130_v1')
    args = parser.parse_args()
    source, target = args.source.resolve(), args.db.resolve()
    temporary = target.with_suffix('.building.sqlite')
    if target.exists() or temporary.exists():
        raise FileExistsError('Target or building file exists; refusing overwrite')
    pointer = json.loads((source / 'current_release.json').read_text(encoding='utf-8'))
    manifest = source / pointer['manifest']
    if (pointer['status'] != 'READY' or pointer['release_id'] != args.release
            or hashlib.sha256(manifest.read_bytes()).hexdigest() != pointer['manifest_sha256']):
        raise ValueError('Production release manifest verification failed')
    spec = importlib.util.spec_from_file_location('_approved_production_rows', source / 'sqlite_import_rows.py')
    adapter = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(adapter)
    lines = (Path(__file__).resolve().parents[1] / 'backend/prediction_rank_schema.sql').read_text(encoding='utf-8').splitlines()
    indexes = [s for s in lines if s.strip().upper().startswith('CREATE INDEX')]
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary.touch(exist_ok=False)
    db = sqlite3.connect(temporary)
    try:
        db.execute('PRAGMA foreign_keys=ON')
        db.executescript('\n'.join(s for s in lines if s not in indexes))
        for table in ['models','genomes','genes','gene_aliases','runs','reference_genes',
                      'candidates','evidence_index','mapping_exclusions','network_support',
                      'releases','release_functions']:
            fields = adapter.FIELDS[table]
            rows, count = iter(adapter.iter_rows(table, args.release)), 0
            sql = f"INSERT INTO {table} ({','.join(fields)}) VALUES ({','.join('?' for _ in fields)})"
            with db:
                while batch := list(islice(rows, 10000)):
                    db.executemany(sql, [tuple(r[k] for k in fields) for r in batch])
                    count += len(batch)
            print(table, count, flush=True)
        for sql in indexes:
            db.execute(sql)
        checks = {
            'genes': db.execute('SELECT count(*) FROM genes').fetchone()[0],
            'functions': db.execute('SELECT count(*) FROM release_functions').fetchone()[0],
            'records': db.execute('SELECT count(*) FROM candidates').fetchone()[0],
            'scorable': db.execute('SELECT count(*) FROM candidates WHERE score IS NOT NULL').fetchone()[0],
            'positive': db.execute('SELECT count(*) FROM candidates WHERE score>0').fetchone()[0],
        }
        if checks != dict(genes=44303,functions=298,records=13202294,scorable=6800779,positive=2687529):
            raise ValueError('Unexpected production counts: '+json.dumps(checks))
        if db.execute('PRAGMA integrity_check').fetchone()[0] != 'ok':
            raise ValueError('SQLite integrity check failed')
        if db.execute('PRAGMA foreign_key_check').fetchone() is not None:
            raise ValueError('Foreign key check failed')
        db.execute('INSERT INTO active_release VALUES(1,?)', (args.release,))
        db.execute("INSERT INTO activation_log(release_id,activated_at) VALUES(?,datetime('now'))", (args.release,))
        db.execute('ANALYZE')
        db.commit()
        print(json.dumps(checks), flush=True)
    finally:
        db.close()
    temporary.replace(target)
    print('Published:', target)


if __name__ == '__main__':
    main()
