"""Immutable offline ranking snapshots; request paths open SQLite read-only.

No network, graph scoring, LLM or cache creation is reachable from this module.
"""
import csv
import json
import os
import sqlite3
from contextlib import contextmanager
from pathlib import Path

from .function_prediction_service import PredictionError, PROJECT

DEFAULT_DB = PROJECT / 'experiments/system_integration_v1/data/prediction_rankings_v1.sqlite'
SCHEMA = Path(__file__).with_name('prediction_rank_schema.sql')


def encode(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, allow_nan=False)


def connect_writer(path):
    path = Path(path).resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    db = sqlite3.connect(path, timeout=30)
    db.row_factory = sqlite3.Row
    db.execute('PRAGMA foreign_keys=ON')
    db.executescript(SCHEMA.read_text(encoding='utf-8'))
    return db


class RankingStore:
    def __init__(self, path=None):
        self.path = Path(path or os.getenv('MAIZE_RANKING_DB', DEFAULT_DB)).resolve()

    @contextmanager
    def connection(self):
        try:
            db = sqlite3.connect(self.path.as_uri() + '?mode=ro', uri=True, timeout=5)
        except sqlite3.Error as exc:
            raise PredictionError(503, 'RANKING_DATABASE_UNAVAILABLE', '预计算排名库未配置或不可用；不会自动运行预测') from exc
        db.row_factory = sqlite3.Row
        try:
            db.execute('PRAGMA query_only=ON')
            yield db
        finally:
            db.close()

    @staticmethod
    def release(db, release_id=None):
        if release_id is None:
            row = db.execute('SELECT release_id FROM active_release WHERE singleton=1').fetchone()
            release_id = row[0] if row else None
        row = db.execute('SELECT * FROM releases WHERE release_id=? AND status=?',
                         (release_id, 'READY')).fetchone()
        if row is None:
            raise PredictionError(404, 'RANKING_RELEASE_NOT_FOUND', '没有可读取的已完成排名版本')
        return dict(row)

    def versions(self):
        with self.connection() as db:
            active = db.execute('SELECT release_id FROM active_release WHERE singleton=1').fetchone()
            return {'active_release': active[0] if active else None,
                    'items': [dict(r) for r in db.execute('SELECT * FROM releases ORDER BY created_at DESC,release_id')]}

    @staticmethod
    def run(db, release, function_id):
        row = db.execute('SELECT r.* FROM release_functions f JOIN runs r USING(run_id) '
                         'WHERE f.release_id=? AND f.function_id=?', (release['release_id'], function_id)).fetchone()
        if row is None:
            raise PredictionError(404, 'FUNCTION_NOT_PRECOMPUTED', '该功能在此版本没有预计算结果；不会自动计算')
        return dict(row)

    @staticmethod
    def resolve_gene(db, genome_id, gene_id):
        rows = db.execute('SELECT gene_id FROM gene_aliases WHERE genome_id=? AND alias=?',
                          (genome_id, gene_id)).fetchall()
        if len(rows) != 1:
            raise PredictionError(409 if rows else 404, 'AMBIGUOUS_GENE' if rows else 'GENE_NOT_FOUND',
                                  '基因不能唯一映射到当前 B73 V5 基因目录')
        return rows[0][0]

    def functions(self, q='', kind=None, release_id=None, limit=20, offset=0):
        with self.connection() as db:
            release = self.release(db, release_id)
            args = [release['release_id']]
            where = 'f.release_id=?'
            if q:
                where += " AND (instr(lower(r.function_id),lower(?))>0 OR instr(lower(r.function_name),lower(?))>0 OR instr(lower(r.catalog_json),lower(?))>0)"
                args.extend([q, q, q])
            if kind:
                where += ' AND r.function_kind=?'; args.append(kind)
            sql = ' FROM release_functions f JOIN runs r USING(run_id) WHERE ' + where
            total = db.execute('SELECT count(*)' + sql, args).fetchone()[0]
            rows = db.execute('SELECT r.function_id,r.function_name,r.function_kind,r.run_id,r.model_id,r.data_version,r.row_count' + sql +
                              ' ORDER BY r.function_id LIMIT ? OFFSET ?', [*args, limit, offset]).fetchall()
            return self.page(rows, total, limit, offset, release)

    @staticmethod
    def page(rows, total, limit, offset, release):
        return {'release': release, 'items': [dict(r) for r in rows], 'total': total,
                'limit': limit, 'offset': offset, 'has_more': offset + limit < total,
                'score_is_probability': False, 'rank_scope': 'all_scorable_B73v5_nonreference_genes_in_function_run',
                'interval_rank_policy': 'retain_global_ranks; do not rerank filtered region'}

    SORTS = {'score_desc': 'c.score DESC,c.gene_id', 'score_asc': 'c.score IS NULL,c.score ASC,c.gene_id',
             'gene': 'c.gene_id', 'rank': 'c.rank_min IS NULL,c.rank_min,c.gene_id'}

    @classmethod
    def clause(cls, run_id, status=None, chromosome=None, start=None, end=None):
        where, args = ['c.run_id=?'], [run_id]
        if status:
            where.append('c.status=?'); args.append(status)
        if chromosome:
            where.append('g.chromosome=?'); args.append(chromosome.lower().removeprefix('chr'))
        if start is not None:
            where.append('g.end>=?'); args.append(start)
        if end is not None:
            where.append('g.start<=?'); args.append(end)
        return ' AND '.join(where), args

    SELECT = ('SELECT c.*,g.chromosome,g.start,g.end FROM candidates c '
              'JOIN genes g ON g.genome_id=? AND g.gene_id=c.gene_id WHERE ')

    def candidates(self, function_id, release_id=None, limit=20, offset=0, sort='score_desc', **filters):
        with self.connection() as db:
            release = self.release(db, release_id); run = self.run(db, release, function_id)
            where, args = self.clause(run['run_id'], **filters)
            base = self.SELECT + where
            params = [run['genome_id'], *args]
            if not any(filters.get(k) is not None for k in ('chromosome','start','end')):
                total = (db.execute('SELECT count(*) FROM candidates c WHERE '+where,args).fetchone()[0]
                         if filters.get('status') else run['row_count'])
                # Apply OFFSET to the covering candidate index before coordinate lookups.
                # Otherwise SQLite reads a gene row for every skipped candidate.
                rows = db.execute('SELECT c.*,g.chromosome,g.start,g.end FROM '
                                  '(SELECT c.gene_id FROM candidates c WHERE '+where+' ORDER BY '+self.SORTS[sort]+
                                  ' LIMIT ? OFFSET ?) p CROSS JOIN candidates c ON c.run_id=? AND c.gene_id=p.gene_id '
                                  'CROSS JOIN genes g ON g.genome_id=? AND g.gene_id=c.gene_id '
                                  'ORDER BY '+self.SORTS[sort], [*args,limit,offset,run['run_id'],run['genome_id']]).fetchall()
            else:
                total = db.execute('SELECT count(*) FROM (' + base + ')', params).fetchone()[0]
                rows = db.execute(base + ' ORDER BY ' + self.SORTS[sort] + ' LIMIT ? OFFSET ?',
                                  [*params, limit, offset]).fetchall()
            return dict(self.page(rows, total, limit, offset, release), function_id=function_id,
                        model_id=run['model_id'], data_version=run['data_version'], run_id=run['run_id'])

    def gene_functions(self, gene_id, release_id=None, limit=20, offset=0):
        with self.connection() as db:
            release = self.release(db, release_id)
            gene = self.resolve_gene(db, release['genome_id'], gene_id)
            sql = (' FROM candidates c JOIN release_functions f USING(run_id) JOIN runs r USING(run_id) '
                   'WHERE f.release_id=? AND c.gene_id=?')
            params = [release['release_id'], gene]
            total = db.execute('SELECT count(*)' + sql, params).fetchone()[0]
            rows = db.execute('SELECT r.function_id,r.function_name,r.model_id,r.data_version,c.*' + sql +
                              ' ORDER BY c.score IS NULL,c.rank_min,r.function_id LIMIT ? OFFSET ?',
                              [*params, limit, offset]).fetchall()
            return dict(self.page(rows, total, limit, offset, release), gene_id=gene, input_gene_id=gene_id,
                        cross_function_comparison='raw scores are not calibrated across functions')

    def evidence(self, function_id, gene_id=None, release_id=None, limit=20, offset=0):
        with self.connection() as db:
            release = self.release(db, release_id); run = self.run(db, release, function_id)
            params = [run['run_id']]; where = 'run_id=?'
            candidate = None
            if gene_id:
                gene = self.resolve_gene(db, run['genome_id'], gene_id)
                candidate = dict(db.execute('SELECT * FROM candidates WHERE run_id=? AND gene_id=?',
                                           (run['run_id'], gene)).fetchone())
                where += ' AND (gene_id=? OR gene_id IS NULL)'; params.append(gene)
            total = db.execute('SELECT count(*) FROM evidence_index WHERE ' + where, params).fetchone()[0]
            evidence = [json.loads(r[0]) for r in db.execute('SELECT payload FROM evidence_index WHERE ' + where +
                        ' ORDER BY evidence_id LIMIT ? OFFSET ?', [*params, limit, offset])]
            supports = []
            support_total = 0
            if gene_id:
                support_total = db.execute('SELECT count(*) FROM network_support WHERE run_id=? AND gene_id=?',
                                           (run['run_id'], gene)).fetchone()[0]
                supports = [dict(r) for r in db.execute('SELECT reference_gene_v4,distance FROM network_support '
                             'WHERE run_id=? AND gene_id=? ORDER BY distance,reference_gene_v4 LIMIT ? OFFSET ?',
                             (run['run_id'], gene, limit, offset))]
            references = [dict(r) | {'payload': json.loads(r['payload'])} for r in db.execute(
                'SELECT * FROM reference_genes WHERE run_id=? ORDER BY reference_id LIMIT ? OFFSET ?', (run['run_id'], limit, offset))]
            reference_total = db.execute('SELECT count(*) FROM reference_genes WHERE run_id=?', (run['run_id'],)).fetchone()[0]
            return {'release': release, 'run_id': run['run_id'], 'function_id': function_id, 'candidate': candidate,
                    'items': evidence, 'total': total, 'limit': limit, 'offset': offset, 'has_more': offset + limit < total,
                    'network_support': supports, 'network_support_total': support_total,
                    'reference_genes': references, 'reference_total': reference_total,
                    'interpretation': 'reference evidence supports reference genes; network support is a computational association, not candidate functional validation'}

    def export_rows(self, function_id, release_id=None):
        # One read transaction pins release, rows and model metadata for the entire stream.
        with self.connection() as db:
            db.execute('BEGIN')
            release = self.release(db, release_id); run = self.run(db, release, function_id)
            rows = db.execute(self.SELECT + 'c.run_id=? ORDER BY c.score DESC,c.gene_id',
                              (run['genome_id'], run['run_id']))
            for row in rows:
                yield dict(row) | {'release_id': release['release_id'], 'model_id': run['model_id'],
                                   'data_version': run['data_version'], 'function_id': function_id}


def get_ranking_store():
    return RankingStore()
