"""Frozen QTG-Miner SD adapter. Local derived cache only; no model fitting.

Scores are computed on the original AGPv4 graph and only then transferred by
the audited reciprocal one-to-one map. Catalog evidence never changes scores.
"""
from collections import OrderedDict
from functools import cached_property, lru_cache
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import sqlite3
import sys
from uuid import uuid4
from datetime import datetime, timezone
from threading import RLock

import numpy as np
from scipy.sparse.csgraph import dijkstra
from scipy.stats import rankdata
from .function_data_release import active_function_data

from .runtime_config import DATA_ROOT as PROJECT, runtime_cache, data_path

DEFAULT_DATA = PROJECT / "experiments/function_prediction_api_v1"
MODEL = "QTG-Miner_SD_lowconf_1_0.01_AGPv4_strictV5_v1"
_IMPORT_LOCK = RLock()


class PredictionError(Exception):
    def __init__(self, status, code, message, **context):
        self.status, self.code, self.message, self.context = status, code, message, context
        super().__init__(message)


def normalize(value):
    return re.sub(r"[^a-z0-9\u4e00-\u9fff]+", " ", value.casefold()).strip()


@lru_cache(maxsize=1)
def original_class():
    # Deployment-only loader; score() below retains the frozen SD implementation.
    from .sd_runtime import NativeSDInputs
    return NativeSDInputs


def make_engine(data):
    class ReadOnlySourceEngine(original_class()):
        def distance(self, gene):
            if gene not in self.index:
                raise ValueError("Reference gene is outside the original network")
            if gene in self._distances:
                self._distances.move_to_end(gene)
                return self._distances[gene]
            old = PROJECT / "experiments/qtg_miner_general_function_prediction_v1/cache" / f"distance_{gene}.npy"
            new = runtime_cache() / "distances" / f"distance_{gene}.npy"
            if old.exists():
                a = np.load(old, allow_pickle=False)
            elif new.exists():
                a = np.load(new, allow_pickle=False)
            else:
                row = dijkstra(self.graph, directed=False, unweighted=True,
                               indices=self.index[gene], limit=2)
                a = np.where(np.isfinite(row), row, 3).astype(np.uint8)
                new.parent.mkdir(parents=True, exist_ok=True)
                temporary = new.with_suffix(".tmp")
                with temporary.open("wb") as stream:
                    np.save(stream, a)
                temporary.replace(new)
            if a.shape != (len(self.nodes),) or a[self.index[gene]] != 0 or np.any(a > 3):
                raise ValueError("Distance cache validation failed")
            self._distances[gene] = a
            while len(self._distances) > 128:
                self._distances.popitem(last=False)
            return a

        def score(self, seeds):
            # Exact original shortest-distance rule, streamed to bound memory.
            covered = sorted(set(seeds) & self.index.keys())
            if not covered:
                return None
            n1 = np.zeros(len(self.nodes), np.int32)
            n2 = np.zeros(len(self.nodes), np.int32)
            for gene in covered:
                distance = self.distance(gene)
                n1 += distance == 1
                n2 += distance == 2
            return {"seeds": covered, "N1": n1, "N2": n2, "q": 100 * n1 + n2}

    # The legacy constructor dynamically imports its own seed helper. Suppress
    # bytecode for that bounded import too; never write into legacy directories.
    with _IMPORT_LOCK:
        old_flag = sys.dont_write_bytecode
        try:
            sys.dont_write_bytecode = True
            engine = ReadOnlySourceEngine()
        finally:
            sys.dont_write_bytecode = old_flag
    engine._distances = OrderedDict()
    return engine


class FunctionPredictionService:
    def __init__(self, data=None):
        self.data = Path(data or active_function_data(DEFAULT_DATA, MODEL)).resolve()
        self.lock = RLock()
        self.cache = runtime_cache()

    @cached_property
    def manifest(self):
        try:
            return json.loads((self.data / "catalog_manifest.json").read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            raise PredictionError(503, "CATALOG_UNAVAILABLE", "功能目录尚未生成或不可读取") from exc

    @cached_property
    def catalog(self):
        self.manifest
        return json.loads((self.data / "catalog.json").read_text(encoding="utf-8"))

    @cached_property
    def functions(self):
        return {r["function_id"]: r for r in self.catalog}

    @cached_property
    def aliases(self):
        index = {}
        for r in self.catalog:
            for value in [r['function_id'], r['original_id'], r['function_name'], r['name_en'], *r['synonyms']]:
                if value:
                    index.setdefault(normalize(value), set()).add(r['function_id'])
        return index

    @cached_property
    def engine(self):
        self.manifest
        return make_engine(self.data)

    @cached_property
    def runtime_version(self):
        h=hashlib.sha256()
        paths=[Path(__file__),
               Path(__file__).with_name('sd_runtime.py'),
               data_path('MAIZE_STRICT_IDENTITY', 'experiments/maizenetome_function_prediction_reproduction_v1/cache/strict_identity.json'),
               data_path('MAIZE_V4_COORDINATES', 'experiments/qtg_miner_failure_diagnosis_v1/sources/agpv4_gene_coordinates.csv')]
        for path in paths:
            h.update(path.name.encode())
            if path.exists():
                with path.open('rb') as f:
                    for block in iter(lambda:f.read(1048576),b''):h.update(block)
            else:h.update(b'ABSENT')
        return h.hexdigest()

    def public_function(self, row):
        return {k: v for k, v in row.items() if not k.startswith('_')}

    def function(self, function_id):
        if function_id not in self.functions:
            raise PredictionError(404, "FUNCTION_NOT_FOUND", "功能ID不在当前目录中")
        return self.functions[function_id]

    def search(self, query="", kind=None, rankable=None, retrievable=None, evaluated=None,
               limit=20, offset=0):
        q = normalize(query)
        rows = []
        for row in self.catalog:
            if kind and row['function_kind'] != kind:
                continue
            if any(flag is not None and row[key] != flag for key, flag in [
                ('can_rank', rankable), ('can_retrieve', retrievable), ('has_evaluation', evaluated)]):
                continue
            if q and not any(q in normalize(str(v)) for v in [row['function_id'], row['original_id'],
                    row['function_name'], row['name_en'], *row['synonyms']]):
                continue
            rows.append(self.public_function(row))
        return self.page(rows, limit, offset)

    @staticmethod
    def page(rows, limit, offset):
        return {'items': rows[offset:offset + limit], 'total': len(rows), 'limit': limit,
                'offset': offset, 'has_more': offset + limit < len(rows)}

    def resolve(self, function_id=None, query=None):
        if function_id:
            return self.function(function_id)
        q = normalize(query or '')
        matches = set(self.aliases.get(q, set()))
        if not matches:
            # Same bounded phrase/Chinese alias rule as the reused KG adapter.
            for alias, ids in self.aliases.items():
                if (len(alias) > 3 and ' ' + alias + ' ' in ' ' + q + ' ') or (
                        re.search(r'[\u4e00-\u9fff]', alias) and len(alias) >= 3 and alias in q):
                    matches.update(ids)
        if not matches:
            raise PredictionError(404, "NO_VERIFIED_FUNCTION_MATCH", "未找到规范功能；可先使用功能检索或现有RAG检索")
        if len(matches) > 1:
            raise PredictionError(409, "AMBIGUOUS_FUNCTION", "匹配多个不同表型或功能，请明确功能ID",
                                  possible_functions=[self.public_function(self.functions[x]) for x in sorted(matches)[:50]])
        return self.functions[next(iter(matches))]

    def seeds(self, function_id):
        return self.function(function_id).get('_seeds', [])

    def evidence(self, function_id=None, gene_id=None, limit=20, offset=0):
        if function_id:
            self.function(function_id)
        where, args = [], []
        if function_id:
            where.append('function_id = ?'); args.append(function_id)
        if gene_id:
            where.append('gene_id_v5 = ?'); args.append(gene_id)
        clause = ' WHERE ' + ' AND '.join(where) if where else ''
        path = self.data / 'evidence.sqlite'
        with sqlite3.connect(path.as_uri() + '?mode=ro', uri=True) as db:
            total = db.execute('SELECT count(*) FROM evidence' + clause, args).fetchone()[0]
            rows = db.execute('SELECT payload FROM evidence' + clause +
                              ' ORDER BY evidence_id LIMIT ? OFFSET ?', [*args, limit, offset]).fetchall()
        return {'items': [json.loads(x[0]) for x in rows], 'total': total, 'limit': limit,
                'offset': offset, 'has_more': offset + limit < total}

    def modules(self, network=None, gene_id=None, limit=20, offset=0):
        ids = None
        if gene_id:
            with sqlite3.connect((self.data/'evidence.sqlite').as_uri()+'?mode=ro', uri=True) as db:
                ids = {x[0] for x in db.execute('SELECT function_id FROM module_members '
                       'WHERE original_gene_id = ? OR gene_id_v5 = ?', (gene_id, gene_id))}
        rows = [self.public_function(r) for r in self.catalog if r['function_kind']=='MCL'
                and (not network or r.get('module_network')==network) and (ids is None or r['function_id'] in ids)]
        return self.page(rows, limit, offset)

    def module(self, function_id, limit=100, offset=0):
        row = self.function(function_id)
        if row['function_kind'] != 'MCL':
            raise PredictionError(422, 'NOT_AN_MCL_MODULE', '该ID不是MCL模块')
        with sqlite3.connect((self.data/'evidence.sqlite').as_uri()+'?mode=ro', uri=True) as db:
            total = db.execute('SELECT count(*) FROM module_members WHERE function_id=?', (function_id,)).fetchone()[0]
            items = db.execute('SELECT original_gene_id,gene_id_v5 FROM module_members WHERE function_id=? '
                               'ORDER BY original_gene_id LIMIT ? OFFSET ?', (function_id,limit,offset)).fetchall()
        return {'module':self.public_function(row), 'score_status':'UNRANKED_MEMBERSHIP_ONLY',
                'items':[{'original_gene_id':a,'gene_id_v5':b} for a,b in items], 'total':total,
                'limit':limit,'offset':offset,'has_more':offset+limit<total}

    @cached_property
    def coordinates(self):
        source = data_path('MAIZE_GENE_REGISTRY', 'experiments/maize_multitrait_v0_3/gene_registry.csv')
        with source.open(encoding='utf-8-sig',newline='') as f:
            return {r['gene_id_v5']:r for r in csv.DictReader(f)}

    @cached_property
    def v4_coordinates(self):
        source = data_path('MAIZE_V4_COORDINATES', 'experiments/qtg_miner_failure_diagnosis_v1/sources/agpv4_gene_coordinates.csv')
        if not source.exists():
            raise PredictionError(503, 'AGPV4_ANNOTATION_UNAVAILABLE', 'AGPv4坐标注释不可用，不能替换为V5坐标')
        with source.open(encoding='utf-8-sig',newline='') as f:
            return {r['gene_id_v4']:r for r in csv.DictReader(f)}

    @staticmethod
    def publication(value):
        value=re.sub(r'^https?://(?:dx\.)?doi\.org/', '', value.strip().casefold())
        return re.sub(r'^doi:\s*','',value)

    def predict(self, request):
        with self.lock:
            return self._predict(request)

    def _predict(self, request):
        eng = self.engine
        excluded = {eng.native(g) for g in request.get('exclude_seed_genes', [])}
        excluded.discard(None)
        pubs = {self.publication(x) for x in request.get('exclude_publications', [])}
        function = None
        if request.get('function_id') or request.get('query'):
            function = self.resolve(request.get('function_id'), request.get('query'))
            if function['function_kind']=='MCL':
                raise PredictionError(422, 'MODULE_IS_NOT_FUNCTIONAL_SEED', 'MCL模块提供成员查询，不能自动当成功能阳性种子')
            qualified = [r for r in function['_seeds'] if r['gene_id_v4'] not in excluded and
                         not pubs.intersection({self.publication(x) for x in [*r.get('dois',[]),*r.get('references',[])]})]
            native = sorted({r['gene_id_v4'] for r in qualified if r['gene_id_v4']})
        else:
            qualified = []
            native = []
            for g in request.get('seed_genes', []):
                v4 = eng.native(g)
                if v4 is None:
                    qualified.append({'input_gene':g,'gene_id_v4':None,'gene_id_v5':g,
                                      'qualification':'USER_REFERENCE_NO_STRICT_V4_MAPPING','dois':[]})
                    continue
                if v4 in excluded:
                    continue
                native.append(v4)
                qualified.append({'input_gene':g,'gene_id_v4':v4,'gene_id_v5':eng.forward.get(v4),
                                  'qualification':'USER_REFERENCE_NOT_AUTOMATICALLY_FUNCTION_VALIDATED','dois':[]})
            native = sorted(set(native))
        covered = sorted(set(native)&eng.index.keys())
        if not covered:
            return {'status':'INSUFFICIENT_REFERENCE_EVIDENCE','prediction_id':None,'candidate_count':0,
                    'reference_genes':qualified,'requested_reference_genes':native,
                    'missing_reference_genes':native,'candidates':[], 'model_version':MODEL,
                    'reason':'无通过准入及排除条件且覆盖原始网络的参考基因'}
        seed_records = [r for r in qualified if r.get('gene_id_v4') in covered]
        key = {'model_version':MODEL,'data_version':self.manifest['data_version'],'runtime_version':self.runtime_version,
               'reference_genes':covered,'request':request}
        digest = hashlib.sha256(json.dumps(key,ensure_ascii=False,sort_keys=True).encode()).hexdigest()
        base = self.cache/'results'/digest
        base.parent.mkdir(parents=True,exist_ok=True)
        if base.with_suffix('.json').exists() and base.with_suffix('.npz').exists():
            return self.result(digest)
        s = eng.score(covered)
        eligible = (s['q']>0)&~np.isin(eng.nodes,native)
        global_ix = np.array([i for i in np.flatnonzero(eligible) if eng.nodes[i] in eng.forward],dtype=np.int32)
        values = s['q'][global_ix]
        global_lo = rankdata(-values,method='min').astype(np.int32)
        global_hi = rankdata(-values,method='max').astype(np.int32)
        region = request.get('region')
        keep = np.ones(len(global_ix),bool)
        if region:
            chrom = region['chromosome'].lower().removeprefix('chr')
            coords = self.coordinates if region['assembly']=='B73v5' else self.v4_coordinates
            for j,i in enumerate(global_ix):
                g = str(eng.nodes[i]);r = coords.get(eng.forward[g] if region['assembly']=='B73v5' else g,{})
                keep[j] = (r.get('chromosome','').lower().removeprefix('chr')==chrom and
                           r.get('start','').isdigit() and r.get('end','').isdigit() and
                           int(r['start'])<=region['end'] and int(r['end'])>=region['start'])
        ix = global_ix[keep];vals = s['q'][ix]
        lo = rankdata(-vals,method='min').astype(np.int32)
        hi = rankdata(-vals,method='max').astype(np.int32)
        order = np.lexsort((eng.nodes[ix],-vals))
        arrays = {'q':s['q'],'N1':s['N1'],'N2':s['N2'],'ix':ix[order],
                  'lo':lo[order],'hi':hi[order],'global_lo':global_lo[keep][order],
                  'global_hi':global_hi[keep][order]}
        metadata = {'prediction_id':digest,'status':'SCORED' if len(ix) else 'NO_SUPPORTED_CANDIDATE',
                    'model_version':MODEL,'data_version':self.manifest['data_version'],'runtime_version':self.runtime_version,
                    'algorithm_source':'hanlinqian/TBNnetwork/sd.pl',
                    'algorithm_caveat':'Not established equivalent to MaizeNetome website QTGFinder',
                    'network':'SlimIO-lowconf original AGPv4; undirected unweighted shortest path',
                    'score_definition':'N1 + 0.01 * N2; network association score, not probability',
                    'function_id':function['function_id'] if function else None,
                    'trait':function['function_name'] if function else None,
                    'reference_genes':seed_records,'reference_gene_ids_v4':covered,
                    'missing_reference_genes':sorted(set(native)-set(covered)),
                    'unmapped_requested_references':[r for r in qualified if not r.get('gene_id_v4')],
                    'candidate_count':len(ix),'native_positive_nonseed_candidates':int(eligible.sum()),
                    'strict_v5_positive_candidates_before_region':len(global_ix),
                    'mapping_loss_count':int(eligible.sum())-len(global_ix),
                    'region':region,'region_interpretation':'user-supplied coordinate constraint, not proof of QTL evidence' if region else None,
                    'rank_scope':'region_positive_strict_v5_candidates' if region else 'positive_strict_v5_nonseed_candidates',
                    'tie_rule':'equal integer hundredths => same competition rank and rank interval; ID only orders display',
                    'evaluation_scope':'exploratory production query; not a held-out benchmark',
                    'created_at':datetime.now(timezone.utc).isoformat(),
                    'request':request}
        temp=base.with_suffix('.'+uuid4().hex+'.tmp')
        with temp.open('wb') as f:
            np.savez_compressed(f,**arrays)
        temp.replace(base.with_suffix('.npz'))
        temp=base.with_suffix('.'+uuid4().hex+'.tmp')
        temp.write_text(json.dumps(metadata,ensure_ascii=False,allow_nan=False),encoding='utf-8')
        temp.replace(base.with_suffix('.json'))
        return self.result(digest)

    def stored(self, prediction_id):
        if not re.fullmatch(r'[0-9a-f]{64}',prediction_id):
            raise PredictionError(422,'INVALID_PREDICTION_ID','预测ID格式错误')
        base=self.cache/'results'/prediction_id
        if not base.with_suffix('.json').exists() or not base.with_suffix('.npz').exists():
            raise PredictionError(404,'PREDICTION_NOT_FOUND','预测结果不存在')
        meta=json.loads(base.with_suffix('.json').read_text(encoding='utf-8'))
        if meta['data_version']!=self.manifest['data_version'] or meta.get('runtime_version')!=self.runtime_version:
            raise PredictionError(409,'STALE_PREDICTION','预测与当前数据版本不同，请重新提交请求')
        with np.load(base.with_suffix('.npz'),allow_pickle=False) as z:
            arrays={k:z[k] for k in z.files}
        return meta,arrays

    def candidate(self, meta, arrays, j, relations=None):
        i=int(arrays['ix'][j]);eng=self.engine;native=str(eng.nodes[i])
        first,second=relations if relations is not None else ([],[])
        if relations is None:
            for seed in meta['reference_gene_ids_v4']:
                d=int(eng.distance(seed)[i])
                if d==1:first.append(seed)
                elif d==2:second.append(seed)
        return {'gene_id_v5':eng.forward[native],'original_gene_id':native,
                'original_score':int(arrays['q'][i])/100,'N1':int(arrays['N1'][i]),'N2':int(arrays['N2'][i]),
                'rank':int(arrays['lo'][j]),'rank_min':int(arrays['lo'][j]),'rank_max':int(arrays['hi'][j]),
                'tie_count':int(arrays['hi'][j]-arrays['lo'][j]+1),
                'global_rank_min':int(arrays['global_lo'][j]),'global_rank_max':int(arrays['global_hi'][j]),
                'one_hop_seed_ids_v4':first,'two_hop_seed_ids_v4':second,
                'one_hop_seed_ids_v5':[eng.forward.get(g) for g in first],
                'two_hop_seed_ids_v5':[eng.forward.get(g) for g in second],
                'mapping_status':'strict_reciprocal_one_to_one',
                'model_version':MODEL,'prediction_status':'POTENTIAL_FUNCTIONAL_ASSOCIATION_NOT_VALIDATED'}

    def candidate_rows(self,meta,arrays,positions):
        positions=list(positions)
        if not positions:return []
        indices=arrays['ix'][positions]
        first=[[] for _ in positions];second=[[] for _ in positions]
        # Read each seed distance once per page, including large explicit pools.
        for seed in meta['reference_gene_ids_v4']:
            d=self.engine.distance(seed)[indices]
            for j in np.flatnonzero(d==1):first[int(j)].append(seed)
            for j in np.flatnonzero(d==2):second[int(j)].append(seed)
        return [self.candidate(meta,arrays,pos,(first[j],second[j])) for j,pos in enumerate(positions)]

    def result(self, prediction_id, limit=20, offset=0):
        with self.lock:
            meta,arrays=self.stored(prediction_id)
            return dict(meta,candidates=self.candidate_rows(meta,arrays,range(offset,min(offset+limit,len(arrays['ix'])))),
                        page={'limit':limit,'offset':offset,'total':meta['candidate_count'],
                              'has_more':offset+limit<meta['candidate_count']})

    def explanation(self,prediction_id,gene_id,limit=20,offset=0):
        with self.lock:
            meta,arrays=self.stored(prediction_id);native=self.engine.native(gene_id)
            node=self.engine.index.get(native)
            hit=np.flatnonzero(arrays['ix']==node) if node is not None else []
            if not len(hit):
                raise PredictionError(404,'CANDIDATE_NOT_FOUND','该基因不在本次正分候选集合中')
            r=self.candidate(meta,arrays,int(hit[0]));connections=[]
            graph=self.engine.graph
            neighbors=set(graph.indices[graph.indptr[node]:graph.indptr[node+1]])
            for seed in r['two_hop_seed_ids_v4']:
                s=self.engine.index[seed]
                common=sorted(neighbors & set(graph.indices[graph.indptr[s]:graph.indptr[s+1]]))
                connections.append({'seed_v4':seed,'intermediate_count':len(common),
                                    'example_intermediates_v4':[str(self.engine.nodes[x]) for x in common[:3]]})
            return {'candidate':r,'reference_genes':meta['reference_genes'],
                    'two_hop_paths':connections,'candidate_evidence':self.evidence(gene_id=r['gene_id_v5'],limit=limit,offset=offset),
                    'reason':f"与{r['N1']}个参考基因一阶连接、{r['N2']}个参考基因最短距离为二阶；分数仅由原SD公式给出。",
                    'interpretation':'种子文献证明种子的已知功能；网络连接和候选已有注释均不能单独证明候选的目标因果功能。'}

    def export_rows(self,prediction_id):
        meta,arrays=self.stored(prediction_id)
        for start in range(0,len(arrays['ix']),200):
            with self.lock:
                batch=self.candidate_rows(meta,arrays,range(start,min(start+200,len(arrays['ix']))))
            for r in batch:
                yield {'gene_id_v5':r['gene_id_v5'],'original_gene_id':r['original_gene_id'],
                   'function_id':meta['function_id'],'original_score':r['original_score'],
                   'rank_min':r['rank_min'],'rank_max':r['rank_max'],'N1':r['N1'],'N2':r['N2'],
                   'reference_genes':'|'.join(meta['reference_gene_ids_v4']),
                   'one_hop_seeds':'|'.join(r['one_hop_seed_ids_v4']),
                   'two_hop_seeds':'|'.join(r['two_hop_seed_ids_v4']),
                   'mapping_status':r['mapping_status'],'model_version':MODEL,
                   'data_version':meta['data_version'],'prediction_status':r['prediction_status']}


@lru_cache(maxsize=1)
def get_service():
    return FunctionPredictionService()
