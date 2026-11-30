"""Offline snapshot builder. Run with python -m backend.ranking_precompute.

Algorithm registry is explicit Python code, never imports request-supplied paths.
Each run and each release publishes atomically. Existing runs are immutable.
"""
import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re

import numpy as np
from scipy.stats import rankdata

from .function_prediction_service import FunctionPredictionService, MODEL, PROJECT, make_engine
from .prediction_rank_store import connect_writer, encode, DEFAULT_DB, RankingStore


def now():
    return datetime.now(timezone.utc).isoformat()


def digest(value):
    return hashlib.sha256(encode(value).encode()).hexdigest()


def file_hash(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()


class SDAdapter:
    name='sd'
    model_version=MODEL
    score_scale=100

    def __init__(self, cache):
        self.engine=make_engine(Path(cache))

    def score(self, seeds):
        return self.engine.score(seeds)


# Future final algorithm: add a reviewed adapter here with a distinct model version,
# provenance, integer score units/scale and precomputed support contract. No training.
ALGORITHMS={'sd': SDAdapter}


def activate(path, release_id):
    db=connect_writer(path)
    try:
        with db:
            release=RankingStore.release(db,release_id)
            count=db.execute('SELECT count(*) FROM release_functions WHERE release_id=?',(release_id,)).fetchone()[0]
            if not count:raise ValueError('Cannot activate an empty release')
            db.execute('INSERT OR REPLACE INTO active_release VALUES(1,?)',(release_id,))
            db.execute('INSERT INTO activation_log(release_id,activated_at) VALUES(?,?)',(release_id,now()))
        return release
    finally:db.close()


def selected_evidence(source, fid):
    items=[]
    for offset in range(0,10_000_000,1000):
        page=source.evidence(function_id=fid,limit=1000,offset=offset)
        items.extend(page['items'])
        if not page['has_more']:return items
    raise ValueError('Evidence exceeds the explicit build bound')


def build(path, release_id, function_ids, parent=None, algorithm='sd', purpose='pilot',
          activate_release=False, source=None, adapter=None):
    if not re.fullmatch(r'[A-Za-z0-9_.-]{1,100}',release_id):raise ValueError('Invalid release ID')
    if not function_ids or len(set(function_ids))!=len(function_ids):raise ValueError('Select unique function IDs')
    source=source or FunctionPredictionService()
    functions=[source.function(fid) for fid in function_ids]
    if any(not f['can_rank'] or f['function_kind']=='MCL' for f in functions):
        raise ValueError('Only rankable GO/TRAIT functions can be precomputed')
    adapter=adapter or ALGORITHMS[algorithm](Path(path).parent/'build_cache')
    eng=adapter.engine
    from .runtime_config import data_path
    identity=data_path('MAIZE_STRICT_IDENTITY', 'experiments/maizenetome_function_prediction_reproduction_v1/cache/strict_identity.json')
    registry=data_path('MAIZE_GENE_REGISTRY', 'experiments/maize_multitrait_v0_3/gene_registry.csv')
    graph=data_path('MAIZE_INM_CACHE', 'experiments/multi_trait_prediction_v1/kernel_development_INM_v1/candidate_ranking_20261125_v1/cache')/'full_binary_undirected_no_selfloops.npz'
    node_order=graph.with_name('node_order.txt')
    inputs=[identity,registry,graph,node_order,source.data/'catalog.json',source.data/'catalog_manifest.json',
            Path(__file__),Path(__file__).with_name('function_prediction_service.py'),
            Path(__file__).with_name('sd_runtime.py')]
    hashes={str(p):file_hash(p) for p in inputs}
    genome_id=digest({str(registry):hashes[str(registry)],str(identity):hashes[str(identity)]})
    model_metadata={'algorithm':algorithm,'model_version':adapter.model_version,'score_scale':adapter.score_scale,
                    'source_hashes':{p:h for p,h in hashes.items() if p not in (str(source.data/'catalog.json'),str(source.data/'catalog_manifest.json'),str(registry))},
                    'score_definition':'N1 + 0.01 * N2','score_is_probability':False}
    model_id=adapter.model_version+'@'+digest(model_metadata)[:16]
    genes=source.coordinates
    if not genes or any(not re.fullmatch(r'Zm00001eb\d{6}',g) for g in genes):
        raise ValueError('Registry must use canonical B73 V5 IDs')
    db=connect_writer(path)
    report={'release_id':release_id,'algorithm':algorithm,'purpose':purpose,'functions':[],'source_hashes':hashes}
    try:
        with db:
            db.execute('INSERT OR IGNORE INTO models VALUES(?,?,?)',(model_id,algorithm,encode(model_metadata)))
            db.execute('INSERT OR IGNORE INTO genomes VALUES(?,?)',(genome_id,encode(hashes)))
            for gid,g in genes.items():
                native=eng.reverse.get(gid)
                mapping='STRICT_RECIPROCAL' if native else 'UNMAPPED'
                db.execute('INSERT OR IGNORE INTO genes VALUES(?,?,?,?,?,?,?)',
                           (genome_id,gid,g.get('chromosome','').lower().removeprefix('chr'),
                            int(g['start']) if str(g.get('start','')).isdigit() else None,
                            int(g['end']) if str(g.get('end','')).isdigit() else None,native,mapping))
                for alias in [gid,*([native] if native else [])]:
                    db.execute('INSERT OR IGNORE INTO gene_aliases VALUES(?,?,?)',(genome_id,alias,gid))
        existing=db.execute('SELECT 1 FROM releases WHERE release_id=?',(release_id,)).fetchone()
        if existing:raise ValueError('Release IDs are immutable; choose a new ID (completed runs will be reused)')
        if parent:
            old=RankingStore.release(db,parent)
            if old['genome_id']!=genome_id:raise ValueError('Genome snapshot changed; build without parent')
        completed=[]
        for f in functions:
            fid=f['function_id'];seeds=f['_seeds']
            evidence=selected_evidence(source,fid)
            metadata={'model_id':model_id,'data_version':source.manifest['data_version'],'genome_id':genome_id,
                      'function':f,'evidence_hash':digest(evidence),'builder_schema':1}
            run_id=digest(metadata)
            if db.execute('SELECT 1 FROM runs WHERE run_id=?',(run_id,)).fetchone():
                completed.append((fid,run_id));report['functions'].append({'function_id':fid,'run_id':run_id,'reused':True});continue
            native={s['gene_id_v4'] for s in seeds if s.get('gene_id_v4')}
            covered=sorted(native & eng.index.keys())
            score=adapter.score(covered) if covered else None
            scorable=[g for g in genes if eng.reverse.get(g) in eng.index and eng.reverse[g] not in native and score is not None]
            units=np.array([score['q'][eng.index[eng.reverse[g]]] for g in scorable],dtype=np.int64)
            lo=rankdata(-units,method='min').astype(int);hi=rankdata(-units,method='max').astype(int)
            ranks={g:(int(a),int(b)) for g,a,b in zip(scorable,lo,hi)}
            rows=[]
            for gid in sorted(genes):
                v4=eng.reverse.get(gid);idx=eng.index.get(v4)
                status=('REFERENCE' if v4 in native else 'UNMAPPED' if not v4 else
                        'NO_NETWORK_SUPPORT' if idx is None else 'NO_REFERENCE_SUPPORT' if score is None else
                        'SCORED' if score['q'][idx]>0 else 'ZERO_SCORE')
                ranked=gid in ranks
                q=int(score['q'][idx]) if ranked else None
                rows.append((run_id,gid,v4,q/adapter.score_scale if ranked else None,q,
                             *ranks.get(gid,(None,None)),int(score['N1'][idx]) if ranked else None,
                             int(score['N2'][idx]) if ranked else None,status))
            with db:
                db.execute('INSERT INTO runs VALUES(?,?,?,?,?,?,?,?,?,?,?)',
                           (run_id,fid,f['function_name'],f['function_kind'],model_id,source.manifest['data_version'],
                            genome_id,encode(source.public_function(f)),encode(metadata),len(rows),now()))
                db.executemany('INSERT INTO candidates VALUES(?,?,?,?,?,?,?,?,?,?)',rows)
                for i,s in enumerate(seeds):
                    db.execute('INSERT INTO reference_genes VALUES(?,?,?,?,?,?)',
                               (run_id,str(i),s.get('gene_id_v5'),s.get('gene_id_v4'),int(s.get('gene_id_v4') in eng.index),encode(s)))
                for i,e in enumerate(evidence):
                    db.execute('INSERT INTO evidence_index VALUES(?,?,?,?,?,?,?)',
                               (run_id,str(e.get('record_id',i)),e.get('gene_id_v5'),e.get('evidence_class','registered_record'),
                                str(e.get('source_file',source.data/'evidence.sqlite')),str(e.get('source_row',e.get('record_id',i))),encode(e)))
                # Store every supported edge to seeds offline, avoiding dijkstra on evidence GETs.
                for seed in covered:
                    distance=eng.distance(seed)
                    db.executemany('INSERT INTO network_support VALUES(?,?,?,?)',
                        ((run_id,eng.forward[str(eng.nodes[i])],seed,int(distance[i]))
                         for i in np.flatnonzero((distance==1)|(distance==2))
                         if eng.forward.get(str(eng.nodes[i])) in genes and eng.forward[str(eng.nodes[i])] in ranks))
                db.executemany('INSERT INTO mapping_exclusions VALUES(?,?,?)',
                    ((run_id,str(g),'NATIVE_NETWORK_WITHOUT_STRICT_V5_MAPPING') for g in eng.nodes if g not in eng.forward))
            completed.append((fid,run_id))
            report['functions'].append({'function_id':fid,'run_id':run_id,'reused':False,
                                        'rows':len(rows),'status_counts':dict(Counter(r[-1] for r in rows))})
        # Detect concurrent source changes before publishing. Other windows are never locked or modified.
        if any(file_hash(p)!=h for p,h in hashes.items()):raise ValueError('Input changed during build; completed runs retained but release not published')
        with db:
            db.execute('INSERT INTO releases VALUES(?,?,?,?,?,?)',(release_id,parent,genome_id,'BUILDING',purpose,now()))
            if parent:
                db.execute('INSERT INTO release_functions SELECT ?,function_id,run_id FROM release_functions WHERE release_id=?',(release_id,parent))
            for fid,run_id in completed:
                db.execute('INSERT OR REPLACE INTO release_functions VALUES(?,?,?)',(release_id,fid,run_id))
            problems=db.execute('PRAGMA foreign_key_check').fetchall()
            if problems:raise ValueError('Foreign key validation failed')
            db.execute('UPDATE releases SET status=? WHERE release_id=?',('READY',release_id))
        db.execute('ANALYZE');db.commit()
    finally:db.close()
    if activate_release:activate(path,release_id)
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--db',type=Path,default=DEFAULT_DB)
    sub=p.add_subparsers(dest='command',required=True)
    b=sub.add_parser('build');b.add_argument('--release',required=True);b.add_argument('--parent')
    b.add_argument('--algorithm',choices=sorted(ALGORITHMS),default='sd')
    b.add_argument('--function',action='append',dest='functions',required=True)
    b.add_argument('--activate',action='store_true');b.add_argument('--report',type=Path)
    a=sub.add_parser('activate');a.add_argument('--release',required=True)
    args=p.parse_args()
    if args.command=='activate':result=activate(args.db,args.release)
    else:
        # This integration delivery intentionally prevents accidental full-SD production runs.
        if len(args.functions)>5:p.error('Pilot builder permits at most five functions; final algorithm approval is pending')
        result=build(args.db,args.release,args.functions,args.parent,args.algorithm,'pilot',args.activate)
        if args.report:
            args.report.parent.mkdir(parents=True,exist_ok=True);args.report.write_text(encode(result),encoding='utf-8')
    print(encode(result))


if __name__=='__main__':main()
