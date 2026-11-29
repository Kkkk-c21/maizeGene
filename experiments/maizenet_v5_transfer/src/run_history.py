"""CLI adapter for the new graph and strict mapping artifacts."""
import argparse
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy import sparse
from evaluate_history import evaluate_history, read_csv, truth, file_sha256, write_csv


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--project', type=Path, default=Path(r'D:\cyq\maizeGene'))
    parser.add_argument('--experiment', type=Path, required=True)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    result = args.experiment / 'results'
    graph = sparse.load_npz(result/'native_graph.npz').tocsr()
    names = (result/'native_nodes.txt').read_text(encoding='utf-8-sig').split()
    index = {g: i for i, g in enumerate(names)}
    assert graph.shape == (len(names), len(names))
    rows = read_csv(result/'native_to_v5.csv')
    native_to_v5 = {r['gene_id_original']: r['gene_id_v5'] for r in rows if r['gene_id_v5']}
    v5_to_native = {v: k for k, v in native_to_v5.items()}
    assert len(v5_to_native) == len(native_to_v5)
    fwd, rev = defaultdict(set), defaultdict(set)
    xref = args.project/'data/maizegdb/supplementary/xref/B73v3_to_B73v4_official.tsv'
    for line in xref.read_text(encoding='utf-8-sig').splitlines():
        old, dest = line.split('\t')
        for target in dest.split(','):
            if target.startswith('Zm00001d'):
                fwd[old].add(target)
                rev[target].add(old)
    v4_to_native = {v4: next(iter(v3s)) for v4, v3s in rev.items()
                    if len(v3s) == 1 and len(fwd[next(iter(v3s))]) == 1
                    and next(iter(v3s)) in index}
    production = defaultdict(list)
    for row in read_csv(result/'global_seeds.csv'):
        if truth(row.get('in_network', False)):
            production[row['trait_id']].append(row['gene_id_v5'])

    score_cache = {}
    def scorer(seed_v5, seed_original_v4, trait_id, repeat):
        if seed_original_v4:
            native = sorted({v4_to_native[g] for g in seed_original_v4 if g in v4_to_native})
        else:
            native = sorted({v5_to_native[g] for g in seed_v5 if g in v5_to_native})
        if not native:
            return dict(scores={}, effective_seed_count=0, effective_seed_ids='')
        cache_key = tuple(native)
        if cache_key in score_cache:
            return score_cache[cache_key]
        ix = [index[g] for g in native]
        values = np.asarray(graph[:, ix].sum(axis=1)).ravel()
        # Number of direct seed edges, independent of total weight sign/value.
        support = np.asarray(graph[:, ix].getnnz(axis=1)).ravel() > 0
        score = {v5: float(values[index[old]]) for old, v5 in native_to_v5.items()
                 if support[index[old]] and old not in native}
        record = dict(scores=score, effective_seed_count=len(native), effective_seed_ids='|'.join(native))
        score_cache[cache_key] = record
        return record

    output = args.output or result/'history'
    evaluate_history(args.project, output, scorer,
                     production_seeds=production, covered_v5=set(v5_to_native))
    files = [xref, result/'native_graph.npz', result/'native_nodes.txt', result/'native_to_v5.csv',
             result/'global_seeds.csv', Path(__file__), Path(__file__).with_name('evaluate_history.py')]
    write_csv(output/'maizenet_evaluation_input_manifest.csv',
              [dict(path=str(p.resolve()), bytes=p.stat().st_size, sha256=file_sha256(p)) for p in files])


if __name__ == '__main__':
    main()
