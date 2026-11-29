"""Measure cached CPU scoring latency by strategy without recording another ranking."""
import time

import numpy as np

from prepare_v2 import OUT, STRATEGIES, json_in, read, write
from evaluate_v2 import Corpus


def main():
    folds=json_in(OUT/'frozen_protocol_folds.json')
    corpus=Corpus(folds)
    traits=sorted({r['trait'] for r in folds})
    unique_queries=[corpus.queries[t]['Q0'][0] for t in traits]
    assert len(unique_queries)==len(traits)
    costs=[r for r in read(OUT/'computational_cost.csv') if r['step']!='cached_gene_scoring_by_strategy']
    for mode in ('strict','full'):
        total={s:0. for s in STRATEGIES}
        for query in unique_queries:
            for s in STRATEGIES:
                start=time.perf_counter()
                score=corpus.score(s,mode,False,*corpus.cosines(query),'Mean')
                maximum=np.max(score[np.isfinite(score)])
                assert np.isfinite(maximum)
                total[s]+=time.perf_counter()-start
        for s,seconds in total.items():
            idx,src,n=corpus.plans[mode,False,s]
            unique=len(np.unique(idx[idx>=0]))
            costs.append(dict(step='cached_gene_scoring_by_strategy',mode=mode,method=s,seconds=seconds,units=len(traits),
                reused='all source fragments from shared cache; timer includes candidate cosine and aggregation, excludes rank sort and model loading',
                mean_seconds_per_query=seconds/len(traits),unique_cached_fragment_vectors=unique,
                bytes=unique*768*4,bytes_index_tables=idx.nbytes+src.nbytes+n.nbytes,
                shared_legacy_parent_vectors=44303 if mode=='full' else 0))
    write('computational_cost.csv',costs)
    print('Verified cached scoring latency',len(traits),'traits',len(STRATEGIES),'methods per evidence regime',flush=True)


if __name__=='__main__':main()
