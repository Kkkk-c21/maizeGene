"""Independently check stored candidate universes, eligibility, recall and MRR."""

from collections import Counter
from hashlib import sha256
import json

import numpy as np

from build_cards import OUT, read_csv, write_json


def check():
    folds=json.loads((OUT/'frozen_folds.json').read_text(encoding='utf-8'))
    metrics=list(read_csv(OUT/'per_split_metrics.csv'))
    audits={(r['trait'],r['split']):r for r in read_csv(OUT/'split_provenance_audit.csv')}
    assert len(metrics)==2048 and len(folds)==len(audits)==32
    evaluated=skipped=0
    test_scopes=Counter()
    for fold in folds:
        trait,split=fold['trait'],fold['split']
        audit=audits[trait,split]
        with np.load(audit['full_score_file'],allow_pickle=False) as z:
            genes=z['gene_id_v5']; shared=z['mask_common_scorable']
            assert len(genes)==len(set(genes))==fold['candidate_count']
            assert sha256('\n'.join(genes).encode()).hexdigest()==fold['candidate_hash']
            assert set(fold['test'])<=set(genes) and set(fold['train']).isdisjoint(genes)
            assert int(audit['common_scored_count'])==int(shared.sum())
            test_scopes['full']+=len(fold['test']);test_scopes['common']+=len(set(genes[shared])&set(fold['test']))
            for row in (v for v in metrics if (v['trait'],v['split'])==(trait,split)):
                if row['status']=='NA':
                    assert row['Recall@50_original']==''
                    assert row['condition']=='masked_prediction' and 'GO' in row['branch']
                    skipped+=1
                    continue
                names=genes if row['space']=='frozen_full_candidates' else genes[shared]
                score=z['__'.join([row['condition'],row['space'],row['strategy'],row['branch'].replace('+','_')])]
                assert len(score)==len(names)==int(row['candidate_n'])
                valid=np.isfinite(score)
                assert valid.sum()==int(row['scored_candidate_n'])
                names_to_index={g:i for i,g in enumerate(names)}
                bounds=[]
                for gene in fold['test']:
                    i=names_to_index.get(gene)
                    if i is not None and valid[i]:
                        bounds.append((1+int((score[valid]>score[i]).sum()),int((score[valid]>=score[i]).sum())))
                assert len(bounds)==int(row['scored_test_n'])
                mrr=sum(sum(1/j for j in range(lo,hi+1))/(hi-lo+1) for lo,hi in bounds)/fold['original_test_n']
                assert abs(float(row['MRR_original'])-mrr)<2e-13
                for k in (50,100,500,1000):
                    raw=sum(max(0,min(k,hi)-lo+1)/(hi-lo+1) for lo,hi in bounds)/fold['original_test_n']
                    assert abs(float(row[f'Recall@{k}_original'])-raw)<1e-13
                    assert sum(hi<=k for _,hi in bounds)==int(row[f'definite_hits@{k}'])
                evaluated+=1
    assert evaluated+skipped==len(metrics)
    result=dict(status='PASS',frozen_folds=len(folds),verified_metric_rows=evaluated,unavailable_GO_rows=skipped,
                verified_test_appearances_by_space=dict(test_scopes),independent_rank_check='count scores strictly greater or greater/equal',
                fixed_boundaries='exact score ties; missing score does not enter any TopK')
    write_json('independent_verification.json',result)
    print(json.dumps(result,ensure_ascii=False),flush=True)


if __name__=='__main__':
    check()
