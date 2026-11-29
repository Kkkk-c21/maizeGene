"""Gene/family-disjoint development evaluation on positive snapshot proxies."""
from collections import defaultdict
from hashlib import sha256
import joblib
import numpy as np
import pandas as pd

from build_features import ROOT, load_config, require
from train_models import COVERAGE, active, fit, fuse, raw_scores

METHODS=("random","frequency","known_GO_count_train_only","domain_count","domain","rice","wheat",
         "ortholog","pan","fusion")
GTO=("random","frequency","domain","rice","wheat","ortholog","pan","fusion")
OTG=tuple(k for k in METHODS if k!="frequency")


def permutation(n, seed, query):
    data=sha256(f"{seed}/{query}".encode()).digest()
    return np.random.default_rng(int.from_bytes(data[:8],"little")).permutation(n)


def rank_indices(indices, score):
    return indices[np.lexsort((indices,-score))]


def get_ranks(matrix, i):
    a,b=matrix.indptr[i:i+2]
    idx=rank_indices(matrix.indices[a:b],matrix.data[a:b])
    return {int(j):n for n,j in enumerate(idx,1)}


def first_k_counts(ranks, ks):
    return [sum(r<=k for r in ranks) for k in ks]


def ranking_metrics(bundle, branch, b, queries, train, groups, scores, cfg, scheme, fold):
    labels=bundle["labels"]
    truth=labels[labels.namespace.eq(branch)&labels.row.isin(queries)]
    id_to_position={gene:i for i,gene in enumerate(queries)}
    term_idx={term:i for i,term in enumerate(b["terms"])}
    component=bundle["groups"][scheme]
    component_sizes=pd.Series(component[bundle["dev"]]).value_counts().to_dict()
    count_domains=np.diff(bundle["matrices"]["domain"].indptr)[queries]
    freq_rank=rank_indices(np.arange(len(b["terms"])),b["frequency"])
    freq={int(j):r for r,j in enumerate(freq_rank,1)}
    # Keep rank math explicit: each row is one query with all its known positives.
    details=[]
    failures=[]
    for gene, sub in truth.groupby("row"):
        i=id_to_position[gene]
        positives=[term_idx[t] for t in sub.GO_id if t in term_idx]
        seed_key=f"{branch}/G/{bundle['genes'][gene]}"
        order=permutation(len(b["terms"]),cfg["seed"],seed_key)
        random_rank={int(j):n for n,j in enumerate(order,1)}
        maps={"frequency":freq,"random":random_rank}
        maps.update({method:get_ranks(scores[method],i) for method in GTO if method in scores})
        for method,ranks in maps.items():
            hit=first_k_counts([ranks[j] for j in positives if j in ranks],cfg["gene_k"])
            details.append((scheme,fold,branch,"Gene_to_GO",method,"overall",bundle["genes"][gene],
                            str(component[gene]),len(sub),len(positives),*hit))
            family="multi_gene_component" if component_sizes[component[gene]]>1 else "singleton"
            details.append((scheme,fold,branch,"Gene_to_GO",method,family,bundle["genes"][gene],
                            str(component[gene]),len(sub),len(positives),*hit))
        if branch=="CC":
            for term in sub.GO_id:
                j=term_idx.get(term)
                rank=maps["domain"].get(j)
                if rank is None or rank>cfg["gene_k"][-1]:
                    failures.append(dict(scheme=scheme,fold=fold,gene_id=bundle["genes"][gene],GO_id=term,
                        train_frequency=int(b["frequency"][j]) if j is not None else 0,
                        raw_domain_count=int(count_domains[i]),domain_rank=rank,
                        rice_rank=maps["rice"].get(j),wheat_rank=maps["wheat"].get(j),pan_rank=maps["pan"].get(j),
                        fusion_rank=maps["fusion"].get(j),coverage_group=COVERAGE[groups[i]],
                        reason=("term_outside_training_vocab" if j is None else
                                "no_raw_domain" if count_domains[i]==0 else
                                "target_no_domain_vote" if rank is None else "below_top20")))
    by_term=truth[truth.GO_id.isin(term_idx)].groupby("GO_id")
    csc={method:mat.tocsc() for method,mat in scores.items()}
    known_counts=labels[labels.row.isin(train)].groupby("row").size().to_dict()
    allowed_counts=np.array([known_counts.get(i,0) for i in queries])
    require(not allowed_counts.any(),"Held-out GO count leaked into baseline")
    group_members={code:np.flatnonzero(groups==code) for code in COVERAGE}
    for term, sub in by_term:
        j=term_idx[term]
        positives={id_to_position[g] for g in sub.row}
        totals={method:np.zeros(len(cfg["go_k"]),dtype=int) for method in OTG}
        # GO-to-gene rankings and all baselines use the same exact coverage groups.
        for code, members in group_members.items():
            gold={i for i in positives if groups[i]==code}
            if not gold:
                continue
            rng=permutation(len(members),cfg["seed"],f"{branch}/O/{term}/{code}/{scheme}/{fold}")
            random_order=members[rng]
            dom_order=random_order[np.argsort(-count_domains[random_order],kind="stable")]
            known_order=random_order[np.argsort(-allowed_counts[random_order],kind="stable")]
            orders={"random":random_order,"domain_count":dom_order,"known_GO_count_train_only":known_order}
            for method,mat in csc.items():
                a,z=mat.indptr[j:j+2]
                ids=mat.indices[a:z]
                mask=groups[ids]==code
                orders[method]=rank_indices(ids[mask],mat.data[a:z][mask])
            for method,order in orders.items():
                hits=first_k_counts([rank for rank,i in enumerate(order,1) if i in gold],cfg["go_k"])
                totals[method]+=hits
                details.append((scheme,fold,branch,"GO_to_Gene",method,COVERAGE[code],term,term,
                                len(gold),len(gold),*hits))
        for method,hits in totals.items():
            details.append((scheme,fold,branch,"GO_to_Gene",method,"each_group_topK",term,term,
                            len(positives),len(positives),*hits))
    return details,failures


def bootstrap_macro(counts, seed, reps):
    # One row per canonical gene; groups are observed family components.
    grouped=counts.groupby("cluster").agg(score=("recall","sum"),n=("recall","size"))
    values=grouped.to_numpy()
    rng=np.random.default_rng(seed)
    estimate=[]
    if len(values)<2:
        return None,None
    for _ in range(reps):
        rows=values[rng.integers(len(values),size=len(values))]
        estimate.append(rows[:,0].sum()/rows[:,1].sum())
    return tuple(np.quantile(estimate,[.025,.975]))


def reduce_metrics(details,cfg):
    rows=[]
    columns=["scheme","fold","branch","direction","model","stratum","query","cluster","positives",
             "in_vocab","hit0","hit1","hit2","hit3"]
    data=pd.DataFrame(details,columns=columns)
    for grouping, group in data.groupby(columns[:1]+columns[2:6],sort=False):
        scheme,branch,direction,method,stratum=grouping
        # A GO term recurs across folds. Aggregate its counts before resampling it.
        for i,k in enumerate(cfg["gene_k"] if direction=="Gene_to_GO" else cfg["go_k"]):
            hits=f"hit{i}"
            counts=group.groupby(["query","cluster"],as_index=False)[[hits,"positives","in_vocab"]].sum()
            counts["recall"]=counts[hits]/counts.positives
            lower,upper=bootstrap_macro(counts,cfg["seed"],cfg["bootstrap_repeats"])
            rows.append(dict(scheme=scheme,branch=branch,direction=direction,method=method,stratum=stratum,k=k,
                             macro_recall=counts.recall.mean(),micro_recall=counts[hits].sum()/counts.positives.sum(),
                             hits=int(counts[hits].sum()),positive_pairs=int(counts.positives.sum()),
                             in_vocab_pairs=int(counts.in_vocab.sum()),queries=len(counts),
                             bootstrap_units=counts.cluster.nunique(),macro_ci95_low=lower,macro_ci95_high=upper))
    return pd.DataFrame(rows),data


def main():
    cfg,splitcfg=load_config()
    bundle=joblib.load(ROOT/"audit/feature_bundle.joblib")
    out=ROOT/"evaluation"
    out.mkdir(exist_ok=True)
    all_rows,failed,coverage,vocab=[],[],[],[]
    for scheme,assignment in bundle["assignments"].items():
        for fold in range(splitcfg["folds"]):
            queries=np.array(sorted(i for i,f in assignment.items() if f==fold))
            train=np.array(sorted(i for i,f in assignment.items() if f!=fold))
            require(not set(queries)&set(train),"Gene split leakage")
            spaces,branches=fit(bundle,train,cfg)
            for branch,b in branches.items():
                scores,_=raw_scores(spaces,queries,b,cfg)
                scores["fusion"],groups,_=fuse(scores,b["reference"])
                rows,failures=ranking_metrics(bundle,branch,b,queries,train,groups,scores,cfg,scheme,fold)
                all_rows.extend(rows)
                failed.extend(failures)
                for term,freq in zip(b["terms"],b["frequency"]):
                    vocab.append((scheme,fold,branch,term,int(freq)))
                for method,mat in scores.items():
                    for code in COVERAGE:
                        mask=groups==code
                        present=active(mat)
                        n=int(mask.sum())
                        count=int((mask&present).sum())
                        coverage.append((scheme,fold,branch,method,COVERAGE[code],n,count,n-count,
                                         (n-count)/n if n else None))
            print(scheme,"fold",fold,"train",len(train),"validation",len(queries),flush=True)
    metrics,details=reduce_metrics(all_rows,cfg)
    metrics.to_csv(out/"metrics.csv",index=False)
    details.to_parquet(out/"query_recall_counts.parquet",index=False)
    pd.DataFrame(failed).to_csv(out/"cc_failures.csv",index=False)
    pd.DataFrame(vocab,columns=["scheme","fold","branch","GO_id","train_positive_genes"]).to_csv(
        out/"fold_vocabulary.csv",index=False)
    pd.DataFrame(coverage,columns=["scheme","fold","branch","method","coverage_group","candidate_genes",
                                   "scored_genes","unscored_genes","abstention_rate"]).to_csv(
        out/"coverage.csv",index=False)
    print("Metrics",len(metrics),"rows",flush=True)


if __name__=="__main__":
    main()

