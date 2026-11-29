from pathlib import Path
import argparse
import ast
from collections import defaultdict
import hashlib
import json
import os
import pickle
import re
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["OMP_NUM_THREADS"] = "4"
sys.dont_write_bytecode = True

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import dijkstra
from scipy.stats import hypergeom, rankdata

OUT = Path(__file__).resolve().parent
V2 = OUT.parent
MULTI = V2.parent / "multi_trait_prediction_v1"
BENCH = V2 / "unified_benchmark_v1"
GO = MULTI / "GO_functional_ranking_full_v1"
FUSION = MULTI / "GO_A2_INM_fusion_validation_v1"
FEATURES = V2 / "multiomics_ranking_v1"
LIT = V2 / "literature_genetics_joint_v1"
PRIOR = MULTI / "kernel_TBN_evidence_weighted_optimization_v1/execution_20261127_v1"
KERNEL = MULTI / "kernel_development_INM_v1/candidate_ranking_20261125_v1"
PAPER = MULTI / "flowering_reproduction/full_prediction_20261123/publication/publisher_article_text.txt"
OLD_PROVENANCE = FUSION / "audit/source_provenance_validation.json"
NETWORK_METHOD_SOURCE = "10.1038/s41588-022-01262-1, Methods: Construction of an integrative omics database"
CUBIC_DOI = "10.1186/s13059-020-1930-x"
GENO_KEYS = ("N", "T", "R", "G", "D")
KS = (50, 100, 500, 1000)
TRAITS = {"kernel": "kernel_development", "TBN": "tassel_branch_number"}
META_DOI = {"10.1038/s41588-022-01262-1"}
GO_RANKS = GO / "evaluation/positive_per_round.csv"
INM_RANKS = FUSION / "evaluation/positive_per_round.csv"
METRICS = ["MRR", "median_positive_midrank", "score_coverage", "positive_score_coverage", *[f"Recall@{k}" for k in KS]]

sys.path[:0] = [str(FEATURES), str(LIT)]
from rank_regions import inputs, safe_mean
from seed_union import general_scores, genetic, lit_groups, loci_by_gene, measure_by_group, net_enrichment, score_ranks


def read(path, **kwargs):
    return pd.read_csv(path, dtype=str, encoding="utf-8-sig", keep_default_na=False, **kwargs)


def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def json_read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def truth(value):
    return str(value).casefold() in {"1", "true", "yes"}


def values(text):
    return sorted(set(str(text).split("|")) - {"", "NA", "nan"})


def doi(text):
    return {v.rstrip(".,;") for v in re.findall(r"10\.\d{4,9}/[-\w./]+", str(text).casefold())} - META_DOI


def col_ids(rows):
    return set(rows.gene_id_v5) - {"", "NA"}


def load_functions(path, names, context):
    source = ast.parse(path.read_text(encoding="utf-8-sig"))
    defs = [n for n in source.body if isinstance(n, ast.FunctionDef) and n.name in names]
    assert {n.name for n in defs} == set(names)
    exec(compile(ast.Module(body=defs, type_ignores=[]), str(path), "exec"), context)
    return [context[k] for k in names]


def save(name, data):
    path = OUT / name
    staged = path.with_suffix(".csv.new")
    data.to_csv(staged, index=False, na_rep="NA", encoding="utf-8-sig")
    staged.replace(path)
    print("SAVED", name, len(data), sha(path), flush=True)


def measure_bounds(scores, test):
    good = np.isfinite(scores)
    lo = np.full(len(test), np.nan)
    hi = lo.copy()
    sorted_scores = np.sort(scores[good])
    present = good[test]
    observed = scores[test[present]]
    lo[present] = len(sorted_scores) - np.searchsorted(sorted_scores, observed, side="right") + 1
    hi[present] = len(sorted_scores) - np.searchsorted(sorted_scores, observed, side="left")
    return lo, hi, int(good.sum())


class FrozenData:
    def __init__(self):
        self.labels = read(BENCH / "benchmark_labels.csv").set_index("label_id", drop=False)
        split = read(BENCH / "benchmark_splits.csv")
        self.manifests = split[split.row_type.eq("candidate_manifest")]
        self.assignments = dict(tuple(split[split.row_type.eq("label_assignment")].groupby(["benchmark_id", "split_id"])))
        self.index, self.order, self.lookup, self.mats, self.obs, degree = inputs()
        self.feature_size = len(self.order)
        self.full = np.arange(self.feature_size)
        self.identity_path = FUSION / "audit/strict_common_identity.csv"
        self.identity = read(self.identity_path).sort_values("gene_id_v5")
        self.common = np.array([self.lookup[g] for g in self.identity.gene_id_v5])
        self.v5_to_v4 = self.identity.set_index("gene_id_v5").gene_id_original.to_dict()
        self.v4_to_v5 = self.identity.set_index("gene_id_original").gene_id_v5.to_dict()
        self.folds = {(r["trait"],r["repeat"]):r for r in json_read(GO / "config/fixed_splits_with_mapping.json")}
        self.own = np.full(self.feature_size, "", dtype=object)
        assert self.feature_size == 44303 and len(self.common) == 25289
        assert len(self.folds) == 200 and self.labels.index.is_unique
        np.testing.assert_array_equal(self.common, self.full[self.obs["N"]])
        cuts = np.quantile(degree[self.obs["N"]], np.linspace(.1, .9, 9))
        band = np.searchsorted(cuts, degree, side="right") + 1
        band[~self.obs["N"]] = 0
        self.strata = sum(self.obs[k].astype(int) * (1 << i) for i, k in enumerate(GENO_KEYS)) * 11 + band
        self.eligible_lit = self.labels[self.labels.source_group_seed_allowed.map(truth)]
        self.quarantine = set(self.labels.loc[self.labels.source_group_quarantine.map(truth), "gene_id_v5"]) - {"", "NA"}
        self.null_quarantine = {self.lookup[g] for g in self.quarantine if g in self.lookup}
        self.prepare_network()
        details = self.labels[(self.labels.gene_id_v5.ne("")) & self.labels.evidence_layer.isin(["functional", "historical_label"])]
        self.known_by_gene = dict(tuple(details.groupby("gene_id_v5")))
        intake = read(LIT / "literature_seed_admission.csv")
        novel = intake[intake.genuinely_new_functional_seed.map(truth) & intake.trait_id.isin(TRAITS.values())].copy()
        novel["layer"] = "v02_new"
        old = read(PRIOR / "results/seed_admission.csv")
        old = old[old.admitted.map(truth)].copy()
        old["trait_id"] = old.trait.map(TRAITS)
        old["doi"] = old.source
        old["pmid"] = ""
        old["layer"] = "prior_curated_addition"
        old["record_id"] = old.symbol
        self.extra_records = pd.concat([novel, old], ignore_index=True).fillna("")
        self.q, self.mapping, self.gen_pools = self.genetic_sources()
        self.own_regions = loci_by_gene(self.mapping, self.lookup)
        self.region_by_v5 = defaultdict(set)
        self.region_by_v4 = defaultdict(set)
        for r in self.mapping.itertuples():
            for g in values(r.candidate_v5_ids_for_audit) + values(r.gene_id_v5):
                self.region_by_v5[g].add(r.evaluation_group_id)
            for g in values(r.gene_v4_candidate_ids):
                self.region_by_v4[g].add(r.evaluation_group_id)

    def prepare_network(self):
        self.graph = sparse.load_npz(KERNEL / "cache/full_binary_undirected_no_selfloops.npz").tocsr()
        self.native = {g:i for i,g in enumerate((KERNEL / "cache/node_order.txt").read_text().split())}
        self.native_common = np.array([self.native[g] for g in self.identity.gene_id_original])
        self.degree = np.asarray(self.graph.sum(axis=1)).ravel()
        self.inv = np.divide(1, np.sqrt(self.degree), out=np.zeros(len(self.degree)), where=self.degree > 0)
        assert self.graph.shape == (30966,30966) and (self.graph != self.graph.T).nnz == 0
        assert not self.graph.diagonal().any()
        np.testing.assert_array_equal(self.degree[self.native_common],
                                      self.index.inm_degree_native_agpv4.astype(int).to_numpy()[self.common])
        np.testing.assert_array_equal(self.graph[self.native_common][:, self.native_common].getnnz(axis=1),
                                      self.index.inm_degree_induced_v5.astype(int).to_numpy()[self.common])
        self.distance = {}

    def genetic_sources(self):
        q = read(V2 / "cubic_qtl_registry.csv")
        mapping = read(V2 / "cubic_qtl_gene_mapping.csv")
        tbn = q[q.trait_id.eq("tassel_branch_number")]
        assert set(tbn.publication_doi) == {CUBIC_DOI}
        assert tbn.trait_definition.str.contains("一级").all()
        assert int(tbn.threshold_consistency.eq("PASS").sum()) == 54
        pools = genetic(tbn, mapping[mapping.trait_id.eq("tassel_branch_number")], self.lookup, self.quarantine)
        return q, mapping, pools.get("tassel_branch_number", {})

    def ids(self, gene_ids):
        return np.array([self.lookup[g] for g in gene_ids], dtype=int)

    def split(self, manifest):
        a = self.assignments[(manifest.benchmark_id,manifest.split_id)]
        train = a[a.assignment.eq("train")]
        test = a[a.assignment.str.startswith("test")]
        assert train.gene_id_v5.is_unique
        assert not test[test.assignment.eq("test")].gene_id_v5.duplicated().any()
        assert set(train.gene_id_v5).isdisjoint(col_ids(test))
        base = self.full if manifest.benchmark_id.startswith("K3") else self.common
        cand = np.setdiff1d(base, self.ids(train.gene_id_v5))
        assert len(cand) == float(manifest.candidate_count)
        ids = [self.order[i] for i in cand]
        actual = hashlib.sha256("\n".join(sorted(ids)).encode()).hexdigest()
        assert actual == manifest.candidate_ids_sha256_sorted_lf
        assert len(test) == float(manifest.original_test_count)
        assert int(test.assignment.eq("test").sum()) == float(manifest.scorable_test_count)
        assert col_ids(test[test.assignment.eq("test")]) <= set(ids)
        if manifest.benchmark_id.startswith("S:"):
            assert set(a[a.assignment.str.startswith("train")].source_component_id).isdisjoint(test.source_component_id)
        return train, test, cand

    def conflict(self, test):
        relevant = [self.labels.loc[test.label_id]]
        relevant.extend(self.known_by_gene[g] for g in col_ids(test) if g in self.known_by_gene)
        combined = pd.concat(relevant)
        components = set(combined.source_component_id) - {"", "NA"}
        refs = self.labels[self.labels.source_component_id.isin(components) & self.labels.evidence_layer.eq("functional")]
        combined = pd.concat([combined, refs])
        genes = col_ids(combined)
        pubs = set().union(*(doi(p) for p in combined.doi))
        pmids = set(x for v in combined.pmid for x in re.findall(r"\b\d{5,10}\b", v))
        originals = set(test.original_gene_id) - {"", "NA"}
        return genes, pubs, pmids, components, originals

    def extra(self, trait, held, cand, coverage, author):
        genes, pubs, pmids, comp, raw = held
        candidates = set(self.order[i] for i in cand)
        layers = defaultdict(set)
        rows = self.extra_records[self.extra_records.trait_id.eq(trait)]
        rejected = 0
        for g, records in rows.groupby("gene_id_v5",sort=True):
            if not g or g in author or g in self.quarantine or g not in candidates:
                continue
            citations = set().union(*(doi(p) for p in records.doi))
            match_pm = set(x for v in records.pmid for x in re.findall(r"\b\d{5,10}\b", v))
            linked = self.known_by_gene.get(g, self.labels.iloc[:0])
            components = set(linked.source_component_id) - {"", "NA"}
            if not citations or g in genes or self.v5_to_v4.get(g) in raw or pubs & citations or pmids & match_pm or comp & components:
                rejected += 1
                continue
            # Freeze the portion covered by the relevant figure's candidate universe.
            if g in coverage:
                layers[g].update(records.layer)
        return set(layers), layers, rejected

    def network(self, kind, seeds, cand):
        nodes = np.array([self.native[g] for g in seeds],dtype=int)
        rev = np.searchsorted(self.common, cand)
        np.testing.assert_array_equal(self.common[rev], cand)
        at = self.native_common[rev]
        assert len(nodes) > 0
        if kind == "N":
            return self.inv[at] * np.asarray(self.graph[:, nodes] @ self.inv[nodes]).ravel()[at] / len(nodes)
        needed = [i for i in nodes if i not in self.distance]
        if needed:
            d = dijkstra(self.graph, directed=False, unweighted=True, indices=needed, limit=2)
            self.distance.update({i:np.where(np.isfinite(row), row, 3).astype(np.uint8) for i,row in zip(needed,d)})
        d = np.stack([self.distance[i][at] for i in nodes])
        return (d == 1).sum(axis=0) + .01*(d == 2).sum(axis=0)

    def functional(self, seeds, include_go=True, include_network=True):
        pools = {"training_pool":self.ids(sorted(seeds))}
        valid = ("T","R","G","D") if include_go else ("T","R")
        v = {k:measure_by_group(self.mats[k],self.obs[k],pools,self.own,False) for k in valid}
        v["EXPR"] = safe_mean(np.stack([v["T"],v["R"]]),axis=0)
        if include_go:
            v["GO_DOMAIN"] = safe_mean(np.stack([v["G"],v["D"]]),axis=0)
        if include_network:
            v["N2"] = net_enrichment(self.mats,self.obs,pools,self.own,self.strata,self.null_quarantine,False)[0]
        return v

    def genetic_arm(self, trait, training, held, cand, allowed):
        if trait != "tassel_branch_number":
            return {}, 0, "no strictly harmonized endpoint for an authorized genetic arm"
        genes,pubs,_,components,raw = held
        if CUBIC_DOI in pubs:
            return {}, 0, "test label source overlaps CUBIC"
        banned = set().union(*(self.region_by_v5[g] for g in genes), *(self.region_by_v4[g] for g in raw))
        banned_pool = self.ids([g for g in genes if g in self.lookup])
        pools = {group:ii for group,ii in self.gen_pools.items() if group not in banned}
        assert all(not set(ii).intersection(banned_pool) for ii in pools.values())
        if not pools:
            return {}, 0, "no genetic region remained after test/overlap quarantine"
        q = general_scores(self.mats,self.obs,pools,self.own_regions,self.strata,self.null_quarantine,True)
        mask = np.zeros(self.feature_size,dtype=bool)
        mask[cand] = True
        gen = score_ranks(q,mask)
        out = {"L3_genetic_region_multimodal":gen[cand]}
        reliable = allowed[allowed.gene_id_v5.isin(training) & ~allowed.gene_id_v5.isin(genes) &
                           ~allowed.source_component_id.isin(components)].copy()
        reliable = reliable.loc[~reliable.doi.map(lambda x:bool(doi(x)&pubs)).astype(bool)]
        refs = lit_groups(reliable,self.lookup)
        if refs:
            l = general_scores(self.mats,self.obs,refs,self.own,self.strata,self.null_quarantine,False)
            lscore = score_ranks(l,mask)
            out["L4_function_plus_genetic_multimodal"] = ((lscore+gen)/2)[cand]
        return out, len(pools), "CUBIC threshold-PASS primary branching; entire matching test regions removed"


class A2Scoring:
    def __init__(self, data):
        go_base = pickle.loads((GO/"cache/base.pkl").read_bytes())
        self.go_genes = go_base["genes"]
        self.gidx = {g:i for i,g in enumerate(self.go_genes)}
        self.meta = pickle.loads((GO/"cache/BP_metadata.pkl").read_bytes())
        self.terminal = sparse.load_npz(GO/"cache/BP_terminal.npz").tocsr()
        prop = sparse.load_npz(GO/"cache/BP_propagated.npz")
        elig = np.flatnonzero(self.meta["eligible"])
        matrix = prop[:,elig].tocsr()
        _,self.enrich,self.a2 = load_functions(GO/"code/02_evaluate.py",["bh","enrichment","scores_for_candidates"],
            dict(np=np,hypergeom=hypergeom,genes=self.go_genes,gidx=self.gidx,meta=self.meta,elig=elig,
                 Pe=matrix,freq=self.meta["freq"][elig],degree=np.asarray(matrix.sum(axis=1)).ravel(),IC=self.meta["IC"][elig],
                 rr=load_functions(GO/"code/common.py",["avg_rank","rr"],dict(np=np,rankdata=rankdata))[1],
                 avg_rank=lambda a:rankdata(-np.asarray(a),method="average")))
        self.cols = {g:i for i,g in enumerate(go_base["refids"])}
        self.old = np.load(GO/"cache/BP_gene_to_reference_BMA.npy",mmap_mode="r")
        self.additional = {}
        self.expr_idx_to_go = np.array([self.gidx[g] for g in data.order])
        helper = (PRIOR/"code/reused_BMA_dynamic.py.txt").read_text(encoding="utf-8-sig")
        ns = dict(np=np,sparse=sparse)
        exec(compile(helper,"audited historical Resnik/BMA function","exec"),ns)
        self.dynamic = ns["dynamic"]
        self.a0 = {}
        self.a1 = {}
        for code in TRAITS:
            path = GO / f"rag_a2_{code.lower()}_all44303.csv"
            p = read(path,usecols=["gene_id_v5","A0_score","A1_score"]).set_index("gene_id_v5")
            assert p.index.is_unique and set(p.index)==set(self.go_genes)
            self.a0[code] = p.loc[self.go_genes,"A0_score"].astype(float).to_numpy()
            self.a1[code] = p.loc[self.go_genes,"A1_score"].astype(float).to_numpy()

    def extend(self, genes):
        new = sorted(set(genes) - self.cols.keys() - self.additional.keys())
        hit = [g for g in new if self.meta["present"][self.gidx[g]]]
        if hit:
            mat = self.dynamic(self.meta,self.terminal,[self.gidx[g] for g in hit])
            for j,g in enumerate(hit):
                i = self.gidx[g]
                assert np.isclose(mat[i,j],np.mean(self.meta["IC"][self.meta["terminal"][i]]),rtol=3e-6,atol=1e-6)
                self.additional[g] = mat[:,j]

    def scores(self, code, train, cand):
        self.extend(train)
        usable = [g for g in train if self.meta["present"][self.gidx[g]]]
        if not usable:
            s = np.zeros(len(self.go_genes))
        elif all(g in self.cols for g in usable):
            s = np.asarray(self.old[:,[self.cols[g] for g in usable]].mean(axis=1),float)
        else:
            columns = [self.old[:,self.cols[g]] if g in self.cols else self.additional[g] for g in usable]
            s = np.asarray(np.asfortranarray(np.column_stack(columns)).mean(axis=1),float)
        e = self.enrich(train)[0]
        ordered = self.expr_idx_to_go[cand]
        return self.a2(self.a0[code][ordered],self.a1[code][ordered],e[ordered],s[ordered])["A2"]


def rrf(a,b):
    return .5/(60+rankdata(-a,method="average"))+.5/(60+rankdata(-b,method="average"))


class Evaluation:
    def __init__(self, data):
        self.d = data
        self.folds = []
        self.genes = []
        self.unavailable = []
        self.harm = np.r_[0., np.cumsum(1/np.arange(1, len(data.order)+1, dtype=float))]

    def base(self,m,protocol,cand,test,method,**notes):
        return dict(benchmark_id=m.benchmark_id,trait_id=m.trait_id,split_id=m.split_id,protocol=protocol,
                    method=method,candidate_count=len(cand),
                    frozen_candidate_count=int(float(m.candidate_count)), mapped_positive=int(test.assignment.eq("test").sum()),
                    original_positive=len(test),frozen_training_seed_count=int(float(m.train_genes)),**notes)

    def record(self,m,protocol,cand,test,method,scores=None,cached=None,random=False,**notes):
        base = self.base(m,protocol,cand,test,method,**notes)
        expected = test.assignment.eq("test").to_numpy()
        g = list(test.gene_id_v5)
        mapped = [v for v,is_mapped in zip(g,expected) if is_mapped]
        local = np.searchsorted(cand,self.d.ids(mapped))
        assert np.array_equal(cand[local],self.d.ids(mapped))
        count = len(cand)
        z = np.full(len(test),np.nan)
        lo,hi,raw = z.copy(),z.copy(),z.copy()
        if random:
            lo[expected], hi[expected] = 1,count
            n_actual = count
        elif cached is not None:
            p = cached.set_index("gene_id_v5",drop=False)
            assert p.index.is_unique and set(p.index)==set(mapped)
            p = p.loc[mapped]
            lo[expected] = p.rank_min.astype(float)
            hi[expected] = p.rank_max.astype(float)
            raw[expected] = p.score.astype(float)
            assert np.isfinite(raw[expected]).all() and (hi[expected] <= count).all()
            n_actual = count
        else:
            assert len(scores)==count and not np.isinf(scores).any()
            lo[expected],hi[expected],n_actual = measure_bounds(scores,local)
            raw[expected] = scores[local]
        scored = np.isfinite(lo)
        assert not (scored & ~expected).any()
        rank = (lo+hi)/2
        rr = np.zeros(len(test))
        left,right = lo[scored].astype(int),hi[scored].astype(int)
        rr[scored] = (self.harm[right]-self.harm[left-1])/(right-left+1)
        # The frozen denominator includes covered test genes even when a method abstains.
        recall = {k:np.nan_to_num(np.clip((k-lo+1)/(hi-lo+1),0.,1.)) for k in KS}
        for i,r in enumerate(test.itertuples()):
            item = dict(base,label_id=r.label_id,gene_id_v5=r.gene_id_v5,original_gene_id=r.original_gene_id,
                        source_component_id=r.source_component_id,pos_candidate_covered=bool(expected[i]),
                        pos_effectively_scored=bool(scored[i]),score=raw[i],rank_lo=lo[i],rank_hi=hi[i],
                        tied_midrank=rank[i],expected_reciprocal_rank=rr[i] if expected[i] else np.nan,
                        exact_single_positive_fold=(expected.sum()==1))
            identity = self.d.labels.loc[r.label_id]
            item.update(gene_symbol=identity.gene_symbol,source_doi=identity.doi, source_pmid=identity.pmid)
            for k,p in recall.items():
                item[f"hit_probability_at_{k}"] = p[i] if expected[i] else np.nan
                item[f"top{k}_status"] = ("out_of_candidate" if not expected[i] else "abstained" if not scored[i] else
                                          "yes" if hi[i]<=k else "boundary_tie" if lo[i]<=k else "no")
            self.genes.append(item)
        totals = {f"Recall@{k}":float(p.sum()/expected.sum()) for k,p in recall.items()}
        if cached is not None:
            for k,p in recall.items():
                np.testing.assert_allclose(p[expected],cached.set_index("gene_id_v5").loc[mapped,f"expected_hit@{k}"].astype(float),
                                           rtol=0,atol=2e-12)
        self.folds.append(dict(base,status="COMPLETED",scored_candidates=n_actual,scored_positive=int(scored.sum()),
                         score_coverage=n_actual/count,positive_score_coverage=scored.sum()/expected.sum(),
                         MRR=float(rr.sum()/expected.sum()),
                         median_positive_midrank=float(np.nanmedian(rank)) if scored.any() else np.nan,
                         **totals,**{f"raw_denominator_Recall@{k}":float(p.sum()/len(test)) for k,p in recall.items()}))

    def skip(self,m,protocol,method,reason):
        self.unavailable.append(dict(row_type="not_executed",benchmark_id=m.benchmark_id,trait_id=m.trait_id,
                                     split_id=m.split_id,protocol=protocol,method=method,status=reason))

    def finalize(self,name,references):
        f = pd.DataFrame(self.folds)
        g = pd.DataFrame(self.genes)
        keys = ["benchmark_id","trait_id","protocol","method"]
        assert not g.duplicated(keys+["split_id","label_id"]).any()
        assert not f.duplicated(keys+["split_id"]).any()
        groups = g.groupby(keys,sort=True)
        totals = []
        for key,x in f.groupby(keys,sort=True):
            y = groups.get_group(key)
            ts = y[y.pos_candidate_covered]
            rec = dict(zip(keys,key),row_type="summary",status="COMPLETED",fold_count=x.split_id.nunique(),
                       distinct_positive_tested=ts.gene_id_v5.nunique(),candidate_count_min=x.candidate_count.min(),
                       candidate_count_max=x.candidate_count.max(),overall_median_scored_positive_midrank=ts.tied_midrank.median(),
                       summary_scope=x.scope.iloc[0])
            rec.update({k:x[k].mean() for k in METRICS})
            for k in KS:
                rec[f"distinct_positive_definite_at_{k}"] = ts.loc[ts[f"top{k}_status"].eq("yes"),"gene_id_v5"].nunique() if key[-1]!="Random" else np.nan
                rec[f"distinct_positive_possible_at_{k}"] = ts.loc[ts[f"hit_probability_at_{k}"].gt(0),"gene_id_v5"].nunique() if key[-1]!="Random" else np.nan
                rec[f"raw_denominator_Recall@{k}"] = x[f"raw_denominator_Recall@{k}"].mean()
            totals.append(rec)
        save(name,pd.concat([pd.DataFrame(totals),f.assign(row_type="fold"),pd.DataFrame(self.unavailable)],ignore_index=True))
        pairs = []
        for ctx,x in f.groupby(["benchmark_id","trait_id","protocol","split_id"],sort=False):
            scope = dict(zip(["benchmark_id","trait_id","protocol","split_id"],ctx))
            lookup = x.set_index("method")
            for reference in references:
                if reference not in lookup.index:
                    continue
                a = lookup.loc[reference]
                for method,b in lookup.iterrows():
                    if method == reference:
                        continue
                    assert a.candidate_count==b.candidate_count and a.mapped_positive==b.mapped_positive
                    ds = {f"delta_{k}":b[k]-a[k] for k in METRICS}
                    pairs.append(dict(scope,method=method,reference=reference,row_type="fold",**ds))
        p = pd.DataFrame(pairs)
        items = []
        for key,x in p.groupby(["benchmark_id","trait_id","protocol","method","reference"],sort=True):
            rec = dict(zip(["benchmark_id","trait_id","protocol","method","reference"],key),row_type="summary",
                       compared_folds=x.split_id.nunique())
            for k in METRICS:
                v = x[f"delta_{k}"].dropna()
                rec[f"delta_{k}"] = v.mean()
                rec[f"median_delta_{k}"] = v.median()
                if k.startswith("Recall"):
                    rec[f"win_{k}"] = int(v.gt(1e-12).sum())
                    rec[f"tie_{k}"] = int(v.abs().le(1e-12).sum())
                    rec[f"loss_{k}"] = int(v.lt(-1e-12).sum())
            items.append(rec)
        return g,pd.concat([pd.DataFrame(items),p],ignore_index=True)


def source_summary(data,held,test):
    genes,pubs,_,_,_ = held
    proven = set()
    for r in data.labels.loc[test.label_id].itertuples():
        g = r.gene_id_v5
        other = data.known_by_gene.get(g,data.labels.iloc[:0])
        if doi(r.doi) or any(doi(x) for x in other.doi) or re.search(r"\d{5,10}",r.pmid):
            proven.add(r.label_id)
    return len(proven), len(pubs)


def input_manifest(data, stage):
    base = [BENCH/"benchmark_labels.csv",BENCH/"benchmark_splits.csv",BENCH/"model_comparability.csv",
            PAPER,OLD_PROVENANCE,data.identity_path,FEATURES/"build_features.py",FEATURES/"rank_regions.py",
            LIT/"seed_union.py",LIT/"literature_seed_admission.csv",
            FEATURES/"trait_specificity_optimization_v1/run_specificity.py",
            V2/"cubic_qtl_registry.csv",V2/"cubic_qtl_gene_mapping.csv",
            KERNEL/"cache/node_order.txt",KERNEL/"cache/full_binary_undirected_no_selfloops.npz",
            *[p for p in (FEATURES/"gene_multiomics_features").iterdir() if p.is_file()]]
    if stage == "A":
        base.extend([GO_RANKS,INM_RANKS,GO/"recall_per_round.csv",FUSION/"fusion_per_round.csv",
                     GO/"audit/output_hashes.json",FUSION/"audit/output_hashes.json",
                     GO/"config/fixed_splits_with_mapping.json",
                     GO/"code/02_evaluate.py",GO/"code/common.py",PRIOR/"code/reused_BMA_dynamic.py.txt",
                     PRIOR/"results/seed_admission.csv",
                     *[GO/"cache"/n for n in ("base.pkl","BP_metadata.pkl","BP_terminal.npz",
                                             "BP_propagated.npz","BP_gene_to_reference_BMA.npy")],
                     *[GO/f"rag_a2_{k.lower()}_all44303.csv" for k in TRAITS]])
    return {p:sha(p) for p in base}


def checked_archive(root,p):
    registered = {k.replace("\\","/"):v for k,v in json_read(root/"audit/output_hashes.json").items()}
    assert sha(p) == registered[p.relative_to(root).as_posix()]
    df = read(p)
    assert not df.duplicated(["trait","repeat","method","gene_id_v5", "gene_id_original" if root==FUSION else "original_gene_id"]).any()
    return dict(tuple(df.groupby(["trait","repeat","method"],sort=False)))


def lit_metadata(extras,layers,rejected,complete,test):
    return dict(additional_functional_seeds=len(extras),additional_seed_v5_ids="|".join(sorted(extras)),
                newly_admitted_v02_count=sum("v02_new" in s for s in layers.values()),
                previously_curated_count=sum("prior_curated_addition" in s for s in layers.values()),
                conflicts_excluded=rejected,test_labels_with_primary_citation=complete,
                test_labels_missing_primary_citation=len(test)-complete)


def run_a(d):
    arc = {"full":checked_archive(GO,GO_RANKS),"inm_common":checked_archive(FUSION,INM_RANKS)}
    metric_meta = {
        "full":read(GO/"recall_per_round.csv").set_index(["trait","repeat","method"]),
        "inm_common":read(FUSION/"fusion_per_round.csv").set_index(["trait","repeat","method"])}
    a = A2Scoring(d)
    out = Evaluation(d)
    all_folds = d.manifests[d.manifests.benchmark_id.str.match(r"K[23]:(kernel|TBN):")].sort_values(["split_id","benchmark_id"])
    assert len(all_folds)==400
    authors = {code:col_ids(d.labels[d.labels.label_id.str.startswith(f"author:{code}:")]) for code in TRAITS}
    a.extend([g for g in d.extra_records.gene_id_v5.unique() if g in a.gidx])
    for m in all_folds.itertuples(index=False):
        train,test,cand = d.split(m)
        code = m.benchmark_id.split(":")[1]
        n = int(m.split_id.split("_")[-1])
        space = "full" if m.benchmark_id.startswith("K3") else "inm_common"
        primary = "historical_frozen_" + space
        augmented = "historical_matched_extra_seed_exclusion_" + space
        inherited = d.folds[code,n]
        seed = col_ids(train)
        held = d.conflict(test)
        known_sources, citation_count = source_summary(d,held,test)
        info = dict(scope="current_knowledge_conditional",test_labels_with_primary_citation=known_sources,
                    test_labels_missing_primary_citation=len(test)-known_sources,
                    known_test_source_doi_count=citation_count)
        assert set(inherited["train_v5"])==seed
        assert set(inherited["test_original_ids"])==set(test.original_gene_id)
        assert set(inherited["test_v5"])==col_ids(test[test.assignment.eq("test")])
        old_methods = ["A2","INM","A2+INM"] if space=="inm_common" else ["A2"]
        out.record(m,primary,cand,test,"Random",random=True,**info)
        for method in old_methods:
            p = arc[space][code,str(n),method]
            orig = set(p.gene_id_original if space=="inm_common" else p.original_gene_id)
            assert orig == set(test.original_gene_id)
            out.record(m,primary,cand,test,method,cached=p[p.gene_id_v5.isin(d.lookup)],score_origin="frozen historical per-positive intervals",**info)
            mt = metric_meta[space].loc[code,str(n),method]
            assert float(mt.candidate_count)==len(cand)
            np.testing.assert_allclose([out.folds[-1][f"Recall@{k}"] for k in KS],[float(mt[f"Recall@{k}"]) for k in KS],rtol=0,atol=2e-12)
        seed_scores = d.functional(seed,include_network=space=="inm_common")
        for key in ("EXPR","GO_DOMAIN","N2"):
            if key in seed_scores:
                out.record(m,primary,cand,test,"legacy_seeds_"+key,seed_scores[key][cand],**info)
        if space=="full" and n==1:
            for method in ("INM","A2+INM","N2","B0–B5"):
                out.skip(m,primary,method,"no aligned full-genome score for this network/region method")
        if space=="inm_common":
            genetic_scores,ng,reason = d.genetic_arm(m.trait_id,seed,held,cand,d.eligible_lit)
            for method,s in genetic_scores.items():
                if np.isfinite(s).any():
                    out.record(m,primary,cand,test,method,s,genetic_region_bags=ng,genetic_provenance=reason,**info)
            if n==1 and not genetic_scores:
                out.skip(m,primary,"L3/L4",reason)
        coverage = set(d.v5_to_v4) if space=="inm_common" else set(d.lookup)
        extras,layers,rejected = d.extra(m.trait_id,held,cand,coverage,authors[code])
        if not extras:
            out.skip(m,augmented,"literature_seed_addition","no eligible additional seed after ID, source and coverage checks")
            continue
        candidate = np.setdiff1d(cand,d.ids(sorted(extras)))
        assert len(candidate)==len(cand)-len(extras)
        info_aug = lit_metadata(extras,layers,rejected,known_sources,test)
        info_aug.update(scope="current_knowledge_conditional_matched_candidate_subset",
                        known_test_source_doi_count=citation_count)
        out.record(m,augmented,candidate,test,"Random",random=True,**info_aug)
        old_train = inherited["train_v5"]
        add_train = old_train + sorted(extras)
        # The A2 RRF input rankings are rebuilt on the shared effective pool;
        # check the same frozen function on the original full universe.
        full = np.setdiff1d(d.full,d.ids(old_train))
        a0_original = a.scores(code,old_train,full)
        original = a0_original[np.searchsorted(full,cand)]
        p = arc[space][code,str(n),"A2"]
        vp = p[p.gene_id_v5.isin(d.lookup)]
        test_pos = np.searchsorted(cand,d.ids(vp.gene_id_v5))
        np.testing.assert_allclose(original[test_pos],vp.score.astype(float),rtol=2e-11,atol=2e-13)
        paired_full = np.setdiff1d(full,d.ids(sorted(extras)))
        idx = np.searchsorted(paired_full,candidate)
        assert np.array_equal(paired_full[idx],candidate)
        old_a2 = a.scores(code,old_train,paired_full)[idx]
        new_a2 = a.scores(code,add_train,paired_full)[idx]
        out.record(m,augmented,candidate,test,"A2",old_a2,**info_aug)
        out.record(m,augmented,candidate,test,"A2_plus_literature_seeds",new_a2,**info_aug)
        add_scores = d.functional(seed | extras,include_network=space=="inm_common")
        for key in ("EXPR","GO_DOMAIN","N2"):
            if key in seed_scores:
                out.record(m,augmented,candidate,test,"legacy_seeds_"+key,seed_scores[key][candidate],**info_aug)
                out.record(m,augmented,candidate,test,"literature_added_"+key,add_scores[key][candidate],**info_aug)
        if space=="inm_common":
            old_native = inherited["train_original_ids"]
            new_native = old_native + sorted(d.v5_to_v4[g] for g in extras)
            kind = "N" if code=="kernel" else "SD"
            z0 = d.network(kind,old_native,candidate)
            z1 = d.network(kind,new_native,candidate)
            original_net = arc[space][code,str(n),"INM"]
            original_net = original_net[original_net.gene_id_v5.isin(d.lookup)]
            net_test = np.searchsorted(candidate,d.ids(original_net.gene_id_v5))
            np.testing.assert_allclose(z0[net_test],original_net.score.astype(float),rtol=1e-10,atol=1e-13)
            out.record(m,augmented,candidate,test,"INM",z0,**info_aug)
            out.record(m,augmented,candidate,test,"INM_plus_literature_seeds",z1,**info_aug)
            oldfuse = rrf(old_a2,z0)
            out.record(m,augmented,candidate,test,"A2+INM",oldfuse,**info_aug)
            out.record(m,augmented,candidate,test,"A2+INM_plus_literature_seeds",rrf(new_a2,z1),**info_aug)
            lit_records = d.extra_records[d.extra_records.gene_id_v5.isin(extras) &
                                          d.extra_records.trait_id.eq(m.trait_id)]
            pools = lit_groups(lit_records,d.lookup)
            extra_lit = general_scores(d.mats,d.obs,pools,d.own,d.strata,d.null_quarantine,False)
            mask = np.zeros(d.feature_size,dtype=bool)
            mask[candidate] = True
            lit_scores = score_ranks(extra_lit,mask)[candidate]
            frozen_baseline = (len(candidate)-rankdata(-oldfuse,method="average"))/(len(candidate)-1)
            out.record(m,augmented,candidate,test,"L1_old_fusion_plus_new_literature_multimodal",(frozen_baseline+lit_scores)/2,**info_aug)
            gs,ng,reason = d.genetic_arm(m.trait_id,seed|extras,held,candidate,d.eligible_lit)
            for method,s in gs.items():
                if np.isfinite(s).any():
                    out.record(m,augmented,candidate,test,method,s,genetic_region_bags=ng,genetic_provenance=reason,**info_aug)
        if n%20==0:
            print("A",code,n,space,"eligible extra",len(extras),flush=True)
    return out.finalize("historical_benchmark_comparison.csv",("A2","A2+INM","INM","legacy_seeds_EXPR","legacy_seeds_GO_DOMAIN","legacy_seeds_N2"))


def run_b(d):
    out = Evaluation(d)
    groups = d.manifests[d.manifests.benchmark_id.str.startswith("S:")]
    assert len(groups)==32
    methods = PAPER.read_text(encoding="utf-8-sig")
    checks = ["ChIA–PET data from Peng","RNA-seq data from 31 tissues or stages","Ribo-seq data from 21 tissues or stages",
              "PPIs from yeast two-hybrid screening","62 of these 63 genes","34 genes related to FT from the literature"]
    assert all(x in methods for x in checks) and json_read(OLD_PROVENANCE)["status"]=="PASS"
    print("INM evidence: four assays; historical labels downstream; no per-edge label-source crosswalk",str(PAPER),flush=True)
    for m in groups.itertuples(index=False):
        train,test,cand = d.split(m)
        seed = col_ids(train)
        held = d.conflict(test)
        assert not (seed & col_ids(test))
        kind = "SD" if m.trait_id=="tassel_branch_number" else "N"
        protocol = "paper_gene_grouped"
        info = dict(scope="source_grouped_molecular_current_data",fully_knowledge_isolated=False,
                    network_provenance=NETWORK_METHOD_SOURCE,
                    network_provenance_limit="author methods place known phenotype labels downstream; per-edge per-publication independence not verified")
        out.record(m,protocol,cand,test,"Random",random=True, scope="source_grouped_uninformed",fully_knowledge_isolated=True)
        reference = "INM-"+kind
        out.record(m,protocol,cand,test,reference,d.network(kind,[d.v5_to_v4[g] for g in sorted(seed)],cand),**info)
        molecular = d.functional(seed,include_go=False)
        for k,name in [("N2","N2"),("T","Transcriptome"),("R","Translatome"),("EXPR","Transcriptome+Translatome")]:
            out.record(m,protocol,cand,test,name,molecular[k][cand],**info)
        g,ng,reason = d.genetic_arm(m.trait_id,seed,held,cand,d.eligible_lit)
        for name,s in g.items():
            if np.isfinite(s).any():
                out.record(m,protocol,cand,test,name,s,
                           scope="source_grouped_current_knowledge_with_GO_only",fully_knowledge_isolated=False,
                           genetic_provenance=reason,genetic_region_bags=ng)
        if not g:
            out.skip(m,protocol,"L3/L4_genetic_assisted",reason)
        out.skip(m,protocol,"A2/GeneCard/GO_strict", "current annotations/cards cannot be isolated from test functional knowledge")
        print("B",m.trait_id,m.split_id,len(seed),int(float(m.scorable_test_count)),ng,flush=True)
    return out.finalize("grouped_benchmark_comparison.csv",("Random","INM-N","INM-SD"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("stage",choices=["A","B"])
    opt = parser.parse_args()
    sys.stdout.reconfigure(encoding="utf-8")
    d = FrozenData()
    baseline = input_manifest(d,opt.stage)
    for p,h in baseline.items():
        print("INPUT_SHA256",h,p,flush=True)
    shared = ["gene_level_evaluation.csv","paired_method_differences.csv"]
    summary = "historical_benchmark_comparison.csv" if opt.stage=="A" else "grouped_benchmark_comparison.csv"
    if (OUT/summary).exists():
        raise FileExistsError(f"{summary} already exists")
    g,p = run_a(d) if opt.stage=="A" else run_b(d)
    assert baseline=={path:sha(path) for path in baseline}
    print("UNCHANGED_HISTORICAL_INPUTS",len(baseline),flush=True)
    for n,frame in zip(shared,[g,p]):
        if opt.stage=="B" and (OUT/n).exists():
            past = pd.read_csv(OUT/n,encoding="utf-8-sig",low_memory=False)
            assert not past.benchmark_id.str.startswith("S:").any()
            frame = pd.concat([past,frame],ignore_index=True)
        save(n,frame)
    print("COMPLETE",opt.stage,flush=True)


if __name__ == "__main__":
    main()

