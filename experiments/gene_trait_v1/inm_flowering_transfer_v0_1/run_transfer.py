"""Run the INM workbook comparison and B73 v5 transfer without sealed data."""

import argparse
import csv
import hashlib
import json
import shutil
from collections import Counter, defaultdict
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import sklearn
from scipy import sparse
from sklearn.model_selection import StratifiedGroupKFold, StratifiedShuffleSplit

from transfer_evaluation import GRID, K, best_threshold, evaluate_fold, inner_splits, predict_lr, rank_map, train_lr
from transfer_features import Features, anchor_distances, family_groups, import_frozen, ribo_matrix, topology, workbook


HERE = Path(__file__).resolve().parent
SEED = 20261112
M3 = "M3_author_workbook_LR"
M4 = "M4_multimodal_LR"
VARIANTS = {
    M3: ("author_distances", "author_static"),
    M4: ("y2h_distances", "y2h_nodes", "han_rna", "han_ribo", "walley"),
    "M4_network_only_LR": ("y2h_distances", "y2h_nodes"),
    "M4_expression_only_LR": ("han_rna", "han_ribo", "walley"),
    "M4_Walley_only_LR": ("walley",),
}


def records(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def csv_out(out, name, data):
    pd.DataFrame(data).to_csv(out / name, index=False, encoding="utf-8-sig", lineterminator="\n")


def checked(root, ledger, names):
    sums = dict((name, digest) for digest, name in
                (line.split("  ", 1) for line in (root / ledger).read_text(encoding="utf-8-sig").splitlines()))
    for name in names:
        if sha(root / name) != sums[name]:
            raise ValueError(f"Frozen input mismatch: {root / name}")
    return [root / name for name in names]


def load_labels(readiness, old_ids, original_y, genes, out):
    review = {r["original_gene_id"]: r for r in records(readiness / "flowering_seed_review.csv") if r["source"] == "INM training"}
    public = dict(line.split() for line in (readiness / "inm_roster.txt").read_text(encoding="utf-8-sig").splitlines())
    if set(review) != set(public) or public != dict(zip(old_ids, map(str, original_y))):
        raise ValueError("Historical workbook, roster and mapping disagree")
    y = np.full(len(genes), -1, dtype=int)
    positions = {g: i for i, g in enumerate(genes)}
    links, result = {}, []
    for source_i, (old, label) in enumerate(zip(old_ids, original_y)):
        row = review[old]
        if str(label) != row["original_training_label"]:
            raise ValueError("Historical label drift")
        target = row["b73_v5_gene_id"] if row["mapping_status"] == "unique" else ""
        if target:
            i = positions[target]
            if y[i] >= 0:
                raise ValueError("Historical aliases collapsed to one labeled B73 v5 gene")
            y[i] = label
            links[i] = source_i
        evidence = ("historical_control" if label == 0 else
                    "direct_maize_functional" if row["evidence_class"] == "strict_functional_positive" else
                    "historical_positive_evidence_subtype_unresolved")
        result.append({"gene_id": target, "original_gene_id": old, "label": int(label), "evidence_type": evidence,
                       "mapping_status": row["mapping_status"], "mapping_candidates": row["mapping_candidates"],
                       "source_id": "INM_Section5_36581701", "original_evidence_pmid": row["original_pmid"],
                       "original_evidence_doi": row["original_doi"], "symbol": row["symbol"],
                       "admitted_for_historical_classification": bool(target),
                       "functional_independent_test_admitted": False})
    if list(np.bincount(y[y >= 0])) != [30, 31]:
        raise ValueError("Unexpected historical mapping counts")
    csv_out(out, "label_mapping.csv", result)
    return y, links, result


def load_expression(path, genes, prefix):
    table = pd.read_parquet(path)
    if not table.index.is_unique or set(table.index) != set(genes):
        raise ValueError(f"Genome axis mismatch: {path}")
    names = [name for name in table if name.startswith(prefix)]
    values = table[names].reindex(genes).to_numpy(dtype=float, na_value=np.nan)
    return values, names


def baselines(model, graph, rwr, config, train, y, rng, score_random=True):
    seeds = train[y[train] == 1]
    sim, valid = model.kernel.jaccard(model.features["domains"], seeds)
    d, _, _ = model.kernel.aggregate_neighbors(sim, valid, model.genes, seeds, 5)
    p, _, _ = rwr.rwr(graph, seeds, config)
    result = {"M1_domain": np.round(d, 12), "M2_domain_PPR": p}
    if score_random:
        result = {"M0_random": np.random.default_rng(rng).random(len(d)), **result}
    return result


def collect_splits(labeled, y, group):
    split = StratifiedShuffleSplit(n_splits=20, test_size=.2, random_state=SEED)
    for i, (a, b) in enumerate(split.split(labeled, y[labeled]), 1):
        yield "stratified_random", i, labeled[a], labeled[b]
    grouped = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=SEED)
    for i, (a, b) in enumerate(grouped.split(labeled, y[labeled], group[labeled]), 1):
        if len(np.unique(y[labeled[a]])) != 2 or len(np.unique(y[labeled[b]])) != 2:
            raise ValueError("Family proxy cannot yield both classes in every planned fold")
        if set(group[labeled[a]]) & set(group[labeled[b]]):
            raise ValueError("Family proxy crossed evaluation split")
        yield "family_proxy_grouped", i, labeled[a], labeled[b]


def summaries(rows):
    df = pd.DataFrame(rows)
    metrics = ["roc_auc", "auprc_average_precision", "f1", "classification_coverage", "genome_coverage_relative_to_eligible_universe",
               "genome_abstention_relative_to_eligible_universe", *(f"recall_at_{k}" for k in K)]
    return df.groupby(["split", "scope", "method"], sort=True, as_index=False).agg(
        folds=("fold", "count"), folds_with_auc=("roc_auc", "count"),
        **{f"{col}_mean": (col, "mean") for col in metrics},
        **{f"{col}_sd": (col, "std") for col in metrics})


def main(project, out, ribo_path):
    trait = project / "experiments/gene_trait_v1"
    release_dir = trait / "inm_flowering_transfer_v0_1"
    if out.is_relative_to(project) and not out.is_relative_to(release_dir):
        raise ValueError("Formal outputs must stay within the new transfer directory")
    v04 = trait / "universal_trait_ranker_v0_4"
    v05 = trait / "network_ranker_v0_5"
    v06 = trait / "feature_enrichment_v0_6"
    ready = trait / "flowering_readiness_v0_1"
    original = project / "experiments/inm_flowering_reproduction_20261112"
    inputs = checked(ready, "SHA256SUMS.txt", ["inm_train.xlsx", "inm_roster.txt", "flowering_seed_review.csv"])
    inputs += checked(v04, "SHA256SUMS.txt", ["trait_ranker.py", "seed_evidence.csv"])
    inputs += checked(v05, "SHA256SUMS.txt", ["network_builder.py", "network_rwr.py", "network_gene_index.csv",
                                             "model_config.json", "network_manifest.json"])
    inputs += checked(v06, "manifests/SHA256SUMS.txt", ["common.py", "data/ppi/geo_y2h_adjacency.npz",
        "data/expression/geo_gene_features.parquet", "data/expression/walley_gene_features.parquet",
        "manifests/feature_manifest.json", "data/metadata/b73_gene_order.csv"])
    inputs += [original / "results/summary.json", original / "results/fold_metrics.csv", original / "run_inm_flowering.py"]
    adapter = import_frozen("frozen_transfer_v04", v04 / "trait_ranker.py").TraitRanker(project)
    network = import_frozen("network_builder", v05 / "network_builder.py")
    rwr = import_frozen("frozen_transfer_v05", v05 / "network_rwr.py")
    mapper = import_frozen("transfer_mapping_v06", v06 / "common.py").Mapping(project)
    genes = tuple(adapter.genes)
    if genes != tuple(mapper.genes) or genes != tuple(r["gene_id"] for r in records(v06 / "data/metadata/b73_gene_order.csv")):
        raise ValueError("Frozen gene order disagreement")
    old_ids, old_y, names, old_d, old_static = workbook(ready / "inm_train.xlsx")
    old_summary = read_json(original / "results/summary.json")
    old_folds = records(original / "results/fold_metrics.csv")
    if sha(ready / "inm_train.xlsx") != old_summary["workbook_sha256"] or len(old_folds) != 60:
        raise ValueError("Original workbook or 20-fold replay mismatch")
    for row in old_summary["metrics"].values():
        if row["repeats"] != 20:
            raise ValueError("Invalid author replay")
    if sha(ribo_path) != "aee435841602893c0c2f477ce06f9b87c5bb0292845e00390f995a921ee46b1f":
        raise ValueError("GEO ribosome profiling archive mismatch")
    out.mkdir(parents=True, exist_ok=False)
    shutil.copy2(ribo_path, out / "ribo_tpm.gz")
    y, links, label_rows = load_labels(ready, old_ids, old_y, genes, out)
    mapped = np.flatnonzero(y >= 0)
    seeds_v04 = {r["gene_id"] for r in records(v04 / "seed_evidence.csv")}
    if len(seeds_v04 & {genes[i] for i in mapped if y[i] == 1}) != 9:
        raise ValueError("The known functional overlap changed")
    groups = family_groups(v05 / "network_gene_index.csv", genes)
    family_sizes = np.bincount(groups)
    csv_out(out, "family_proxy_groups.csv", [{"gene_id": genes[i], "historical_label": y[i], "family_proxy": groups[i],
                                             "n_genes_in_proxy": family_sizes[groups[i]]} for i in mapped])
    graph = sparse.load_npz(v06 / "data/ppi/geo_y2h_adjacency.npz").tocsr()
    if graph.shape != (44303, 44303) or graph.nnz != 2 * 248245 or (graph != graph.T).nnz or (graph.data != 1).any():
        raise ValueError("Unexpected experimental Y2H graph")
    domain_edges = project / "data/maizegdb/relationships/edges_gene_domain.csv"
    domain_nodes = project / "data/maizegdb/core/nodes_protein_domain.csv"
    for p in (domain_edges, domain_nodes):
        if sha(p) != read_json(v05 / "network_manifest.json")["inputs_sha256"][str(p)]:
            raise ValueError("Frozen Domain graph source changed")
    # Rebuild the v0.5 Domain graph in the original connector insertion order.
    signatures = {r["id"]: r["signature_id"] for r in records(domain_nodes)}
    domain_groups = defaultdict(set)
    for row in records(domain_edges):
        if row["type"] != "HAS_DOMAIN":
            raise ValueError("Non-Domain relation")
        domain_groups[row["end_id"] + "|" + signatures[row["end_id"]]].add(adapter.position[row["start_id"]])
    domain_graph = network.projection(domain_groups, len(genes))
    config = read_json(v05 / "model_config.json")
    source_rows = [links[i] for i in mapped]
    author_d = np.full((len(genes), len(mapped)), np.nan)
    author_d[mapped] = old_d[np.ix_(source_rows, source_rows)]
    author_d[author_d == 0] = np.nan
    author_static = np.full((len(genes), 56), np.nan)
    author_static[mapped] = old_static[source_rows]
    y2h_d = anchor_distances(graph, mapped)
    nodes = topology(graph, 64, mapped)
    print("Y2H topology and fold-ready anchor distances computed", flush=True)
    ribo, ribo_names, ribo_counts = ribo_matrix(out / "ribo_tpm.gz", mapper, genes, out)
    static = {
        "author_static": (author_static, names[68:]),
        "y2h_nodes": (nodes, ["Y2H_degree", "Y2H_eccentricity_landmark", "Y2H_closeness_landmark", "Y2H_eigenvector"]),
        "han_rna": load_expression(v06 / "data/expression/geo_gene_features.parquet", genes, "log1p_tpm_"),
        "han_ribo": (np.log1p(ribo), ribo_names),
        "walley": load_expression(v06 / "data/expression/walley_gene_features.parquet", genes, "log1p_fpkm_median_"),
    }
    features = Features(static, mapped, {"author_distances": author_d, "y2h_distances": y2h_d}, genes)
    feature_blocks = {k: v[0] for k, v in static.items() if k != "author_static"}
    feature_blocks["y2h_anchor_distance"] = y2h_d
    cover = [{"feature_block": key, "n_columns": value.shape[1], "n_genes": int(np.isfinite(value).any(axis=1).sum()),
              "n_complete": int(np.isfinite(value).all(axis=1).sum()), "n_historical_genes": int(np.isfinite(value[mapped]).any(axis=1).sum()),
              "n_total_b73_v5": len(genes)} for key, value in feature_blocks.items()]
    cover.append({"feature_block": "author_workbook_restricted_mapped_roster", "n_columns": 124,
                  "n_genes": len(mapped), "n_complete": 0, "n_historical_genes": len(mapped), "n_total_b73_v5": len(genes)})
    csv_out(out, "feature_coverage.csv", cover)
    csv_out(out, "author_feature_order.csv", [{"column_1based": i, "feature": name,
             "block": "reference_distance" if i <= 68 else "node" if i <= 72 else "RNA_TPM" if i <= 103 else "Ribo_TPM"}
             for i, name in enumerate(names, 1)])
    metrics, ranked, paired, split_rows, fit_rows = [], [], [], [], []
    for scope, fid, train, test in collect_splits(mapped, y, groups):
        inner = inner_splits(train, y, groups if scope == "family_proxy_grouped" else None, SEED + fid)
        score_map = baselines(adapter, domain_graph, rwr, config, train, y, SEED + fid)
        thresholds = {"M0_random": .5}
        oof = {m: np.full(len(genes), np.nan) for m in ("M1_domain", "M2_domain_PPR")}
        for a, b in inner:
            pred = baselines(adapter, domain_graph, rwr, config, a, y, 0, score_random=False)
            for method in oof:
                oof[method][b] = pred[method][b]
        for method in oof:
            thresholds[method] = best_threshold(y[train], oof[method][train])
        for method, blocks in VARIANTS.items():
            fitted = train_lr(features, blocks, train, y, inner)
            score_map[method] = predict_lr(features, blocks, train, fitted)[0]
            thresholds[method] = .5
            fit_rows.append({"split": scope, "fold": fid, "method": method, "fit_status": "fit" if fitted else "insufficient_coverage",
                             "C": fitted["c"] if fitted else None, "intercept": fitted["fit_intercept"] if fitted else None,
                             "inner_auc": fitted["inner_auc"] if fitted else None,
                             "n_selected_features": int(fitted["kept"].sum()) if fitted else 0})
        part = evaluate_fold(scope, fid, train, test, groups, score_map, thresholds, y, genes)
        metrics.extend(part[0]); ranked.extend(part[1]); paired.extend(part[2])
        split_rows.append({"split": scope, "fold": fid, "train": "|".join(genes[i] for i in train),
                           "heldout": "|".join(genes[i] for i in test)})
        print(scope, fid, flush=True)
    final_inner = inner_splits(mapped, y, groups, SEED)
    final_fit = train_lr(features, VARIANTS[M4], mapped, y, final_inner)
    if final_fit is None:
        raise ValueError("No deployable exploratory logistic fit")
    final_scores, evidence, n_features = predict_lr(features, VARIANTS[M4], mapped, final_fit, explain=True)
    final_design, final_names = features.assemble(VARIANTS[M4], mapped)
    pd.DataFrame(final_design[:, final_fit["kept"]], index=pd.Index(genes, name="gene_id"),
                 columns=np.asarray(final_names)[final_fit["kept"]]).to_parquet(out / "b73v5_transfer_features.parquet")
    rank = rank_map(final_scores, np.flatnonzero(y < 0))
    context = {r["gene_id"]: r["evidence_type"] for r in label_rows if r["gene_id"]}
    csv_out(out, "flowering_predictions.csv", [{"gene_id": gene, "prediction_score": final_scores[i] if np.isfinite(final_scores[i]) else None,
        "prediction_rank": int(rank[i]) or None, "feature_coverage": n_features[i] / int(final_fit["kept"].sum()),
        "observed_feature_count": n_features[i], "model_version": "INM_transfer_v0.1_exploratory",
        "supporting_features": evidence[i], "evidence_status": context.get(gene, "unlabeled"),
        "prediction_status": "historical_label_not_ranked" if y[i] >= 0 else "exploratory_candidate" if rank[i] else "abstained"}
        for i, gene in enumerate(genes)])
    joblib.dump({"fit": final_fit, "variant": VARIANTS[M4], "genome_gene_count": len(genes),
                 "interpretation": "historical-case-control score", "source_group": "Han RNA, Ribo and Y2H not independent of original roster",
                 "matrix": "b73v5_transfer_features.parquet"},
                out / "trained_model.joblib")
    csv_out(out, "fold_metrics.csv", metrics)
    csv_out(out, "heldout_gene_ranks.csv", ranked)
    csv_out(out, "paired_comparison.csv", paired)
    csv_out(out, "splits.csv", split_rows)
    csv_out(out, "fit_diagnostics.csv", fit_rows)
    summaries(metrics).to_csv(out / "model_comparison.csv", index=False, encoding="utf-8-sig", lineterminator="\n")
    inputs += [domain_edges, domain_nodes, adapter.feature_path, adapter.kernel_path, adapter.base_config_path,
               mapper.gene_file, mapper.old_to_v4, mapper.v4_to_v5]
    write_json(out / "feature_manifest.json", {
        "genome": "Zm-B73-REFERENCE-NAM-5.0", "n_genes": len(genes), "input_sha256": {str(p): sha(p) for p in inputs},
        "GEO_Ribo": {"url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE160nnn/GSE160288/suppl/GSE160288_ribo-TPM.txt.gz",
                     "sha256": sha(ribo_path), **ribo_counts},
        "original_author_replay": old_summary["metrics"], "author_comparison": "workbook historical classification only",
        "variants": VARIANTS, "search": GRID, "seed": SEED, "scikit_learn": sklearn.__version__,
        "landmarks_per_component": 64, "landmarks_exclude_entire_historical_roster": True,
        "fold_counts": dict(Counter(r["split"] for r in split_rows)),
        "author_code": {
            "commit": "4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb",
            "predresult.py": "7eba60b414b2e184e81370e2efaea00e4f9d743a1b7b895b6d8c86d28a59d01b",
            "Training_results_for_different_features.py": "517a79ab6d53d641cbb0d5f4007b736f9d2ff1cfee769cf18cfe66b2afa020ef",
        },
        "family_proxy": "union of full-genome ortholog-sharing and PanGene connected components; does not establish independence for all maize homologues",
        "n_labeled_family_proxies": len(set(groups[mapped])), "max_labeled_per_proxy": max(Counter(groups[mapped]).values()),
        "label_evidence_counts": dict(Counter(r["evidence_type"] for r in label_rows if r["gene_id"])),
        "source_group_validation": "unavailable: all controls and many positives have only the INM roster source",
        "M5": "unavailable in existing project environment; omitted as optional",
        "full_model": {"C": final_fit["c"], "fit_intercept": final_fit["fit_intercept"], "n_labels": final_fit["train_gene_count"],
                       "n_scored": int(np.isfinite(final_scores).sum()), "n_abstained": int(np.isnan(final_scores).sum()),
                       "n_ranked_unlabeled": int(np.count_nonzero(rank)), "selected_features": int(final_fit["kept"].sum())},
    })
    for name in ("run_transfer.py", "transfer_evaluation.py", "transfer_features.py", "README.md", "report_transfer.py", "verify_transfer.py"):
        shutil.copy2(HERE / name, out / name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path(r"D:\cyq\maizeGene"))
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--ribo", type=Path, default=HERE / "ribo_tpm.gz")
    args = parser.parse_args()
    main(args.project.resolve(), args.output.resolve(), args.ribo.resolve())
