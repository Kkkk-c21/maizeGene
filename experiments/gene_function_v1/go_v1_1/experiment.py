"""Train, predict and evaluate the B73 v5 GO v1.1 development experiment."""
import argparse
from collections import Counter
from hashlib import file_digest, sha256
import json
from pathlib import Path
import platform
import re

import joblib
import numpy as np
import pandas as pd
import pyarrow
import scipy
from scipy import sparse

HERE = Path(__file__).resolve().parent
V1 = HERE.parent / "run_20261109_snapshot_proxy"
CONFIG = HERE / "config.json"
GENE_ID = r"Zm00001eb[0-9]{6}"
DOMAIN_KEY = r"(?:IPR[0-9]+|Pfam:PF[0-9]+(?:\.[0-9]+)?)\|PF[0-9]+(?:\.[0-9]+)?"
SPLITS = {"train": "train_gene_ids.csv", "validation": "validation_gene_ids.csv",
          "historical_test_excluded": "test_gene_ids.csv"}
LABEL_FIELDS = ["gene_id", "GO_id", "namespace", "evidence_refs"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def write_json(path, data):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(data, stream, indent=2, ensure_ascii=False, sort_keys=True, allow_nan=False)
        stream.write("\n")


def verify(path, expected):
    require(digest(path) == expected, f"SHA256 mismatch: {path}")
    return path


def csv_fields(path, names):
    return pd.read_csv(path, usecols=names, dtype=str, keep_default_na=False)


def inherited_inputs():
    freeze_path = V1 / "models/freeze.json"
    freeze = read_json(freeze_path)["run_sha256"]
    config_path = verify(V1 / "models/model_config.json", freeze["models/model_config.json"])
    manifest_path = verify(V1 / "data/manifest.json", freeze["data/manifest.json"])
    legacy = read_json(config_path)
    require(legacy["target_tier"] == "snapshot_proxy", "Unexpected inherited label tier")
    entries = read_json(manifest_path)["inputs"]
    paths = {"v1_freeze": freeze_path, "v1_model_config": config_path,
             "v1_input_manifest": manifest_path}
    for key in ("genes", "transcripts", "domain_nodes", "domain_edges", "evidence", "roadmap"):
        item = entries[key]
        paths[key] = verify(Path(item["path"]), item["sha256"])
    for key, relative in (("features", "data/features.parquet"), ("train_labels", "splits/train_labels.parquet"),
                          ("term_catalog", "data/term_catalog.csv"), ("aliases", "data/query_aliases.parquet")):
        path = V1 / relative
        if relative in legacy["development_inputs"]:
            verify(path, legacy["development_inputs"][relative])
        paths[key] = path
    for key, filename in SPLITS.items():
        relative = f"splits/{filename}"
        expected = freeze[relative] if key == "historical_test_excluded" else legacy["development_inputs"][relative]
        paths[key] = verify(V1 / relative, expected)
    return paths, legacy["development_inputs"]["splits/validation_labels.parquet"]


def checked_labels(path, ids, catalog, branches):
    labels = pd.read_parquet(path, columns=LABEL_FIELDS)
    require(set(labels.gene_id) == set(ids), "Label genes differ from their canonical split roster")
    require(not labels.duplicated(["gene_id", "GO_id"]).any(), "Duplicate gene–GO pair")
    require(set(labels.namespace) == set(branches), "Insufficient branch representation")
    require(labels.GO_id.map(catalog).eq(labels.namespace).all(), "Term catalog branch mismatch")
    require(set(labels.evidence_refs) == {"EVIDENCE:eeeb144e047b247d"}, "Unexpected label provenance")
    return labels


def check_domain_features(paths, features):
    domain = csv_fields(paths["domain_nodes"], ["id", "signature_db", "signature_id"])
    require(domain.id.is_unique and domain.signature_db.eq("Pfam").all(), "Unexpected domain catalog")
    signatures = domain.id + "|" + domain.signature_id
    require(signatures.str.fullmatch(DOMAIN_KEY).all(), "Unexpected InterPro/Pfam signature")
    edges = csv_fields(paths["domain_edges"], ["start_id", "end_id", "transcript_id", "type", "evidence_id",
                                              "dataset_release_id"])
    tx = csv_fields(paths["transcripts"], ["start_id", "end_id"])
    require(tx.end_id.is_unique and tx.start_id.isin(features.gene_id).all(), "Unresolved transcript owner")
    require(edges.transcript_id.map(tx.set_index("end_id").start_id).eq(edges.start_id).all(),
            "Domain hit is not attached to its canonical transcript owner")
    require(edges.type.eq("HAS_DOMAIN").all(), "Unexpected domain relationship")
    require(edges.start_id.isin(features.gene_id).all(), "Domain hit outside canonical universe")
    evidence = csv_fields(paths["evidence"], ["id", "evidence_code", "method", "original_payload_uri",
                                            "dataset_release_id"]).set_index("id")
    source_ids = sorted(set(edges.evidence_id))
    sources = evidence.loc[source_ids]
    require(sources.evidence_code.eq("MaizeGDB InterProScan").all()
            and sources.method.eq("parsed_from_maizegdb_download").all()
            and sources.original_payload_uri.str.endswith(".interproscan.tsv.gz").all()
            and set(edges.dataset_release_id) == set(sources.dataset_release_id), "Unverified domain provenance")
    edges["signature"] = edges.end_id.map(dict(zip(domain.id, signatures, strict=True)))
    require(edges.signature.notna().all(), "Dangling domain hit")
    observed = edges.groupby("start_id").signature.agg(set).to_dict()
    for row in features.itertuples(index=False):
        hits = observed.get(row.gene_id, set())
        require(hits == set(row.domains) and len(hits) == len(row.domains) and bool(hits) == row.has_domain,
                f"Domain cache differs from hit edges at {row.gene_id}")
    return {"raw_hit_edges": len(edges), "unique_gene_signature_pairs": sum(map(len, observed.values())),
            "genes_with_raw_domain": len(observed), "evidence_ids": source_ids,
            "original_payload_uris": sources.original_payload_uri.tolist(),
            "verification": "all cached gene signatures equal the transcript-resolved HAS_DOMAIN snapshot"}


def build_domain(lists, train_rows):
    counts = Counter(token for i in train_rows for token in lists[i])
    vocabulary = sorted(counts)
    require(bool(vocabulary), "Training fold has no domain signature")
    lookup = {token: j for j, token in enumerate(vocabulary)}
    weights = np.array([1 + np.log((1 + len(train_rows)) / (1 + counts[token])) for token in vocabulary])
    rows, cols = [], []
    for i, tokens in enumerate(lists):
        hits = [lookup[token] for token in tokens if token in lookup]
        rows.extend([i] * len(hits))
        cols.extend(hits)
    matrix = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(lists), len(vocabulary)))
    return matrix, weights, vocabulary


def fit_branch(train_labels, gene_row):
    refs = sorted(set(train_labels.gene_id))
    terms = sorted(set(train_labels.GO_id))
    ri = {gene: i for i, gene in enumerate(refs)}
    ti = {term: i for i, term in enumerate(terms)}
    rows = train_labels.gene_id.map(ri).to_numpy()
    cols = train_labels.GO_id.map(ti).to_numpy()
    labels = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(refs), len(terms)))
    return {"refs": np.array([gene_row[gene] for gene in refs]), "terms": terms, "labels": labels,
            "frequency": np.asarray(labels.sum(axis=0)).ravel().astype(int)}


def train(out):
    cfg = read_json(CONFIG)
    paths, validation_hash = inherited_inputs()
    features = pd.read_parquet(paths["features"], columns=["gene_id", "domains", "has_domain"])
    genes = features.gene_id.tolist()
    reference = csv_fields(paths["genes"], ["gene_id", "assembly", "annotation_release"])
    require(reference.gene_id.is_unique and set(genes) == set(reference.gene_id)
            and len(set(genes)) == len(genes) == cfg["genes_expected"]
            and features.gene_id.str.fullmatch(GENE_ID).all()
            and reference.assembly.eq("Zm-B73-REFERENCE-NAM-5.0").all()
            and reference.annotation_release.eq("Zm00001eb.1").all(), "Invalid B73 v5 universe")
    splits = {key: csv_fields(paths[key], ["gene_id"]).gene_id.tolist() for key in SPLITS}
    combined = [gene for ids in splits.values() for gene in ids]
    require(len(set(combined)) == len(combined) and set(combined) <= set(genes)
            and all(splits.values()), "Canonical split rosters overlap, are empty, or contain invalid IDs")
    assignment = {gene: key for key, ids in splits.items() for gene in ids}
    aliases = pd.read_parquet(paths["aliases"], columns=["alias", "gene_id"])
    require(aliases.gene_id.isin(genes).all(), "Alias resolves outside the B73 v5 universe")
    ambiguous = aliases.groupby("alias").gene_id.nunique().gt(1)
    alias_folds = aliases.assign(fold=aliases.gene_id.map(assignment)).dropna(subset=["fold"])
    cross_fold_aliases = int(alias_folds.groupby("alias").fold.nunique().gt(1).sum())
    require(set(alias_folds.groupby("alias").fold.nunique().loc[lambda x: x.gt(1)].index)
            <= set(ambiguous[ambiguous].index), "Unique alias appears in multiple folds")
    domain_audit = check_domain_features(paths, features)
    catalog_rows = csv_fields(paths["term_catalog"], ["GO_id", "GO_name", "namespace"])
    require(catalog_rows.GO_id.is_unique, "Duplicate canonical GO term")
    catalog = catalog_rows.set_index("GO_id").namespace.to_dict()
    train_labels = checked_labels(paths["train_labels"], splits["train"], catalog, cfg["branches"])
    gene_row = {gene: i for i, gene in enumerate(genes)}
    matrix, weights, vocabulary = build_domain(features.domains.tolist(),
                                                [gene_row[gene] for gene in splits["train"]])
    branches = {b: fit_branch(train_labels[train_labels.namespace == b], gene_row) for b in cfg["branches"]}
    out.mkdir(exist_ok=False)
    model = {"genes": genes, "splits": splits, "matrix": matrix, "weights": weights,
             "raw_domain": features.has_domain.to_numpy(dtype=bool), "branches": branches,
             "catalog": catalog, "term_names": catalog_rows.set_index("GO_id").GO_name.to_dict(),
             "feature_vocabulary": vocabulary, "config": cfg}
    model_path = out / "model.joblib"
    joblib.dump(model, model_path, compress=3)
    pd.DataFrame(assignment.items(), columns=["gene_id", "role"]).to_csv(
        out / "split_ids.csv", index=False, lineterminator="\n", mode="x")
    write_json(out / "model_config.json", cfg)
    write_json(out / "split_manifest.json", {
        "unit": "canonical B73 v5 gene_id", "original_split_seed": 20261109, "reused_development_split": True,
        "counts": {key: len(ids) for key, ids in splits.items()}, "pairwise_gene_overlap": 0,
        "alias_policy": "Ambiguous aliases are never used as labels or features. Canonical genes are not merged.",
        "ambiguous_alias_strings": int(ambiguous.sum()), "ambiguous_alias_strings_crossing_rosters": cross_fold_aliases,
        "old_test_labels_used": False, "split_ids_sha256": digest(out / "split_ids.csv"),
        "validation_label_expected_sha256": validation_hash,
    })
    write_json(out / "data_manifest.json", {
        "inputs": {name: {"path": str(path), "sha256": digest(path)} for name, path in paths.items()},
        "program_sha256": digest(Path(__file__)), "config_sha256": digest(CONFIG), "model_sha256": digest(model_path),
        "software": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
                     "scipy": scipy.__version__, "pyarrow": pyarrow.__version__, "joblib": joblib.__version__},
        "target_tier": "snapshot_proxy", "genome_genes": len(genes),
        "domain": {**domain_audit, "train_signature_count": len(vocabulary)},
        "branch_training": {branch: {"positive_genes": len(b["refs"]), "eligible_terms": len(b["terms"]),
                                    "positive_pairs": int(b["labels"].nnz)} for branch, b in branches.items()},
    })
    print("Train complete:", len(genes), "genes,", len(vocabulary), "train-fold domain signatures", flush=True)


def load_model(out):
    manifest = read_json(out / "data_manifest.json")
    require(digest(Path(__file__)) == manifest["program_sha256"], "Program changed after training")
    model = joblib.load(verify(out / "model.joblib", manifest["model_sha256"]))
    require(read_json(out / "model_config.json") == model["config"], "Model config changed")
    return model


def score_branch(matrix, weights, refs, labels, neighbors, batch_size):
    """Sparse weighted intersections and weighted votes from train references only."""
    weighted = matrix.multiply(weights).tocsr()
    masses = np.asarray(weighted.sum(axis=1)).ravel()
    ref_transpose = matrix[refs].T.tocsr()
    result, votes = [], []
    for start in range(0, matrix.shape[0], batch_size):
        intersections = (weighted[start:start + batch_size] @ ref_transpose).tocsr()
        rows, columns, values = [], [], []
        for i in range(intersections.shape[0]):
            lo, hi = intersections.indptr[i:i + 2]
            indices = intersections.indices[lo:hi]
            dots = intersections.data[lo:hi]
            keep = refs[indices] != start + i
            indices, dots = indices[keep], dots[keep]
            if not len(indices):
                continue
            jaccard = dots / (masses[start + i] + masses[refs[indices]] - dots)
            order = np.lexsort((refs[indices], -jaccard))[:neighbors]
            selected = jaccard[order]
            rows.extend([i] * len(order))
            columns.extend(indices[order])
            values.extend(selected / selected.sum())
        edge = sparse.csr_matrix((values, (rows, columns)), shape=intersections.shape)
        votes.append(edge)
        result.append(edge @ labels)
    return sparse.vstack(result, format="csr"), sparse.vstack(votes, format="csr")


def order_scores(indices, scores, tie_break=None):
    return np.lexsort((indices if tie_break is None else tie_break[indices], -scores))


def genome_rows(model, scores, branch, limit, unknown, direction):
    genes = model["genes"]
    terms = model["branches"][branch]["terms"]
    if direction == "gene_to_GO":
        for i, gene in enumerate(genes):
            lo, hi = scores.indptr[i:i + 2]
            col, values = scores.indices[lo:hi], scores.data[lo:hi]
            for rank, j in enumerate(order_scores(col, values)[:limit], 1):
                yield branch, gene, terms[col[j]], rank, values[j], gene in unknown
    else:
        col_major = scores.tocsc()
        gene_tie = np.argsort(np.argsort(genes))
        for j, term in enumerate(terms):
            lo, hi = col_major.indptr[j:j + 2]
            row, values = col_major.indices[lo:hi], col_major.data[lo:hi]
            for rank, i in enumerate(order_scores(row, values, gene_tie)[:limit], 1):
                gene = genes[row[i]]
                yield branch, gene, term, rank, values[i], gene in unknown


def predict(out):
    model = load_model(out)
    cfg = model["config"]
    target = out / "predictions"
    target.mkdir(exist_ok=False)
    genes = model["genes"]
    assignment = {gene: key for key, ids in model["splits"].items() for gene in ids}
    matrices, coverage = {}, {}
    for branch in cfg["branches"]:
        b = model["branches"][branch]
        scores, neighbors = score_branch(model["matrix"], model["weights"], b["refs"], b["labels"],
                                         cfg["k_neighbors"], cfg["batch_size"])
        require(np.isfinite(scores.data).all() and (scores.data > 0).all()
                and (scores.data <= 1.000000000001).all(), "Unexpected score range")
        sparse.save_npz(target / f"{branch}_scores.npz", scores)
        sparse.save_npz(target / f"{branch}_neighbor_votes.npz", neighbors)
        matrices[branch] = scores
        scored = np.diff(scores.indptr) > 0
        coverage[branch] = {"scored_genes": int(scored.sum()), "unscored_genes": int((~scored).sum()),
                            "sparse_score_entries": scores.nnz}
        print(branch, coverage[branch], flush=True)
    # This published flag is display metadata. Neither fitting nor scoring consumes it.
    unknown_file = V1 / "results/unknown_gene_predictions.csv"
    unknown_rows = csv_fields(unknown_file, ["gene_id", "no_snapshot_GO_any_branch"])
    unknown = set(unknown_rows.loc[unknown_rows.no_snapshot_GO_any_branch == "True", "gene_id"])
    require(unknown <= set(genes) and len(unknown) == 13966 and not (unknown & assignment.keys()),
            "Unexpected v1.0 unannotated-gene roster")
    genome = pd.DataFrame({"gene_id": genes, "raw_domain": model["raw_domain"],
                           "snapshot_unannotated": [gene in unknown for gene in genes],
                           "development_role": [assignment.get(gene, "outside_development_rosters") for gene in genes]})
    train_vocab_present = np.diff(model["matrix"].indptr) > 0
    for branch, scores in matrices.items():
        genome[f"{branch}_status"] = np.select(
            [np.diff(scores.indptr) > 0, ~model["raw_domain"], ~train_vocab_present],
            ["scored", "abstain_no_raw_domain", "abstain_no_train_vocabulary_domain"],
            default="abstain_no_positive_branch_neighbor")
    genome.to_parquet(target / "genome_status.parquet", index=False)
    candidate_fields = ["namespace", "gene_id", "GO_id", "rank", "score", "snapshot_unannotated"]
    for direction, limit, name in (("gene_to_GO", cfg["gene_export_k"], "gene_to_go_top20"),
                                   ("GO_to_gene", cfg["term_export_k"], "go_to_gene_top100")):
        rows = (row for branch, scores in matrices.items()
                for row in genome_rows(model, scores, branch, limit, unknown, direction))
        ranking = pd.DataFrame.from_records(rows, columns=candidate_fields)
        ranking["GO_name"] = ranking.GO_id.map(model["term_names"])
        ranking.to_parquet(target / f"{name}.parquet", index=False)
        if direction == "gene_to_GO":
            ranking[ranking.snapshot_unannotated].to_parquet(target / "unannotated_gene_candidates.parquet",
                                                           index=False)
    pd.DataFrame([(b, j, term, model["term_names"].get(term), int(info["frequency"][j]))
                  for b, info in model["branches"].items() for j, term in enumerate(info["terms"])],
                 columns=["namespace", "matrix_column", "GO_id", "GO_name", "train_positive_genes"]).to_csv(
                     target / "vocabulary.csv", index=False, lineterminator="\n", mode="x")
    write_json(out / "prediction_manifest.json", {
        "model_sha256": digest(out / "model.joblib"), "coverage": coverage,
        "status_roster_source": {"path": str(unknown_file), "sha256": digest(unknown_file), "genes": len(unknown)},
        "score_index": "rows follow predictions/genome_status.parquet; columns follow predictions/vocabulary.csv",
        "neighbor_index": "columns are branch training gene IDs sorted in ascending order, as in model.joblib",
        "files_sha256": {path.name: digest(path) for path in sorted(target.iterdir())},
        "score_semantics": "positive-label neighbor votes; ranking score, not probability",
    })


def random_ranks(n, seed, branch, query, direction):
    token = sha256(f"{seed}/{branch}/{direction}/{query}".encode()).digest()
    rng = np.random.default_rng(int.from_bytes(token[:8], "little"))
    ranks = np.empty(n, dtype=int)
    ranks[rng.permutation(n)] = np.arange(1, n + 1)
    return ranks


def positive_ranks(indices, values):
    return {int(indices[j]): rank for rank, j in enumerate(order_scores(indices, values), 1)}


def direction_observations(truth, genes, terms, branch, method, direction, matrix, frequency, seed):
    if direction == "gene_to_GO":
        pools, queries, size = truth, genes, len(terms)
    else:
        pools = {}
        for i, (known, _) in truth.items():
            for j in known:
                pools.setdefault(j, (set(), 0))[0].add(i)
        pools = {j: (members, len(members)) for j, (members, _) in pools.items()}
        queries, size = terms, len(genes)
        matrix = matrix.T.tocsr()
    if method == "frequency":
        indices = np.arange(len(terms))
        ranks = np.empty(len(terms), dtype=int)
        ranks[order_scores(indices, frequency)] = np.arange(1, len(terms) + 1)
    for i, (positives, total) in sorted(pools.items()):
        if method == "random":
            ranks = random_ranks(size, seed, branch, queries[i], direction)
            found = [int(ranks[p]) for p in positives]
        elif method == "frequency":
            found = [int(ranks[p]) for p in positives]
        else:
            lo, hi = matrix.indptr[i:i + 2]
            ranks = positive_ranks(matrix.indices[lo:hi], matrix.data[lo:hi])
            found = [ranks[p] for p in positives if p in ranks]
        yield total, len(positives), found


def metric_rows(truth, genes, terms, branch, stratum, matrix, frequency, cfg):
    for method in ("random", "frequency", "weighted_domain_knn"):
        scored = np.diff(matrix.indptr) > 0 if method == "weighted_domain_knn" else np.ones(len(genes), dtype=bool)
        directions = [("gene_to_GO", cfg["gene_to_go_k"])]
        if method != "frequency":
            directions.append(("GO_to_gene", cfg["go_to_gene_k"]))
        for direction, ks in directions:
            records = list(direction_observations(truth, genes, terms, branch, method, direction,
                                                  matrix, frequency, cfg["seed"]))
            denominator = sum(r[0] for r in records)
            first_ranks = [min(ranks) for _, _, ranks in records if ranks]
            for k in ks:
                hits = [sum(rank <= k for rank in ranks) for _, _, ranks in records]
                yield {
                    "branch": branch, "stratum": stratum, "direction": direction, "method": method, "k": k,
                    "recall_macro": float(np.mean([h / r[0] for h, r in zip(hits, records)])) if records else None,
                    "recall_micro": sum(hits) / denominator if denominator else None,
                    "query_hit_rate": float(np.mean(np.asarray(hits) > 0)) if records else None,
                    "median_first_positive_rank_if_ranked": float(np.median(first_ranks)) if first_ranks else None,
                    "queries": len(records), "queries_without_ranked_positive": len(records) - len(first_ranks),
                    "candidate_genes": len(genes), "candidate_terms": len(terms), "known_positive_pairs": denominator,
                    "in_vocabulary_positive_pairs": sum(r[1] for r in records), "hits": sum(hits),
                    "scored_candidate_genes": int(scored.sum()), "unscored_candidate_genes": int((~scored).sum()),
                    "scored_positive_genes": int(scored[list(truth)].sum()),
                }


def failure_cases(labels, term_idx, model, branch, genome, matrix, gene_row):
    seen = Counter()
    status = genome.set_index("gene_id")[f"{branch}_status"].to_dict()
    for gene, term in labels[["gene_id", "GO_id"]].sort_values(["gene_id", "GO_id"]).itertuples(index=False):
        idx = gene_row[gene]
        lo, hi = matrix.indptr[idx:idx + 2]
        ranks = positive_ranks(matrix.indices[lo:hi], matrix.data[lo:hi])
        rank = ranks.get(term_idx.get(term))
        if term not in term_idx:
            reason = "term_outside_training_vocabulary"
        elif status[gene] != "scored":
            reason = status[gene]
        elif rank is None:
            reason = "no_neighbor_votes_for_target"
        elif rank > model["config"]["gene_to_go_k"][-1]:
            reason = "rank_below_top20"
        else:
            continue
        seen[reason] += 1
        if seen[reason] <= 2:
            yield {"branch": branch, "gene_id": gene, "GO_id": term, "reason": reason, "rank": rank}


def evaluate(out):
    model = load_model(out)
    cfg = model["config"]
    prediction = read_json(out / "prediction_manifest.json")
    require(prediction["model_sha256"] == digest(out / "model.joblib"), "Prediction model mismatch")
    target = out / "predictions"
    for name, expected in prediction["files_sha256"].items():
        verify(target / name, expected)
    split = read_json(out / "split_manifest.json")
    expected = split["validation_label_expected_sha256"]
    # The validation label file is opened only by this command, after score artifacts are locked.
    validation_path = verify(V1 / "splits/validation_labels.parquet", expected)
    validation_ids = sorted(model["splits"]["validation"])
    labels = checked_labels(validation_path, validation_ids, model["catalog"], cfg["branches"])
    genome = pd.read_parquet(target / "genome_status.parquet")
    require(genome.gene_id.tolist() == model["genes"], "Score rows do not match the gene roster")
    gene_row = {gene: i for i, gene in enumerate(model["genes"])}
    rows, failures, branch_counts = [], [], {}
    for branch in cfg["branches"]:
        b = model["branches"][branch]
        matrix = sparse.load_npz(target / f"{branch}_scores.npz").tocsr()
        term_idx = {term: j for j, term in enumerate(b["terms"])}
        subset = labels[labels.namespace == branch]
        branch_counts[branch] = {"validation_positive_genes": int(subset.gene_id.nunique()),
                                 "validation_positive_pairs": len(subset),
                                 "validation_terms": int(subset.GO_id.nunique()),
                                 "validation_terms_in_train_vocabulary": int(subset[subset.GO_id.isin(term_idx)].GO_id.nunique()),
                                 "validation_pairs_in_train_vocabulary": int(subset.GO_id.isin(term_idx).sum())}
        failures.extend(failure_cases(subset, term_idx, model, branch, genome, matrix, gene_row))
        for stratum, ids in (
            ("all_validation", validation_ids),
            ("with_raw_domain", [g for g in validation_ids if model["raw_domain"][gene_row[g]]]),
            ("without_raw_domain", [g for g in validation_ids if not model["raw_domain"][gene_row[g]]]),
        ):
            indices = {gene: i for i, gene in enumerate(ids)}
            truth = {}
            for gene, group in subset.groupby("gene_id"):
                if gene in indices:
                    truth[indices[gene]] = ({term_idx[term] for term in group.GO_id if term in term_idx}, len(group))
            rows.extend(metric_rows(truth, ids, b["terms"], branch, stratum,
                                    matrix[[gene_row[g] for g in ids]], b["frequency"], cfg))
    metrics = pd.DataFrame(rows)
    metrics.to_csv(out / "metrics.csv", index=False, lineterminator="\n", mode="x", float_format="%.12g")
    pd.DataFrame(failures).to_csv(out / "failure_examples.csv", index=False, lineterminator="\n", mode="x")
    write_json(out / "evaluation_manifest.json", {
        "evaluation": "development_snapshot_retrieval", "external_or_historical_test_labels_used": False,
        "validation_labels": {"path": str(validation_path), "sha256": expected},
        "prediction_manifest_sha256": digest(out / "prediction_manifest.json"),
        "metrics_sha256": digest(out / "metrics.csv"), "failure_examples_sha256": digest(out / "failure_examples.csv"),
        "branch_validation": branch_counts,
        "denominators": {"gene_to_GO": "all known validation pairs, including unseen training terms",
                         "GO_to_gene": "training vocabulary terms with validation positives; all genes in the selected validation pool"},
        "unknown_status": "unlabeled; never assigned negative labels",
        "v1_comparator": "historical descriptive context only; v1.0 tuned k using the same validation split",
    })
    print("Evaluation complete:", len(metrics), "metric rows", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("train", "predict", "evaluate"))
    parser.add_argument("--out", type=Path, default=HERE / "run_development")
    args = parser.parse_args()
    output = args.out.resolve()
    if not output.is_relative_to(HERE) or output == HERE:
        parser.error("Output must be a new subdirectory within go_v1_1")
    {"train": train, "predict": predict, "evaluate": evaluate}[args.command](output)


if __name__ == "__main__":
    main()

