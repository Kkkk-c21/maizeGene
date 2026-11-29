
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from scipy.sparse import load_npz, save_npz
from threadpoolctl import threadpool_limits

from common import BRANCHES, FEATURES, digest, read_json, require, table, write_json
from knn import neighbors, scores
from prepare_labels import NAMESPACE, read_ontology

KNOWN = "已有注释"
PREDICTED = "模型预测"
WEAK = "证据不足"
UNSCORABLE = "暂不可评分"
GENE_FIELDS = ("gene_id", "GO_id", "GO_name", "namespace", "rank", "score",
               "supporting_neighbors", "feature_coverage", "evidence_refs", "prediction_status")
CONCEPT_FIELDS = ("gene_id", "GO_id", "GO_name", "namespace", "rank", "score",
                  "supporting_neighbors", "feature_coverage", "evidence_refs", "prediction_status")
UNKNOWN_FIELDS = ("gene_id", "predicted_GO_id", "predicted_GO_name", "namespace", "rank",
                  "association_score", "supporting_domains", "ortholog_support",
                  "pan_genome_support", "feature_coverage", "prediction_status",
                  "supporting_neighbors", "evidence_refs", "no_snapshot_GO_any_branch")


def write_csv(path, fields, rows):
    with Path(path).open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def ranked_row(matrix, row):
    start, end = matrix.indptr[row:row + 2]
    cols = matrix.indices[start:end]
    vals = matrix.data[start:end]
    order = np.lexsort((cols, -vals))
    return zip(cols[order], vals[order])


class Prediction:
    def __init__(self, run):
        self.run = run
        lock = read_json(run / "sealed_test/final_test_lock.json")
        require(lock["state"] == "evaluated_once", "Complete one-shot evaluation first")
        require(digest(run / "models/model.joblib") == lock["model_sha256"]
                and digest(run / "models/model_config.json") == lock["model_config_sha256"],
                "Deployment model differs from frozen test model")
        self.model = joblib.load(run / "models/model.joblib")
        self.config = read_json(run / "models/model_config.json")
        self.manifest = read_json(run / "data/manifest.json")
        self.features = pd.read_parquet(run / "data/features.parquet")
        require(self.features.gene_id.tolist() == self.model["genes"], "Feature row order mismatch")
        require(digest(run / "data/features.parquet") ==
                self.config["development_inputs"]["data/features.parquet"], "Feature hash mismatch")
        self.terms = table(run / "data/term_catalog.csv").set_index("GO_id").to_dict("index")
        self.alt = table(run / "data/term_aliases.csv").set_index("alias").GO_id.to_dict()
        inputs = self.manifest["inputs"]
        ontology_input = inputs["ontology"]
        require(digest(ontology_input["path"]) == ontology_input["sha256"],
                "Ontology snapshot changed")
        ontology, _, _, _ = read_ontology(Path(ontology_input["path"]))
        self.term_namespace = {term: NAMESPACE.get(info.get("namespace"))
                               for term, info in ontology.items()}
        annotation_input = inputs["go_edges"]
        require(digest(annotation_input["path"]) == annotation_input["sha256"],
                "Annotation snapshot changed")
        observed = table(annotation_input["path"], ["start_id", "end_id", "evidence_id"])
        self.known = defaultdict(dict)
        for gene, term, ref in observed.itertuples(index=False, name=None):
            self.known[gene][self.alt.get(term, term)] = ref
        if "verified_go" in inputs:
            item = inputs["verified_go"]
            require(digest(item["path"]) == item["sha256"], "Verified annotation snapshot changed")
            observed_verified = table(item["path"], sep="\t")
            for row in observed_verified.itertuples(index=False):
                term = self.alt.get(row.GO_id, row.GO_id)
                if row.gene_id in self.model["gene_to_row"] and "NOT" not in row.qualifier.split("|"):
                    self.known[row.gene_id].setdefault(term, row.reference_id)
        self.coverage = [
            "+".join(mode for mode, present in zip(FEATURES, values) if present) or "none"
            for values in self.features[["has_domain", "has_ortholog", "has_pan"]].itertuples(
                index=False, name=None
            )
        ]
        self.domains = [set(x) for x in self.features.domains]
        self.pan = self.features[["pan_group_count", "pan_member_models"]].to_numpy()
        ortho_cols = [col for col in self.features
                      if col.startswith("ortholog_") and col.endswith("_count")]
        self.ortho = self.features[ortho_cols].to_dict("records")
        self.cache = run / "results/deployment_cache"

    def resolve_gene(self, key):
        aliases = pd.read_parquet(self.run / "data/query_aliases.parquet")
        if key in self.model["gene_to_row"]:
            return key
        candidates = aliases.loc[aliases.alias == key.strip().casefold(), "gene_id"].tolist()
        require(len(candidates) == 1, f"Gene lookup ambiguous or absent: {candidates}")
        return candidates[0]

    def resolve_term(self, key):
        token = self.alt.get(key.strip().upper(), key.strip().upper())
        if token in self.terms:
            return token
        matches = [term for term, row in self.terms.items()
                   if row["GO_name"].casefold() == key.strip().casefold()]
        require(len(matches) == 1, f"GO lookup ambiguous or absent: {matches}")
        return matches[0]

    def matrices(self, branch, build=False):
        paths = [self.cache / f"{branch}_{part}" for part in ("scores.npz", "neighbors.npz")]
        if build:
            self.cache.mkdir(exist_ok=True)
            mode = self.config["primary"]
            k = self.model["selected_k"][branch][mode]
            queries = np.arange(len(self.model["genes"]))
            ix, similarities = neighbors(self.model, queries, branch, mode, k)
            matrix = scores(self.model, branch, ix, similarities, k)
            save_npz(paths[0], matrix)
            np.savez_compressed(paths[1], ix=ix, similarities=similarities)
            return matrix, ix, similarities
        cache_manifest = read_json(self.cache / "manifest.json")
        require(cache_manifest["model_config_sha256"] == digest(self.run / "models/model_config.json"),
                "Deployment cache configuration mismatch")
        for path in paths:
            require(digest(path) == cache_manifest["sha256"][path.name],
                    f"Deployment cache hash mismatch: {path.name}")
        with np.load(paths[1], allow_pickle=False) as data:
            return load_npz(paths[0]), data["ix"], data["similarities"]

    def evidence(self, branch, row, col, ix, similarities):
        branch_model = self.model["branches"][branch]
        refs = branch_model["refs"]
        supporting = []
        supporting_indices = []
        sources = set()
        for ref, sim in zip(ix[row], similarities[row]):
            if sim <= 0:
                break
            ref_key = branch_model["evidence"].get((int(ref), int(col)))
            if ref_key:
                idx = refs[ref]
                supporting_indices.append(idx)
                supporting.append({"gene_id": self.model["genes"][idx],
                                   "similarity": round(float(sim), 7)})
                sources.update(ref_key.split("|"))
        return supporting, sorted(sources), supporting_indices

    def record(self, branch, row, term, col, rank, score, ix, sim, status):
        gene = self.model["genes"][row]
        known = self.known.get(gene, {}).get(term)
        supporting, refs, indices = [], [], []
        if score is not None and score > 0:
            supporting, refs, indices = self.evidence(branch, row, col, ix, sim)
        if known:
            refs.append(known)
            status = KNOWN
        return {
            "gene_id": gene, "GO_id": term, "GO_name": self.terms.get(term, {}).get("GO_name"),
            "namespace": branch, "rank": rank, "score": score,
            "supporting_neighbors": json.dumps(supporting, separators=(",", ":")),
            "feature_coverage": self.coverage[row], "evidence_refs": "|".join(sorted(set(refs))),
            "prediction_status": status,
        }, indices

    def unsupported(self, row):
        return UNSCORABLE if self.coverage[row] == "none" else WEAK

    def gene_rows(self, gene, limit, branches=BRANCHES):
        row = self.model["gene_to_row"][gene]
        for branch in branches:
            matrix, ix, similarities = self.matrices(branch)
            vocab = self.model["branches"][branch]["terms"]
            candidates = list(ranked_row(matrix, row))[:limit]
            emitted = set()
            for rank, (col, score) in enumerate(candidates, 1):
                term = vocab[col]
                emitted.add(term)
                yield self.record(branch, row, term, col, rank, float(score), ix, similarities,
                                  PREDICTED)[0]
            known = self.known.get(gene, {})
            for term in sorted(set(known) - emitted):
                if self.terms.get(term, {}).get("namespace") == branch:
                    yield self.record(branch, row, term, 0, None, None, ix, similarities, KNOWN)[0]
            if not candidates:
                yield self.record(branch, row, "", 0, None, None, ix, similarities,
                                  self.unsupported(row))[0]

    def concept_rows(self, term, limit=None):
        branch = self.terms[term]["namespace"]
        matrix, ix, similarities = self.matrices(branch)
        terms = self.model["branches"][branch]["terms"]
        col = terms.index(term) if term in terms else None
        scorable = np.diff(matrix.indptr) > 0 if col is not None else np.zeros(matrix.shape[0], bool)
        if col is not None:
            positive = matrix.getcol(col).tocoo()
            positive_order = np.lexsort((positive.row, -positive.data))
            positive_rows = positive.row[positive_order]
            positive_scores = positive.data[positive_order]
        else:
            positive_rows, positive_scores = np.empty(0, int), np.empty(0)
        zero_mask = scorable.copy()
        zero_mask[positive_rows] = False
        ranked = [(int(i), float(s)) for i, s in zip(positive_rows, positive_scores)]
        ranked.extend((int(i), 0.0) for i in np.flatnonzero(zero_mask))
        for rank, (row, value) in enumerate(ranked, 1):
            if limit is not None and rank > limit:
                return
            yield self.record(branch, row, term, col, rank, value, ix, similarities,
                              PREDICTED if value > 0 else WEAK)[0]
        if limit is None:
            for row in np.flatnonzero(~scorable):
                yield self.record(branch, row, term, col, None, None, ix, similarities,
                                  self.unsupported(row))[0]

    def unknown_rows(self, summaries):
        for branch in BRANCHES:
            matrix, ix, similarities = self.matrices(branch, build=True)
            vocab = self.model["branches"][branch]["terms"]
            status_counts = Counter()
            record_count = 0
            genome_unannotated = Counter()
            for row, gene in enumerate(self.model["genes"]):
                known = self.known.get(gene, {})
                known_branches = {self.term_namespace.get(term) for term in known}
                if branch in known_branches:
                    continue
                candidates = list(ranked_row(matrix, row))[:5]
                if not candidates:
                    status = self.unsupported(row)
                    candidates = [(None, None)]
                else:
                    status = PREDICTED
                status_counts[status] += 1
                if not known:
                    genome_unannotated[status] += 1
                for rank, (col, score) in enumerate(candidates, 1):
                    term = vocab[col] if col is not None else ""
                    record, supporting = self.record(
                        branch, row, term, col, rank if term else None,
                        float(score) if score is not None else None, ix, similarities, status
                    )
                    shared = set().union(*(self.domains[row] & self.domains[i] for i in supporting))
                    ortholog = {k: v for k, v in self.ortho[row].items() if v}
                    pan = {"group_count": int(self.pan[row, 0]),
                           "member_models": int(self.pan[row, 1])} if self.pan[row, 0] else {}
                    record_count += 1
                    yield {
                        "gene_id": gene, "predicted_GO_id": term,
                        "predicted_GO_name": record["GO_name"], "namespace": branch,
                        "rank": record["rank"], "association_score": record["score"],
                        "supporting_domains": "|".join(sorted(shared)),
                        "ortholog_support": json.dumps(ortholog, separators=(",", ":")),
                        "pan_genome_support": json.dumps(pan, separators=(",", ":")),
                        "feature_coverage": record["feature_coverage"],
                        "prediction_status": status,
                        "supporting_neighbors": record["supporting_neighbors"],
                        "evidence_refs": record["evidence_refs"],
                        "no_snapshot_GO_any_branch": not known,
                    }
            summaries[branch] = {
                "gene_status": dict(status_counts), "output_rows": record_count,
                "no_GO_any_branch": dict(genome_unannotated),
            }
            print(f"{branch}: deployment generated {record_count} candidate/status rows.", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run", required=True, type=Path)
    parser.add_argument("--gene")
    parser.add_argument("--go")
    parser.add_argument("--top", type=int)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    require(not (args.gene and args.go), "Choose one query direction")
    require(args.top is None or args.top > 0, "--top must be positive")
    pred = Prediction(args.run)
    result = args.run / "results"
    if args.gene:
        gene = pred.resolve_gene(args.gene)
        write_csv(args.output or result / "gene_to_concept_topk.csv", GENE_FIELDS,
                  pred.gene_rows(gene, args.top or 10))
    elif args.go:
        go = pred.resolve_term(args.go)
        write_csv(args.output or result / "concept_to_gene_topk.csv", CONCEPT_FIELDS,
                  pred.concept_rows(go, args.top))
    else:
        require(args.top is None, "Unknown discovery uses the fixed top five per gene and branch")
        require(not pred.cache.exists(), "Deployment cache already exists")
        summaries = {}
        write_csv(args.output or result / "unknown_gene_predictions.csv", UNKNOWN_FIELDS,
                  pred.unknown_rows(summaries))
        write_json(pred.cache / "manifest.json", {
            "model_config_sha256": digest(args.run / "models/model_config.json"),
            "sha256": {p.name: digest(p) for p in sorted(pred.cache.glob("*.npz"))},
        })
        write_json(result / "unknown_summary.json", {
            "target_tier": pred.config["target_tier"], "branches": summaries,
            "no_GO_any_branch_genes": len(pred.model["genes"]) - len(pred.known),
            "scope": "Genes without an annotation in the target branch of the local snapshot",
        })


if __name__ == "__main__":
    with threadpool_limits(limits=4):
        main()

