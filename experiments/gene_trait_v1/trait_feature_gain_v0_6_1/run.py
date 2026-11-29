"""Run a fixed, source-gated development comparison on the frozen v0.5 folds."""

import argparse
import csv
import hashlib
import importlib.util
import json
import platform
import shutil
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

from domain_weighted import load_domain, score_domains
from evaluate import collect, paired_summary, random_summary, rank_target, summarize
from expression_ranker import ExpressionRanker
from fusion import fuse
from y2h_ranker import Y2HRanker


HERE = Path(__file__).resolve().parent


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        yield from csv.DictReader(file)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def sha(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def verify(root, ledger, names):
    checks = {name: digest for digest, name in (line.split("  ", 1)
              for line in (root / ledger).read_text(encoding="utf-8-sig").splitlines())}
    for name in names:
        if sha(root / name) != checks[name]:
            raise ValueError(f"Frozen input checksum mismatch: {root / name}")
    return [root / n for n in names]


def import_readonly(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    previous = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.dont_write_bytecode = previous
    return mod


def load_feature_matrix(path, cols, genes):
    table = pd.read_parquet(path, columns=cols)
    if not table.index.is_unique or set(table.index) != set(genes):
        raise ValueError(f"Feature genome differs: {path}")
    return table.reindex(genes).to_numpy(dtype=float, na_value=np.nan)


def check_sources(trait_root, labels, review, feature_root):
    # These links come exclusively from the published v0.5 training roster.
    evidence = trait_root / "height_ranker_v0_1/height_trait_evidence.csv"
    requested = {(gene, ref) for gene, record in labels.items() for ref in record["evidence_ids"].split("|")}
    found = [row for row in read_rows(evidence) if (row["gene_id"], row["evidence_id"]) in requested]
    if {(r["gene_id"], r["evidence_id"]) for r in found} != requested:
        raise ValueError("Could not verify the lineage of all height seed evidence")
    actual = {(r["pmid"], r["study_id"]) for r in found}
    expected = {(p, study) for p, data in review["height_seed_papers"].items() for study in data["studies"]}
    if actual != expected or not all(r["population"] and r["sample_size"] for r in found):
        raise ValueError("Height source set differs from reviewed primary sources")
    geo = list(read_rows(feature_root / "data/metadata/geo_expression_samples.csv"))
    manifest = read_json(feature_root / "manifests/feature_manifest.json")
    ppi = {entry["id"]: entry for entry in manifest["sources_and_gates"]}["GSE160288_Y2H"]
    if {r["source_pmid"] for r in geo} != {review["Han"]["pmid"]} or {r["cultivar"] for r in geo} != {"B73"}:
        raise ValueError("Han expression source differs from reviewed experiment")
    if ppi["group"] != "Han_2022_B73_IntegrativeNetworkMap" or review["Han"]["pmid"] in {p for p, _ in actual}:
        raise ValueError("Unresolved Han PPI provenance or height source collision")
    source_rows = []
    for (pmid, study), count in sorted(Counter((r["pmid"], r["study_id"]) for r in found).items()):
        matching = [r for r in found if r["pmid"] == pmid and r["study_id"] == study]
        source_rows.append({"height_seed_pmid": pmid, "height_seed_study": study, "n_seed_evidence": count,
                            "population_original": matching[0]["population"], "sample_size_original": matching[0]["sample_size"],
                            "seed_publication": review["height_seed_papers"][pmid]["url"],
                            "han_source": review["Han"]["url"], "han_height_decision": review["Han"]["height"],
                            "han_flowering_decision": review["Han"]["flowering"]})
    return source_rows, evidence


def score_trait(name, assets, seeds, reference, expression, config):
    domain, idf = score_domains(assets["model"].kernel, assets["model"].features["domains"], assets["incidence"],
                                assets["weights"], assets["model"].genes, seeds, config)
    walley, n_walley = expression["walley"].score(seeds)
    d = config["decimals"]
    if name == "flowering":
        combo, n_fit = fuse([domain, walley], reference, d)
        return {"F0": domain, "F1": walley, "F2": combo}, {"walley_seeds": n_walley, "fusion_reference": n_fit}
    ppr, steps, error = assets["ppr_module"].rwr(assets["domain_graph"], seeds, assets["old_config"])
    combo, n_fit = fuse([idf, walley], reference, d)
    scores = {"H0": domain, "H0b": ppr, "H1": idf, "H2": walley, "H3": combo}
    meta = {"walley_seeds": n_walley, "H3_reference": n_fit, "ppr_iterations": steps, "ppr_residual": error}
    if "han" in expression:
        scores["H4"], meta["han_seeds"] = expression["han"].score(seeds)
        scores["H5"], meta["y2h_seeds"] = assets["y2h"].score(seeds)
        scores["H6"], meta["H6_reference"] = fuse([idf, walley, scores["H5"]], reference, d)
    return scores, meta


def exact_parity(name, new, legacy, gene):
    requested = {("v05_feature_group", "H0"): ("feature_group", "M0_v04_domain"),
                 ("v05_feature_group", "H0b"): ("feature_group", "M2_domain_RWR"),
                 ("whole_fold", "H0b"): ("global_network", "M2_domain_RWR")} if name == "height" else {
                 ("v05_feature_group", "F0"): ("feature_group", "M0_v04_domain")}
    tested = 0
    for row in new:
        key = (row["scope"], row["method"])
        if key not in requested:
            continue
        old = legacy[(gene, *requested[key])]
        for field, prior in (("rank", "rank"), ("tie_first", "tie_first"), ("tie_last", "tie_last"),
                             ("n_candidates", "candidates_in_pool"), ("n_scored_candidates", "scored_in_pool")):
            if ("" if row[field] is None else str(row[field])) != old[prior]:
                raise ValueError(f"Frozen baseline parity failed for {gene}, {key}, {field}: {row[field]} vs {old[prior]}")
        tested += 1
    return tested


def write_csv(out, name, rows):
    pd.DataFrame(rows).to_csv(out / name, index=False, encoding="utf-8-sig", lineterminator="\n")


def predictions(out, name, trait, genes, scores, seeds, quarantine, config):
    candidate = np.array([g not in seeds and g not in quarantine for g in genes])
    output = {"gene_id": genes, "trait_id": trait["trait_id"], "model_version": config["version"],
              "candidate_status": ["known_seed" if g in seeds else "historical_quarantine" if g in quarantine
                                   else "unlabeled_development_candidate" for g in genes]}
    coverage = []
    for method, values in scores.items():
        scored = np.isfinite(values)
        eligible = np.flatnonzero(scored & candidate)
        order = eligible[np.lexsort((eligible, -values[eligible]))]
        rank = pd.array([pd.NA] * len(genes), dtype="Int64")
        rank[order] = np.arange(1, len(order) + 1)
        output[f"{method}_score"] = values
        output[f"{method}_rank"] = rank
        output[f"{method}_status"] = np.where(scored, "scored", "abstained_missing_or_unreachable")
        coverage.append({"trait": name, "methods": method, "n_genome": len(genes), "scored": int(scored.sum()),
                         "abstained": int((~scored).sum()), "scored_eligible_for_ranking": len(order),
                         "n_zero_scores": int((values == 0).sum())})
    for a, b in config[f"{name}_pairs"]:
        if a not in scores or b not in scores:
            continue
        shared = np.isfinite(scores[a]) & np.isfinite(scores[b])
        coverage.append({"trait": name, "methods": f"{a}__{b}", "n_genome": len(genes),
                         "scored": int(shared.sum()), "abstained": int((~shared).sum()),
                         "scored_eligible_for_ranking": int((shared & candidate).sum()), "n_zero_scores": None})
    write_csv(out, f"{name}_predictions.csv", output)
    return coverage


def run(project, out):
    trait_root = project / "experiments/gene_trait_v1"
    v04, v05, v06 = [trait_root / name for name in ("universal_trait_ranker_v0_4", "network_ranker_v0_5", "feature_enrichment_v0_6")]
    v04_paths = verify(v04, "SHA256SUMS.txt", ["trait_ranker.py", "ranker_config.json", "seed_evidence.csv"])
    v05_paths = verify(v05, "SHA256SUMS.txt", ["network_manifest.json", "heldout_ranks.csv", "random_heldout_ranks.csv",
                                            "network_builder.py", "network_rwr.py", "model_config.json"])
    v06_paths = verify(v06, "manifests/SHA256SUMS.txt", ["data/expression/walley_gene_features.parquet",
        "data/expression/geo_gene_features.parquet", "data/ppi/geo_y2h_adjacency.npz", "data/metadata/geo_expression_samples.csv",
        "data/metadata/b73_gene_order.csv", "data/metadata/walley_verified_groups.csv", "manifests/feature_manifest.json"])
    model = import_readonly("maizegene_v04_adapter", v04 / "trait_ranker.py").TraitRanker(project)
    network_builder = import_readonly("network_builder", v05 / "network_builder.py")
    ppr_module = import_readonly("maizegene_v05_ppr", v05 / "network_rwr.py")
    legacy_manifest = read_json(v05 / "network_manifest.json")
    config, review = read_json(HERE / "model_config.json"), read_json(HERE / "source_review.json")
    old_config = read_json(v05 / "model_config.json")
    if (config["top_k"], config["random"]["first_seed"], config["random"]["replicates"]) != (
            old_config["top_k"], old_config["random_seed_start"], old_config["random_replicates"]):
        raise ValueError("Evaluation thresholds or random rules changed since v0.5")
    genes = model.genes
    if len(genes) != 44303 or list(genes) != sorted(genes) or tuple(r["gene_id"] for r in read_rows(
            v06 / "data/metadata/b73_gene_order.csv")) != genes:
        raise ValueError("B73 v5 gene axes disagree")
    domain_sources = [project / "data/maizegdb" / n for n in ("relationships/edges_gene_domain.csv", "core/nodes_protein_domain.csv")]
    for path in domain_sources:
        if sha(path) != legacy_manifest["inputs_sha256"][str(path)]:
            raise ValueError("Raw Domain source changed since v0.5")
    incidence, weights, graph, domains, df = load_domain(genes, model.features, *domain_sources, read_rows, network_builder)
    source_rows, evidence = check_sources(trait_root, legacy_manifest["traits"]["height"]["seeds"], review, v06)
    geo_columns = {f"tpm_{r['column_id']}" for r in read_rows(v06 / "data/metadata/geo_expression_samples.csv")
                   if r["height_context"] == "True"}
    if set(config["height_han"]) != geo_columns:
        raise ValueError("Han height tissue selection does not match verified annotations")
    walley_groups = {f"fpkm_median_{r['group_id']}" for r in read_rows(v06 / "data/metadata/walley_verified_groups.csv")}
    if not (set(config["height_walley"]) | set(config["flowering_walley"])) <= walley_groups:
        raise ValueError("Unverified Walley columns")
    assets = {"model": model, "incidence": incidence, "weights": weights, "domain_graph": graph,
              "ppr_module": ppr_module, "old_config": old_config,
              "y2h": Y2HRanker(v06 / "data/ppi/geo_y2h_adjacency.npz", len(genes))}
    old = {(r["heldout_gene_id"], r["scope"], r["method"]): r for r in read_rows(v05 / "heldout_ranks.csv")
           if r["method"] in {"M0_v04_domain", "M2_domain_RWR"}}
    random = np.array([np.random.Generator(np.random.PCG64(seed)).permutation(len(genes))
                       for seed in range(config["random"]["first_seed"], config["random"]["first_seed"] + config["random"]["replicates"])],
                      dtype=np.int32)
    archived_random = {(r["heldout_gene_id"], r["scope"], int(r["seed"])): int(r["rank"])
                       for r in read_rows(v05 / "random_heldout_ranks.csv")
                       if r["scope"] in {"feature_group", "global_network"}}
    if out.is_relative_to(project) and not out.is_relative_to(trait_root / HERE.name):
        raise ValueError("Formal output must stay in the new v0.6.1 directory")
    out.mkdir(parents=True, exist_ok=False)
    write_csv(out, "source_independence.csv", source_rows)
    write_csv(out, "domain_idf.csv", [{"domain": n, "document_frequency": int(f), "idf": float(w)}
                                      for n, f, w in zip(domains, df, weights)])
    all_rows, all_pairs, all_draws, cover, fold_stats = [], [], [], [], []
    baseline_checks = random_checks = 0
    feature_groups = np.array([model.static_strata[g] for g in genes])
    for name, record in legacy_manifest["traits"].items():
        trait = record["definition"]
        labels, quarantine = record["seeds"], set(record["historical_exclusions"])
        seeds = model.validate_genes(labels, name)
        if len(seeds) != {"height": 29, "flowering": 10}[name] or set(seeds) & quarantine:
            raise ValueError("Frozen fold identity mismatch")
        if name == "flowering" and set(seeds) != {r["gene_id"] for r in read_rows(v04 / "seed_evidence.csv")}:
            raise ValueError("Published flowering crosswalk changed")
        excluded = set(seeds) | quarantine
        reference = np.array([g not in excluded for g in genes])
        source = v06 / "data/expression"
        expression = {"walley": ExpressionRanker(load_feature_matrix(
            source / "walley_gene_features.parquet", config[f"{name}_walley"], genes), reference)}
        if name == "height" and review["Han"]["height"] == "admit_for_development_distinct_measurement_source":
            expression["han"] = ExpressionRanker(load_feature_matrix(
                source / "geo_gene_features.parquet", config["height_han"], genes), reference)
        for gene in seeds:
            fold = old[(gene, "feature_group", "M0_v04_domain")]
            training = model.validate_genes(fold["training_gene_ids"].split("|"), "frozen train")
            if set(training) != set(seeds) - {gene}:
                raise ValueError("Held-out gene or alias entered training")
            ti = np.array([model.position[g] for g in training])
            target = model.position[gene]
            pool = np.sort(np.r_[np.flatnonzero(reference), target])
            if len(pool) != int(fold["whole_fold_candidate_count"]):
                raise ValueError("Candidate pool differs from frozen v0.5")
            gp = pool[feature_groups[pool] == fold["coverage_group"]]
            scores, meta = score_trait(name, assets, ti, reference, expression, config)
            rows, pairs, draws = collect(name, fold, genes, scores, pool, gp, target, config, random, feature_groups)
            baseline_checks += exact_parity(name, rows, old, gene)
            for _, scope, _, _, values in draws[:2]:
                archive_scope = "global_network" if scope == "whole_fold" else "feature_group"
                for j, value in enumerate(values):
                    if value != archived_random[(gene, archive_scope, config["random"]["first_seed"] + j)]:
                        raise ValueError("Random baseline parity failed")
                    random_checks += 1
            all_rows.extend(rows)
            all_pairs.extend(pairs)
            all_draws.extend(draws)
            fold_stats.append({"trait": name, "heldout_gene_id": gene, **meta})
            print(f"{name} {gene}", flush=True)
        scores, _ = score_trait(name, assets, np.array([model.position[g] for g in seeds]), reference, expression, config)
        cover.extend(predictions(out, name, trait, genes, scores, labels, quarantine, config))
    if baseline_checks != 97 or random_checks != 7800:
        raise ValueError("Incomplete frozen parity checks")
    write_csv(out, "comparison_metrics.csv", summarize(all_rows, config))
    write_csv(out, "heldout_ranks.csv", all_rows)
    write_csv(out, "paired_rank_changes.csv", all_pairs)
    write_csv(out, "ablation_results.csv", paired_summary(all_pairs))
    write_csv(out, "modality_coverage.csv", cover)
    write_csv(out, "random_baseline_distribution.csv", random_summary(all_draws, config))
    write_csv(out, "fold_diagnostics.csv", fold_stats)
    inputs = [*v04_paths, *v05_paths, *v06_paths, *domain_sources, evidence, model.feature_path,
              model.kernel_path, model.base_config_path]
    manifest = {"config": config, "source_review": review, "scope": "exploratory_development",
                "input_sha256": {str(p): sha(p) for p in inputs}, "n_genes": len(genes),
                "n_folds": len(fold_stats), "baseline_parity_checks": baseline_checks,
                "random_parity_checks": random_checks,
                "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                            "pandas": pd.__version__, "scipy": scipy.__version__}}
    (out / "input_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    release_sources = ("run.py", "domain_weighted.py", "expression_ranker.py", "y2h_ranker.py", "fusion.py",
                       "evaluate.py", "model_config.json", "source_review.json", "README.md", "report_results.py",
                       "verify_results.py", "scientific_decision.md")
    for name in release_sources:
        shutil.copy2(HERE / name, out / name)
    print("Frozen baseline parity:", baseline_checks, "random ranks:", random_checks, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path(r"D:\cyq\maizeGene"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    run(args.project.resolve(), args.output.resolve())
