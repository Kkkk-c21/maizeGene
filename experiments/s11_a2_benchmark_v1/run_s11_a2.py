import sys
import json
import csv
import re
from pathlib import Path
from hashlib import sha256

import numpy as np

O = Path(__file__).resolve().parent
V = O.parent / "rag_multitrait_optimization_v2"
R = O.parent / "relaxed_evidence_benchmark_v1"
D = O.parent / "maize_multitrait_v0_3"

sys.path.insert(0, str(V))
sys.path.insert(0, str(R))

from prepare_v2 import old, read, json_in, arms, refs
from evaluate_v2 import GOBranch, Network, cutstats, fuse, go_rr
from run_relaxed import phrase, norm

K = (50, 100, 500, 1000)

def save(name, rows):
    rows = list(rows)
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with (O / name).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)

# Frozen evaluation folds
archived = {
    (r["trait"], r["fold"], r["method"]): r
    for r in read(R / "per_fold_metrics.csv")
    if r["group"] == "M2"
    and r["space"] == "frozen_full"
    and r["status"] == "COMPUTED"
}

keys = {
    (t, f) for t, f, m in archived
    if m == "S11_cached_core_INM_RRF"
}

folds = [
    f for f in json_in(V / "frozen_protocol_folds.json")
    if f["cohort"] == "v03_source_grouped_exploratory"
    and (f["trait"], f["fold"]) in keys
]

assert len(folds) == 92

# Existing biological data
db = [
    json.loads(line)
    for line in (V / "gene_chunk_recipes.jsonl").open(encoding="utf-8")
]

genes = np.array([r["gene"] for r in db])
gi = {g: i for i, g in enumerate(genes)}

assert len(gi) == 44303

registry = {
    r["trait_id"]: r
    for r in read(D / "trait_registry.csv")
}

labels = {
    (r["trait_id"], r["gene_id_v5"]): r
    for r in read(D / "gene_trait_functional_labels.csv")
}

cross = {
    r["gene_id_v5"]: r["gene_id_original"]
    for r in read(old.COMMON)
}

common = np.isin(genes, list(cross))
net = Network(cross)
targets = np.array([net.v5[g] for g in genes[common]])

# Original GO branch
go = GOBranch(set().union(*(set(f["train"]) for f in folds)))

# Existing TBN distance cache
ck = json_in(R / "cache/tbn_checkpoint.json")
assert ck["done"] == len(ck["genes"])

dist = np.load(R / "cache/tbn_radius2.npy", mmap_mode="r")
tix = {g: i for i, g in enumerate(ck["genes"])}

# Existing embedding caches
lex = {
    s: i for i, s in enumerate(
        json_in(V / "encoding_vocabulary.json")
    )
}

vec = np.load(V / "vectors.npy", mmap_mode="r")
cv = np.load(V / "S11_context_vectors.npy", mmap_mode="r")

cx = {
    tuple(v): i for i, v in enumerate(
        json_in(V / "S11_contexts.json")
    )
}

queries = json_in(V / "query_provenance.json")["queries"]

def network(train, trait):
    result = np.full(len(genes), np.nan)
    seeds = [g for g in train if g in cross]

    if not seeds:
        return result

    if trait != "tassel_branch_number":
        nodes = np.array([net.v5[g] for g in seeds])
        signal = np.asarray(
            net.graph[:, nodes] @ net.inv[nodes]
        ).ravel()

        result[common] = (
            net.inv[targets] * signal[targets] / len(seeds)
        )
    else:
        direct = np.zeros(len(targets), dtype=np.int64)
        two = direct.copy()

        for g in seeds:
            row = dist[tix[g], targets]
            direct += row == 1
            two += row == 2

        result[common] = direct + .01 * two

    return result

metrics = []
positives = []

print("READY: 92 folds", flush=True)

for number, f in enumerate(folds, 1):
    trait = f["trait"]
    test = set(f["test"])
    blocked = set(f.get("source_keys", []))

    for g in test:
        if (trait, g) in labels:
            blocked |= refs(labels[trait, g])

    base = np.ones(len(genes), dtype=bool)
    base[[gi[g] for g in f["train"]]] = False

    assert sha256(
        "\n".join(sorted(genes[base])).encode()
    ).hexdigest() == f["candidate_hash"]

    q = vec[lex[queries[trait]["Q0"][0]]]
    score = vec @ q
    late = cv @ q

    patterns = phrase(trait, registry[trait]["trait_name_en"])
    sem = np.full(len(genes), np.nan)

    # Reproduce the previous M2 semantic branch
    for i, r in enumerate(db):
        atoms = [
            x["text"] for x in r["strict"]
            if not (
                f["mask_expr"]
                and x["source"] == "expression"
            )
        ]

        ss = [
            t for t, s in arms(
                r, "strict", f["mask_expr"]
            )["S7"]
        ]

        core = late[cx[tuple(atoms)]] if ss else 0.0

        kept = []

        for x in r["extra"]:
            if x["source"] in (
                "experimental_label",
                "genetic_association"
            ):
                continue

            text = x["text"]
            pmids = {
                "pmid:" + v
                for v in re.findall(r"PMID:(\d+)", text)
            }

            if pmids & blocked:
                continue

            if r["gene"] in test and any(
                p and p in norm(text) for p in patterns
            ):
                continue

            kept.append(text)

        m = len(kept)

        if len(ss) + m:
            b = sum(float(score[lex[t]]) for t in kept)

            sem[i] = (
                float(core) * len(atoms) + b
            ) / (len(atoms) + m)

    ids = genes[base]
    s11 = sem[base]
    ns = network(f["train"], trait)[base]

    # Restore the original A2 GO calculation
    goe, gos, _ = go.score(f["train"], f["test"], ids)

    gfn = (
        .5 * go_rr(goe, True)
        + .5 * go_rr(gos, True)
    )

    a2 = fuse(s11, gfn, True)

    methods = {
        "GO_only": gfn,
        "INM": ns,
        "S11_cached_core": s11,
        "S11_GO": a2,
        "S11_cached_core_INM_RRF": fuse(s11, ns),
        "S11_GO_INM": fuse(a2, ns)
    }

    for name, z in methods.items():
        stats, ranks = cutstats(
            z, ids, f["test"], f["original_n"]
        )

        key = (trait, f["fold"], name)

        # Check the old branches against archived results
        if name in (
            "INM",
            "S11_cached_core",
            "S11_cached_core_INM_RRF"
        ):
            assert key in archived, key
            previous = archived[key]

            for k in K:
                field = f"Recall@{k}"
                assert np.isclose(
                    stats[field],
                    float(previous[field]),
                    atol=1e-12
                ), (key, field)

            assert np.isclose(
                stats["MRR"],
                float(previous["MRR"]),
                atol=1e-11
            ), key

        meta = dict(
            trait=trait,
            fold=f["fold"],
            method=name
        )

        metrics.append(meta | stats)

        positives.extend(
            meta | dict(
                gene_id_v5=g,
                rank_min=lo,
                rank_max=hi
            )
            for g, lo, hi in ranks
        )

    if number % 10 == 0 or number == 92:
        print("FOLDS", number, "/ 92", flush=True)

save("per_fold_metrics.csv", metrics)
save("positive_rank_bounds.csv", positives)

def summarize(rows):
    result = []

    for name in dict.fromkeys(r["method"] for r in rows):
        group = [r for r in rows if r["method"] == name]
        total = sum(int(r["test_n"]) for r in group)

        rec = dict(
            method=name,
            folds=len(group),
            positive_occurrences=total
        )

        for k in K:
            rec[f"Recall@{k}"] = round(
                100 * sum(
                    float(r[f"expected_hits@{k}"])
                    for r in group
                ) / total, 4
            )

        rec["MRR"] = sum(
            float(r["MRR"]) * int(r["test_n"])
            for r in group
        ) / total

        result.append(rec)

    return result

summary = summarize(metrics)
save("model_comparison.csv", summary)

trait_rows = []

for trait in sorted({r["trait"] for r in metrics}):
    trait_rows.extend(
        dict(trait=trait) | r
        for r in summarize(
            [x for x in metrics if x["trait"] == trait]
        )
    )

save("per_trait_metrics.csv", trait_rows)

print("BASELINE_REPRODUCTION_PASS", flush=True)
print("COMPLETE:", len(metrics), "records", flush=True)

for row in summary:
    print(row, flush=True)
