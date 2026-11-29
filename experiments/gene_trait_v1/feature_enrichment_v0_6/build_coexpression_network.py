"""Gate coexpression on repeated independent libraries within comparable strata."""

from collections import defaultdict

from common import write_csv


def audit_coexpression(samples, output):
    strata = defaultdict(list)
    for row in samples:
        strata[(row["tissue"], row["stage"], row["cultivar"], row["treatment"], row["platform"])].append(row)
    result = []
    for (tissue, stage, cultivar, treatment, platform), rows in sorted(strata.items()):
        independent = {row["biological_replicate_id"] for row in rows if row["biological_replicate_id"]}
        result.append({"tissue": tissue, "stage": stage, "cultivar": cultivar, "treatment": treatment,
                       "platform": platform, "gsm_count": len(rows), "verified_independent_replicates": len(independent),
                       "batch_identifiers": ";".join(sorted({r["batch"] for r in rows if r["batch"]})),
                       "status": "insufficient_independent_libraries_and_batch_metadata"})
    write_csv(output / "data/coexpression/sample_strata_gate.csv", result)
    return {"n_strata": len(strata), "max_reported_libraries_per_stratum": max(map(len, strata.values())),
            "eligible_strata": 0, "constructed_edges": 0, "model_feature_allowed": False}
