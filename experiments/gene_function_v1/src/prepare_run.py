
import argparse
from pathlib import Path

from audit_data import audit
from build_features import build
from common import require, write_json
from make_split import split
from prepare_labels import prepare


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--ontology", type=Path, required=True)
    parser.add_argument("--roadmap", type=Path)
    parser.add_argument("--verified-go", type=Path)
    parser.add_argument("--allow-snapshot-proxy", action="store_true")
    parser.add_argument("--run", type=Path, required=True)
    args = parser.parse_args()
    require(args.verified_go or args.allow_snapshot_proxy,
            "Provide experimental annotations or explicitly enable the snapshot proxy")
    run = args.run.resolve()
    run.mkdir(parents=True, exist_ok=False)
    for name in ("data", "splits", "sealed_test", "models", "results", "reports"):
        (run / name).mkdir()
    paths, genes = audit(args.project.resolve(), args.ontology.resolve(), run,
                         args.roadmap, args.verified_go)
    print(f"Audited {len(genes)} B73 v5 gene IDs and {len(paths)} input files.", flush=True)
    features, feature_audit = build(paths, genes, run)
    print(f"Built independent feature tables. Coverage {feature_audit['coverage']}.", flush=True)
    labels, label_audit, graph = prepare(paths, genes, features, run)
    print(f"Prepared {label_audit['eligible_pairs']} {label_audit['target_tier']} pairs.", flush=True)
    split_manifest = split(labels, graph, run, label_audit)
    write_json(run / "data/preparation_complete.json", {"gene_counts": split_manifest["gene_counts"]})
    print(f"Sealed gene-level holdout: {split_manifest['gene_counts']}.", flush=True)


if __name__ == "__main__":
    main()
