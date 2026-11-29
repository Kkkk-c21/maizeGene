"""Query frozen v1.2 ranked exports without recomputing scores."""
import argparse
import pandas as pd
from build_features import ROOT,load_config


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    target=parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--gene")
    target.add_argument("--go")
    parser.add_argument("--top",type=int,default=5,choices=range(1,21))
    args=parser.parse_args()
    cfg,_=load_config()
    out=ROOT/"predictions"
    if args.gene:
        status=pd.read_parquet(out/"genome_branch_status.parquet")
        rows=status[status.gene_id.eq(args.gene)]
        if rows.empty:
            parser.error("Unknown canonical B73 v5 gene ID")
        predictions=[pd.read_parquet(out/f"{b}_gene_to_go_top20.parquet") for b in cfg["branches"]]
        data=pd.concat(predictions)
        result=data[data.gene_id.eq(args.gene)&data["rank"].le(args.top)]
    else:
        predictions=[pd.read_parquet(out/f"{b}_go_to_gene_top100_by_group.parquet") for b in cfg["branches"]]
        data=pd.concat(predictions)
        matched=data[data.GO_id.eq(args.go.upper())]
        if matched.empty:
            parser.error("GO term is outside exported positive-score support")
        result=matched[matched["rank"].le(args.top)]
        rows=matched[["namespace","coverage_group"]].drop_duplicates()
    import json
    print(json.dumps({"status":json.loads(rows.to_json(orient="records")),
                      "candidates":json.loads(result.to_json(orient="records"))},ensure_ascii=True))


if __name__=="__main__":
    main()

