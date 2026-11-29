"""Record the v1.2 model freeze before any new validation-label work."""
from datetime import datetime,timezone
import json

from build_features import ROOT,digest,read_json,require


def main():
    target=ROOT/"freeze"
    target.mkdir(exist_ok=False)
    verify=read_json(ROOT/"audit/prediction_verification.json")
    require(verify["all_44303_genes_verified"],"Prediction verification absent")
    files=[]
    for directory in ("src","config","models","predictions","evaluation","audit"):
        files.extend(p for p in (ROOT/directory).rglob("*") if p.is_file() and p.suffix!=".pyc"
                     and "__pycache__" not in p.parts)
    hashes={p.relative_to(ROOT).as_posix():digest(p) for p in sorted(files)}
    with (target/"SHA256SUMS").open("x",encoding="ascii",newline="\n") as f:
        for name,value in hashes.items():
            f.write(f"{value}  {name}\n")
    with (target/"prediction_freeze.json").open("x",encoding="utf-8",newline="\n") as f:
        json.dump({"state":"development_model_and_predictions_frozen",
                   "frozen_at_utc":datetime.now(timezone.utc).isoformat(),
                   "label_tier":"filtered_snapshot_proxy","final_external_evaluation_performed":False,
                   "custody_state":"external independent custodian has not been appointed",
                   "sha256sums_sha256":digest(target/"SHA256SUMS"),
                   "files_sha256":hashes},f,indent=2,sort_keys=True)
        f.write("\n")
    require(all(digest(ROOT/name)==value for name,value in hashes.items()),"Freeze checksum verification failed")
    print("Frozen and verified",len(hashes),"files",flush=True)


if __name__=="__main__":
    main()

