
import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CODE = ("common.py", "prepare.py", "rank.py", "evaluate.py")
CONFIG = "ranker_config.json"
REVIEW = "source_review.json"
LOCK = "final_test_lock.json"
PLAN = "frozen_rank_request.json"
PRED = "predictions_before_evaluation.csv"
CHECKSUM = "predictions_before_evaluation.sha256"
TEST = "sealed_test/final_test_labels.csv"
BASELINES = ("domain", "ortholog", "pan", "fusion", "random")
MODALITIES = BASELINES[:3]

def rows(path, delim=","):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter=delim)

def write_rows(path, data):
    it = iter(data)
    first = next(it)
    with Path(path).open("x", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(first), lineterminator="\n")
        writer.writeheader()
        writer.writerow(first)
        writer.writerows(it)

def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))

def write_json(path, obj):
    with Path(path).open("x", encoding="utf-8", newline="\n") as f:
        json.dump(obj, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")

def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def check(path, expected):
    if sha(path) != expected:
        raise ValueError(f"SHA256 mismatch: {path}")

def unique(seq):
    return sorted(set(v for v in seq if v))

def bar(seq):
    return "|".join(unique(seq))

def values(s):
    return set(s.split("|")) - {""}

def truth(s):
    return str(s).lower() == "true"

def metadata(path):
    path = Path(path).resolve()
    return {"path":str(path), "sha256":sha(path), "bytes":path.stat().st_size}

def verify_code(lock):
    for name, fingerprint in lock["code"].items():
        check(HERE/name, fingerprint)

def verified_lock(run):
    lock = read_json(run/LOCK)
    verify_code(lock)
    for name, fingerprint in lock["run_files"].items():
        check(run/name, fingerprint)
    return lock
