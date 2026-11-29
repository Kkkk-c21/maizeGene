import os, json, time, hashlib, urllib.request
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(r"D:\cyq\maizeGene\embeddings")
OUT = ROOT / "literature-full-v1"
OUT.mkdir(parents=True, exist_ok=True)

MODEL = ROOT / "maize-gene-emb-768-full" / "embeddinggemma-300m-qat-Q8_0.gguf"
API = "http://127.0.0.1:18084/v1/embeddings"
SOURCE = Path(os.environ["MAIZE_PAPERS"])
BATCH = 100
MAX_CHARS = 1100

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

assert sha256(MODEL).upper() == (
    "6FA0C02A9C302BE6F977521D399B4DE3A46310A4F2621EE0063747881B673F67"
)

manifest = {
    "model": "embeddinggemma-300m",
    "model_sha256": sha256(MODEL),
    "source_sha256": sha256(SOURCE),
    "dimensions": 768,
    "pooling": "mean",
    "max_chars": MAX_CHARS,
    "aggregation": "character_length_weighted_mean_l2",
    "batch_size": BATCH,
    "version": 1
}

manifest_path = OUT / "manifest.json"
if manifest_path.exists():
    assert json.loads(manifest_path.read_text(encoding="utf-8")) == manifest, (
        "Manifest mismatch: source or configuration changed"
    )
else:
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

columns = [
    "source_record_key", "title", "doi", "pmid",
    "embedding_text", "screen_decision", "is_duplicate_representative"
]
papers, seen = [], set()

for chunk in pd.read_csv(
    SOURCE, usecols=columns, dtype=str,
    keep_default_na=False, chunksize=3000
):
    for p in chunk.to_dict("records"):
        key = p["source_record_key"].strip()
        if p["screen_decision"].strip() != "\u4fdd\u7559":
            continue
        if p["is_duplicate_representative"].strip() != "1":
            continue
        if not key or not p["embedding_text"].strip() or key in seen:
            continue
        seen.add(key)
        papers.append(p)

print("Eligible:", len(papers), flush=True)
assert len(papers) == 71767

# Reuse matching vectors from the completed pilot.
pilot_vectors = {}
pilot_dir = ROOT / "literature-pilot-100"
if (pilot_dir / "vectors.npy").exists():
    pm = json.loads((pilot_dir / "manifest.json").read_text(encoding="utf-8"))
    if (pm.get("model_sha256", "").lower() == manifest["model_sha256"]
        and pm.get("max_chars") == MAX_CHARS
        and pm.get("pooling") == "mean"):
        pv = np.load(pilot_dir / "vectors.npy", allow_pickle=False)
        meta = json.loads((pilot_dir / "metadata.json").read_text(encoding="utf-8"))
        assert len(pv) == len(meta)
        for v, m in zip(pv, meta):
            pilot_vectors[(m["source_record_key"], m["text_sha256"])] = v
print("Reusable pilot vectors:", len(pilot_vectors), flush=True)

def embed(text):
    payload = json.dumps({
        "model": "embeddinggemma-300m",
        "input": text
    }).encode("utf-8")

    for attempt in range(3):
        try:
            req = urllib.request.Request(
                API, data=payload,
                headers={"Content-Type": "application/json"}
            )
            with urllib.request.urlopen(req, timeout=120) as r:
                response = json.load(r)
            v = np.asarray(response["data"][0]["embedding"], dtype=np.float32)
            assert v.shape == (768,) and np.isfinite(v).all()
            return v
        except Exception as exc:
            if attempt == 2:
                print("FAILED CHUNK LENGTH:", len(text), flush=True)
                print("FAILED CHUNK PREVIEW:", repr(text[:200]), flush=True)
                if hasattr(exc, "read"):
                    print("SERVER ERROR:", exc.read().decode("utf-8", "replace")[:1000], flush=True)
                raise
            time.sleep(2 * (attempt + 1))

def encode_document(content):
    chunks = [content[i:i+MAX_CHARS] for i in range(0, len(content), MAX_CHARS)]
    v = np.stack([embed(c) for c in chunks])
    w = np.array([len(c) for c in chunks], dtype=np.float32)
    result = np.average(v, axis=0, weights=w).astype(np.float32)
    norm = np.linalg.norm(result)
    assert np.isfinite(norm) and norm > 0
    return result / norm

reused = 0
for start in range(0, len(papers), BATCH):
    subset = papers[start:start+BATCH]
    target = OUT / f"batch_{start//BATCH:05d}.npz"

    ids = [p["source_record_key"] for p in subset]
    hashes = [
        hashlib.sha256(p["embedding_text"].strip().encode("utf-8")).hexdigest()
        for p in subset
    ]

    if target.exists():
        with np.load(target, allow_pickle=False) as saved:
            assert saved["vectors"].shape == (len(subset), 768)
            assert saved["ids"].tolist() == ids
            assert saved["hashes"].tolist() == hashes
            assert np.isfinite(saved["vectors"]).all()
        continue

    vectors = []
    for p, h in zip(subset, hashes):
        key = (p["source_record_key"], h)
        if key in pilot_vectors:
            v = np.asarray(pilot_vectors[key], dtype=np.float32)
            reused += 1
        else:
            print("ENCODING PAPER:", start + len(vectors) + 1, p["source_record_key"], flush=True)
            v = encode_document(p["embedding_text"].strip())
        assert v.shape == (768,) and np.isfinite(v).all()
        vectors.append(v)

    tmp = target.with_suffix(".partial")
    with open(tmp, "wb") as f:
        np.savez_compressed(
            f,
            vectors=np.stack(vectors).astype(np.float32),
            ids=np.asarray(ids),
            hashes=np.asarray(hashes),
            titles=np.asarray([p["title"] for p in subset]),
            dois=np.asarray([p["doi"] for p in subset]),
            pmids=np.asarray([p["pmid"] for p in subset])
        )
    os.replace(tmp, target)

    print(f"Saved: {min(start+BATCH, len(papers))}/{len(papers)}", flush=True)

print("SUCCESS")
print("Total:", len(papers))
print("Pilot vectors reused:", reused)
print("Output:", OUT)
