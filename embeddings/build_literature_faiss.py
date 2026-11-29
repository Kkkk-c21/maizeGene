import csv
import json
import os
from pathlib import Path

import faiss
import numpy as np

ROOT = Path(r"D:\cyq\maizeGene\embeddings\literature-full-v1")
OUT = ROOT / "faiss"
OUT.mkdir(exist_ok=True)

files = sorted(ROOT.glob("batch_*.npz"))
assert len(files) == 718, f"Expected 718 batches, found {len(files)}"

index = faiss.IndexFlatIP(768)
seen = set()
total = 0

metadata_tmp = OUT / "papers_index.csv.tmp"
index_tmp = OUT / "index.faiss.tmp"

with open(metadata_tmp, "w", newline="", encoding="utf-8-sig") as f:
    writer = csv.writer(f)
    writer.writerow([
        "row_id", "source_record_key", "title",
        "doi", "pmid", "text_sha256"
    ])

    for i, path in enumerate(files):
        assert path.name == f"batch_{i:05d}.npz"

        with np.load(path, allow_pickle=False) as data:
            vectors = np.ascontiguousarray(
                data["vectors"], dtype=np.float32
            )
            ids = data["ids"].tolist()
            titles = data["titles"].tolist()
            dois = data["dois"].tolist()
            pmids = data["pmids"].tolist()
            hashes = data["hashes"].tolist()

        n = len(ids)
        expected = 67 if i == 717 else 100

        assert vectors.shape == (expected, 768)
        assert all(len(x) == n for x in [titles, dois, pmids, hashes])
        assert np.isfinite(vectors).all()
        assert np.allclose(
            np.linalg.norm(vectors, axis=1), 1.0, atol=1e-4
        )

        for j in range(n):
            key = ids[j]
            assert key and key not in seen
            seen.add(key)
            writer.writerow([
                total + j, key, titles[j],
                dois[j], pmids[j], hashes[j]
            ])

        index.add(vectors)
        total += n

        if (i + 1) % 100 == 0:
            print(f"Indexed: {total}/71767", flush=True)

assert total == 71767
assert index.ntotal == total

faiss.write_index(index, str(index_tmp))
os.replace(index_tmp, OUT / "index.faiss")
os.replace(metadata_tmp, OUT / "papers_index.csv")

manifest = {
    "index_type": "IndexFlatIP",
    "distance": "inner_product_on_l2_normalized_vectors",
    "documents": total,
    "dimensions": 768,
    "metadata": "papers_index.csv",
    "index": "index.faiss",
    "source_manifest": json.loads(
        (ROOT / "manifest.json").read_text(encoding="utf-8")
    )
}

(OUT / "manifest.json").write_text(
    json.dumps(manifest, indent=2, ensure_ascii=False),
    encoding="utf-8"
)

# Independent index reload check
loaded = faiss.read_index(str(OUT / "index.faiss"))
assert loaded.ntotal == 71767
assert loaded.d == 768

print("FAISS BUILD SUCCESS")
print("Documents:", loaded.ntotal)
print("Dimensions:", loaded.d)
print("Output:", OUT)
