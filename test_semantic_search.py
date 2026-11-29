
import json
import os
import urllib.request
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
DATA = BASE / "embeddings" / "maize-gene-emb-768-full"
EMBEDDING_API_URL = os.getenv(
    "EMBEDDING_API_URL",
    "http://127.0.0.1:18084/v1/embeddings",
)

# 加载现有基因向量及对应ID
emb = np.load(DATA / "maize_gene_emb.npy")
ids = (DATA / "maize_gene_ids.txt").read_text(encoding="utf-8").splitlines()

# 向本地Embedding服务发送自然语言问题
query = "哪些玉米基因可能参与干旱响应？"
payload = json.dumps({
    "input": query,
    "model": "embeddinggemma-300m"
}).encode("utf-8")

request = urllib.request.Request(
    EMBEDDING_API_URL,
    data=payload,
    headers={"Content-Type": "application/json"},
    method="POST"
)

with urllib.request.urlopen(request, timeout=60) as response:
    result = json.load(response)

q = np.asarray(result["data"][0]["embedding"], dtype=np.float32)

# 计算余弦相似度
q = q / (np.linalg.norm(q) + 1e-9)
m = emb / (np.linalg.norm(emb, axis=1, keepdims=True) + 1e-9)

scores = m @ q
top_indices = np.argsort(-scores)[:5]

print("问题：", query)
print("向量维度：", len(q))
print("Top 5候选基因：")

for i in top_indices:
    print(ids[i], round(float(scores[i]), 6))
