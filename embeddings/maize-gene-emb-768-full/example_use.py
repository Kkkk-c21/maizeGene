# -*- coding: utf-8 -*-
"""玉米基因 768 维 embedding 用法示例 (numpy, 纯本地, 零依赖)"""
import numpy as np, os

BASE = os.path.dirname(os.path.abspath(__file__))
emb = np.load(os.path.join(BASE, "maize_gene_emb.npy"))          # (44303, 768) float32
ids = open(os.path.join(BASE, "maize_gene_ids.txt"), encoding="utf-8").read().splitlines()
print("matrix:", emb.shape, "ids:", len(ids))

# 向量已由 embeddinggemma-300m 产出; 新查询需用同一模型(768维)编码后比对:
#   POST http://<host>:18084/v1/embeddings  {"input": "...", "model": "embeddinggemma-300m"}
def search(qvec, k=5):
    q = np.asarray(qvec, dtype=np.float32)
    q = q / (np.linalg.norm(q) + 1e-9)
    m = emb / (np.linalg.norm(emb, axis=1, keepdims=True) + 1e-9)
    sim = m @ q
    idx = np.argsort(-sim)[:k]
    return [(ids[i], float(sim[i])) for i in idx]

# 示例: 用库里第一条当查询, 看能不能召回自己
if __name__ == "__main__":
    print(search(emb[0], 5))
