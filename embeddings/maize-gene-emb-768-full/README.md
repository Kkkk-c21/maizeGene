# 玉米基因 768 维 embedding 使用包

## 内容
- maize_gene_emb.npy        (44303 x 768) float32 向量矩阵
- maize_gene_ids.txt         44303 行 gene_id, 与矩阵逐行对齐
- embeddinggemma-300m-qat-Q8_0.gguf   产出该向量的模型
- manifest.json              模型/维度/构建参数
- example_use.py             加载+检索示例(零依赖)

## 关键: 查询向量必须用同一个模型(768 维)编码, 否则空间对不上
可用 llama.cpp 起本地服务:
  llama-server -m embeddinggemma-300m-qat-Q8_0.gguf --embedding --port 18084
调用:
  POST http://127.0.0.1:18084/v1/embeddings
  {"input": "your text", "model": "embeddinggemma-300m"}
后端和测试脚本默认使用该地址；需要更换服务地址时可设置环境变量 `EMBEDDING_API_URL`。
注意: pooling/分块要和构建时一致(chunking=length_weighted_mean_l2, maxChars=1100)
