# 数据与方法来源

INM网络：GSE199932，https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199932 。原INM论文：https://doi.org/10.1038/s41588-022-01262-1 。lowconf完整二值无向去自环CSR沿用kernel_development_INM_v1缓存，没有重建。

TBN：QTG-Miner，https://doi.org/10.1038/s41467-023-41022-1 ，原作者仓库https://github.com/hanlinqian/TBNnetwork 。固定提交、6个原始文件URL/字节数/SHA256见tassel_branch_number_INM_v1/audit/official_source_receipt.json。作者57列距离矩阵与既有全网络节点集合完全相同，3个源节点完整BFS列核对通过，全部输出分数重算最大误差1.07e-14。

标签：作者原始57阳性+63对照，全部在网内、无重复。63对照是否经过实验排除TBN功能未核实。未将全基因组背景作为训练阴性。TBN标签逐基因原始研究引用缺失，不能证明与检索文献独立。

映射：复用用户MaizeMine原始导出所建立的全局双向一对一且无跨来源冲突lookup。当前网络完整映射25289个；TBN最终新候选排除120个建模标签，其中112有v5，因此新候选25177个。原始v4、映射来源保留，5669个未解决候选单列。

TBN新增评价：固定100轮80/20分层留出，46阳性+50对照训练，11阳性+13对照测试。每轮排除96个训练标签，候选30870；测试全部保留。SD仅使用46个训练阳性距离列。LR仅SD与log1p度数两特征，训练内3折选L2的C，内层重构种子列，训练内标准化。Recall使用边界并列的期望命中；另保存ID固定破并列的实际命中。AP是已知阳性检索AP，不是真实基因组Precision。

RAG：既有44303×768 EmbeddingGemma向量和71767篇FAISS仅只读复用，固定TBN五短语合并为一次兼容查询；临时本机CPU编码器已退出。GO/InterPro BM25复用原稀疏索引、ID顺序、k1=1.2/b=.75；附加花序/雄穗/小穗/分枝分生组织注释上下文门限。预先固定A1=.5Pcard+.2PGO+.2Pdomain+.1×.5；无合适TBN表达，缺失不是0。Domain有注释27512个但TBN上下文命中0；不声称已提供TBN特异结构域证据。文献仅展示，未加分。

融合：共同候选内两路按原始分数平均名次，加权RRF k60固定等权，零分同平均名次。敏感性固定.25/.75、.5/.5、.75/.25，不据阳性挑权重。

开花期：复用full_prediction_20261123五模型15231行真实结果及provenance中的源码恢复、独立审查和execution_changes记录。早期final_run_status.json是恢复运行前状态，不能代表后续完成结果。恢复历史代码中的KNN/AdaBoost定义与执行路径兼容调整已记录；这里没有重跑或补写模型。Figure5a Co-expression数值阻塞仍然保留，不把五模型结果当Figure5a完成。
