# INM Section5历史只读审计参考

固定提交：[4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb](https://github.com/hanlinqian/IntegrativeNetworkMap/tree/4b8a0c13ca4c8ef1e59aa44883781b995d1fdbfb/Section5)。
项目内已有原始参考仅train.xlsx、test.xls；代码副本在本聊天work/github_audit固定提交目录，实际绝对路径逐个列入resource_inventory.csv，明确为项目外。不将项目外副本说成原项目已存代码。

已核查：原始Excel68行/126列和15231行/125列、特征顺序一致、样本ID无交集；P代码195–196行读取train.xlsx/test.xlsx而仓库预测文件为.xls；150–164行引用未定义self.knn/self.adaboost；203–216行写20次平均但没有2651筛选阈值。F代码207–225行同验证集选epoch及评价；341–356行保存/加载路径不一致。S263行读取仓库未提供的transsd.xlsx。仅引用此前审计，不执行或修补。

作者的68个距离列对应高置信PPI最短距离；这不等于本地edge-slimio-highconf的整合网络。两个网络不可混为同一资源。原始数值核对和source_verification.json仍留在本聊天outputs，原始模型不改写。
