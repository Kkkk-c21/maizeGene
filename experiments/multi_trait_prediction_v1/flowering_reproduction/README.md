# 花期复现审计 2026-11-23

原始训练未启动成功：两份原脚本因缺TensorFlow导入失败；P还存在未定义KNN/AdaBoost算法定义，按用户要求停止，不自行补齐。
成功执行的是历史INM_transfer_v0.1_exploratory的推理复核，27149个有效分数与历史值在1e-12容差内一致；这不是原始GitHub复现或新训练。

完整报告：`D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\reports\flowering_reproduction_audit.md`。原始代码/兼容性副本/diff/真实stdout与stderr/依赖环境/历史文件清单/原始数据核查/v4-v5映射/推理复核均在本目录。纸面2651名单和完整验证名单尚未取到，重叠NA。
