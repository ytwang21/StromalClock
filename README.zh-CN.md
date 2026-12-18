# StromalClock

本仓库已更新为 **2026-12-17 的五张主图版本**。本项目、年龄预测流程及相关数据库/网页资源统一命名为 StromalClock（2026-12-18）。此次更名不改变原始数据、模型指标或统计结论。

## 当前图件

| 主图 | 内容 | 页面 |
|---|---|---|
| Figure 1 | 人类基质细胞图谱及探索性年龄组成趋势 | [图件与源表](Paper_Figure_Redistribution/Main_Fig/Fig1/README.md) |
| Figure 2 | 时钟概览、14 类模型和最终紧凑时钟表现 | [图件与源表](Paper_Figure_Redistribution/Main_Fig/Fig2/README.md) |
| Figure 3 | 稳定特征、7 套衰老名单、功能及调控先验 | [图件与源表](Paper_Figure_Redistribution/Main_Fig/Fig3/README.md) |
| Figure 4 | 遗传性状背景及依赖于基因注释的关联 | [图件与源表](Paper_Figure_Redistribution/Main_Fig/Fig4/README.md) |
| Figure 5 | 外部癌细胞系的实测药物反应关联 | [图件与源表](Paper_Figure_Redistribution/Main_Fig/Fig5/README.md) |

最终 Fibroblast/Endothelial 时钟分别保留 724/375 个 Celltype_Gene 特征、662/360 个去重基因和 28/24 个状态。训练拟合 n=650/442，R²=0.953/0.905，MAE=4.90/6.71 年。适配后 ALL100 外部结果 n=93/77，R²=0.249/0.318，MAE=9.92/11.13 年；这些样本参与适配或历史模型选择，不能称为独立外部验证。Figure 2F 中其他 13 个模型未适配，排名不构成公平协议下的算法优越性证明。

图谱细胞数为 5,916,760/2,239,277；样本标签和 GSE/GSM 代理单位不等同核实过的独立供者。图中 atlas 组成趋势的调整后检验均未显著。稳定基因的名单交集不是衰老驱动因子的证明。iFibro 的 1,629 个显著 Catalog 标签中，1,622 个包含 FADS2；没有显式衰老性状通过全可检验家族 q<0.05。药物结果为 12 套无方向签名与癌细胞系实测 AUC 的关联，共 18,012 项检验、56 个稳健 profile–signature 配对，不能解读为正常基质细胞抗衰老疗效。

[三个英文 Results 及 Word/PDF](docs/results/README.md) · [证据登记](evidence/evidence_registry.csv) · [图件索引](audit/figure_manifest.csv) · [审计说明](audit/README.md)

原始 PNG/PDF 字节保留；名单、统计结果和多重校正家族未因发布而改变。公开范围不含临床样本逐例预测、表达矩阵、模型权重或完整未投稿论文。11 月版本及旧 PPT 保留为历史快照。两个既定 F3 audit 子树继续排除。
