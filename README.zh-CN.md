# StromalClock

当前科学版本已更新至 **2026-12-22**，包含五张主图、四张补充图、可公开的源表、三个英文 Results 及对应 Word/PDF。

[五张主图](docs/main_figures.md) · [补充图 S1–S4](F1_StromalAtlas/supplementary_figures/README.md) · [英文 Results](docs/results/README.md) · [证据登记](evidence/evidence_registry.csv) · [审计说明](audit/README.md)

| 图件 | 当前内容 |
|---|---|
| Figure 1 | 5,916,760/2,239,277 个 fibroblast/endothelial 系细胞，四类/六类状态及年龄组成曲线 |
| Figure 2 | 14 类模型、724/375 个特征的紧凑时钟及不同评估协议 |
| Figure 3 | 七套衰老资源交集、功能富集与 CollecTRI 调控先验 |
| Figure 4 | 16 套基因集、830 个预计算 GWAS 数据集及探索性遗传性状背景 |
| Figure 5 | A–I 面板：无方向签名与癌细胞系实测药物反应，共 18,012 项有效检验及 56 个稳健配对 |
| Figures S1–S4 | 筛选策略、固定阈值验证、批次整合诊断、详细注释 |

时钟训练拟合 n=650/442，R²=0.953/0.905，MAE=4.90/6.71 年；适配后的 ALL100 n=93/77，R²=0.249/0.318，MAE=9.92/11.13 年。ALL100 和 REUSED70 均有适配或选择复用，不能称为独立外部验证；其他十三个模型未适配，排名不能证明公平协议下的算法优越性。

Figure 4 使用参考口径 q≤0.25。参考重叠检验和 FDR_all_testable 在背景限制及检验家族上均不同，不能混用；例如生物年龄标签参考 q=0.035，而全可检验口径 q=0.172。关联不证明遗传因果。药物结果来自癌细胞系，不能解释为正常基质细胞抗衰老疗效。

本地审计含 419 条证据和 812 项通过的数值/统计检查，直接阅读 180 个源文件；另建立 46,622 条文件清单。公开检查与本地私有源数据检查分别记录。原图 PNG/PDF 字节保留；S1 原始 PNG 约 85 MB，另有浏览预览。临床逐例数据、表达矩阵、模型权重及完整未投稿论文不公开。既定两个 F3 audit 子树继续排除，旧版本保留历史标识。

仓库已于 2026-12-23 按 F1–F5 五张主图重新组织。主页 Model Overview 展示 Fig2A，Model Performance 仅展示 Fig2F。原 Unique genes / states 标签改为 Stable aging genes 和 Stable aging celltypes，数值分别为 662/360 和 28/24。F4、F5 提供可配置输入的完整分析代码；原始资源和模型对象不随仓库发布，默认重算输出到 outputs/。
