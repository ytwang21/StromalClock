# Supplementary Figure 2 — Filtering strategy validation

输出为 `supp_fig2_filtering strategy validation.pdf` 与同名 300 dpi PNG。本次按要求将所有保留文字字号扩大到原来的 200%，删除图中的两段 Setting / AveExp setting 说明，并调整画布及文字间距。A 为 TISCH 全部 24 套数据集，B 为 HUSCH 全部 32 套数据集；只展示 Fibroblast 和 Endothelial。

图形采用 ground truth 锚定的配对点图。每行是一套数据集：黑色竖线为参考注释比例；绿圆、蓝方块和橙色空心三角分别为 Marker、DEG(only)、DEG(like)。连接线显示各方法与参考比例的差距。蓝色方块突出用户已选定的 DEG(only)。右侧数值为 DEG(only) 预测比例减去 ground truth 比例，单位为百分点（pp），并非相对百分比。左侧保留完整数据集名称及分母细胞数；同一行的所有比例使用同一分母。两种 lineage、两种数据库均采用相同的 0–70% 横轴范围，所有点在范围内。

每个 lineage 标题下面标注 DEG(only) 在该数据库内的中位数占比差和中位数预测/参考比例比值。先计算每套数据的比值，再取中位数；不是两个中位占比的比值，也不是合并所有细胞后的比值。

## 数据与计算口径

原始 PKL：

- `<external-project>/project/LLM/LLM_Aging/small_file/tisch_24dataset_marker_deg_aveExp.pkl`
- `<external-project>/project/LLM/LLM_Aging/small_file/husch_32dataset_marker_deg_aveExp.pkl`

直接复用 SuppFig1 从这两个原文件计算出的全量筛选结果，没有重新调阈值或挑选展示数据集。运行时核对原 PKL 的字节数及 mtime、四份 DEG TSV 的 SHA256，并使用保留的 `selection_counts.csv`、`reference_counts.csv` 与阈值 0.2 的 TP/FP/FN/TN 交叉核对。逐细胞 CSV 已在节省空间的清理中删除；删除前已通过全部标签重计数，原完整验证报告归档于 `data/cleanup_validation_history.json`。常规重画无需恢复 CSV；`--recount-full-cells` 仅用于重新生成这些文件后主动要求完整逐细胞复核。各数据集顺序与原 PKL 一致。比例分母为源 PKL 中完整的 QC 后细胞集，不是 UMAP 的抽样子集，也不是筛选后的细胞总数。

沿用 SuppFig1 的实际实现：在源标准化表达矩阵上计算 Scanpy `score_genes`（use_raw=False, ctrl_size=50, n_bins=25, random_state=0），选择原 Leiden 簇中细胞得分均值严格大于 0.2 的簇。这个量是扣除对照基因表达后的基因集得分的簇均值，不是未扣对照基因的简单平均表达。图中的 Setting / AveExp setting 两段说明已按要求删除，计算定义保留在本文档中。

Marker 使用用户指定的完整 general list；DEG(only)、DEG(like) 分别使用指定 TSV 原始行序前 10 个基因，列表见 `data/gene_lists.json`。Endothelial 两组 DEG 的前 10 个基因集合相同，图中两组点的横坐标一致；使用不同形状和固定的纵向偏移，保证两者均可见。纵向偏移只用于排版，没有改变任何比例。

TISCH 的参考标签为 `Celltype_curated` 中的 Fibroblasts、Endothelial；HUSCH 为 `Celltype_level3` 中的 Fibroblast、Endothelial。没有包含 Mono/Macro。

## 结果的解释范围

保留了全部真实结果，不能将当前图解释为所有预测占比均与参考相近或仅略高。DEG(only) 的数据库内中位数为：

| 数据库 | Lineage | 预测 − 参考（百分点） | 预测/参考比值 |
|---|---|---:|---:|
| TISCH | Fibroblast | +5.61 | 1.88 |
| TISCH | Endothelial | +10.90 | 4.38 |
| HUSCH | Fibroblast | +3.70 | 1.31 |
| HUSCH | Endothelial | +2.70 | 1.28 |

例如，HUSCH 的 HU_0269_Uterus_GSE134355 中，Endothelial 的参考占比约 63.35%，DEG(only) 预测约 13.16%，低约 50.20 个百分点；这些偏离同样保留。完整数值以 CSV 的未四舍五入数据为准。

占比比较可用于检查筛选数量的偏差，但占比接近本身不能证明选中的是同一批细胞；也不能凭这张固定阈值图证明 0.2 优于其他阈值。需要结合 SuppFig1 的阈值曲线以及 precision、recall、F1 等细胞级指标解读。相关指标保存在本图的完整数据表中。本图没有计算 logFC 筛选，也没有把用户提供的肝脏 logFC 下游整合代码当作这 56 套数据的 logFC benchmark。

## 数据表和复现

- `data/supp_fig2/proportion_comparison.csv`：336 个 dataset × lineage × method 组合的全量计数、参考与预测比例、百分点差、比值，以及阈值 0.2 的分类指标。
- `data/supp_fig2/summary_by_cohort_lineage_method.csv`：12 个数据库 × lineage × method 组合的汇总统计。
- `data/supp_fig2/source_provenance.json`：来源、输入校验和、方法及分母定义。
- `data/supp_fig2/validation_report.json`：数据一致性、PDF 字体、像素尺寸及文件校验。

在仓库根目录运行：

```bash
OPENBLAS_NUM_THREADS=1 <external-project>/miniconda3/bin/python -u StromalClock/Paper_Figure_Redistribution/SuppFig/data_filtering/code/plot_filtering_validation.py
```

不覆盖 SuppFig1 的图、数据或验证报告。PDF 保留矢量点、连接线和文字，并嵌入 TrueType 字体。
