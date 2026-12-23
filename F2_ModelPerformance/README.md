# F2_ModelPerformance

Current scientific results: 22 December 2026. Repository layout: 23 December 2026.

![Figure 2: Model performance](figures/Fig2_StromalClock_ModelPerformance.png)

[Vector PDF](figures/Fig2_StromalClock_ModelPerformance.pdf) · [PNG](figures/Fig2_StromalClock_ModelPerformance.png) · [Panels, caption and source data](figures/README.md) · [Evidence register](../evidence/evidence_registry.csv) · [English Results](../docs/results/README.md)

## Model Overview

![Figure 2A](figures/panels/Fig2A_workflow.png)

## Model Performance

![Figure 2F](figures/panels/Fig2F_external_benchmark.png)

[Vector Figure 2F](figures/panels/Fig2F_external_benchmark.pdf)

| Compact clock | Fibroblast | Endothelial |
|---|---:|---:|
| Stable Celltype_Gene features | 724 | 375 |
| Stable aging genes | 662 | 360 |
| Stable aging celltypes | 28 | 24 |

These labels describe membership in model-selected stable features. Development fits are in-sample; adapted ALL100 and REUSED70 include historical selection reuse. Thirteen comparator pipelines are unadapted, so the ranking is not a matched-protocol superiority claim.

[Model workflow and inference](../workflows/benchmark/) · [Protocol interpretation](../docs/workflow.md) · [Exact current external metrics](figures/source_data/external_metrics_long.csv) · [Historical rebenchmark archive](archive/rebenchmark/README.md)
