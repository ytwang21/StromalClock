# F3_Model features

Current scientific results: 22 December 2026. Repository layout: 23 December 2026.

![Figure 3: Model features](figures/Fig3.png)

[Vector PDF](figures/Fig3.pdf) · [PNG](figures/Fig3.png) · [Panels, caption and source data](figures/README.md) · [Evidence register](../evidence/evidence_registry.csv) · [English Results](../docs/results/README.md)

## Stable aging genes and celltypes

Current stable feature tables retain all 724/375 features, including 79/37 zero source-model coefficients. They contain 662/360 unique genes across 28/24 represented celltypes. Stable aging membership is a model-derived label, not validated biological causation.

[Current fibroblast features](tables/Fibro/current_performance_first/performance_first_features.csv) · [Current endothelial features](tables/Endo/current_performance_first/performance_first_features.csv) · [Functional enrichment inputs](data/) · [Top5 source-nonzero analysis snapshots](code/source_algorithms/F3_analysis/Top5_SourceNonzero_Fig4_cg/)

Figure 3 uses seven aging-resource intersections, complete per-library pathway BH families, and CollecTRI target-overlap tests. Only BMAL1 and CLOCK in eFibro_COL6A3_pan meet separate-query TF q<0.05. Network module sharing means Top5 candidate sharing across displayed states, irrespective of significance. Other retained F3 branches and presentations are historical analyses with their own definitions.
