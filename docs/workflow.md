# StromalClock workflow and project resources

![Current Figure 2A](../Paper_Figure_Redistribution/Main_Fig/Fig2/panels/Fig2A_workflow.png)

The current master is [Figure 2A](../Paper_Figure_Redistribution/Main_Fig/Fig2/README.md), updated 22 December 2026. StromalClock is the unified name of the project, chronological-age modeling workflow and associated database/webserver resources. The historical URL docs/assets/StromalClock_Workflow_V6.png now contains exact current Figure 2A PNG bytes.

| Display or result | Protocol | Interpretation |
|---|---|---|
| Workflow performance examples / Figure 2B,C | Saved K=20,000, fold-4 snapshot; ElasticNet validation used for tuning; earlier adapted ALL100 external snapshot | Not a five-fold mean or final compact-model test |
| Figure 2D,E | Compact source models, 724/375 features, 650/442 development samples | In-sample fits |
| Figure 2F ElasticNet | Fixed 28/23 external adaptation records; predict all 93/77; historical ALL100 selection | Exploratory adapted estimates, not independent validation |
| Figure 2F other thirteen models | Original K=20,000/fold-4 weights and frozen preprocessing; no external adaptation | A different protocol from adapted ElasticNet |
| REUSED70 | Remaining 65/54 records outside adaptation fitting, reused in pipeline selection | Not an untouched holdout |

Donor and cluster glyphs are illustrative. Input features are sample-by-state mean gene expression; explicit proportions are not predictors, although state observability can affect the representation. The target is chronological age. Downstream cartoons depict categories and do not establish measured pathway activation, genetic causality or treatment efficacy. MAD in current training/external compact outputs denotes MedAE; the older November MAD heatmap has a different age-label definition and is not a current main panel.

[Current metrics](../results/current_clock_summary.csv) · [Detailed Results](results/Results_Part2_ClockPerformance_CellAge.md) · [All five figures](../Paper_Figure_Redistribution/Main_Fig/README.md)

Workflow cartoons summarize analysis categories. The workflow biological-age example uses all-testable q = 0.172, while Figure 4G uses reference q = 0.035 for the same label; their query/background and correction definitions differ. Current Figure 3 networks define shared modules by Top5 candidate rank in at least two displayed states, regardless of statistical significance.
