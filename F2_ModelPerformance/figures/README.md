# Figure 2 — StromalClock overview and chronological-age performance

Current edition: 2026-12-22. [All five figures](../../docs/figures.md) · [English Results](../../docs/results/README.md)

![Figure 2](Fig2_StromalClock_ModelPerformance.png)

[Original vector PDF](Fig2_StromalClock_ModelPerformance.pdf) · [Original PNG](Fig2_StromalClock_ModelPerformance.png) · [Source caption](figure_caption.md) · [Panel/source manifest](../../audit/figure_manifest.csv)

The source PNG/PDF bytes are copied unchanged. Independent panels and available source tables are retained in this directory. See the source caption for panel lettering and inference units. The project, clock workflow and associated database/webserver resources are uniformly named StromalClock; scientific values are unchanged.

Figure 2. Development and evaluation of lineage-specific StromalClock models. (A) Separate Fibroblast and Endothelial feature construction, a 14-model benchmark, internal/external validation, and downstream analyses. Enrichment dots use saved pathway gene ratios and gene counts; the GRN, sc2GWAS gene-set-overlap and CCLE/ssGSEA–drug-sensitivity diagrams summarize analytical operations. Workflow validation scatters display fixed subsets, with full-cohort metrics. (B,C) Original R² and MAE across all 14 models and Train/Valid/External datasets in each lineage. (D,E) Development-set fits of the final Fibroblast and Endothelial clocks, with 645 and 338 nonzero features from the 724- and 375-feature sets, respectively. These are in-sample fits. (F) Complete external benchmark, including the original values, rankings and evaluation metrics. StromalClock is the display name of the ElasticNet-based clock; raw model keys are unchanged. Internal Valid results participated in tuning. B/C and F retain their original, differing external-adaptation protocols; the StromalClock ALL100 evaluation includes the 30% externally fitted samples. Thus the external rankings are descriptive and do not constitute a uniformly held-out comparison.

Current rendering: body/axis/numeric text 28 pt; main titles 36.4 pt; bold panel letters 44 pt; statistical markers 20 pt. Data, statistics and plotted relationships are unchanged. Detailed prior analysis/method statements are preserved in figure_methods.md; earlier size/layout statements there are superseded by uniform_typography_validation.json.


[Detailed source methods](figure_methods.md) · [Upstream typography validation](uniform_typography_validation.json)
