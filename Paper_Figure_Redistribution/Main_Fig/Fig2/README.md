# Figure 2 — StromalClock overview and chronological-age performance

Current edition: 2026-12-17. [All five figures](../../README.md) · [English Results](../../../docs/results/README.md)

![Figure 2](Fig2_StromalClock_ModelPerformance.png)

[Original vector PDF](Fig2_StromalClock_ModelPerformance.pdf) · [Original PNG](Fig2_StromalClock_ModelPerformance.png) · [Source caption](figure_caption.md) · [Panel/source manifest](../../../audit/figure_manifest.csv)

The source PNG/PDF bytes are copied unchanged. Independent panels and available source tables are retained in this directory. See the source caption for panel lettering and inference units. Figure 2 was updated on 17 December to distinguish StromalClock (the clock workflow) from TabulaStromal (the associated webserver/database extension); its scientific values are unchanged.

Fig2. StromalClock model performance.
A, four-step workflow: (1) data processing and feature construction; (2) model training and evaluation; (3) external validation; (4) downstream analysis and biological insights. The data-collection stage and outer workflow title are removed. Original processing/annotation and downstream illustration artwork is reused in the original red/blue style. Each of the 14 models has an individual vector glyph, including Ensemble and JungClock; the glyphs are schematic, not fitted architecture/weight diagrams. The model list is: XGBoost, ExtraTrees, ElasticNet, MLP, Ridge, Lasso, RandomForest, GradientBoosting, Supervised_PCA_Ridge, SVR, IdealAge(DeepSets), IdealAge(Pseudobulk), Ensemble, JungClock. Performance examples use the original saved K=20,000 / fold-4 ElasticNet training predictions and R² / MAE values; MedAE is not displayed. External adaptation and result diagrams retain the original saved values and note that the all-sample evaluation includes fitted 30% samples and is exploratory. The five downstream modules are stable aging celltypes, GO/KEGG enrichment, TF (GRN), GWAS and drug targets linking; these illustrations depict analysis categories, not newly computed results.
B–C, original R² and MAE values in enlarged heatmaps; D–E, original final source-clock training fits with coordinated typography. F, original external model-comparison artwork with only panel letter F above it; the extra External validation title is removed. No model fitting, benchmark values or statistical analysis is changed by this workflow update.


Current layout: two rows. A occupies exactly 75% of the canvas width, with D above E in the right column. B/C/F occupy the second row at widths 6.40/6.40/9.04 inches. Canvas 22.20 × 24.17 inches. C shifts left by 0.25 inches; the F table body shifts down by 0.28 inches below its letter. Fonts are coordinated at native composition size. All panels and all original values, color scales, observations and statistical results are retained. Rebuild: code/render_fig2_compact_two_rows.py.


Workflow heading update: StromalClock identifies the clock workflow; TabulaStromal identifies the associated webserver/database extension. The title wording is updated with all plot geometry and scientific results retained.
