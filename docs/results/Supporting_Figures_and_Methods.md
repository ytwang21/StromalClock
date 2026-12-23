# Supporting Information

## StromalClock: A Cell State–Resolved Human Stromal Atlas Connects Chronological-Age Prediction with Genetic and Pharmacogenomic Context


## Supplementary Methods and Scope

The four current supporting figures cover lineage-filtering determination, fixed-threshold validation, integration diagnostics, and detailed annotation. They are numbered Figures S1–S4 in source-file order; their source names supp_fig1 through supp_fig4 are retained. Source PDFs provide the full-resolution figures. Overview images embedded here reproduce the supplied figures, which contain more detail than can be read at a one-page reduction. The editable legends and methodological notes accompany these overviews; original vector PDFs should be uploaded as separate Supporting Information display files for review.

## Figure S1. Reference-annotation benchmark of lineage-filtering strategies.

(A,B) Fibroblast comparisons in 24 TISCH and 32 HUSCH datasets. (C,D) Corresponding endothelial comparisons. Each dataset contains recall, accuracy, precision, and F1 threshold curves, its original reference-annotation UMAP, and Marker, DEG(only), and DEG(like) selections at the fixed threshold 0.2. All metrics and selected/reference counts use full source-cell populations; matching UMAP views retain identical sampled cells and original coordinates, with at most 12,000 display cells per dataset. Reference counts denote annotated positives, whereas selection titles denote all selected cells, including false positives. Scanpy control-subtracted scores use stored X, ctrl_size = 50, n_bins = 25, random_state = 0, and use_raw = False; pre-existing Leiden clusters are selected when their mean cell score is strictly greater than threshold. Curves span 0.1–0.9. Lists contain the specified general markers or original first-ten DEG-table genes, excluding unavailable genes without automatic alias substitution. Endothelial DEG(only) and DEG(like) have identical gene membership and therefore identical selections. The benchmark does not demonstrate that the fixed threshold is universally optimal or establish the correctness of all original reference labels.

[Figure S1: full-resolution originals and preview](../../F1_StromalAtlas/supplementary_figures/README.md)

## Figure S2. Fixed-threshold selection fractions relative to reference annotations.

(A) All 24 TISCH datasets. (B) All 32 HUSCH datasets. Fibroblast and endothelial views share dataset-wise full-cell denominators. The black reference tick denotes the original annotated fraction; green circles, blue squares, and open orange triangles denote Marker, DEG(only), and DEG(like) selections. Connecting lines show differences, not paired statistical tests. Right-hand values are selected minus reference percentage points. Summaries are medians of dataset-wise differences and ratios, not ratios of pooled cell counts or of medians. DEG(only) median differences are +5.61/+10.90 percentage points in TISCH and +3.70/+2.70 in HUSCH for fibroblast/endothelial populations. All original outlying and under-selected datasets remain displayed. Agreement in fraction does not establish cell-level identity or classification accuracy; confusion matrices and Figure S1 provide complementary information. No log-fold-change benchmark is inferred from these comparisons.

[Figure S2: full-resolution originals and preview](../../F1_StromalAtlas/supplementary_figures/README.md)

## Figure S3. Matched-subset integration and full-atlas-reference diagnostics.

(A,B) Official scIB-scaled graph metrics on identical 32,863 fibroblast and 33,984 endothelial cells, comparing PCA, tissue-based BBKNN, and a newly run tissue-based Scanorama integration. Scores measure GSE/tissue graph iLISI, broad/fine graph cLISI, and broad/fine graph connectivity, with higher scaled scores indicating greater mixing or conservation as appropriate. Each value is a single frozen-subset estimate, not a replicate mean or overall method rank. (C) Broad-state preservation at 30, 90, and 390 strongest neighbors against full-atlas reference pools. (D) Same-study enrichment within tissue × broad-state strata using paired eligible queries and matched conditional neighbor counts of at least five; the dashed line indicates random mixing. Confidence intervals in C,D use 500 GSE-block bootstraps. (E–H) Matched-subset UMAPs colored by tissue or broad state for both lineages, with common cell IDs and initialization but separately optimized layouts. Display graphs retain the strongest 30 edges and are symmetrized; A,B use unpruned graphs. More tissue mixing is not automatically better technical correction, and the existing annotations are not independent truth. Residual study structure remains. Exploratory scPoli/SCALEX attempts are not ranked, and the new Scanorama run is not presented as recovery of historical results.

[Figure S3: full-resolution originals and preview](../../F1_StromalAtlas/supplementary_figures/README.md)

## Figure S4. Detailed cell-state annotation, retained marker expression, and tissue-suffix consistency.

(A–E) Fibroblast atlas. (F–J) Endothelial atlas. (A,F) Saved UMAP colored by the 32/38 detailed cell-state labels. (B,G) Arithmetic means of available marker genes for T, B, natural killer, epithelial, monocyte/macrophage, fibroblast, and endothelial lineages; titles give available/nominal coverage. These means differ from control-subtracted filtering scores. (C,H) Eight retained marker genes per lineage. (D,I) Full-cell tissue fractions per Leiden cluster, summing to 100%; borders identify the largest tissue fraction. (E,J) Dominant tissue fraction and the original suffix rule: >0.7 receives the dominant tissue label, otherwise pan. The rule matches all 55 fibroblast and 44 endothelial clusters. UMAP expression views use exactly 300,000 distinct sampled cells per lineage, stratified by detailed state and 48 × 48 spatial bins with seed 20261219; full tissue summaries use all cells. Lineage maps share a color range based on 99.5th percentiles, and single genes use their 99th-positive-percentile cap. Original expression values are retained. Color is white-to-red for expression/fraction; detailed-state categorical palettes match the source atlas. T/NK coverage is particularly incomplete (fibroblast: 1/11 and 2/13; endothelial: 5/11 and 3/13), limiting contamination claims. These are already lineage-selected objects, so excluded upstream cells are not reassessed here.

[Figure S4: full-resolution originals and preview](../../F1_StromalAtlas/supplementary_figures/README.md)

## Table S1. Aggregate Atlas Metadata Companion

The source sample-level workbook remains local. The [public aggregate companion](../../F1_StromalAtlas/supplementary_tables/README.md) reports recorded sample counts, study coverage and metadata completeness; its validation receipt preserves source workbook hashes. The 848/748 study lists overlap in 655 GSEs and have a union of 941. Recorded samples are not verified unique donors.

## Prediction-Protocol Notes

The K = 20,000 fold-4 snapshot, compact source-model fits, and adapted compact ALL100 evaluation have different training sets, feature schemas, and selection histories. They are not pooled to form a five-fold performance claim. Compact development n is 650/442, external ALL100 n is 93/77, and adaptation n is 28/23 for fibroblasts/endothelial cells. Remaining 65/54 records are REUSED70 because their outcomes contribute to historical pipeline choice. All displayed models share their lineage's external records, but adaptation access differs. The MAD label means median absolute prediction error. Strong in-sample fit, high correlation, and improved adapted metrics do not establish transportability or validated biological age.

## Annotation and Identity Review

Suffix labels and recorded tissues have different definitions. Shared GSE/GSM/sample identifiers between stromal lineages are expected when a library contains both populations. Full study–GSM–sample–cell-ID comparison yields zero exact matches, but study–GSM–cell-ID comparison across different sample labels yields 14 candidate pairs. Eleven pairs from one source library have highly similar stored expression, warranting original-library review rather than automatic deletion or a claim of confirmed exclusivity. A suffix-normalized sensitivity screen yields 446 candidate pairs and can collapse distinct library identities; it is not used to edit atlas membership. The candidate review does not change source data or current figures.

## Statistical Interpretation Across Modules

Aging-resource intersections are descriptive. Functional q values are lineage/library-specific; prior-target q values refer to separate-query lineage families. GWAS reference q ≤ 0.25 excludes zero-overlap comparisons for overlap tests, whereas FDR_all_testable additionally uses background-restricted query sizes and full eligible families. The latter changes test construction as well as correction scope. Drug q values include both correlation directions within query and global families. These q definitions cannot be compared as if they represented one uniform experiment. Network sharing is candidate-rank sharing, and pharmacogenomic sensitivity analyses reuse overlapping cancer-cell measurements.

## Additional Analyses Outside the Current Figure Set

CellAge-expression exploration, optional LISA analyses, extended age-trajectory branches, and additional drug/target analyses are not promoted to main findings without a figure-linked, verified result in this edition. CellAge in Figure 3 denotes gene-resource membership, not an individual's age estimate or a quantitative senescence score. Excluded audit descendants VenEC_CLU_eye_audit and F3_features/Age10_20_audit_20261117 are not used as evidence. No new model fitting, cell relabeling, or therapeutic experiment is performed during manuscript preparation.
