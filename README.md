# StromalClock

**Human stromal transcriptomic atlas, StromalClock age prediction, and genetic and pharmacogenomic context.**

This repository's current scientific entry point is the **five-figure paper edition updated 22 December 2026**. It replaces the November homepage narrative. Five original main figures, four supporting figures, independent panels, aggregate source tables, three English Results sections and evidence records are linked below.

**StromalClock** is the unified name of this project, its chronological-age modeling workflow, and its associated webserver/database resources. Project names, paths, figures and documents were unified on 18 December 2026. This naming update does not retrain models or change the scientific results.

## Model Overview

![StromalClock workflow — current Figure 2A](Paper_Figure_Redistribution/Main_Fig/Fig2/panels/Fig2A_workflow.png)

[Vector workflow PDF](Paper_Figure_Redistribution/Main_Fig/Fig2/panels/Fig2A_workflow.pdf) · [Workflow and protocol interpretation](docs/workflow.md)

The workflow contains **14 model families** and a sample-by-cell-state gene-expression representation. Donor/cell glyphs are schematic: recorded samples and GSE/GSM specimen proxies are not verified unique individuals. Model predictions target chronological age. The workflow's performance examples, the fold-4 heatmaps, and the final compact clock are distinct saved analyses.

## Model Performance

![Current Figure 2: StromalClock model performance](Paper_Figure_Redistribution/Main_Fig/Fig2/Fig2_StromalClock_ModelPerformance.png)

[Vector Figure 2](Paper_Figure_Redistribution/Main_Fig/Fig2/Fig2_StromalClock_ModelPerformance.pdf) · [Independent panels and exact source tables](Paper_Figure_Redistribution/Main_Fig/Fig2/README.md) · [Results Part 2](docs/results/Results_Part2_ClockPerformance_CellAge.md)

| Current compact clock | Fibroblast | Endothelial |
|---|---:|---:|
| Retained Celltype_Gene features | 724 | 375 |
| Unique genes / states | 662 / 28 | 360 / 24 |
| Full-development fit n | 650 | 442 |
| Full-development R² / MAE, years | 0.953 / 4.90 | 0.905 / 6.71 |
| Adapted ALL100 n | 93 | 77 |
| Adapted ALL100 R² / MAE, years | 0.249 / 9.92 | 0.318 / 11.13 |
| Reused 70% subset R² / MAE, years | 0.037 / 13.26 | −0.019 / 13.10 |

The development fits are in-sample. **ALL100 includes the 30% adaptation observations and historical model-selection reuse; REUSED70 also participated in selection. Neither is an untouched independent test.** Figure 2F compares the adapted compact ElasticNet pipeline with thirteen unadapted K=20,000/fold-4 source models. Its ranking does not establish algorithmic superiority under matched protocols. The unadapted compact source clocks have negative external R² (−2.416/−2.710). MAD in current fit/benchmark panels denotes **median absolute prediction error (MedAE)**. Earlier snapshots use other definitions; their files remain historical.

[Machine-readable current summary](results/current_clock_summary.csv) · [Exact external metrics](Paper_Figure_Redistribution/Main_Fig/Fig2/source_data/external_metrics_long.csv)

## Explore the Five Current Figures

| Figure | Content and main finding | Original figures, panels and evidence |
|---|---|---|
| 1 | Atlas: 5,916,760 fibroblast-lineage and 2,239,277 endothelial-lineage cells; four fibroblast and six endothelial broad-state composition curves | [Figure 1](Paper_Figure_Redistribution/Main_Fig/Fig1/README.md) |
| 2 | StromalClock overview, 14-model comparison and compact 724/375-feature clocks | [Figure 2](Paper_Figure_Redistribution/Main_Fig/Fig2/README.md) |
| 3 | Stable genes, seven aging-resource intersections, pathway ORA and CollecTRI prior-target context | [Figure 3](Paper_Figure_Redistribution/Main_Fig/Fig3/README.md) |
| 4 | Genetic context: 16 gene sets, 830 precomputed scored-GWAS datasets, and exploratory aging-trait annotation | [Figure 4](Paper_Figure_Redistribution/Main_Fig/Fig4/README.md) |
| 5 | Twelve unsigned signatures versus measured CCLE/PRISM cancer-cell drug response: 18,012 tests and 56 robust profile–signature pairs | [Figure 5](Paper_Figure_Redistribution/Main_Fig/Fig5/README.md) |

[Full figure gallery](Paper_Figure_Redistribution/Main_Fig/README.md) · [Panel/source manifest](audit/figure_manifest.csv) · [Evidence register](evidence/evidence_registry.csv)

The atlas has 4,818/3,553 recorded sample labels and 848/748 study labels; the collections overlap and counts are not unique people. Tissue suffixes, including pan, describe the annotation hierarchy. None of the atlas broad-state adjusted trends reaches q < 0.05. External Myfibro and ArtEC trends have adjusted q = 0.0333 and 0.0281, respectively; these are sample-proxy composition associations.

At least one of seven aging resources annotates **174/662** fibroblast genes and **77/360** endothelial genes. These are annotation intersections, not proof of senescence. BMAL1 and CLOCK prior-target overlap is significant in eFibro_COL6A3_pan; no endothelial separate-query TF test is significant. Networks retain curated priors and ranked candidates rather than demonstrating direct binding or causal regulation.

Figure 4 uses an exploratory **reference q ≤ 0.25** display. The reference overlap analysis uses full input gene lists and omits zero-overlap comparisons from BH; the all-testable sensitivity analysis restricts queries to background genes and includes the complete eligible family. For example, fibroblast biological-age annotation has reference q = 0.035 but all-testable q = 0.172. These definitions are distinct. The analysis reuses precomputed gene-level GWAS/MAGMA tables; it does not calculate new MAGMA scores or establish causal genes.

Figure 5 contains panels **A–I**, including a workflow and four measured cancer-cell response examples. High unsigned ssGSEA scores do not mean older age; lower cancer-cell AUC does not demonstrate normal stromal rejuvenation or senolytic efficacy.

## Supporting Figures

| Figure | Content | Files and evidence |
|---|---|---|
| S1 | Marker/DEG lineage-filtering benchmarks across 24 TISCH and 32 HUSCH datasets | [Originals and preview](Paper_Figure_Redistribution/SuppFig/README.md) |
| S2 | Fixed-threshold selected fractions versus reference annotations | [Originals and preview](Paper_Figure_Redistribution/SuppFig/README.md) |
| S3 | Matched-subset integration metrics and full-atlas-reference diagnostics | [Originals and preview](Paper_Figure_Redistribution/SuppFig/README.md) |
| S4 | Detailed cell-state annotations, marker coverage and tissue-suffix consistency | [Originals and preview](Paper_Figure_Redistribution/SuppFig/README.md) |

[Supporting methods and legends](docs/results/Supporting_Figures_and_Methods.md) · [Supporting-figure hashes](audit/supplementary_figure_manifest.csv) · [Table S1 aggregate metadata companion](Paper_Figure_Redistribution/SuppTable/README.md)

The full S1 image is approximately 85 MB; bounded previews aid browsing while the original PNG/PDF files remain available. Integration diagnostics are not an overall method ranking. Incomplete T/NK marker coverage limits contamination claims. Table S1 sample-level metadata stays local; the public companion reports study coverage and missingness.

## Read the Updated Results

| Section | GitHub text | Editable Word | Word-rendered PDF |
|---|---|---|---|
| Atlas and composition | [Results Part 1](docs/results/Results_Part1_StromalAtlas.md) | [DOCX](docs/results/Results_Part1_StromalAtlas.docx) | [PDF](docs/results/Results_Part1_StromalAtlas.pdf) |
| Overview and age-clock performance | [Results Part 2](docs/results/Results_Part2_ClockPerformance_CellAge.md) | [DOCX](docs/results/Results_Part2_ClockPerformance_CellAge.docx) | [PDF](docs/results/Results_Part2_ClockPerformance_CellAge.pdf) |
| Stable features, genetic traits and drug response | [Results Part 3](docs/results/Results_Part3_StableFeatures_Mechanisms.md) | [DOCX](docs/results/Results_Part3_StableFeatures_Mechanisms.docx) | [PDF](docs/results/Results_Part3_StableFeatures_Mechanisms.pdf) |

[Combined Results Word](docs/results/StromalClock_Results_Combined.docx) · [Combined PDF](docs/results/StromalClock_Results_Combined.pdf) · [Five figure legends](docs/results/Figure_Legends.md) · [References](docs/results/References.md)

The Part 2 filename retains CellAge for compatibility; its current content follows Figure 2. This update publishes the Results and supporting figure evidence, not the full unsubmitted manuscript. Literature numbering follows the manuscript's reference list.

## Audit, Scope and Reproduction

The **22 December scientific refresh** follows the current five main figures and four supporting figures. The local source audit records **812 passing numerical/statistical checks**, **419 evidence records**, **180 directly read source files**, and **46,622 inventoried files**. Inventory entries do not imply every file was read. All registered source hashes are rechecked at export. [Local audit receipt](audit/local_scientific_audit.json) · [Source recheck](audit/source_recheck.csv) · [Publicly rerunnable checks](audit/results_release_validation.json).

Public files contain original figures, aggregate tests, selected gene lists and public cancer-cell-line data. Clinical sample predictions, cell matrices, fitted weights and local credentials are not bundled. The drug export has 18,024 rows, including twelve ineligible rows with missing P values; 18,012 finite tests enter correction. Two selected GWAS datasets lack their original raw score tables; saved aggregate results and coverage receipts remain explicit. [Audit details](audit/README.md).

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements/benchmark.txt
python scripts/validate_repository.py --verify-checksums
python scripts/validate_results_release.py
python -m unittest discover -s tests -v
```

Existing atlas, benchmark and CellAge workflow entry points remain available. Their original data contracts and historical result snapshots retain their own protocols; they do not automatically reproduce the current compact models without the original source inputs and weights. [Reproduction](docs/reproducing.md) · [Data requirements](docs/data.md) · [Current figure export](scripts/sync_paper_figures.py).

The excluded F3 audit descendants VenEC_CLU_eye_audit and F3_features/Age10_20_audit_20261117 remain excluded. A legitimate state label with a similar name is not that directory. Older files and the 56-slide presentation remain as historical evidence under their original modules and are explicitly labeled; current figures and claims are identified by the five-figure manifest.

## Citation and Permissions

[CITATION.cff](CITATION.cff) supplies project attribution; it does not assert a published paper or manuscript DOI. A project-wide license remains an author decision: [NOTICE](NOTICE). Third-party resources retain their terms; see the current captions and reference list.

[中文说明](README.zh-CN.md) · [Contributing](CONTRIBUTING.md)

Source recheck note: three background full-atlas job status JSONs changed after the local audit; these runtime receipts do not supply the current matched-subset figure statistics. All registered scientific evidence and documentation hashes remained unchanged. [Exact recheck](audit/source_recheck.csv).
