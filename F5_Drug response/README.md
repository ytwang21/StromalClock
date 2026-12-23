# F5_Drug response

Current scientific results: 22 December 2026. Repository layout: 23 December 2026.

![Figure 5: Drug response](figures/Fig5.png)

[Vector PDF](figures/Fig5.pdf) · [PNG](figures/Fig5.png) · [Panels, caption and source data](figures/README.md) · [Evidence register](../evidence/evidence_registry.csv) · [English Results](../docs/results/README.md)

## Complete analysis code

[scripts/run_drug_response.py](scripts/run_drug_response.py) implements public-resource retrieval and checksum checks, HGNC symbol mapping, twelve unsigned signatures, transcriptome-background ssGSEA, PRISM AUC QC and duplicate policies, pairwise Pearson and lineage-adjusted correlations, complete query/global BH, robustness flags, post-selection diagnostics, result plots and reports. [plot_integrated_drug_response.py](scripts/plot_integrated_drug_response.py) renders the integrated drug/signature heatmap.

```bash
python -m pip install -r "F5_Drug response/requirements.txt"
python "F5_Drug response/scripts/run_drug_response.py" \
  --hgnc /path/to/hgnc_complete_set.tsv --check-inputs
python "F5_Drug response/scripts/run_drug_response.py" \
  --hgnc /path/to/hgnc_complete_set.tsv --output outputs/drug_response
# To reuse a complete official download cache:
python "F5_Drug response/scripts/run_drug_response.py" \
  --hgnc /path/to/hgnc_complete_set.tsv --output outputs/drug_response --offline
```

The current feature tables default to F3; override with --fibro-features/--endo-features. Genes from all selected features, including zero source-model coefficients, are retained exactly as in the source signature definition. No fitted model object is required to reconstruct these published sets. Optional --fibro-source-bundle/--endo-source-bundle verify trusted original bundles; without them no model-object verification is claimed. The pipeline obtains the named DepMap 23Q4/PRISM public resources and records versions/hashes. Exact dated regeneration needs the original resource snapshots. Default outputs go to ignored outputs/drug_response.

## Current measured associations

[Complete drug/signature tests](tables/all_drug_signature_tests.csv) · [Measured example points](figures/source_data/) · [Supporting methods](../docs/results/Supporting_Figures_and_Methods.md)

There are 476 matched cancer cell lines, 18,012 finite tests and 56 robust profile–signature pairs. Twelve additional ineligible export rows have missing P values. Figure 5 panels are A–I. The unsigned signatures do not encode an older-versus-younger direction, and cancer-cell drug sensitivity does not establish efficacy or rejuvenation in normal stromal cells.
