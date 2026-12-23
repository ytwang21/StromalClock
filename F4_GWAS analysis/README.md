# F4_GWAS analysis

Current scientific results: 22 December 2026. Repository layout: 23 December 2026.

![Figure 4: GWAS analysis](figures/Fig4.png)

[Vector PDF](figures/Fig4.pdf) · [PNG](figures/Fig4.png) · [Panels, caption and source data](figures/README.md) · [Evidence register](../evidence/evidence_registry.csv) · [English Results](../docs/results/README.md)

## Complete analysis code

[scripts/run_gwas.py](scripts/run_gwas.py) implements the full analysis: 16 fixed stable-gene sets, complete gene-score input parsing, hypergeometric overlap, one-sided Mann–Whitney tests, reference and all-testable BH families, Catalog/GENEasso annotation, ontology classification, reports, notebooks and result plots. [fetch_expanded_traits.py](scripts/fetch_expanded_traits.py) downloads and records public resource snapshots. [validate_outputs.py](scripts/validate_outputs.py) independently checks complete pipeline outputs.

```bash
python -m pip install -r "F4_GWAS analysis/requirements.txt"
python "F4_GWAS analysis/scripts/run_gwas.py" --check-inputs
python "F4_GWAS analysis/scripts/run_gwas.py" \
  --source-base /path/to/complete/static \
  --hgnc /path/to/hgnc_complete_set.tsv \
  --output outputs/gwas
# With all required resources already cached in outputs/gwas:
python "F4_GWAS analysis/scripts/run_gwas.py" \
  --source-base /path/to/complete/static \
  --hgnc /path/to/hgnc_complete_set.tsv --output outputs/gwas --offline
python "F4_GWAS analysis/scripts/validate_outputs.py" --output outputs/gwas
```

The two current feature CSVs default to F3 and can be overridden with --fibro-features/--endo-features. --source-base must contain tables/gwas/GWAS_unique_trait_tissue.csv, tables/gwas/gwas_download_url.tsv and all referenced gwas/SC_G_*/magma_gene.genes.out files. These are precomputed gene statistics; no new MAGMA calculation is performed. A versioned HGNC TSV and complete public download cache are additional inputs. --reference optionally supplies the separately obtained original GWAS_map.py for exact numeric parity; without it no original-reference parity is claimed. Default outputs go to ignored outputs/gwas, not the published result files.

## Current results and reproducibility limits

The published edition has 830 scored-GWAS datasets (784 sc2GWAS and 46 public precomputed MAGMA tables), 54,745 exact Catalog labels and 16 query sets. Figure 4 uses exploratory reference q≤0.25; all-testable sensitivity changes query-background restriction and the correction family. Positional gene annotation does not establish causality.

[Complete scored-GWAS tests](tables/gwas_enrichment/all_results.csv.gz) · [Two global Catalog families](tables/expanded_traits/GWASCatalog/by_gene_set/) · [Selected source coverage](figures/source_data/C_selected_GWAS_coverage.csv)

The original raw tables for SC_G_706 and SC_G_680 were unavailable at the current audit; their saved aggregate results remain public. Full raw-score regeneration requires recovering those inputs. The public validator can reproduce aggregate correction families without them. Public URLs can change releases; use the original cached snapshots and hashes to reproduce the dated analysis. Optional third-party resources retain their original terms.
