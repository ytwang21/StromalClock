# Project scripts — five-figure layout

The current public modules are F1_StromalAtlas, F2_ModelPerformance, F3_Model features, F4_GWAS analysis and F5_Drug response. Source-project paths in audit records remain separate provenance. Historical publication helpers cannot overwrite this layout.

## Current verification and document build

```bash
python scripts/sync_paper_figures.py --source-root /path/to/StromalClock
python scripts/build_results_documents.py
python scripts/render_results_documents.py --soffice /path/to/soffice
# Inspect every page and record the current hash-bound visual review.
python scripts/finalize_release_assets.py
python scripts/validate_results_release.py
python scripts/validate_repository.py --write-checksums
python scripts/validate_repository.py --verify-checksums
python -m unittest discover -s tests -v
```

The figure sync verifies reviewed source-image hashes at current public destinations. Its optional --apply restores those exact reviewed bytes; it does not introduce unreviewed new results or recreate retired root directories. A new scientific edition requires a new evidence audit. Build Word from the public Markdown after a path or text change, then render and inspect it again.

## Analysis entry points

[Atlas workflow](../workflows/atlas/) · [Model workflow](../workflows/benchmark/) · [CellAge workflow](../workflows/cellage/) · [Complete GWAS pipeline](../F4_GWAS%20analysis/README.md) · [Complete drug-response pipeline](../F5_Drug%20response/README.md).

The downstream pipelines take explicit resource/input paths, default to ignored outputs/ and preserve the published statistical definitions. Their input requirements and raw-source limitations are documented in the corresponding module. Use original resource snapshots to reproduce the dated results; downloads of later releases are new analyses.
