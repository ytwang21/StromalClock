# StromalClock naming update — 18 December 2026

This release updates names, file paths, document headings and repository links. The scientific edition remains the 17 December snapshot. Original numerical-audit dates and version-bound source hashes are preserved; no new model training or scientific reanalysis is claimed.

# Current public evidence and provenance

The current release is the 17 December 2026 five-figure edition. [current_release.json](current_release.json) defines its scope; [figure_manifest.csv](figure_manifest.csv) identifies all ten master PNG/PDF files. The [evidence register](../evidence/evidence_registry.csv) contains 278 records with original row selectors, public evidence locations and interpretation limits.

The [local scientific receipt](local_scientific_audit.json) records 397 numerical/statistical checks performed on the original inputs. Clinical sample-pair predictions remain private; corresponding aggregate metrics and the source hashes/receipt are public. A local receipt is not misrepresented as a new public rerun. [source_recheck.csv](source_recheck.csv) rechecks the 89 recorded sources; only Figure 2's README and caption naming text changed after that audit, with registered scientific tables unchanged.

Complete aggregate correction families are exported for functional ORA, TF prior-target ORA, GWAS Catalog, complete scored-GWAS tests, and drug-response correlations. `scripts/validate_results_release.py` recalculates eligible BH families and selected aggregate statistics from these public files. Source PNG/PDF hashes must match unchanged original bytes. Public release checks and Word rendering receipts bind to the exact delivered artifacts.

file_inventory.csv and figure_inventory.csv describe the source five-figure edition and directly audited inputs, including metadata for inputs that are not redistributed. released_assets.csv describes actual public files and distinguishes historical files from current exports. Historical 25 November counts are retained in [historical_release_20261125.json](historical_release_20261125.json) and are not current-release counts. The older million-entry discovery is not claimed as a fresh read of every file.

The exclusions VenEC_CLU_eye_audit and F3_features/Age10_20_audit_20261117 remain in force. Clinical sample identifiers/predictions, raw expression matrices, model weights and credentials are not published by this update. Cancer ModelID point rows in Figure 5 are public CCLE/PRISM cell-line observations, not human-cohort participant records. Full unsubmitted manuscript chapters are not part of this export.
