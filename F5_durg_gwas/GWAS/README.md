# Current Figure 4 — genetic trait context

![Figure 4](../../Paper_Figure_Redistribution/Main_Fig/Fig4/Fig4.png)

[Panels, caption and measured source tables](../../Paper_Figure_Redistribution/Main_Fig/Fig4/README.md). The current reference-mode display uses q ≤ 0.25 across 16 gene sets and 830 precomputed scored-GWAS datasets (784 sc2GWAS and 46 public MAGMA tables); no new MAGMA calculation was performed. Complete scored-GWAS families and the two global Catalog families supporting panel G are exported under tables/.

Reference hypergeometric tests use the full input query and omit zero-overlap tests from BH. FDR_all_testable additionally restricts queries to the measured background and includes all eligible tests. These definitions change both query construction and multiplicity, so their q values are not interchangeable. Direct aging-related Catalog results shown in G are exploratory; none meets all-testable q < 0.05. Positional mapping does not identify causal genes or a stromal site of action.

Panel C retains saved aggregate results for SC_G_706 and SC_G_680; the original raw score tables were unavailable at the current audit. See C_selected_GWAS_coverage.csv for this reproducibility limitation. Older iFibro/FADS2 display files are historical and are not the current Figure 4 claim.
