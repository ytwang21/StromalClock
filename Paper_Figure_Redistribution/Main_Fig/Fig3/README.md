# Figure 3 — Stable features and functional/regulatory context

Current edition: 2026-12-17. [All five figures](../../README.md) · [English Results](../../../docs/results/README.md)

![Figure 3](Fig3.png)

[Original vector PDF](Fig3.pdf) · [Original PNG](Fig3.png) · [Source caption](figure_caption.md) · [Panel/source manifest](../../../audit/figure_manifest.csv)

The source PNG/PDF bytes are copied unchanged. Independent panels and available source tables are retained in this directory. See the source caption for panel lettering and inference units. Figure 2 was updated on 17 December to distinguish StromalClock (the clock workflow) from TabulaStromal (the associated webserver/database extension); its scientific values are unchanged.

Fig3. Stable features and biological context.

A–B, fibroblast and endothelial stable-feature counts, respectively; values and original general-state colors are unchanged, with tighter bar/legend spacing and no descriptive panel titles.

C–D, Fibroblast and Endothelial, respectively: unique stable genes intersected with seven original source-defined aging/senescence sets: SenMayo, CellAge, SigRS, SenUp, AgingAtlas, ASIG and GenAge. SASP is excluded from this plot, without altering the source definition files. Original HGNC normalization is retained. Removing SASP is followed by recomputation of exact combinations among the remaining seven sets; all nonempty combinations are displayed, while each retained set's marginal count matches the original version. Bars above the dot matrix count unique genes in each exact combination; bars to its left count the overlapping marginals. These are annotation intersections, not a new enrichment test. Complete per-gene memberships, exact combinations and overlap genes are in source_data/C_*.

E–F, Fibroblast and Endothelial, respectively: overall ORA results integrated into one pathway list per lineage instead of separate database blocks. All existing GO BP/CC/MF, KEGG, Reactome and Hallmark results meeting FDR <0.10 and overlap >=3 are eligible. Exact normalized pathway-name duplicates are collapsed; in the current results, two redundant Reactome annotations (Metallothioneins Bind Metals / Response to Metal Ions) share precisely MT1E, MT1M, MT1X and MT2A and are represented as Metallothionein-mediated metal-ion response. Other pathways with related biology but different gene support are retained separately. Bubble values (ratio, overlap, p and q) come from the original lowest-FDR representative term, not a pooled gene union or a newly calculated test. Source membership and representative selection are fully recorded in D_enrichment_merge_members.csv and D_merged_enrichment_displayed.csv. Colors encode -log10(original per-library BH FDR), capped at 3; area = 18 + 7*overlap (pt²). Filled points: FDR <0.05; hollow: exploratory 0.05–0.10. The bottom prose footnote is removed; statistical legends remain.

G–H, Fibroblast and Endothelial, respectively: original shared-TF heatmap contents, unchanged. Only the outer descriptive title, empty margins and bottom explanatory prose are removed. Original symbols still mean: open circle = celltype top-five TF candidate; asterisk = BH q <0.05; grey = fewer than two prior target overlaps. The heatmap color is descriptive -log10(ORA p).

I–J, Fibroblast and Endothelial, respectively: the original circular TF/target GRNs, retaining node membership, edge membership, colors and coefficient scales; outer descriptive title removed. Networks are not inferred again. TF_literature_annotations.csv is historical and not displayed in these unchanged networks/heatmaps.

Layout: three rows. Top: A, B, and C above D. Middle: E, F, G, H. Bottom: I, J. Each lineage has independent enrichment, TF, and GRN panel files. All panel letters are 33 pt. Canvas: 26.24 × 28.94 inches (width × height), versus 14 × 38.01 inches previously. GRN circle diameters increase from 5.28 to 9.86 inches (1.866×). Each network retains its four vertically aligned legends. Gene/TF labels are 14 pt; celltype labels 10 pt; legend text 12 pt. Scientific source CSVs, graph coordinates/edges, enrichment statistics and other figures are unchanged. The seven-set source tables retain their original C_* identifiers; enrichment source tables retain D_*; original TF and graph tables retain Fig3E_* and Fig3F_*. These are data provenance identifiers, not the new panel letters.


Current palette update (2026-12-16): Fibroblast #B84C55; Endothelial #337CB5. Subtype colors follow Main Fig1 B/C; fine Celltype colors follow the existing Extend Fig1 A/B UMAP palette. Fig1 main J/K retains one parent subtype each; full and 30–90 standalone curves use the same canonical subtype/fine maps. Fig3 enrichment colors show raw BH FDR; TF rows cluster the saved ORA activity profiles using average linkage and Euclidean distance, without new functional labels or tests. Fig4 F and Fig5 E–H put Fibroblast first. Fig5 B retains all 54 source drugs × 12 signatures, plus target/MOA/indication/subtype/lineage/support annotations; displayed correlation and p/q values are unchanged.
