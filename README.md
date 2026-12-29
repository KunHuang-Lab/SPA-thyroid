# SPA-thyroid: Network toxicology of synthetic phenolic antioxidants and thyroid function

Data and code for **Figure 7 and Table S9** of the manuscript *Association between synthetic phenolic antioxidants and thyroid function in children: Integration of metabolomics and network toxicology analysis*.

This repository contains public-database gene lists, protein associations, Cytoscape/MCODE/cytoHubba analyses, GO/KEGG enrichment results, and modular R scripts. It contains no individual-level cohort, clinical, or metabolomics records.

[Figure 7A](results/Figure7A_venn_reproduced.pdf) · [Figure 7B](results/Figure7B_GO_top10_reproduced.pdf) · [Figure 7C](results/Figure7C_KEGG_top20_reproduced.pdf) · [34 shared targets](results/shared_targets_34.csv) · [Cytoscape session](03_network_analysis/SPA_thyroid_STRING_MCODE.cys)

## Repository Structure

```text
.
├── 01_data_collection/       # CTD & GeneCards exports + target screening script (Figure 7A)
├── 02_ppi_network/           # STRING PPI network (.tsv / .sif) + topology check (Figure 7D)
├── 03_network_analysis/      # Cytoscape 3.10.3 session (.cys) + session verification
├── 04_mcode_analysis/        # MCODE v2.0.3 parameters, node table & verification (Figure 7F)
├── 05_cytohubba_analysis/    # cytoHubba 5-algorithm top-10 CSVs & verification (Figure 7E, Table S9)
├── 06_enrichment_analysis/   # GO & KEGG enrichment script (Figure 7B–C; live & --offline)
├── results/                  # Archived summary tables, enrichment tables, Figure 7A–C PDFs, sessionInfo
├── CITATION.cff
├── LICENSE
├── .gitignore
└── README.md
```

## Reproduce the Analyses

Run all six steps from the repository root after installing the R packages listed below. Generated files are written under `reproduced/` (ignored by Git), leaving archived files in `results/` unchanged.

```bash
Rscript --vanilla 01_data_collection/01_target_screening.R
Rscript --vanilla 02_ppi_network/02_verify_ppi_network.R
Rscript --vanilla 03_network_analysis/03_verify_cytoscape_session.R
Rscript --vanilla 04_mcode_analysis/04_verify_mcode.R
Rscript --vanilla 05_cytohubba_analysis/05_verify_cytohubba.R
Rscript --vanilla 06_enrichment_analysis/06_go_kegg_enrichment.R
```

- **Offline alternative for Step 06** — rerun GO enrichment and rebuild Figure 7C from the [archived KEGG table](results/KEGG_clusterProfiler.csv) without a live KEGG REST request:

```bash
Rscript --vanilla 06_enrichment_analysis/06_go_kegg_enrichment.R --offline
```

### Software

The reference run used R 4.3.0 and Bioconductor 3.18 annotations. See [R_sessionInfo.txt](results/R_sessionInfo.txt) for the live KEGG query time and the complete R session.

| Source | Packages / Software |
| --- | --- |
| CRAN | dplyr 1.1.4, ggplot2 4.0.1, ggvenn 0.1.19, gridExtra 2.3, igraph 2.2.1, jsonlite 2.0.0 |
| Bioconductor | clusterProfiler 4.10.1, enrichplot 1.22.0, org.Hs.eg.db 3.18.0, AnnotationDbi 1.64.1, GO.db 3.18.0 |
| Network analysis | Cytoscape 3.10.3, cytoHubba 0.1, MCODE 2.0.3 |

```r
install.packages(c("BiocManager", "dplyr", "ggplot2", "ggvenn", "gridExtra", "igraph", "jsonlite"))
BiocManager::install(c("clusterProfiler", "enrichplot", "org.Hs.eg.db", "AnnotationDbi", "GO.db"),
                     update = FALSE, ask = FALSE)
```

## Workflow Summary

### 01. Data Collection & Target Screening (Figure 7A)

- [CTD](01_data_collection/raw_CTD/) (accessed 2025-12-08): pooled SPAs include BHA (`D002083`, 165 rows), 4-tBP (`C006862`, 29), BHT-CHO (`C513957`, 6), and BHT-OH (`C010915`, 1). Disease exports retain default mapped and descendant MeSH terms.
- [GeneCards](01_data_collection/raw_GeneCards/) (accessed 2025-12-17): pooled SPAs include BHA (162 rows) and 4-tBP (36). For each condition, records are sorted by descending `Relevance_score` and the first `floor(n/2)` rows are retained before deduplication (`Thyroiditis` reached the 50,000-row web-export cap).
- Pooling and deduplicating within each database yielded 186 CTD and 190 GeneCards SPA targets (**53 genes** in both). Intersecting with the four thyroid conditions yielded **34 shared targets** present in at least two conditions ([intersection_summary.csv](results/intersection_summary.csv), [shared_targets_34.csv](results/shared_targets_34.csv)):

| Condition | CTD ID | GeneCards rows | Genes in both databases | Overlap with the 53 |
| --- | --- | ---: | ---: | ---: |
| Hyperthyroidism (HT) | D006980 | 2,161 | 721 | 11 |
| Hyperthyroxinemia (HT4) | D006981 | 37 | 8 | 0 |
| Thyroiditis | D013966 | 50,000 | 13,823 | 53 |
| Abnormal thyroid hormone metabolism (ATHM) | C566454 | 14,081 | 3,096 | 32 |

### 02–05. PPI Network, Cytoscape Session, MCODE & cytoHubba (Figures 7D–F, Table S9)

- **02_ppi_network (Figure 7D):** Human [STRING network](02_ppi_network/string_interactions_short.tsv) (exported 2025-12-18, `combined_score ≥ 0.400`) contains **32 connected nodes** and **201 undirected edges**; `GSTT1` and `LPO` have no retained edges. `string_interactions_short.sif` encodes the identical topology.
- **03_network_analysis:** [SPA_thyroid_STRING_MCODE.cys](03_network_analysis/SPA_thyroid_STRING_MCODE.cys) stores the complete network and MCODE annotations in Cytoscape 3.10.3; `03_verify_cytoscape_session.R` verifies it in memory against the STRING TSV and MCODE node table.
- **04_mcode_analysis (Figure 7F):** MCODE v2.0.3 (`degreeCutoff = 2`, `nodeScoreCutoff = 0.02`, `kCore = 2`, `maxDepthFromStart = 100`, `haircut = true`, `fluff = false`, `includeLoops = false`) identified two modules ([MCODE_clusters_summary.json](04_mcode_analysis/MCODE_clusters_summary.json), [MCODE_node_table.csv](04_mcode_analysis/MCODE_node_table.csv)) and 17 unclustered nodes:

| Module | Seed | Score | Members |
| --- | --- | ---: | --- |
| 1 | TP53 | 10.0 | CASP3, HMOX1, IL6, JUN, MAPK3, NFE2L2, NFKB1, PTGS2, TNF, TP53 |
| 2 | SOD1 | 3.0 | EGFR, FOS, MAPK14, NQO1, SOD1 |

- **05_cytohubba_analysis (Figure 7E, Table S9):** Five cytoHubba top-10 tables ([05_cytohubba_analysis/](05_cytohubba_analysis/)) cover MCC, Degree, EPC, BottleNeck, and MNC. `05_verify_cytohubba.R` independently recalculates MCC, Degree, and MNC on the 32-node network, checks EPC and BottleNeck exports, and verifies the five-way intersection: **TP53, IL6, JUN, NFE2L2, TNF**.

### 06. GO and KEGG Enrichment Analysis (Figures 7B–C)

The candidate background (`ctd_all`, 14,054 symbols → **14,034 unique Entrez IDs**) is the union of the SPA intersection and the four condition intersections. All 34 shared targets mapped. Both GO and KEGG use BH correction (`pvalueCutoff = 0.05`, `qvalueCutoff = 0.2`).

| Collection | Annotated targets | Annotated background | Significant terms | Shown |
| --- | ---: | ---: | ---: | ---: |
| [GO biological process](results/GO_BP_clusterProfiler.csv) | 34 | 13,104 | 593 | 10 |
| [GO cellular component](results/GO_CC_clusterProfiler.csv) | 34 | 13,566 | 2 | 2 |
| [GO molecular function](results/GO_MF_clusterProfiler.csv) | 34 | 13,332 | 26 | 10 |
| [KEGG human pathways](results/KEGG_clusterProfiler.csv) | 32 | 6,969 | 127 | 20 |

- **Figure 7B:** Top terms per ontology ranked by BH-adjusted P value, then raw P value ([GO_BP_CC_MF_top10_combined.csv](results/GO_BP_CC_MF_top10_combined.csv)).
- **Figure 7C:** Top 20 KEGG pathways ([KEGG_top20.csv](results/KEGG_top20.csv)) plotted by −log₁₀(FDR), 6 discrete FDR color bins (boundaries at 10⁻¹¹, 10⁻⁹, 10⁻⁸, 10⁻⁷, 10⁻⁶), and greedy gene-set grouping at Jaccard similarity ≥ 0.8 (`GroupID`, `PlotRow`).

## Citation and Reuse

Please cite the manuscript listed in [CITATION.cff](CITATION.cff) and acknowledge the source databases. The [MIT License](LICENSE) covers the analysis scripts; third-party database exports remain governed by CTD, GeneCards, STRING (CC BY 4.0), Gene Ontology, and KEGG terms.
