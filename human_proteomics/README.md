# PHH CSF proteomics re-analysis: scripts

## Setup and run

1. Put `measurements.xlsx`, `fdata.xlsx` and `pdata.xlsx` in `data/` (not included here).
2. Once per machine: `source("R/00_install.R")` (Biobase, limma, limpa, clusterProfiler, org.Hs.eg.db, enrichplot, EnhancedVolcano, ggplot2, readxl).
3. Open `phh_proteomics.Rproj` in RStudio and run `source("run_all.R")`, or from a terminal in this folder: `Rscript run_all.R`.

The scripts find `config.R` and the data whether the working directory is this folder or `R/`. All settings (groups, contrasts, filters, cutoffs, normalisation, GO ontologies) are in `R/config.R`. Everything is written to `output/`.

## Steps

| Script | What it does |
|---|---|
| `R/01_build_eset.R` | Reads and cross-checks the three spreadsheets; removes MaxQuant contaminant/decoy entries (`CON__`, `REV__`); converts the pdata labels `PHH.V`/`PHH.LP` to `PHH_V`/`PHH_LP`; treats zero intensities as not detected (NA); keeps proteins detected in >= 50% of samples in at least one group; log2; median-normalises on the proteins detected in every sample; QC plots. |
| `R/02_limma.R` | Sensitivity analysis: limma on observed values only (proteins with >= 3 values in each group compared), plus Fisher's exact tests of detection frequency. |
| `R/02b_limpa.R` | **Primary analysis.** limpa: detection probability curve, DPC-Quant (a value and standard error for every protein in every sample), then limma with precision weights, a group-means model with explicit contrasts and robust empirical Bayes. Also writes the alternative (all-protein) normalisation as a sensitivity analysis. |
| `R/03_enrichment.R` | Volcano plots and GO enrichment (clusterProfiler) for each comparison, for each ontology in `GO_ONTOLOGIES` (default BP and CC): over-representation of hits (all / up / down) against the analysed proteins as background, and GSEA on all proteins ranked by moderated t. |
| `R/04_go_plots.R` | GO dot plots drawn from the enrichment tables with ggplot2 only (works whatever the enrichplot version; can be rerun without Bioconductor). |
| `R/05_pca.R` | PCA of all samples on the limpa DPC-Quant abundances. |
| `R/legacy_limma_paeni.R` | Cleaned version of the older PIH (Paeni) limma script; not part of `run_all.R`. |

Contrasts are named `A_vs_B`: logFC = log2(A/B), positive = higher in A. Hits = adj. P < 0.05 and |log2FC| > 1.

## Protein-protein interaction networks

The networks were not made with these scripts. They were built from STRING v12 (string-db.org, Homo sapiens), using high-confidence interactions (combined score >= 0.7) among each comparison's hits in `output/limpa/`. For comparisons with more than 200 hits, the 200 with the smallest adjusted P were used. Any STRING client (the STRINGdb R package, Cytoscape's stringApp, or the STRING website) with these settings will give the same edges.

## Notes

- If enrichplot's plots fail with errors such as "no applicable method for `@` applied to an object of class NULL", ggplot2 4.x is clashing with older Bioconductor plotting packages. The GO tables are still written correctly, and `04_go_plots.R` draws the dot plots. Updating Bioconductor (`BiocManager::install(version = "3.22")`) fixes the enrichplot figures.
- On older limpa releases without `dpcQuantByRow()`, `02b_limpa.R` uses `dpcQuant()` with one row per protein, which gives identical results.
