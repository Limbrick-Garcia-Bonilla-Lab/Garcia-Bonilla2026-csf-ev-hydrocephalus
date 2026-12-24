# Runs the whole pipeline. From a terminal in this folder:  Rscript run_all.R
# or in RStudio: open phh_proteomics.Rproj, then source("run_all.R").
steps <- c("R/01_build_eset.R",   # read, check, filter, log2, normalise, QC
           "R/02_limma.R",        # limma on observed values + detection tests (sensitivity)
           "R/02b_limpa.R",       # limpa / DPC-Quant (primary) + normalisation sensitivity
           "R/03_enrichment.R",   # volcano, GO ORA and GSEA on the primary tables
           "R/04_go_plots.R",     # GO dot plots from the enrichment tables (ggplot2 only)
           "R/05_pca.R")          # PCA of all samples
for (s in steps) {
  message("\n### ", s)
  local(source(s, local = TRUE))
}
