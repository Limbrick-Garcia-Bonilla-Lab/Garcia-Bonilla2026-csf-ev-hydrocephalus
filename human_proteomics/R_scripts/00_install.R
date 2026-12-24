# Run once per machine, not as part of the pipeline.
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c(
  "Biobase", "limma", "limpa", "readxl",
  "clusterProfiler", "org.Hs.eg.db", "enrichplot", "EnhancedVolcano", "ggplot2"
), update = FALSE)
