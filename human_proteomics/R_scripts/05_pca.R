# 05  PCA of all samples on the limpa DPC-Quant abundances (the values used for the tests).
# Output: output/figures/PCA_all_samples.pdf (PC1 vs PC2, PC1 vs PC3), output/pca_scores.csv

source(if (file.exists("R/config.R")) "R/config.R" else "config.R")
suppressPackageStartupMessages({
  library(Biobase)
  library(ggplot2)
})

E   <- readRDS(file.path(OUT_DIR, "limpa_fit.rds"))$primary$y$E   # proteins x samples, no NAs
obj <- readRDS(ESET_FILE)
grp <- droplevels(pData(obj)[[GROUP_VAR]])
stopifnot(identical(colnames(E), sampleNames(obj)), !anyNA(E))

pc <- prcomp(t(E), center = TRUE, scale. = FALSE)
ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
cat("Variance explained, PC1-5 (%):", ve[1:5], "\n")

df <- data.frame(sample = colnames(E), group = grp, pc$x[, 1:4])
write.csv(df, file.path(OUT_DIR, "pca_scores.csv"), row.names = FALSE)

labels <- c(Control = "Control", Congenital = "Congenital", IVH = "IVH", PHH_LP = "PHH-LP", PHH_V = "PHH-V")
cols   <- c(Control = "grey45", Congenital = "#1b9e77", IVH = "#7570b3", PHH_LP = "#d95f02", PHH_V = "#e7298a")

pca_plot <- function(a, b) {
  ia <- as.integer(sub("PC", "", a)); ib <- as.integer(sub("PC", "", b))
  ggplot(df, aes(.data[[a]], .data[[b]], colour = group)) +
    geom_point(size = 3, alpha = 0.9) +
    geom_text(aes(label = sample), size = 2.3, vjust = -1, show.legend = FALSE) +
    scale_colour_manual(values = cols, labels = labels, name = NULL) +
    labs(x = sprintf("%s (%.1f%%)", a, ve[ia]), y = sprintf("%s (%.1f%%)", b, ve[ib]),
         title = sprintf("PCA of CSF proteomes, all %d samples", ncol(E)),
         subtitle = sprintf("limpa DPC-Quant log2 abundance, %d proteins, median-normalised", nrow(E))) +
    theme_bw(base_size = 12) +
    theme(plot.subtitle = element_text(size = 9))
}

pdf(file.path(FIG_DIR, "PCA_all_samples.pdf"), width = 8, height = 6.5)
print(pca_plot("PC1", "PC2"))
print(pca_plot("PC1", "PC3"))
invisible(dev.off())
