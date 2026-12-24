# 04  GO dot plots drawn from the enrichment tables written by 03_enrichment.R.
# Uses ggplot2 only, so it works whatever the enrichplot version, and can be rerun
# without Bioconductor. One PDF per comparison: ORA (up, down) and GSEA (activated, suppressed).
# Output: output/figures/<contrast>_GO_<ONT>_dotplots.pdf

source(if (file.exists("R/config.R")) "R/config.R" else "config.R")
suppressPackageStartupMessages(library(ggplot2))

N_TERMS <- 15     # terms shown per panel

wrap <- function(x, width = 50) vapply(x, function(s) paste(strwrap(s, width), collapse = "\n"), "")
ratio <- function(r) vapply(strsplit(r, "/"), function(z) as.numeric(z[1]) / as.numeric(z[2]), 0)

panel <- function(d, x, size, xlab, title) {
  d <- d[order(d$p.adjust), ][seq_len(min(N_TERMS, nrow(d))), ]
  d$term <- factor(wrap(d$Description), levels = rev(wrap(d$Description)))
  ggplot(d, aes(x = .data[[x]], y = term, size = .data[[size]], colour = p.adjust)) +
    geom_point() +
    scale_colour_gradient(low = "#b2182b", high = "#2166ac", name = "adj. P") +
    scale_size_area(max_size = 7, name = if (size == "Count") "Proteins" else "Set size") +
    labs(x = xlab, y = NULL, title = title) +
    theme_bw(base_size = 11) +
    theme(axis.text.y = element_text(size = 8, lineheight = 0.85),
          plot.title = element_text(face = "bold", size = 11))
}

ONT_NAMES <- c(BP = "biological process", CC = "cellular component", MF = "molecular function")
files <- list.files(ENRICH_DIR, pattern = "_(BP|CC|MF)_(ORA|GSEA)\\.csv$")
keys <- unique(sub("_(ORA|GSEA)\\.csv$", "", files))          # <contrast>_<ONT>
for (key in keys) {
  ont <- sub(".*_", "", key); k <- sub("_(BP|CC|MF)$", "", key)
  plots <- list()
  f_ora <- file.path(ENRICH_DIR, paste0(key, "_ORA.csv"))
  if (file.exists(f_ora)) {
    ora <- read.csv(f_ora)
    ora$GeneRatioNum <- ratio(ora$GeneRatio)
    for (s in c("up", "down")) {
      d <- ora[ora$hit_set == s & ora$p.adjust < ADJ_P_CUTOFF, ]
      if (nrow(d)) plots[[length(plots) + 1]] <- panel(d, "GeneRatioNum", "Count", "Gene ratio",
        sprintf("%s: GO %s over-representation, proteins %s", k, ONT_NAMES[[ont]], if (s == "up") "higher" else "lower"))
    }
  }
  f_gsea <- file.path(ENRICH_DIR, paste0(key, "_GSEA.csv"))
  if (file.exists(f_gsea)) {
    gs <- read.csv(f_gsea)
    gs <- gs[!is.na(gs$p.adjust) & gs$p.adjust < ADJ_P_CUTOFF, ]
    for (s in c("pos", "neg")) {
      d <- gs[if (s == "pos") gs$NES > 0 else gs$NES < 0, ]
      if (nrow(d)) plots[[length(plots) + 1]] <- panel(d, "NES", "setSize", "Normalised enrichment score",
        sprintf("%s: GO %s GSEA, %s", k, ONT_NAMES[[ont]], if (s == "pos") "higher in first group" else "lower in first group"))
    }
  }
  if (!length(plots)) { message(key, ": no significant GO terms, no plot"); next }
  pdf(file.path(FIG_DIR, paste0(k, "_GO_", ont, "_dotplots.pdf")), width = 9, height = 7.5)
  for (p in plots) print(p)
  invisible(dev.off())
  message(sprintf("%s: %d GO dot plot page(s)", key, length(plots)))
}
