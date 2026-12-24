# 03  Volcano plots and GO enrichment for each limma table.
# Replaces GSEA_prot.R / GSEA.R.
#   ORA  : enrichGO on hits (all, up, down), background = proteins actually tested
#   GSEA : gseGO on all tested proteins ranked by moderated t
# Usage:  Rscript R/03_enrichment.R                    # every table in PRIMARY_DE_DIR (output/limpa/)
#         Rscript R/03_enrichment.R path/to/table.csv  # specific tables (e.g. the legacy Paeni output)
# Output: output/enrichment/<contrast>_<ONT>_{ORA,GSEA}.csv for each ontology in GO_ONTOLOGIES,
#         output/figures/<contrast>_volcano.pdf, output/figures/<contrast>_<ONT>_enrichplot.pdf

source(if (file.exists("R/config.R")) "R/config.R" else "config.R")
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(EnhancedVolcano)
  library(ggplot2)
})

MIN_ORA_HITS <- 5      # skip ORA when fewer hits than this

## Symbol -> Entrez, joined by name (never by position) -----------------------
map_to_entrez <- function(symbols) {
  symbols <- unique(symbols)
  m <- suppressMessages(suppressWarnings(bitr(symbols, "SYMBOL", "ENTREZID", OrgDb = org.Hs.eg.db)))
  miss <- setdiff(symbols, m$SYMBOL)
  if (length(miss)) {           # retry outdated symbols as aliases
    a <- suppressMessages(suppressWarnings(tryCatch(bitr(miss, "ALIAS", "ENTREZID", OrgDb = org.Hs.eg.db),
                                                    error = function(e) NULL)))
    if (!is.null(a)) m <- rbind(m, setNames(a, c("SYMBOL", "ENTREZID")))
  }
  m <- m[!duplicated(m$SYMBOL), ]   # one Entrez ID per symbol
  setNames(m$ENTREZID, m$SYMBOL)
}

read_de_table <- function(f) {
  d <- read.csv(f, check.names = FALSE)
  if (!"gene" %in% names(d)) names(d)[1] <- "gene"   # older tables: symbols in the row-name column
  need <- c("gene", "logFC", "t", "adj.P.Val")
  if (!all(need %in% names(d))) stop(f, " lacks columns: ", paste(setdiff(need, names(d)), collapse = ", "))
  d
}

has_terms <- function(x, n = 1) !is.null(x) && nrow(as.data.frame(x)) >= n

run_enrichment <- function(de_file) {
  label <- tools::file_path_sans_ext(basename(de_file))
  d <- read_de_table(de_file)
  message("== ", label)

  volcano <- EnhancedVolcano(d, lab = d$gene, x = "logFC", y = "adj.P.Val",
                             pCutoff = ADJ_P_CUTOFF, FCcutoff = LOGFC_CUTOFF,
                             ylab = bquote(~-Log[10] ~ "adj. P"),
                             labSize = 4, colAlpha = 0.9,
                             col = c("grey30", "forestgreen", "royalblue", "red2"),
                             title = label, subtitle = NULL,
                             caption = sprintf("%d proteins tested", nrow(d)))

  sym2eg <- map_to_entrez(d$gene)
  d$ENTREZID <- unname(sym2eg[d$gene])
  message(sprintf("  %d of %d proteins mapped to Entrez IDs", sum(!is.na(d$ENTREZID)), nrow(d)))
  d <- d[!is.na(d$ENTREZID), ]
  d <- d[order(-abs(d$t)), ]
  d <- d[!duplicated(d$ENTREZID), ]      # several symbols -> one ID: keep the strongest

  universe <- d$ENTREZID
  fc <- setNames(d$logFC, d$ENTREZID)
  hit <- d$adj.P.Val < ADJ_P_CUTOFF & abs(d$logFC) > LOGFC_CUTOFF
  hit_sets <- list(all  = d$ENTREZID[hit],
                   up   = d$ENTREZID[hit & d$logFC > 0],
                   down = d$ENTREZID[hit & d$logFC < 0])

  ora <- lapply(hit_sets, function(g) {
    if (length(g) < MIN_ORA_HITS) return(NULL)
    enrichGO(g, OrgDb = org.Hs.eg.db, ont = GO_ONT, universe = universe, readable = TRUE)
  })
  ora_tab <- do.call(rbind, lapply(names(ora), function(s)
    if (has_terms(ora[[s]])) cbind(hit_set = s, as.data.frame(ora[[s]]))))
  if (!is.null(ora_tab)) write.csv(ora_tab, file.path(ENRICH_DIR, paste0(label, "_", GO_ONT, "_ORA.csv")), row.names = FALSE)

  ranks <- sort(setNames(d$t, d$ENTREZID), decreasing = TRUE)
  gsea <- gseGO(ranks, OrgDb = org.Hs.eg.db, ont = GO_ONT, minGSSize = 10, maxGSSize = 500,
                pvalueCutoff = ADJ_P_CUTOFF, eps = 0, seed = TRUE, verbose = FALSE,
                nPermSimple = 10000)   # passed to fgsea; avoids NA p-values for lopsided gene sets
  if (has_terms(gsea)) {
    gsea <- setReadable(gsea, org.Hs.eg.db, "ENTREZID")
    write.csv(as.data.frame(gsea), file.path(ENRICH_DIR, paste0(label, "_", GO_ONT, "_GSEA.csv")), row.names = FALSE)
  }
  message(sprintf("  GO %s. hits: %d up, %d down; ORA terms (all/up/down): %s; GSEA terms: %d", GO_ONT,
                  length(hit_sets$up), length(hit_sets$down),
                  paste(sapply(ora, function(x) if (is.null(x)) "-" else nrow(as.data.frame(x))), collapse = "/"),
                  if (has_terms(gsea)) nrow(as.data.frame(gsea)) else 0))

  # Each plot is drawn on its own: if one fails (enrichplot and ggplot2 versions
  # do not always agree), the message names it and the rest still get drawn.
  # The plot is built completely before a page is started, so a failure
  # leaves no blank page behind.
  page_used <- FALSE
  safe_plot <- function(what, p) {
    g <- tryCatch(ggplotGrob(p), error = function(e) {
      message(sprintf("  ! %s plot '%s' skipped: %s", label, what, conditionMessage(e)))
      NULL
    })
    if (is.null(g)) return(invisible())
    if (page_used) grid::grid.newpage()
    grid::grid.draw(g)
    page_used <<- TRUE
  }

  if (GO_ONT == GO_ONTOLOGIES[1]) {           # volcano once per comparison
    pdf(file.path(FIG_DIR, paste0(label, "_volcano.pdf")), width = 11, height = 9)
    print(volcano)
    invisible(dev.off())
  }
  # enrichplot figures (optional; 04_go_plots.R draws dot plots from the tables regardless)
  pdf(file.path(FIG_DIR, paste0(label, "_", GO_ONT, "_enrichplot.pdf")), width = 11, height = 9)
  on.exit(invisible(dev.off()), add = TRUE)   # close the PDF even after an error
  grid::grid.newpage()                         # page 1 exists before any plot is built
  for (s in names(ora)) {
    x <- ora[[s]]
    if (!has_terms(x)) next
    ttl <- sprintf("%s: GO %s ORA, %s hits", label, GO_ONT, s)
    safe_plot(paste("ORA dotplot", s), dotplot(x, showCategory = 30) + ggtitle(ttl))
    safe_plot(paste("ORA cnetplot", s), cnetplot(x, foldChange = fc) + ggtitle(ttl))
    safe_plot(paste("ORA heatplot", s), heatplot(x, foldChange = fc) + ggtitle(ttl))
    if (has_terms(x, 2)) safe_plot(paste("ORA emapplot", s), emapplot(pairwise_termsim(x)) + ggtitle(ttl))
  }
  if (has_terms(gsea)) {
    safe_plot("GSEA dotplot", dotplot(gsea, showCategory = 15, split = ".sign") + facet_grid(. ~ .sign) +
                ggtitle(sprintf("%s: GO %s GSEA", label, GO_ONT)))
    if (has_terms(gsea, 2)) safe_plot("GSEA emapplot", emapplot(pairwise_termsim(gsea)) +
                                        ggtitle(sprintf("%s: GSEA", label)))
  }
  invisible(list(ora = ora, gsea = gsea))
}

de_files <- commandArgs(trailingOnly = TRUE)
if (!length(de_files)) de_files <- list.files(PRIMARY_DE_DIR, pattern = "\\.csv$", full.names = TRUE)
results <- list()
for (GO_ONT in GO_ONTOLOGIES) {
  message("\n##### GO ", GO_ONT)
  results[[GO_ONT]] <- lapply(setNames(de_files, basename(de_files)), run_enrichment)
}
