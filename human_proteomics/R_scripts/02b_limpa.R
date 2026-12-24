# 02b  Differential abundance with limpa (primary analysis).
# Missing values are modelled with a detection probability curve (DPC): the chance a protein is
# detected rises with its abundance, so a missing value is evidence of low abundance rather than
# an unknown. DPC-Quant gives every protein a value and a standard error in every sample, and the
# standard errors become precision weights in limma (Li, Cobbold & Smyth 2025).
# Output: output/limpa/<contrast>.csv               primary (LIMPA_NORMALIZATION)
#         output/limpa_sensitivity/<contrast>.csv   the other normalisation
#         output/limpa_summary.csv                  hits per contrast, both normalisations + 02
#         output/figures/02b_limpa_qc.pdf
#         output/limpa_fit.rds

source(if (file.exists("R/config.R")) "R/config.R" else "config.R")
suppressPackageStartupMessages({
  library(Biobase)
  library(limma)
  library(limpa)
})

obj <- readRDS(ESET_FILE)
grp <- droplevels(pData(obj)[[GROUP_VAR]])
log_raw <- assayDataElement(obj, "log2_raw")     # filtered proteins, log2, NA = not detected

## Detection probability curve and DPC-Quant ---------------------------------
dpc_fit <- dpc(log_raw)
cat(sprintf("DPC: intercept %.2f, slope %.2f (50%% detection at log2 intensity %.1f)\n",
            dpc_fit$dpc[1], dpc_fit$dpc[2], -dpc_fit$dpc[1] / dpc_fit$dpc[2]))
# dpcQuantByRow() exists only in newer limpa releases. dpcQuant() with each row as its own
# protein gives identical values and standard errors, so older installs use that instead.
if (exists("dpcQuantByRow", where = asNamespace("limpa"), mode = "function")) {
  yq_raw <- limpa::dpcQuantByRow(log_raw, dpc = dpc_fit, verbose = FALSE)
} else {
  message("limpa ", packageVersion("limpa"), " has no dpcQuantByRow(); using dpcQuant() with one row per protein")
  yq_raw <- suppressMessages(dpcQuant(log_raw, protein.id = rownames(log_raw), dpc = dpc_fit, verbose = FALSE))
  yq_raw <- yq_raw[rownames(log_raw), colnames(log_raw)]
  yq_raw$genes <- yq_raw$genes[, "PropObs", drop = FALSE]   # same columns as dpcQuantByRow()
}
stopifnot(identical(rownames(yq_raw$E), rownames(log_raw)), !anyNA(yq_raw$E))

normalise <- function(y, method) {
  offs <- switch(method,
    reference = apply(log_raw[rowSums(is.na(log_raw)) == 0, , drop = FALSE], 2, median),
    all       = apply(y$E, 2, median),
    stop("LIMPA_NORMALIZATION must be 'reference' or 'all'"))
  y$E <- sweep(y$E, 2, offs - median(offs))
  y
}

## Model ------------------------------------------------------------------------
design <- model.matrix(~ 0 + grp)
colnames(design) <- levels(grp)
cm <- makeContrasts(contrasts = CONTRASTS, levels = design)
colnames(cm) <- names(CONTRASTS)

n_obs <- sapply(levels(grp), function(g) rowSums(!is.na(log_raw[, grp == g, drop = FALSE])))
colnames(n_obs) <- paste0("n_", colnames(n_obs))
annot <- data.frame(gene = rownames(obj), fData(obj)[, c("prot_acc", "prot_desc")],
                    row.names = rownames(obj))

run_limpa <- function(method, out_dir) {
  y <- normalise(yq_raw, method)
  fit <- eBayes(contrasts.fit(dpcDE(y, design, plot = FALSE), cm), robust = TRUE)
  for (k in colnames(cm)) {
    tt <- topTable(fit, coef = k, number = Inf, sort.by = "P")
    involved <- paste0("n_", names(cm[, k])[cm[, k] != 0])
    tt <- cbind(annot[rownames(tt), ], tt, n_obs[rownames(tt), involved, drop = FALSE])
    write.csv(tt, file.path(out_dir, paste0(k, ".csv")), row.names = FALSE)
  }
  list(y = y, fit = fit)
}

other <- setdiff(c("reference", "all"), LIMPA_NORMALIZATION)
primary <- run_limpa(LIMPA_NORMALIZATION, LIMPA_DIR)
sens    <- run_limpa(other, LIMPA_SENS_DIR)
saveRDS(list(dpc = dpc_fit, primary = primary, sensitivity = sens,
             normalization = c(primary = LIMPA_NORMALIZATION, sensitivity = other)),
        file.path(OUT_DIR, "limpa_fit.rds"))

## Summary: primary vs sensitivity vs observed-values limma (02) ---------------
count_hits <- function(tt) {
  h <- tt$adj.P.Val < ADJ_P_CUTOFF & abs(tt$logFC) > LOGFC_CUTOFF
  c(hits = sum(h), up = sum(h & tt$logFC > 0), down = sum(h & tt$logFC < 0))
}
summ <- do.call(rbind, lapply(colnames(cm), function(k) {
  a <- topTable(primary$fit, coef = k, number = Inf, sort.by = "none")
  b <- topTable(sens$fit,    coef = k, number = Inf, sort.by = "none")
  ha <- count_hits(a); hb <- count_hits(b)
  lf <- file.path(DE_DIR, paste0(k, ".csv"))
  hl <- if (file.exists(lf)) count_hits(read.csv(lf)) else c(hits = NA, up = NA, down = NA)
  data.frame(contrast = k, n_tested = nrow(a),
             primary_hits = ha[["hits"]], primary_up = ha[["up"]], primary_down = ha[["down"]],
             sens_hits = hb[["hits"]], sens_up = hb[["up"]], sens_down = hb[["down"]],
             rank_cor_primary_vs_sens = round(cor(a$t, b$t, method = "spearman"), 2),
             limma_observed_hits = hl[["hits"]])
}))
names(summ) <- sub("^primary", paste0("limpa_", LIMPA_NORMALIZATION), names(summ))
names(summ) <- sub("^sens",    paste0("limpa_", other), names(summ))
write.csv(summ, file.path(OUT_DIR, "limpa_summary.csv"), row.names = FALSE)
print(summ, row.names = FALSE)

## QC plots ------------------------------------------------------------------------
cols <- setNames(c("grey40", "#1b9e77", "#7570b3", "#d95f02", "#e7298a"), GROUP_LEVELS)
pdf(file.path(FIG_DIR, "02b_limpa_qc.pdf"), width = 9, height = 7)
plotDPC(dpc_fit)
plotMDS(primary$y$E, labels = colnames(primary$y$E), col = cols[as.character(grp)],
        main = sprintf("MDS of DPC-Quant values (%s normalisation)", LIMPA_NORMALIZATION))
invisible(dev.off())
