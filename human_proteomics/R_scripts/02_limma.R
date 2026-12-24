# 02  Differential abundance with limma, one table per contrast.
# Replaces Limma_Paeni_coeff3_contrasts.R.
# Output: output/limma/<contrast>.csv           moderated t-tests (quantified proteins)
#         output/detection/<contrast>.csv       detected vs not detected, Fisher's exact test
#         output/limma_summary.csv              hit counts per contrast
#         output/phh_limma_fit.rds

source(if (file.exists("R/config.R")) "R/config.R" else "config.R")
suppressPackageStartupMessages({
  library(Biobase)
  library(limma)
})

obj <- readRDS(ESET_FILE)
grp <- droplevels(pData(obj)[[GROUP_VAR]])

## Model: one mean per group, so every contrast is written out explicitly --------
design <- model.matrix(~ 0 + grp)
colnames(design) <- levels(grp)
cm <- makeContrasts(contrasts = CONTRASTS, levels = design)
colnames(cm) <- names(CONTRASTS)

fit  <- lmFit(exprs(obj), design)          # NAs are handled protein by protein
fit2 <- eBayes(contrasts.fit(fit, cm), trend = TRUE, robust = TRUE)
saveRDS(list(design = design, contrasts = cm, fit = fit2), FIT_FILE)

n_obs <- sapply(levels(grp), function(g) rowSums(!is.na(exprs(obj)[, grp == g, drop = FALSE])))
n_tot <- table(grp)
annot <- data.frame(gene = rownames(obj), fData(obj)[, c("prot_acc", "prot_desc")],
                    row.names = rownames(obj))

summary_rows <- list()
for (k in colnames(cm)) {
  w <- cm[, k]
  involved <- names(w)[w != 0]
  numer <- names(w)[w > 0]
  denom <- names(w)[w < 0]

  ## Moderated t-test on proteins quantified in every group involved --------
  testable <- apply(n_obs[, involved, drop = FALSE] >= MIN_OBS_PER_GROUP, 1, all)
  tt <- topTable(fit2[testable, ], coef = k, number = Inf, sort.by = "P")   # BH over tested proteins
  nn <- n_obs[rownames(tt), involved, drop = FALSE]
  colnames(nn) <- paste0("n_", colnames(nn))
  tt <- cbind(annot[rownames(tt), ], tt, nn)
  write.csv(tt, file.path(DE_DIR, paste0(k, ".csv")), row.names = FALSE)

  ## Presence/absence: proteins detected in one arm and not the other --------
  # Pooled detection counts in the numerator vs denominator groups.
  d_num <- rowSums(n_obs[, numer, drop = FALSE]); t_num <- sum(n_tot[numer])
  d_den <- rowSums(n_obs[, denom, drop = FALSE]); t_den <- sum(n_tot[denom])
  p <- mapply(function(a, b) fisher.test(matrix(c(a, t_num - a, b, t_den - b), 2))$p.value,
              d_num, d_den)
  det <- data.frame(annot,
                    frac_detected_num = round(d_num / t_num, 3),
                    frac_detected_den = round(d_den / t_den, 3),
                    diff = round(d_num / t_num - d_den / t_den, 3),
                    P.Value = p, adj.P.Val = p.adjust(p, "BH"),
                    tested_in_limma = testable)
  det <- det[order(det$P.Value), ]
  write.csv(det, file.path(DETECT_DIR, paste0(k, ".csv")), row.names = FALSE)

  hit <- tt$adj.P.Val < ADJ_P_CUTOFF & abs(tt$logFC) > LOGFC_CUTOFF
  summary_rows[[k]] <- data.frame(
    contrast = k, definition = CONTRASTS[[k]],
    n_tested = nrow(tt),
    n_adjP = sum(tt$adj.P.Val < ADJ_P_CUTOFF),
    n_hits_up = sum(hit & tt$logFC > 0), n_hits_down = sum(hit & tt$logFC < 0),
    n_detection_adjP = sum(det$adj.P.Val < ADJ_P_CUTOFF)
  )
}
summary_tab <- do.call(rbind, summary_rows)
write.csv(summary_tab, file.path(OUT_DIR, "limma_summary.csv"), row.names = FALSE)
print(summary_tab, row.names = FALSE)
