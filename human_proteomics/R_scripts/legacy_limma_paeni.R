# Legacy PIH analysis (Paeni_PIH vs NPIH), cleaned from Limma_Paeni_coeff3.R.
# Gives the same estimates as the original coef = 3 (Paeni_PIH - NPIH), written as an
# explicit contrast. eBayes is left at its defaults so the published numbers are reproduced.
# Run from the folder holding pih_proteo_batch_normalized_reduced.rds; feed the
# output to R/03_enrichment.R.

suppressPackageStartupMessages({
  library(Biobase)
  library(limma)
})

obj <- readRDS("pih_proteo_batch_normalized_reduced.rds")   # assumed already on log2 scale

pData(obj)$Paeni_status <- factor(pData(obj)$Paeni_status,
                                  levels = c("NPIH", "NonPaeni_PIH", "Paeni_PIH"))
stopifnot(!anyNA(pData(obj)$Paeni_status))

design <- model.matrix(~ 0 + Paeni_status, data = pData(obj))
colnames(design) <- levels(pData(obj)$Paeni_status)
cm <- makeContrasts(Paeni_PIH_vs_NPIH = Paeni_PIH - NPIH, levels = design)

fit <- eBayes(contrasts.fit(lmFit(exprs(obj), design), cm))
res <- topTable(fit, coef = "Paeni_PIH_vs_NPIH", number = Inf, sort.by = "P")
res <- cbind(gene = rownames(res), res)
write.csv(res, "Paeni_PIH_vs_NPIH.csv", row.names = FALSE)
