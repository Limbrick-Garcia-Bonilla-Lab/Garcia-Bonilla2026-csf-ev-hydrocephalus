# 01  Build the ExpressionSet: read, check, filter, log2-transform, normalise.
# Replaces Normalization_exosomes.R.
# Output: output/phh_proteo_log2_norm.rds  (exprs = normalised log2 abundance, NA = not detected)
#         output/figures/01_qc.pdf

source(if (file.exists("R/config.R")) "R/config.R" else "config.R")
suppressPackageStartupMessages({
  library(Biobase)
  library(readxl)
  library(limma)
})

## Read ------------------------------------------------------------------------
read_sheet <- function(f) as.data.frame(read_excel(file.path(DATA_DIR, f)))
cnts <- read_sheet("measurements.xlsx")
fd   <- read_sheet("fdata.xlsx")
pd   <- read_sheet("pdata.xlsx")

rownames(cnts) <- cnts$Gene_ID; cnts$Gene_ID <- NULL
rownames(fd)   <- fd$gene
rownames(pd)   <- pd$ID

## Remove contaminants (bovine serum proteins, trypsin, streptavidin, ...) ------
contam <- grepl(CONTAMINANT_PATTERN, rownames(cnts))
cat(sprintf("Removed %d contaminant/decoy entries\n", sum(contam)))
cnts <- cnts[!contam, ]
fd   <- fd[!grepl(CONTAMINANT_PATTERN, rownames(fd)), ]

## Check that samples and proteins line up -------------------------------------
stopifnot(
  !anyDuplicated(rownames(cnts)), !anyDuplicated(rownames(pd)),
  setequal(colnames(cnts), rownames(pd)),
  setequal(rownames(cnts), rownames(fd))
)
pd <- pd[colnames(cnts), ]
fd <- fd[rownames(cnts), ]

pd[[GROUP_VAR]] <- gsub(".", "_", pd[[GROUP_VAR]], fixed = TRUE)
bad <- setdiff(unique(pd[[GROUP_VAR]]), GROUP_LEVELS)
if (length(bad)) stop("Unexpected group labels in pdata: ", paste(bad, collapse = ", "))
pd[[GROUP_VAR]] <- factor(pd[[GROUP_VAR]], levels = GROUP_LEVELS)

keep_samples <- setdiff(colnames(cnts), EXCLUDE_SAMPLES)
cnts <- cnts[, keep_samples]
pd   <- pd[keep_samples, ]
grp  <- pd[[GROUP_VAR]]
print(table(grp))

## Missing values and filtering ------------------------------------------------
raw <- as.matrix(cnts)
raw[raw == 0] <- NA     # 0 = not detected; log2(0 + 1) would turn it into a real value
cat(sprintf("Not detected: %.0f%% of cells\n", 100 * mean(is.na(raw))))

det_frac <- sapply(levels(grp), function(g) rowMeans(!is.na(raw[, grp == g, drop = FALSE])))
keep <- apply(det_frac, 1, max) >= MIN_DETECT_FRAC_ANY_GROUP
cat(sprintf("Kept %d of %d proteins (detected in >= %.0f%% of at least one group)\n",
            sum(keep), nrow(raw), 100 * MIN_DETECT_FRAC_ANY_GROUP))

## log2 + median normalisation ------------------------------------------------
# Medians are taken over proteins detected in every sample: the median of only
# the observed values drifts upward in samples with more missing values.
log_raw <- log2(raw[keep, ])
ref <- rowSums(is.na(log_raw)) == 0
if (sum(ref) < 50) stop("Only ", sum(ref), " proteins are detected in every sample; choose another normalisation reference.")
sample_med <- apply(log_raw[ref, ], 2, median)
log_norm <- sweep(log_raw, 2, sample_med - median(sample_med))
cat(sprintf("Normalised on %d proteins detected in all samples\n", sum(ref)))

## Assemble and save ----------------------------------------------------------
fd_keep <- fd[keep, ]
colnames(det_frac) <- paste0("detect_", colnames(det_frac))
fd_keep <- cbind(fd_keep, round(det_frac[keep, ], 3))

obj <- ExpressionSet(
  assayData   = assayDataNew(exprs = log_norm, log2_raw = log_raw),
  phenoData   = AnnotatedDataFrame(pd),
  featureData = AnnotatedDataFrame(fd_keep)
)
saveRDS(obj, ESET_FILE)

## QC plots -------------------------------------------------------------------
cols <- setNames(c("grey40", "#1b9e77", "#7570b3", "#d95f02", "#e7298a"), GROUP_LEVELS)
pdf(file.path(FIG_DIR, "01_qc.pdf"), width = 10, height = 6)
op <- par(mar = c(7, 4, 3, 1))
barplot(colMeans(is.na(raw))[order(grp)], col = cols[as.character(sort(grp))], las = 2,
        ylab = "Fraction not detected", main = "Missingness per sample (all proteins)")
legend("topright", legend = GROUP_LEVELS, fill = cols, bty = "n", cex = 0.8)
boxplot(log_raw, col = cols[as.character(grp)], las = 2, ylab = "log2 abundance", main = "Before normalisation")
boxplot(log_norm, col = cols[as.character(grp)], las = 2, ylab = "log2 abundance", main = "After normalisation")
par(op)
plotDensities(log_norm, group = grp, col = cols, legend = "topright",
              main = "Normalised log2 abundance (observed values)")
plotMDS(log_norm[ref, ], labels = colnames(log_norm), col = cols[as.character(grp)],
        main = sprintf("MDS, %d proteins detected in all samples, coloured by group", sum(ref)))
cmv <- factor(pd$CMV_Blood)
plotMDS(log_norm[ref, ], labels = colnames(log_norm), col = c("black", "red")[cmv],
        main = "MDS coloured by CMV_Blood (red = Y)")
dev.off()
