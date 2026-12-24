# Shared settings for the PHH CSF proteomics pipeline.
#
#   project/
#     data/      measurements.xlsx, fdata.xlsx, pdata.xlsx
#     R/         these scripts
#     output/    everything the pipeline writes
#
# The working directory can be the project folder or R/; the input files can
# sit in data/ or directly beside the scripts. Output goes next to the data.

find_data_dir <- function() {
  for (d in c("data", "../data", ".", "..")) {
    if (file.exists(file.path(d, "measurements.xlsx"))) return(normalizePath(d))
  }
  stop("Can't find measurements.xlsx (looked in data/, ../data, ./ and ../ from ",
       getwd(), "). setwd() to the project folder, or put the three .xlsx files in data/.")
}
DATA_DIR <- find_data_dir()
ROOT_DIR <- if (basename(DATA_DIR) == "data") dirname(DATA_DIR) else DATA_DIR
OUT_DIR  <- file.path(ROOT_DIR, "output")
FIG_DIR    <- file.path(OUT_DIR, "figures")
LIMPA_DIR  <- file.path(OUT_DIR, "limpa")                   # primary analysis (02b)
LIMPA_SENS_DIR <- file.path(OUT_DIR, "limpa_sensitivity")   # same, other normalisation (02b)
DE_DIR     <- file.path(OUT_DIR, "limma")                   # observed values only (02), sensitivity
DETECT_DIR <- file.path(OUT_DIR, "detection")
ENRICH_DIR <- file.path(OUT_DIR, "enrichment")
for (d in c(OUT_DIR, FIG_DIR, LIMPA_DIR, LIMPA_SENS_DIR, DE_DIR, DETECT_DIR, ENRICH_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

ESET_FILE <- file.path(OUT_DIR, "phh_proteo_log2_norm.rds")
FIT_FILE  <- file.path(OUT_DIR, "phh_limma_fit.rds")

# Groups. pdata.xlsx uses "PHH.V"/"PHH.LP"; dots are converted to underscores
# so the labels are valid names in makeContrasts(). First level = reference.
GROUP_VAR    <- "Hydrocephalus"
GROUP_LEVELS <- c("Control", "Congenital", "IVH", "PHH_LP", "PHH_V")

# Samples to drop before anything else, e.g. "CH.BR10" (the only batch-2
# sample, and the only one with no clinical metadata).
EXCLUDE_SAMPLES <- character(0)

# MaxQuant contaminant (CON__) and decoy (REV__) entries are removed before analysis.
CONTAMINANT_PATTERN <- "^(CON|REV)__"

# Missing values: a 0 in measurements.xlsx means "not detected" and is set to NA.
# Keep proteins detected in at least this fraction of samples of at least one group.
MIN_DETECT_FRAC_ANY_GROUP <- 0.5
# Per contrast, test only proteins with at least this many observed values in
# every group the contrast involves (PHH_LP has n = 4, so 3 means 3 of 4).
MIN_OBS_PER_GROUP <- 3

# limpa normalisation (02b):
#   "reference" = median of the proteins detected in every sample (default; assumes these
#                 high-abundance proteins do not differ systematically between groups)
#   "all"       = median of all proteins after DPC-Quant (assumes balanced composition)
# The other one is always written to output/limpa_sensitivity/.
LIMPA_NORMALIZATION <- "reference"

# Tables that 03_enrichment.R uses by default
PRIMARY_DE_DIR <- LIMPA_DIR

# GO ontologies for 03_enrichment.R: BP = biological process, CC = cellular component,
# MF = molecular function. Each adds a few minutes (GSEA permutations).
GO_ONTOLOGIES <- c("BP", "CC")

# Hit thresholds (tables, volcano colouring, over-representation analysis)
ADJ_P_CUTOFF <- 0.05
LOGFC_CUTOFF <- 1

# Contrasts: name = "A_vs_B" means log2(A / B); positive logFC = higher in A.
CONTRASTS <- c(
  Congenital_vs_Control = "Congenital - Control",
  IVH_vs_Control        = "IVH - Control",
  PHH_LP_vs_Control     = "PHH_LP - Control",
  PHH_V_vs_Control      = "PHH_V - Control",
  PHH_vs_Control        = "(PHH_LP + PHH_V)/2 - Control",
  PHH_V_vs_Congenital   = "PHH_V - Congenital",
  PHH_LP_vs_Congenital  = "PHH_LP - Congenital",
  PHH_vs_Congenital     = "(PHH_LP + PHH_V)/2 - Congenital",
  PHH_V_vs_PHH_LP       = "PHH_V - PHH_LP"
)
