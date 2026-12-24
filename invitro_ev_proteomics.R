# In vitro EV proteomics (Marie Michenkova, Limbrick/Garcia-Bonilla lab)
# Mouse EVs, blood-treated ("PHH", b1-b5) vs PBS control (pbs1-pbs5).
# Input values are Scaffold spectral counts (integers; 0 = not detected).
#
# Usage: Rscript marie_invitro_ev.R <data_dir> <out_dir>
#
# Steps
#  1. read, align, check; flag keratins/trypsin as likely handling contaminants
#  2. filter: detected (count > 0) in >= 3 of 5 samples of at least one group
#  3. differential abundance: edgeR quasi-likelihood negative binomial GLM,
#     TMM normalisation (primary). Sensitivity: limma-voom (TMM), and edgeR with
#     plain total-count normalisation.
#  4. detection table: proteins seen only in one group
#  5. flag proteins that could come straight from the blood added in the
#     treatment (GO CC: blood microparticle, haemoglobin complex, spectrin,
#     immunoglobulin complex, via MOUSE Entrez IDs) # >>> MOUSE
#  6. GO enrichment (BP, MF, CC): over-representation of up / down hits against
#     the tested proteins (limma::goana, species: Mm), plus a rank-based test on all tested # >>> MOUSE
#     proteins (limma::cameraPR on the QL F statistic signed by logFC)
#  7. PCA, volcano, heatmap, QC plots
suppressPackageStartupMessages({
  library(readxl); library(edgeR); library(limma)
  library(AnnotationDbi); library(org.Mm.eg.db); library(GO.db) # >>> MOUSE library
  library(ggplot2); library(ggrepel); library(pheatmap); library(openxlsx); library(tidyverse) # >>> added tidyverse
})
set.seed(1)
#args <- commandArgs(trailingOnly = TRUE)
DATA <- "data"  #DATA <- args[1]; OUT <- args[2]
OUT  <- "output"
dir.create(file.path(OUT, "figures"), recursive = TRUE, showWarnings = FALSE)
ADJ_P <- 0.05; LFC <- 1; MIN_DET <- 3

## 1. Read -------------------------------------------------------------------

cnts <- read_excel("data/measurements.xlsx") %>% data.frame
fd   <- read_excel("data/fdata.xlsx") %>% data.frame
pd   <- read_excel("data/pdata.xlsx") %>% data.frame
# one protein is "NJMU" in measurements and "Njmu" in fdata; rows are in the same order
stopifnot(nrow(cnts) == nrow(fd), all(toupper(cnts$gene_id) == toupper(fd$gene_id)))
rownames(cnts) <- fd$gene_id; cnts$gene_id <- NULL
rownames(fd) <- fd$gene_id
rownames(pd) <- pd$ID
stopifnot(setequal(colnames(cnts), pd$ID), !anyDuplicated(rownames(cnts)))
pd <- pd[colnames(cnts), ]
pd$Group <- factor(ifelse(pd$Group == "control", "Control", "PHH"), levels = c("Control", "PHH"))
grp <- pd$Group
X <- as.matrix(cnts); storage.mode(X) <- "integer"

contam <- grepl("^Krt[0-9]", rownames(X)) & !rownames(X) %in% c("Krt8", "Krt18", "Krt19", "Krt7") |
          rownames(X) %in% c("Prss1", "Prss2", "Prss3")
cat(sprintf("Flagged %d keratin/trypsin entries as likely handling contaminants (removed)\n", sum(contam)))
contam_tab <- data.frame(gene_id = rownames(X)[contam], X[contam, ], check.names = FALSE)
X <- X[!contam, ]; fd <- fd[rownames(X), ]

## sample QC table
qc <- data.frame(sample = colnames(X), group = grp, peptide_yield = pd$Peptide_Yield,
                 total_spectra = colSums(X), proteins_detected = colSums(X > 0))

## 2. Filter -----------------------------------------------------------------
det <- sapply(levels(grp), function(g) rowSums(X[, grp == g] > 0))
keep <- apply(det, 1, max) >= MIN_DET
cat(sprintf("Kept %d of %d proteins (detected in >= %d of 5 in at least one group)\n",
            sum(keep), nrow(X), MIN_DET))
Xk <- X[keep, ]; detk <- det[keep, ]

## 5 (prep). Mouse Entrez IDs and blood-origin flag ----------------------------    # >>> MOUSE
# Mouse symbols are used as they are: no upper-casing to human symbols, and no     # >>> MOUSE
# stripping of the text after a hyphen (mouse symbols such as Hbb-b1, Hba-a1       # >>> MOUSE
# need the hyphen part).                                                          # >>> MOUSE
mm_sym <- rownames(Xk)                                                            # >>> MOUSE (hs_sym <- toupper(sub("-.*$", "", ...)))
mm_sym[mm_sym == "Hba"] <- "Hba-a1"                                               # >>> MOUSE (was "HBA1")
eg <- suppressMessages(mapIds(org.Mm.eg.db, mm_sym, "ENTREZID", "SYMBOL", multiVals = "first"))   # >>> MOUSE
miss <- is.na(eg)
eg[miss] <- suppressMessages(mapIds(org.Mm.eg.db, mm_sym[miss], "ENTREZID", "ALIAS", multiVals = "first"))  # >>> MOUSE
names(eg) <- rownames(Xk)                                                         # >>> MOUSE (keep IDs tied to their protein)
# official mouse symbol for each Entrez ID (differs from gene_id when matched by alias, e.g. Ca1 -> Car1)
mm_official <- suppressMessages(mapIds(org.Mm.eg.db, unname(eg[!is.na(eg)]), "SYMBOL", "ENTREZID"))   # >>> MOUSE
mm_official <- setNames(unname(mm_official[as.character(eg)]), rownames(Xk))     # >>> MOUSE
cat(sprintf("Mapped %d of %d proteins to a mouse Entrez ID for GO\n", sum(!is.na(eg)), length(eg)))   # >>> MOUSE

# CHECK: each Entrez ID maps back to the protein it is attached to
stopifnot(all(names(eg) == rownames(Xk)))
mismatch <- data.frame(gene_id = rownames(Xk), entrez = unname(eg), symbol_of_entrez = unname(mm_official))
mismatch <- mismatch[!is.na(mismatch$entrez) & mismatch$gene_id != mismatch$symbol_of_entrez, ]
cat("Entrez IDs that map back to a different symbol (should be renamed genes only, e.g. Ca1 -> Car1):\n")
print(mismatch, row.names = FALSE)

blood_go <- c(GO_blood_microparticle = "GO:0072562", GO_hemoglobin_complex = "GO:0005833", ## change the GO??
              GO_spectrin = "GO:0008091", GO_immunoglobulin_complex = "GO:0019814")
go2eg <- as.list(org.Mm.egGO2ALLEGS)                                              # >>> MOUSE (was org.Hs.egGO2ALLEGS)
blood_eg <- unique(unlist(go2eg[blood_go]))
# erythrocyte-specific proteins (membrane skeleton, haemoglobin, RBC cytosolic enzymes);
# GO alone misses most of these
rbc <- c("Hba","Hba-a1","Hba-a2","Hbb-b1","Hbb-b2","Hbb-bs","Hbb-bt","Hbq1","Hbb-y","Hba-x","Alas2",
         "Spta1","Sptb","Ank1","Epb41","Epb42","Add1","Add2","Tmod1","Dmtn","Slc4a1","Gypa","Gypc",
         "Rhd","Rhag","Kel","Ermap","Car1","Car2","Ca1","Ca2","Bpgm","Pklr","Gpx1","Prdx2","Alad",
         "Uros","Blvrb","Hmbs","Slc14a1","Ubb","Fech","Urod","Gypa","Trim10","Hebp1")

rbc_flag <- rownames(Xk) %in% rbc

# Check if they are detected in PBS too
rbc_in_data <- rownames(Xk)[rbc_flag]
data.frame(gene_id = rbc_in_data,
           detected_PBS = detk[rbc_in_data, "Control"],
           mean_PBS     = rowMeans(Xk[rbc_in_data, grp == "Control"]),
           mean_blood   = rowMeans(Xk[rbc_in_data, grp == "PHH"]))



blood_flag <- (!is.na(eg) & eg %in% blood_eg) | rbc_flag
## 3. Differential abundance ---------------------------------------------------
design <- model.matrix(~ grp); colnames(design) <- c("Intercept", "PHH_vs_Control")
dge <- DGEList(Xk, group = grp)
dge <- calcNormFactors(dge, method = "TMM") # TMM adjusts for differences in total protein loaded per sample
dge <- estimateDisp(dge, design, robust = TRUE) 
fit <- glmQLFit(dge, design, robust = TRUE)
qlf <- glmQLFTest(fit, coef = 2)
tt  <- topTags(qlf, n = Inf, sort.by = "none")$table

ann <- data.frame(gene_id = rownames(Xk),
                  protein = sub(" OS=.*$", "", fd[rownames(Xk), "prot_desc"]),
                  accession = fd[rownames(Xk), "prot_acc"],
                  mouse_symbol = unname(mm_official), entrez_mouse = unname(eg),   # >>> MOUSE (was human_symbol, entrez_human)
                  possible_blood_origin = blood_flag, erythrocyte_protein = rbc_flag,
                  detected_PHH = detk[, "PHH"], detected_Control = detk[, "Control"],
                  stringsAsFactors = FALSE)
cpm_k <- cpm(dge, log = FALSE)
ann$mean_count_PHH <- rowMeans(Xk[, grp == "PHH"]); ann$mean_count_Control <- rowMeans(Xk[, grp == "Control"])
res <- cbind(ann, logFC = tt$logFC, logCPM = tt$logCPM, F = tt$F, P.Value = tt$PValue, adj.P.Val = tt$FDR)
res$detection <- ifelse(res$detected_Control == 0, "PHH only",
                  ifelse(res$detected_PHH == 0, "Control only", "both"))
res$hit <- with(res, ifelse(adj.P.Val < ADJ_P & logFC >= LFC, "up in PHH",
                     ifelse(adj.P.Val < ADJ_P & logFC <= -LFC, "down in PHH", "")))

## sensitivity 1: limma-voom
v <- voom(dge, design)
vf <- eBayes(lmFit(v, design))
vt <- topTable(vf, coef = 2, n = Inf, sort.by = "none")
res$voom_logFC <- vt$logFC; res$voom_adj.P.Val <- vt$adj.P.Val
## sensitivity 2: edgeR, total-count normalisation only
dge2 <- DGEList(Xk, group = grp)
dge2 <- estimateDisp(dge2, design, robust = TRUE)
q2 <- glmQLFTest(glmQLFit(dge2, design, robust = TRUE), coef = 2)
t2 <- topTags(q2, n = Inf, sort.by = "none")$table
res$libsize_logFC <- t2$logFC; res$libsize_adj.P.Val <- t2$FDR
res$hit_in_all_three <- res$hit != "" &
  res$voom_adj.P.Val < ADJ_P & abs(res$voom_logFC) >= LFC & sign(res$voom_logFC) == sign(res$logFC) &
  res$libsize_adj.P.Val < ADJ_P & abs(res$libsize_logFC) >= LFC & sign(res$libsize_logFC) == sign(res$logFC)

#edgeR tests each protein for PHH vs. control, then FDR correction. Hits: FDR < 0.05 and |log2FC| ≥ 1. 
#The voom and total-count versions check that hits don't depend on the method

# proteins detected in >= 3 of 5 samples of BOTH groups and not flagged as possible blood origin:
# the comparison least affected by carry-over of the blood itself
res$shared_not_blood <- res$detected_PHH >= MIN_DET & res$detected_Control >= MIN_DET & !res$possible_blood_origin
res <- res[order(res$adj.P.Val, -abs(res$logFC)), ]
## share of spectra from flagged blood proteins, per sample
bl_ids <- res$gene_id[res$possible_blood_origin]
qc$pct_spectra_blood_flagged <- round(100 * colSums(Xk[bl_ids, ]) / colSums(Xk), 1)
qc$pct_spectra_haemoglobin <- round(100 * colSums(Xk[grepl("^Hb[ab]", rownames(Xk)), ]) / colSums(Xk), 1)
qc$pct_spectra_proteins_only_in_PHH <- round(100 * colSums(Xk[res$gene_id[res$detection == "PHH only"], ]) / colSums(Xk), 1)
cat("\nPrimary (edgeR QL, TMM):\n"); print(table(res$hit))
cat("Hits robust to voom and total-count normalisation:", sum(res$hit_in_all_three), "\n")
cat("Up hits flagged possible blood origin:", sum(res$hit == "up in PHH" & res$possible_blood_origin), "\n")
cat("Detection: \n"); print(table(res$detection))

## 6. GO enrichment ------------------------------------------------------------
univ <- unique(na.omit(res$entrez_mouse))                                         # >>> MOUSE (entrez_human -> entrez_mouse, here and below)
up_eg <- unique(na.omit(res$entrez_mouse[res$hit == "up in PHH"]))                # >>> MOUSE
dn_eg <- unique(na.omit(res$entrez_mouse[res$hit == "down in PHH"]))              # >>> MOUSE
sh <- res$shared_not_blood
up2 <- unique(na.omit(res$entrez_mouse[sh & res$hit == "up in PHH"]))             # >>> MOUSE
dn2 <- unique(na.omit(res$entrez_mouse[sh & res$hit == "down in PHH"]))           # >>> MOUSE
univ2 <- unique(na.omit(res$entrez_mouse[sh]))                                    # >>> MOUSE
ora2 <- goana(list(Up = up2, Down = dn2), universe = univ2, species = "Mm")       # >>> MOUSE (was species = "Hs")
ora2 <- ora2[ora2$Ont %in% c("BP", "CC", "MF") & ora2$N >= 5 & ora2$N <= 500, ]
ora2$FDR.Up <- ave(ora2$P.Up, ora2$Ont, FUN = function(p) p.adjust(p, "BH"))
ora2$FDR.Down <- ave(ora2$P.Down, ora2$Ont, FUN = function(p) p.adjust(p, "BH"))
ora2 <- cbind(GO_ID = rownames(ora2), ora2)
ora2_up <- ora2[order(ora2$Ont, ora2$P.Up), c("GO_ID", "Term", "Ont", "N", "Up", "P.Up", "FDR.Up")]
ora2_dn <- ora2[order(ora2$Ont, ora2$P.Down), c("GO_ID", "Term", "Ont", "N", "Down", "P.Down", "FDR.Down")]
ora <- goana(list(Up = up_eg, Down = dn_eg), universe = univ, species = "Mm")     # >>> MOUSE (was species = "Hs")
ora <- ora[ora$Ont %in% c("BP", "CC", "MF") & ora$N >= 10 & ora$N <= 500, ]
ora$FDR.Up <- ave(ora$P.Up, ora$Ont, FUN = function(p) p.adjust(p, "BH"))
ora$FDR.Down <- ave(ora$P.Down, ora$Ont, FUN = function(p) p.adjust(p, "BH"))
ora <- cbind(GO_ID = rownames(ora), ora)
## rank-based (all tested proteins): signed QL statistic
stat <- sign(res$logFC) * sqrt(res$F)
ok <- !is.na(res$entrez_mouse) & !duplicated(res$entrez_mouse)                    # >>> MOUSE
st <- setNames(stat[ok], res$entrez_mouse[ok])                                    # >>> MOUSE
sets <- lapply(go2eg[ora$GO_ID], function(e) which(names(st) %in% e))
sets <- sets[sapply(sets, length) >= 10 & sapply(sets, length) <= 500]
cam <- cameraPR(st, sets, sort = FALSE)
cam <- cbind(GO_ID = rownames(cam), Term = ora$Term[match(rownames(cam), ora$GO_ID)],
             Ont = ora$Ont[match(rownames(cam), ora$GO_ID)], cam)
cam$FDR <- ave(cam$PValue, cam$Ont, FUN = function(p) p.adjust(p, "BH"))
cam <- cam[order(cam$Ont, cam$PValue), ]
ora_up <- ora[order(ora$Ont, ora$P.Up), c("GO_ID", "Term", "Ont", "N", "Up", "P.Up", "FDR.Up")]
ora_dn <- ora[order(ora$Ont, ora$P.Down), c("GO_ID", "Term", "Ont", "N", "Down", "P.Down", "FDR.Down")]

## 7. Figures ----------------------------------------------------------------
cols <- c(Control = "grey45", PHH = "#c0392b")
lcpm <- cpm(dge, log = TRUE, prior.count = 2)
pdf(file.path(OUT, "figures", "01_qc.pdf"), width = 9, height = 5.5)
op <- par(mfrow = c(1, 3), mar = c(6, 4, 3, 1))
barplot(qc$total_spectra, names.arg = qc$sample, col = cols[as.character(grp)], las = 2, main = "Total spectra")
barplot(qc$proteins_detected, names.arg = qc$sample, col = cols[as.character(grp)], las = 2, main = "Proteins detected")
barplot(qc$peptide_yield, names.arg = qc$sample, col = cols[as.character(grp)], las = 2, main = "Peptide yield (pdata)")
par(op)
boxplot(lcpm, col = cols[as.character(grp)], las = 2, ylab = "log2 CPM (TMM)", main = "Normalised abundance")
plotBCV(dge, main = "Biological coefficient of variation")
plotQLDisp(fit, main = "Quasi-likelihood dispersion")
dev.off()

pc <- prcomp(t(lcpm), scale. = FALSE)
ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
pcd <- data.frame(pc$x[, 1:2], sample = colnames(lcpm), group = grp)
write.csv(pcd, file.path(OUT, "pca_scores.csv"), row.names = FALSE)
g <- ggplot(pcd, aes(PC1, PC2, colour = group, label = sample)) + geom_point(size = 3) +
  geom_text_repel(show.legend = FALSE, size = 3) + scale_colour_manual(values = cols) +
  labs(x = sprintf("PC1 (%.0f%%)", ve[1]), y = sprintf("PC2 (%.0f%%)", ve[2]),
       title = sprintf("PCA, %d proteins (log2 CPM, TMM)", nrow(lcpm)), colour = NULL) + theme_bw()
ggsave(file.path(OUT, "figures", "02_pca.pdf"), g, width = 6, height = 5)
ggsave(file.path(OUT, "figures", "02_pca.png"), g, width = 6, height = 5, dpi = 200)

res$neglogp <- -log10(res$P.Value)
res$colour <- ifelse(res$hit == "", "n.s.", ifelse(res$possible_blood_origin, paste(res$hit, "(possible blood origin)"), res$hit))
lab <- res[res$hit != "", ]; lab <- head(lab[order(lab$adj.P.Val), ], 30)
g <- ggplot(res, aes(logFC, neglogp, colour = colour)) + geom_point(size = 1.3, alpha = 0.8) +
  geom_vline(xintercept = c(-LFC, LFC), linetype = 2, colour = "grey60") +
  geom_text_repel(data = lab, aes(label = gene_id), size = 2.7, max.overlaps = 40, show.legend = FALSE) +
  scale_colour_manual(values = c("n.s." = "grey75", "up in PHH" = "#c0392b", "down in PHH" = "#2471a3",
                                 "up in PHH (possible blood origin)" = "#f0a35e",
                                 "down in PHH (possible blood origin)" = "#85c1e9")) +
  labs(x = "log2 fold change (blood-treated / PBS)", y = "-log10 P", colour = NULL,
       title = sprintf("Blood vs PBS EVs: %d up, %d down (FDR < 0.05, |log2FC| >= 1)",
                       sum(res$hit == "up in PHH"), sum(res$hit == "down in PHH"))) +
  theme_bw() + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))
ggsave(file.path(OUT, "figures", "03_volcano.pdf"), g, width = 7.5, height = 6.5)
ggsave(file.path(OUT, "figures", "03_volcano.png"), g, width = 7.5, height = 6.5, dpi = 200)

top <- head(res$gene_id[res$hit != ""][order(res$adj.P.Val[res$hit != ""])], 50)
if (length(top) >= 2) {
  m <- lcpm[top, ]; m <- t(scale(t(m)))
  rowann <- data.frame(blood_origin = ifelse(res$possible_blood_origin[match(top, res$gene_id)], "yes", "no"), row.names = top)
  pheatmap(m, annotation_col = data.frame(group = grp, row.names = colnames(m)),
           annotation_row = rowann, fontsize_row = 6, main = "Top 50 hits (z-scored log2 CPM)",
           filename = file.path(OUT, "figures", "04_heatmap_top50.pdf"), width = 7, height = 9)
}
go_dot <- function(tab, pcol, fcol, kcol, title, file, ont = "BP") {
  t <- tab[tab$Ont == ont, ]; t <- head(t[order(t[[pcol]]), ], 15)
  t$Term <- factor(t$Term, levels = rev(t$Term))
  g <- ggplot(t, aes(-log10(.data[[fcol]]), Term, size = .data[[kcol]])) + geom_point(colour = "#c0392b") +
    geom_vline(xintercept = -log10(0.05), linetype = 2, colour = "grey60") +
    labs(x = "-log10 FDR", y = NULL, size = "proteins", title = title) + theme_bw()
  ggsave(file, g, width = 8, height = 5.5)
}
go_dot(ora_up, "P.Up", "FDR.Up", "Up", "GO BP over-represented among EV proteins up in PHH",
       file.path(OUT, "figures", "05_go_bp_up.pdf"), ont = "BP")
go_dot(ora_dn, "P.Down", "FDR.Down", "Down", "GO BP over-represented among EV proteins down in PHH",
       file.path(OUT, "figures", "05_go_bp_down.pdf"), ont = "BP")

# Cellular Component
go_dot(ora_up, "P.Up", "FDR.Up", "Up", "GO CC over-represented among EV proteins up in PHH",
       file.path(OUT, "figures", "05_go_cc_up.pdf"), ont = "CC")
go_dot(ora_dn, "P.Down", "FDR.Down", "Down", "GO CC over-represented among EV proteins down in PHH",
       file.path(OUT, "figures", "05_go_cc_down.pdf"), ont = "CC")

# Molecular function
go_dot(ora_up, "P.Up", "FDR.Up", "Up", "GO MF over-represented among EV proteins up in PHH",
       file.path(OUT, "figures", "05_go_mf_up.pdf"), ont = "MF")
go_dot(ora_dn, "P.Down", "FDR.Down", "Down", "GO MF over-represented among EV proteins down in PHH",
       file.path(OUT, "figures", "05_go_mf_down.pdf"), ont = "MF")

## Write ----------------------------------------------------------------------
out_cols <- c("gene_id", "protein", "accession", "mouse_symbol", "entrez_mouse", "logFC", "logCPM", "P.Value", "adj.P.Val",   # >>> MOUSE (was human_symbol)
              "hit", "hit_in_all_three", "detection", "detected_PHH", "detected_Control",
              "mean_count_PHH", "mean_count_Control", "possible_blood_origin", "erythrocyte_protein", "shared_not_blood",
              "voom_logFC", "voom_adj.P.Val", "libsize_logFC", "libsize_adj.P.Val")
write.csv(res[, out_cols], file.path(OUT, "DE_blood_vs_PBS_all_proteins.csv"), row.names = FALSE)
wb <- createWorkbook()
sheets <- list(README = data.frame(note = c(
  "In vitro EV proteomics: blood-treated (b1-b5, 'PHH' in pdata) vs PBS (pbs1-pbs5). Values are spectral counts.",
  sprintf("Filter: detected in >= %d of 5 samples in at least one group (%d of %d proteins kept, after removing %d keratin/trypsin entries).", MIN_DET, sum(keep), nrow(X) , sum(contam)),
  "Primary test: edgeR quasi-likelihood negative binomial GLM, TMM normalisation. logFC = log2(blood / PBS).",
  sprintf("Hit: FDR < %.2f and |log2FC| >= %g. hit_in_all_three = also a hit with limma-voom and with total-count normalisation.", ADJ_P, LFC),
  "shared_not_blood: detected in >= 3 of 5 samples in BOTH groups and not flagged as possible blood origin; hits_shared_not_blood is the subset least affected by carry-over of the blood itself.",
  "erythrocyte_protein: on a short list of red-cell-specific proteins (haemoglobins, spectrin/ankyrin/band 3/protein 4.1 membrane skeleton, Pklr, Bpgm, carbonic anhydrases, Gpx1, Prdx2, haem synthesis). Also counted in possible_blood_origin.",
  "possible_blood_origin: erythrocyte_protein, or mouse protein annotated to GO blood microparticle, haemoglobin complex, spectrin or immunoglobulin complex. These may come from the blood added to the cells rather than from the cells' EVs.",   # >>> MOUSE
  "detection: 'PHH only' = not detected in any PBS sample.",
  "GO: mouse Entrez IDs (org.Mm.eg.db; by official symbol, then alias); ORA with limma::goana (species Mm) against tested proteins; rank-based with limma::cameraPR on the signed QL statistic.")),   # >>> MOUSE
  sample_QC = qc, all_proteins = res[, out_cols],
  hits = res[res$hit != "", out_cols],
  hits_shared_not_blood = res[res$hit != "" & res$shared_not_blood, out_cols],
  GO_ORA_up = ora_up, GO_ORA_down = ora_dn, GO_rank_cameraPR = cam,
  GO_ORA_up_shared_not_blood = ora2_up, GO_ORA_down_shared_not_blood = ora2_dn,
  removed_contaminants = contam_tab)
for (s in names(sheets)) { addWorksheet(wb, s); writeData(wb, s, sheets[[s]]); freezePane(wb, s, firstRow = TRUE) }
saveWorkbook(wb, file.path(OUT, "marie_invitro_EV_results.xlsx"), overwrite = TRUE)
saveRDS(list(dge = dge, fit = fit, res = res, ora = ora, cam = cam), file.path(OUT, "results.rds"))

cat("\nTop up hits:\n"); print(head(res[res$hit == "up in PHH", c("gene_id", "logFC", "adj.P.Val", "detection", "possible_blood_origin")], 25))
cat("\nTop down hits:\n"); print(head(res[res$hit == "down in PHH", c("gene_id", "logFC", "adj.P.Val", "detection", "possible_blood_origin")], 25))
cat("\nGO BP up:\n"); print(head(ora_up[ora_up$Ont == "BP", c("Term", "N", "Up", "FDR.Up")], 12))
cat("\nGO CC up:\n"); print(head(ora_up[ora_up$Ont == "CC", c("Term", "N", "Up", "FDR.Up")], 8))
cat("\nGO MF up:\n"); print(head(ora_up[ora_up$Ont == "MF", c("Term", "N", "Up", "FDR.Up")], 10))
cat("\nGO BP down:\n"); print(head(ora_dn[ora_dn$Ont == "BP", c("Term", "N", "Down", "FDR.Down")], 12))
cat("\nGO CC down:\n"); print(head(ora_dn[ora_dn$Ont == "CC", c("Term", "N", "Down", "FDR.Down")], 8))
cat("\nGO MF down:\n"); print(head(ora_dn[ora_dn$Ont == "MF", c("Term", "N", "Down", "FDR.Down")], 10))
cat("\nShared-not-blood: hits\n"); print(table(res$hit[res$shared_not_blood])); cat("of", sum(res$shared_not_blood), "\n")
print(head(res[res$shared_not_blood & res$hit == "up in PHH", c("gene_id","logFC","adj.P.Val")], 20))
print(head(res[res$shared_not_blood & res$hit == "down in PHH", c("gene_id","logFC","adj.P.Val")], 20))
cat("\nGO BP up shared:\n"); print(head(ora2_up[ora2_up$Ont == "BP", c("Term", "N", "Up", "FDR.Up")], 10))
cat("\nGO BP down shared:\n"); print(head(ora2_dn[ora2_dn$Ont == "BP", c("Term", "N", "Down", "FDR.Down")], 10))
cat("\nGO CC up shared:\n"); print(head(ora2_up[ora2_up$Ont == "CC", c("Term", "N", "Up", "FDR.Up")], 6))
cat("\nGO CC down shared:\n"); print(head(ora2_dn[ora2_dn$Ont == "CC", c("Term", "N", "Down", "FDR.Down")], 6))
cat("\nGO MF up shared:\n"); print(head(ora2_up[ora2_up$Ont == "MF", c("Term", "N", "Up", "FDR.Up")], 6))
cat("\nGO MF down shared:\n"); print(head(ora2_dn[ora2_dn$Ont == "MF", c("Term", "N", "Down", "FDR.Down")], 6))
cat("\ncameraPR BP:\n"); print(head(cam[cam$Ont == "BP", c("Term", "NGenes", "Direction", "FDR")], 12))
print(qc)
cat("PCA variance:", ve[1:3], "\n")
cat("Norm factors:", round(dge$samples$norm.factors, 2), "\n")

sessionInfo()
