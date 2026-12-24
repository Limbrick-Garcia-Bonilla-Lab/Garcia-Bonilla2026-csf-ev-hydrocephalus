#Graphing and Analysis

#Load Libraries
library(Seurat)
library(ggplot2)
library(dplyr)
library(DoubletFinder)
library(patchwork)
library(tidyverse)
library(harmony)


#Load Data
obj <- readRDS("PHH_obj.rds")




#Graphing

#############
#Figure 1
#############

#Figure 1A
#Factor Conditions
obj$Condition <- factor(obj$Condition, levels = c('PHH','CH'))

#Split UMAP
pdf(file = 'Split_UMAPs.pdf',width = 16)
DimPlot(obj, group.by = 'Cell_Type',split.by = 'Condition' , label = T, repel = T)+ggtitle(NULL)
dev.off()




#Figure 1B
#Factor and order 
ctype_order <- c('CD4_T-Cells','CD8_T-Cells','Prolif.T','Th17-Like','NK','Macrophage',
                 'Microglia','CD14_Mono','MMP9_Macro','cDC2','pDC','B-Cell','Plasma',
                 'Neural','Glial','Proliferating')

unique(obj$Cell_Type) %in% ctype_order
obj$Cell_Type <- factor(obj$Cell_Type, levels = ctype_order)
table(obj$Cell_Type)

#Official DotPlot
official_marks <-  c( "CD3D", "CD3E", "CD8A",'CD8B',"MKI67", "TOP2A", 'RORC','IL4I1',
                      "KLRD1", "KLRC1", 
                      "TYROBP", "C1QC",'C1QB','P2RY12',"CD14",'CSF3R','FCN1','MMP9','CTSK',
                      'CD1E',"CD1C", 
                      "LILRA4", "SERPINF1", "CD19",'IGHM',"CD79A", 
                      "JCHAIN",'IGHG1', "GRIN2B",'SCN2A', "PDGFRA",'SOX10')

obj <- SetIdent(obj, value = 'Cell_Type')


pdf(file = 'Type_Dot_Plot.pdf', width = 14)
DotPlot(obj, features = official_marks, 
        cols = c('blue','red'))+ 
  theme(axis.text.x = element_text(angle = 90, hjust = 1),
        panel.border = element_rect(color = "black", fill = NA, size = 1))
dev.off()




#Figure 1C
#Load neuroglial subset
ngl <- readRDS("PHH_ngl_obj.rds")

#Split Umap
pdf(file = 'NeuralGlial_Split_UMAP.pdf',width = 16)
DimPlot(ngl, group.by = 'Cell_Type',split.by = 'Condition' , label = T, repel = T)+ggtitle(NULL)
dev.off()



#Figure 1D
#Neuroglial relative abundance 
custom_theme <- theme_minimal(base_size = 14) +
  theme(
    panel.background = element_rect(fill = "gray95", color = "black", size = 1), # Light gray background with black border
    panel.grid.major = element_blank(),  # Remove major grid lines
    panel.grid.minor = element_blank(),  # Remove minor grid lines
    axis.text.x = element_text(angle = 45, hjust = 1))


#Grouped bar of percentages 
df_pct <- ngl@meta.data %>%
  group_by(Cell_Type, Condition) %>%
  summarise(CellCount = n(), .groups = "drop") %>%
  group_by(Condition) %>%
  mutate(Percent = CellCount / sum(CellCount) * 100)

df_pct <- df_pct %>% filter(Cell_Type %in% c('Astrocyte','Neuroblast_1','Neuroblast_2','Neuron_1',
                                                 'Neuron_2','NSC','Oligodendrocyte','OPC','Proliferating_Neuron'))

# New row data
new_row <- data.frame(
  Cell_Type = "Neuron_1",
  Condition = "CH",
  CellCount = 0,
  Percent = 0
)

df_pct <- rbind(df_pct,new_row)

pdf(file = 'ngl_relative_pct_cond_bar.pdf', width = 10, height = 7)
ggplot(df_pct, aes(x = Cell_Type_New, y = Percent, fill = Condition)) +
  geom_bar(stat = "identity", position = position_dodge(),color='black') +
  labs(x = "Cell Type", y = "Percentage of Cells in Condition") +
  theme_minimal() +
  custom_theme
dev.off()


#Figure 1E
official_marks <- c('GAS1','VIM','SLC1A3','DLX1','DLX5','NRXN3','UNC5D','NEFM','SLC17A7',
                    'SCN2A', 'GRIN2B','PDGFRA','OLIG2','SOX10','CLDN11','AQP4','GFAP','TOP2A','MKI67')

pdf(file = 'NeuralGlial_Type_Dot_Plot.pdf', width = 14)
DotPlot(ngl, features = official_marks, 
        cols = c('blue','red'))+ 
  theme(axis.text.x = element_text(angle = 90, hjust = 1),
        panel.border = element_rect(color = "black", fill = NA, size = 1))
dev.off()


#Supplemental Feature Plots
feats <- c('PTPRC','CD3D','TYROBP','RORC','MKI67','KLRD1','CD79A','PDGFRA','NCAM1')

for (gene in feats) {
  pdf(file = paste0('FigS1_feat_plots/', gene, '_feat_plot.pdf'))
  print(FeaturePlot(obj, features = gene))
  dev.off()}


feats <- c('NRXN3','SCN2A','VIM','PDGFRA','SLC17A7','CLDN11','AQP4')

for (gene in feats) {
  pdf(file = paste0('FigS1_ngl_feat_plots/', gene, '_feat_plot.pdf'))
  print(FeaturePlot(ngl, features = gene))
  dev.off()}





#############
#Figure 2
#############

#Figure 2A
#Load Lymphocyte subset
lym <- readRDS("PHH_lym_obj.rds")

#Split Umap
pdf(file = 'Lymph_Split_UMAP.pdf',width = 16)
DimPlot(lym, group.by = 'Cell_Type',split.by = 'Condition' , label = T, repel = T)+ggtitle(NULL)
dev.off()



#Figure 2B
#Official DotPlot
official_marks <-  c('CD3E','CD3D','RORC','IL4I1','CD40LG','CD4','FOXP3','IL2RA','CCR7','CD8A','TCF7',
                     'GZMA','KLRD1', 'KLRC1','MKI67','TOP2A','CD19','CD79A')


pdf(file = 'Lymph_Dot_Plot.pdf', width = 14)
DotPlot(lym, features = official_marks, 
        cols = c('blue','red'))+ 
  theme(axis.text.x = element_text(angle = 90, hjust = 1),
        panel.border = element_rect(color = "black", fill = NA, size = 1))
dev.off()



#Figure 2C
#Read in enrichment tables
rds_files <- list.files("Gprof_tabs", pattern = "_gp_200\\.rds$", full.names = TRUE)

# Loop over each file and assign to a variable in the global environment
for (file in rds_files) {
  var_name <- tools::file_path_sans_ext(basename(file)) 
  assign(var_name, readRDS(file), envir = .GlobalEnv)}

#Make list of enrichment tables
tables <- list(
  CD4_T = `CD4_T-Cells_gp_200`,
  CD8_T = `CD8_T-Cells_gp_200`,
  NK = NK_gp_200,
  Myeloid = Myeloid_gp_200,
  Bcell = `B-Cell_gp_200`)

#For loop to generate and save plots
for (name in names(tables)) {
  df <- tables[[name]] %>%
    filter(source == "GO:BP") %>%
    mutate(LOG = -log10(p_value)) %>%
    slice_max(order_by = LOG, n = 10)
  
  p <- ggplot(df, aes(x = LOG, y = reorder(term_name, LOG), label = term_name)) + 
    geom_col(fill = "skyblue", color = 'black') +
    geom_richtext(aes(x = 0.02), size = 6.5, color = "black", hjust = 0,
                  fill = NA, fontface = "bold", label.colour = NA) +
    ggtitle(paste(name, "GO BP")) +
    geom_vline(xintercept = 1.28, color = "red", size = 0.3) +
    theme_classic() +
    theme(axis.text.y = element_blank(), axis.title.y = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 15),
          axis.text.x = element_text(size = 15),
          axis.title.x = element_text(size = 14)) +
    xlab("-Log10(Adj. P-Value)")
  
  ggsave(paste0('Gprof_graphs_official/',name, "_GO_BP.pdf"), p, width = 6.5, height = 5)}






#Figure 2D
#Read in differential expression results
combined_df <- readRDS('combined_differential_expression_results.rds')

# Retrieve gene sets for Homo sapiens (human) from msigdbr
library(msigdbr)
gos <- msigdbr(species = "Homo sapiens", category = "C5")

#Get Genes of Interest
t_act <- gos %>% filter(gs_exact_source == 'GO:0042110') %>% select('gene_symbol')
t_act <- t_act$gene_symbol
cyt_prod <- gos %>% filter(gs_exact_source == 'GO:0001819') %>% select('gene_symbol')
cyt_prod <- cyt_prod$gene_symbol


#Filter to differentially expressed genes
goi <- c(t_act, cyt_prod)
goi <- goi[goi %in% combined_df$gene]
genes <- unique(goi)


#Get Gene Colors 
# Combine gene group info into one vector of named colors
gene_colors <- rep("black", length(genes))
names(gene_colors) <- genes
gene_colors[genes %in% cyt_prod] <- "firebrick"
gene_colors[genes %in% t_act] <- "black"
gene_colors[genes %in% intersect(cyt_prod, t_act)] <- "darkorange"  # overlap, if any



# Fitler to differentialy expressed genes
filtered_df <- combined_df %>%
  filter(gene %in% genes) %>%
  mutate(
    gene = factor(gene, levels = genes),
    source_file = as.factor(source_file)
  )

full_df <- expand.grid(gene = genes, source_file = unique(filtered_df$source_file)) %>%
  left_join(filtered_df, by = c("gene", "source_file")) %>%
  mutate(
    plot_size = ifelse(is.na(p_val_adj) | p_val_adj > 0.05, 0, -log10(p_val_adj)),
    plot_color = ifelse(is.na(p_val_adj) | p_val_adj > 0.05, NA, avg_log2FC)
  )

mat <- full_df %>%
  select(gene, source_file, plot_size) %>%
  pivot_wider(names_from = source_file, values_from = plot_size) %>%
  column_to_rownames("gene") %>%
  as.matrix()

# --- Clustering ---
gene_dist <- dist(mat)
gene_clust <- hclust(gene_dist)
gene_order <- rownames(mat)[gene_clust$order]
full_df$gene <- factor(full_df$gene, levels = gene_order)

# Update gene_colors to reflect new order
gene_colors_ordered <- gene_colors[gene_order]

# --- Plot ---
p <- ggplot(full_df, aes(x = gene, y = source_file)) +
  geom_point(aes(size = pmin(plot_size, 30), fill = plot_color), shape = 21, color = "black", show.legend = c(fill = FALSE)) +
  scale_fill_viridis_c(
    option = "magma",
    limits = c(0.25, 2),
    oob = scales::squish,
    name = "avg_log2FC"
  ) +
  scale_size_continuous(range = c(0.5, 6), name = "-log10(p_adj)") +
  theme_minimal() +
  labs(x = "Gene", y = "Cell Type", title = "Combined T-Cell Activation and Cytokine Production") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = gene_colors_ordered),
    plot.title = element_text(hjust = 0.5)
  )

# --- Combine with legend ---
gg_grob <- ggplotGrob(p)

pdf('Combined_Cyto_Prod_T_Act.pdf', height = 5, width = 20)
cowplot::ggdraw() +
  draw_grob(gg_grob, 0, 0, 0.8, 1) + 
  draw_grob(grid::grid.grabExpr(draw(lgd)), 0.7, 0.2, 0.13, 0.10)
dev.off()







#Figure 2E
#Load in Cell Chat Objects
PHH_cc <- readRDS('PHH_cc.rds')
CH_cc <- readRDS('CH_cc.rds')

#Merge
object.list <- list(CH = CH_cc, PHH = PHH_cc)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
cellchat

#Differential Heatmap
pdf(file = 'CC_Dif_hmap.pdf', width = 14)
gg1 <- netVisual_heatmap(cellchat)
gg2 <- netVisual_heatmap(cellchat, measure = "weight")
gg1 + gg2
dev.off()



#Figure 2F
pdf(file = 'CC_Comparison_bar.pdf', height = 4, width = 7)
gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), color.use = c('cornflowerblue','coral2'))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight",color.use = c('cornflowerblue','coral2'))
gg1 + gg2
dev.off()


#Figure 2G and 2H
pathways_all <- c('TNF','TGFb')

cells_show <- unique(cellchat@idents$joint)
cells_show <- as.character(cells_show)
cells_show <- cells_show[!cells_show %in% c("Neuron", "Neuroblast",'Glial','Proliferating')]

pdf(file = 'CC_Paths_of_Interest.pdf',height = 7,width = 14)
# Loop through each pathway
for (pathway in pathways_all) {
  
  message("Processing pathway: ", pathway)
  
  # Compute weight max for current pathway
  weight.max <- getMaxWeight(object.list, slot.name = "netP", attribute = pathway)
  
  # Set up plotting area
  par(mfrow = c(1, 2), xpd = TRUE)
  
  # Loop through each dataset in object.list
  for (i in 1:length(object.list)) {
    netVisual_aggregate(
      object.list[[i]],
      signaling = pathway,
      layout = "circle",
      sources.use = cells_show,
      targets.use = cells_show,
      edge.weight.max = weight.max[1],
      edge.width.max = 10,
      signaling.name = paste(pathway, names(object.list)[i])
    )
  }
}
dev.off()


#Supplemental Incoming and Outgoing Signals Heatmaps
# combining all the identified signaling pathways from different datasets 
i = 1
pathway.union <- union(object.list[[i]]@netP$pathways, object.list[[i+1]]@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i], width = 10, height = 45, font.size = 6)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i+1], width = 10, height = 45, font.size = 6)

pdf(file = 'Graphs/Paths_outgoing_hmap.pdf', height = 20, width = 14)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
dev.off()

i = 1
pathway.union <- union(object.list[[i]]@netP$pathways, object.list[[i+1]]@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "incoming", signaling = pathway.union, title = names(object.list)[i], width = 10, height = 45, font.size = 6)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "incoming", signaling = pathway.union, title = names(object.list)[i+1], width = 10, height = 45, font.size = 6)

pdf(file = 'Graphs/Paths_incoming_hmap.pdf', height = 20, width = 14)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
dev.off()









