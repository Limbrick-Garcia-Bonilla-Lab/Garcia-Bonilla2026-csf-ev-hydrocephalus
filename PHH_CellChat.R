#PHH Cell Chat Processing


#Load libraries
library(Seurat)
library(SeuratObject)
library(ggplot2)
library(cowplot)
library(patchwork)
library(dplyr)
library(data.table)
library(CellChat)
options(stringsAsFactors = FALSE)

options(future.seed = TRUE)

#Load in Object
obj <- readRDS("PHH_obj.rds")

#Join Layers
obj <- JoinLayers(obj)

#Subset objects
CH_obj <- subset(obj, Condition == 'CH')
PHH_obj <- subset(obj, Condition == 'PHH')
rm(obj)

########Creating Cell Chat and Processing###############

#Create Cell Chat Object from Seurat
CH_obj$samples <- CH_obj$Cond_ID
CH_cc <- createCellChat(CH_obj, meta = CH_obj@meta.data, group.by = 'CC_Cell_Type', assay ='RNA')

#Set interaction DB...mouse also available
CellChatDB <- CellChatDB.human
CH_cc@DB<- CellChatDB.human

sum(!CH_cc@DB$interaction$ligand %in% rownames(CH_obj))


#Pre-Processing

#You can subset data to look at specific cells or genes
CH_cc <- subsetData(CH_cc) #Even if you use whole data set, running this command is still required

options(future.globals.maxSize = 3500 * 1024^2) #Maximum allowed total size (in bytes) of global variables identified

#Identifying over expressed ligands or receptors in cell groups
CH_cc <- identifyOverExpressedGenes(CH_cc)
#If either a ligand or receptor is overexpressed, then interactions are identified
CH_cc <- identifyOverExpressedInteractions(CH_cc)

#Optional, but recommended by CellChat to reduce dropout effects of signalnig genes
#Projects gene expression onto a protein-protein interaction network
CH_cc <- smoothData(CH_cc, adj = PPI.human)

#Computing probabilities of signficant communications between cell groups
CH_cc <- computeCommunProb(CH_cc) #This is computationally intensive

CH_cc <- filterCommunication(CH_cc, min.cells = 10) #Filter
CH_cc.net <- subsetCommunication(CH_cc) #Get DF of Communication Network

#Computing communication probabilities on the pathway level (eg. COLLAGEN pathway)
CH_cc <- computeCommunProbPathway(CH_cc)

#Calculate aggregated communication network of all signaling pathways between cells
CH_cc <- aggregateNet(CH_cc)

CH_cc <- netAnalysis_computeCentrality(CH_cc, slot.name = "netP")

#Save RDS
saveRDS(CH_cc, file = 'CH_cc.rds')





#Same for PHH

#Create Cell Chat Object from Seurat
PHH_obj$samples <- PHH_obj$Cond_ID
PHH_cc <- createCellChat(PHH_obj, meta = PHH_obj@meta.data, group.by = 'CC_Cell_Type', assay ='RNA')

#Set interaction DB...mouse also available
CellChatDB <- CellChatDB.human
PHH_cc@DB<- CellChatDB.human

sum(!PHH_cc@DB$interaction$ligand %in% rownames(PHH_obj))

#You can subset data to look at specific cells or genes
PHH_cc <- subsetData(PHH_cc) #Even if you use whole data set, running this command is still required


#Identifying over expressed ligands or receptors in cell groups
PHH_cc <- identifyOverExpressedGenes(PHH_cc)
#If either a ligand or receptor is overexpressed, then interactions are identified
PHH_cc <- identifyOverExpressedInteractions(PHH_cc)

#Optional, but recommended by CellChat to reduce dropout effects of signalnig genes
#Projects gene expression onto a protein-protein interaction network
PHH_cc <- smoothData(PHH_cc, adj = PPI.human)


#Computing probabilities of signficant communications between cell groups
PHH_cc <- computeCommunProb(PHH_cc) #This is computationally intensive

PHH_cc <- filterCommunication(PHH_cc, min.cells = 10) #Filter
PHH_cc.net <- subsetCommunication(PHH_cc) #Get DF of Communication Network

#Computing communication probabilities on the pathway level (eg. COLLAGEN pathway)
PHH_cc <- computeCommunProbPathway(PHH_cc)

#Calculate aggregated communication network of all signaling pathways between cells
PHH_cc <- aggregateNet(PHH_cc)

PHH_cc <- netAnalysis_computeCentrality(PHH_cc, slot.name = "netP")

#Save RDS
saveRDS(PHH_cc, file = 'PHH_cc.rds')

