library(Seurat)
library(tidyverse)
library(viridis)
library(EnhancedVolcano)

# download merged_integrated.rds from here: https://drive.google.com/drive/folders/1VIG-_a_Yh3WnuZCr7Q4K-DBURHkZE5SI?usp=drive_link
## figure aesthetics were further modified using Adobe Illustrator

merged_integrated <- readRDS("merged_integrated.rds")

# FIGURE 6A
Idents(merged_integrated) <- "RNA_snn_res.0.7"
merged_c16 <- subset(merged_integrated, subset = !(RNA_snn_res.0.7 %in% c(20, 18, 2, 10, 17)))
merged_c16 <- subset(merged_c16, subset = !(cell_type %in% c("type_3", "prolif", "type_1")))
DotPlot(merged_c16, features = c("Il4", "Ccr8", "Il17rb", "Cd40lg", "Icos", "Zbtb16", "Tcrg-V1", "Tcrg-V4", 
                                 "Trav15d-1-dv6d-1"), group.by = "timepoint") + scale_color_viridis()

# FIGURE 6D
  # TYPE 3 CELLS
LN_type_3 <- subset(merged_integrated, subset = cell_type == "type_3")
LN_type_3 <- ScaleData(LN_type_3)
genes_show <- c("Igf2bp3", "Dusp1", "Rgs1", "Fos", "Ccr9", "Junb", "Ahr", "Tnfaip3", "Itga4", "Jun", "Zbtb20", "Klf2", 
                "Trdv5", "Jaml", "Klrk1", "Ccr6", "Btg2", "Id2", "Cd7", "Ccr10", "H2-Q6", "H2-Q7", "Ly6a", "Lgals3", "Itgb1")
Idents(LN_type_3) <- "timepoint"
LN_type_3_deg <- FindMarkers(LN_type_3, ident.1 = "NEO", ident.2 = "LN0", min.pct = 0.25)
EnhancedVolcano(LN_type_3_deg,
                        lab = rownames(LN_type_3_deg),
                        selectLab = genes_show,
                        x = 'avg_log2FC',
                        y = 'p_val_adj',
                        pCutoff = 0.05,
                        FCcutoff = 1,
                        pointSize = 3.0,
                        labSize = 3.0,
                        colAlpha = 1,
                        cutoffLineType = 'blank',
                        cutoffLineCol = 'black',
                        cutoffLineWidth = 0.8,
                        gridlines.major = FALSE,
                        gridlines.minor = FALSE, drawConnectors = TRUE,
                        widthConnectors = 0.75)

 # TYPE 1 CELLS
LN_type_1 <- subset(merged_integrated, subset = cell_type == "type_1")
LN_type_1 <- ScaleData(LN_type_1)
genes_show <- c("Igf2bp3", "Cd163l1", "Cd8a", "Cd8b1", "Dusp1", "Tnfaip3", "S100a4", "Rgs1", "Ccr5", "Junb", "Fos", 
                "Zfp362", "Zfp36", "Irf2bp2", "Tnfsf8", "Gpr183", "Il7r", "Btg2", "Il6st", "Ifi27l2a", "H2-Q7", "Ifi213", 
                "Zbtb20", "Serpina3g", "Xcl1")
Idents(LN_type_1) <- "timepoint"
LN_type_1_deg <- FindMarkers(LN_type_1, ident.1 = "NEO", ident.2 = "LN0", min.pct = 0.25)
EnhancedVolcano(LN_type_1_deg,
                        lab = rownames(LN_type_1_deg),
                        selectLab = genes_show,
                        x = 'avg_log2FC',
                        y = 'p_val_adj',
                        pCutoff = 0.05,
                        FCcutoff = 1,
                        pointSize = 3.0,
                        labSize = 3.0,
                        colAlpha = 1,
                        cutoffLineType = 'blank',
                        cutoffLineCol = 'black',
                        cutoffLineWidth = 0.8,
                        gridlines.major = FALSE,
                        gridlines.minor = FALSE, drawConnectors = TRUE,
                        widthConnectors = 0.75)
