library(Seurat)
library(tidyverse)
library(EnhancedVolcano)

# download merged_integrated.rds from here: https://drive.google.com/drive/folders/1VIG-_a_Yh3WnuZCr7Q4K-DBURHkZE5SI?usp=drive_link
## figure aesthetics were further modified using Adobe Illustrator

merged_integrated <- readRDS("merged_integrated.rds")

# FIGURE S3A
  # LYMPH NODE
LN_type_3 <- subset(merged_integrated, subset = cell_type == "type_3")
LN_type_3 <- subset(LN_type_3, subset = !(timepoint %in% c("thymus", "NEO", "B0", "B11", "B21")))
LN_type_3 <- ScaleData(LN_type_3)
Idents(LN_type_3) <- "timepoint"
LN_type_3_deg <- FindMarkers(LN_type_3, ident.1 = "LN21", ident.2 = "LN11", min.pct = 0.25)
EnhancedVolcano(LN_type_3_deg,
                        lab = rownames(LN_type_3_deg),
                        selectLab = c("Il17a", "Gzmb", "Hspa1b"),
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

  # BRAIN
Brain_type_3 <- subset(merged_integrated, subset = cell_type == "type_3")
Brain_type_3 <- subset(Brain_type_3, subset = !(timepoint %in% c("thymus", "NEO", "LN0", "LN11", "LN21")))
Brain_type_3 <- ScaleData(Brain_type_3)
Idents(Brain_type_3) <- "timepoint"
Brain_type_3_deg <- FindMarkers(Brain_type_3, ident.1 = "B21", ident.2 = "B11", min.pct = 0.25)
EnhancedVolcano(Brain_type_3_deg,
                        lab = rownames(Brain_type_3_deg),
                        genes <- c("Bcl2a1d", "Gbp6", "Stat1", "Nlrc5", "Isg20", "Hspa1b", "Bcl2a1a", "Hspa1a", "Irf4", 
                                   "Hsph1", "Egr1", "Itgae", "Ifi213", "Batf", "Cd48", "Cd7", "Il31ra"),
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
