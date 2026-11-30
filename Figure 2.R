library(Seurat)
library(tidyverse)
library(EnhancedVolcano)

mycols <- rev(c('#a50026','#d73027','#f46d43','#fdae61','#fee090','#e0f3f8','#abd9e9','#74add1','#4575b4','#313695'))

# download merged_integrated.rds from here: https://drive.google.com/drive/folders/1VIG-_a_Yh3WnuZCr7Q4K-DBURHkZE5SI?usp=drive_link
## figure aesthetics were further modified using Adobe Illustrator

merged_integrated <- readRDS("merged_integrated.rds")

# FIGURE 2A
  # LYMPH NODE
LN_type_3 <- subset(merged_integrated, subset = cell_type == "type_3")
LN_type_3 <- subset(LN_type_3, subset = !(timepoint %in% c("thymus", "NEO", "B0", "B11", "B21")))
LN_type_3 <- ScaleData(LN_type_3)
# the below genes were selected from Table S2
genes_plot <- c("Blm", "Lime1", "Batf","Il17a", "Gem", "Hspa1a", "Hspa1b", "Hsph1", "Bhlhe40", "Map3k8", "Bcl3", "Socs3", 
                "Dusp1", "Fos",  "Fosb", "Jun", "Junb", "Tnfaip3", "Cd69", "Ppp1r15a", "Zfp36", "Gadd45b", "Nfkbiz", 
                "Cebpb", "Nfil3", "Nfkbia", "Dtx1", "Serpina3g", "Jak3", "Il2rb", "Ly6a", "Dnajb1", "Lgals3", "Fgfr2", 
                "Camk1d", "Rgs1", "Dgat1", "Furin", "Myd88", "Jund", "Cd48", "Il31ra", "Mapkapk2", "Camk2n1",  "Zbtb20", 
                "Mir142hg", "Txnip", "Tox", "Igf1r", "Bcl2")
pseudo_LN_type_3 <- AggregateExpression(LN_type_3, assays = "RNA", return.seurat = T, group.by = "timepoint")
DoHeatmap(pseudo_LN_type_3, features = genes_plot, draw.lines = FALSE, group.bar.height = 0.025) + scale_fill_gradientn(colours = mycols) 

  # BRAIN
Brain_type_3 <- subset(merged_integrated, subset = cell_type == "type_3")
Brain_type_3 <- subset(Brain_type_3, subset = !(timepoint %in% c("thymus", "NEO", "LN0", "LN11", "LN21")))
Brain_type_3 <- ScaleData(Brain_type_3)
# the below genes were selected from Table S2
genes_brain <- c("Cd7", "Cdc25b", "Acsbg1", "S1pr1", "Cd48", "Rasgrp2", "Tcrg-V4", "Batf", "Anxa1", "Cmas", 
                 "Pdlim1", "Crip1", "Nfil3", "Ubald2", "Ly6a", "Ctla4", "Glipr2", "Map3k8", "Il17a", "Itgb1", "Nr4a1", 
                 "Hif1a", "Bhlhe40", "Socs3", "Prr7", "Adam8", "Furin", "Glrx", "Jak3", "Csrnp1", "Stat3", "Ms4a4b", 
                 "Naga", "Gem", "Gphn", "Atf6", "Ern1", "Runx2", "Irf1", "Gadd45b", "AW112010", "Spcs3", "Trdv2-2", 
                 "Lgals3", "5830411N06Rik", "Txnip", "Vkorc1", "Bcl2", "Cxcr3", "Hist1h4d")
pseudo_Brain_type_3 <- AggregateExpression(Brain_type_3, assays = "RNA", return.seurat = T, group.by = "timepoint")
DoHeatmap(pseudo_Brain_type_3, features = genes_brain, draw.lines = FALSE, group.bar.height = 0.025) + scale_fill_gradientn(colours = mycols) 

# FIGURE 2D
  # LYMPH NODE
LN_type_1 <- subset(merged_integrated, subset = cell_type == "type_1")
LN_type_1 <- subset(LN_type_1, subset = !(timepoint %in% c("thymus", "NEO", "B0", "B11", "B21")))
LN_type_1 <- ScaleData(LN_type_1)
# the below genes were selected from Table S3
genes_plot <- c("Ttc14", "Kcnq1ot1", "Gclm", "Hspa1a", "Hspa1b", "Dusp1", "Fos", "Ppp1r15a", "Tnfaip3", "Jun", "Zfp36",
                "Junb", "Fosb", "Cd69", "Socs3", "Ier2", "Tagap", "Nfkbia", "Rgs1", "Klf6", "Hsph1", "Dnajb1", "Sertad1", 
                "Ier5", "Jund", "Nfkbiz", "Cebpb", "Ubc", "Dennd4a", "Nr4a1", "Egr1", "Ifng", "Rhob", "Nr4a2", "Kdm6b", 
                "Zc3h12a", "Tob1", "Camk1d", "Kdm2b", "Ywhaq", "Nfkb2", "Fgfr2", "Pim1", "Nfkbid", "Il31ra", "Hexb", 
                "Map3k8", "Plek", "Crtc2", "Tsc22d3")
pseudo_LN_type_1 <- AggregateExpression(LN_type_1, assays = "RNA", return.seurat = T, group.by = "timepoint")
DoHeatmap(pseudo_LN_type_1, features = genes_plot, draw.lines = FALSE, group.bar.height = 0.025) + scale_fill_gradientn(colours = mycols) 

  # BRAIN
Brain_type_1 <- subset(merged_integrated, subset = cell_type == "type_1")
Brain_type_1 <- subset(Brain_type_1, subset = !(timepoint %in% c("thymus", "NEO", "LN0", "LN11", "LN21")))
Brain_type_1 <- ScaleData(Brain_type_1)
# the below genes were selected from Table S3
genes_plot <- c("S100a6", "S100a4", "Hexb", "Il31ra", "Efhd2", "Xcl1", "Cxcr6", "Inpp4b", "Fgl2", "H2afz", "Emp3", "Klf2", 
                "Lgals1", "Rasgrp2", "Nr4a1", "Dtx1", "Tagap", "Dusp5", "Ccl5", "Ier2", "Ppp1r15a", "Hspa1a", "Vps26b", 
                "Hspa1b", "Flii", "Nfil3", "Lilrb4a", "Tle3", "Cdk2ap1", "Pde2a", "Atf3", "Eomes", "Irf7", "Slc25a4", 
                "Bhlhe40", "Skil", "Jak2", "Atp5k", "Znrf2", "Sp140", "Gphn", "Camk1d", "Gbp6", "Lime1", "Plac8", "Tgtp2", 
                "Zgpat", "Ywhaq", "Stat1", "Lars2")
pseudo_Brain_type_1 <- AggregateExpression(Brain_type_1, assays = "RNA", return.seurat = T, group.by = "timepoint")
DoHeatmap(pseudo_Brain_type_1, features = genes_plot, draw.lines = FALSE, group.bar.height = 0.025) + scale_fill_gradientn(colours = mycols) 

# FIGURE 2E
  # LYMPH NODE
Idents(LN_type_1) <-"timepoint"
LN_type_1_deg <- FindMarkers(LN_type_1, ident.1 = "LN21", ident.2 = "LN11", min.pct = 0.25)
EnhancedVolcano(LN_type_1_deg,
                        lab = rownames(LN_type_1_deg),
                        selectLab = c("Hspa1b", "Hspa1a", "Egr1", "Nr4a1"),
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
Idents(Brain_type_1) <-"timepoint"
Brain_type_1_deg <- FindMarkers(Brain_type_1, ident.1 = "B21", ident.2 = "B11", min.pct = 0.25)
# the below genes were selected from Table S3
EnhancedVolcano(Brain_type_1_deg,
                        lab = rownames(Brain_type_1_deg),
                        selectLab = c("Lime1", "Trafd1", "Cxcr4", "Nfat5", "Tnfrsf1b", "Isg20", "Gbp6", 
                                      "Tgtp2", "Sp140", "Stat1"),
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
