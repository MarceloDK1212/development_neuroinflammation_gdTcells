library(Seurat)
library(tidyverse)
library(EnhancedVolcano)

# download merged_integrated.rds from here: https://drive.google.com/drive/folders/1VIG-_a_Yh3WnuZCr7Q4K-DBURHkZE5SI?usp=drive_link
## figure aesthetics were further modified using Adobe Illustrator

merged_integrated <- readRDS("merged_integrated.rds")

# FIGURE 5A
mycols <- rev(c('#a50026','#d73027','#f46d43','#fdae61','#fee090','#e0f3f8','#abd9e9','#74add1','#4575b4','#313695'))
Idents(merged_integrated) <- "RNA_snn_res.0.7"
prolif <- subset(merged_integrated, subset = !(timepoint %in% c("B0", "B11", "B21")))
prolif <- subset(prolif, subset = !(RNA_snn_res.0.7 %in% c(20, 18)))
prolif <- subset(prolif, subset = !(cell_type %in% c("unclass", "type_1", "type_3")))
# the below genes are the top 10 from each timepoint from Table S5
genes <- c("Gm2682", "BE692007", "Gimap3", "Clec2d", "Ifi213", "Ar", "Bach2", "Sidt1", "Il6st", "Tagap", "Lgals3", "Havcr2", 
           "Car5b", "Cdkn2a", "Casp1", "Mt1", "Msc", "Tppp3", "Gm16104", "9330111N05Rik", "H2-Q7", "H2-Q6", "Tmem176b", 
           "Abi3bp", "Cryba4", "Cd74", "Arnt2", "Ccr10", "Serpina3g", "Il7r", "Pxdc1", "4933406I18Rik", "Ccl5", "Slc14a1", 
           "Camk2b", "Gimap4", "Slc28a2", "Gm49980", "Tox2", "Etv5", "Arpp21", "Cpa3", "Mzb1", "Aqp11", "Gfra1", "Inava", 
           "Igf2bp1", "Iqch")
pseudo_prolif <- AggregateExpression(prolif, assays = "RNA", return.seurat = T, group.by = "timepoint")
DoHeatmap(pseudo_prolif, features = genes, draw.lines = FALSE, group.bar.height = 0.025) + scale_fill_gradientn(colours = mycols) 

# FIGURE 5B
prolif <- subset(merged_integrated, subset = cell_type == "prolif")
prolif <- ScaleData(prolif)
Idents(prolif) <- "timepoint"
genes_prolif <- c("Havcr2", "Car5b", "Cdkn2a", "Mt1", "Msc", "Tppp3", "Cd74", "Gm16104", "Serpina3g", 
                  "Igf2bp3", "Tnfsf11", "Cd81", "Igf2bp1")

  # d0 EAE vs d11 EAE
prolif_degs <- FindMarkers(prolif, ident.1 = "LN11", ident.2 = "LN0", min.pct = 0.25)
EnhancedVolcano(prolif_degs,
                        lab = rownames(prolif_degs),
                        selectLab = genes_prolif,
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

  # d11 EAE vs d6-9 neonatal
prolif_degs <- FindMarkers(prolif, ident.1 = "LN11", ident.2 = "NEO", min.pct = 0.25)
EnhancedVolcano(prolif_degs,
                        lab = rownames(prolif_degs),
                        selectLab = genes_prolif,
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

  # d11 EAE vs newborn thymus
prolif_degs <- FindMarkers(prolif, ident.1 = "LN11", ident.2 = "thymus", min.pct = 0.25)
EnhancedVolcano(prolif_degs,
                        lab = rownames(prolif_degs),
                        selectLab = genes_prolif,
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
