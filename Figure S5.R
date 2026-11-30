library(Seurat)
library(tidyverse)

# download merged_integrated.rds from here: https://drive.google.com/drive/folders/1VIG-_a_Yh3WnuZCr7Q4K-DBURHkZE5SI?usp=drive_link
## figure aesthetics were further modified using Adobe Illustrator

merged_integrated <- readRDS("merged_integrated.rds")

# FIGURE S5A
Idents(merged_integrated) <- "RNA_snn_res.0.7"
prolif <- subset(merged_integrated, subset = !(timepoint %in% c("B0", "B11", "B21", "NEO", "thymus")))
prolif <- subset(prolif, subset = !(RNA_snn_res.0.7 %in% c(20, 18)))
prolif <- subset(prolif, subset = !(cell_type %in% c("unclass")))
DotPlot(prolif, cols = c("lightgrey", "red"), features = c("Havcr2", "Car5b", "Cdkn2a", "Mt1", "Msc", "Tppp3", "Cd74", "Gm16104", "Serpina3g"), group.by = "cell_type")

# FIGURE S5B
Idents(merged_integrated) <- "RNA_snn_res.0.7"
prolif <- subset(merged_integrated, subset = !(timepoint %in% c("B0", "B11", "B21", "LN0", "LN11", "LN21")))
prolif <- subset(prolif, subset = !(RNA_snn_res.0.7 %in% c(20, 18)))
prolif <- subset(prolif, subset = !(cell_type %in% c("unclass")))
DotPlot(prolif, cols = c("lightgrey", "red"), features = c("Tnfsf11", "Cd81", "Igf2bp3", "Igf2bp1"), group.by = "cell_type")