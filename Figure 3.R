library(Seurat)
library(tidyverse)

# download merged_integrated.rds from here: https://drive.google.com/drive/folders/1VIG-_a_Yh3WnuZCr7Q4K-DBURHkZE5SI?usp=drive_link
## figure aesthetics were further modified using Adobe Illustrator

merged_integrated <- readRDS("merged_integrated.rds")

# FIGURE 3A
Idents(merged_integrated) <- "timepoint"
merged_multiple <- FindAllMarkers(merged_integrated, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 1)
merged_multiple <- merged_multiple %>% dplyr::filter(p_val_adj < 0.05)
mycols <- rev(c('#a50026','#d73027','#f46d43','#fdae61','#fee090','#e0f3f8','#abd9e9','#74add1','#4575b4','#313695'))
pseudo_merged <- AggregateExpression(merged_integrated, assays = "RNA", return.seurat = T, group.by = "timepoint")
DoHeatmap(pseudo_merged, features = merged_multiple$gene, draw.lines = FALSE, group.bar.height = 0.025) + scale_fill_gradientn(colours = mycols) 

# FIGURE 3B
Idents(merged_integrated) <- "timepoint"
merged_multiple <- FindAllMarkers(merged_integrated, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 1)
merged_multiple <- merged_multiple %>% dplyr::filter(p_val_adj < 0.05)
mycols <- rev(c('#a50026','#d73027','#f46d43','#fdae61','#fee090','#e0f3f8','#abd9e9','#74add1','#4575b4','#313695'))
pseudo_merged <- AggregateExpression(merged_integrated, assays = "RNA", return.seurat = T, group.by = "timepoint")
genes <- c("Jun", "Fos", "Dusp1", "Il17a", "Tnf", "Tnfaip3", "Nfkbia", "Nr4a1", "Bhlhe40", "Ctla4", "Csf2", "Bcl2a1a", 
           "Bcl2a1b", "Bcl2a1d", "Il2ra", "Gphn", "Ar", "Zbtb20", "Ccr6", "Lgals3", "Bcl3", "Ly6a", "Itgb1", "Cd48", "Batf", 
           "Cd7", "Tcrg−V5", "Cd24a", "Gzma", "Ccr9", "Igf2bp3", "Cd81", "Sox4", "Tnfsf11")
DoHeatmap(pseudo_merged, features = genes, draw.lines = FALSE, group.bar.height = 0.025) + scale_fill_gradientn(colours = mycols) 

# FIGURE 3C
pseudo_merged <- AggregateExpression(merged_integrated, assays = "RNA", return.seurat = T, group.by = "timepoint")
agg_exp <- GetAssayData(pseudo_merged, assay = "RNA", layer = "data")
mat <- as.matrix(agg_exp)
var_genes <- apply(mat, 1, var)
agg_exp_filtered <- agg_exp[var_genes > 0, ]
pseudo_bulk_matrix <- t(agg_exp_filtered)
pca_result <- prcomp(pseudo_bulk_matrix, scale. = TRUE)
plot(pca_result$x[,1], pca_result$x[,2], pch = 19, xlab = "PC1", ylab = "PC2")
plot <- text(pca_result$x[,1], pca_result$x[,2], labels = rownames(pseudo_bulk_matrix), pos = 3)
variance_explained <- (pca_result$sdev^2 / sum(pca_result$sdev^2)) * 100