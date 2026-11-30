library(Seurat)
library(tidyverse)

# download merged_integrated.rds from here: https://drive.google.com/drive/folders/1VIG-_a_Yh3WnuZCr7Q4K-DBURHkZE5SI?usp=drive_link
## figure aesthetics were further modified using Adobe Illustrator

merged_integrated <- readRDS("merged_integrated.rds")
cluster_colors <- setNames(c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#A65628", "#F781BF", "#999999", 
                             "#66C2A5", "#FC8D62","#8DA0CB", "#E78AC3", "#A6D854", "#E5C494", "#B3B3B3","#1B9E77", 
                             "#D95F02", "#7570B3", "#E7298A", "#66A61E","#E6AB02", "#A6761D"),as.character(0:21))


# FIGURE 1A
DimPlot(merged_integrated, cols = cluster_colors, group.by = "RNA_snn_res.0.7")

# FIGURE 1B
table <- table(merged_integrated$RNA_snn_res.0.7, merged_integrated$timepoint)
proportions <- prop.table(table, margin = 2)
df <- as.data.frame(as.table(proportions*100))
colnames(df) <- c("cluster", "Timepoint", "Proportion")
df_labeled <- df %>% group_by(Timepoint) %>% arrange(Timepoint, desc(cluster)) %>% mutate(pos = cumsum(Proportion) - Proportion / 2, label = paste0(round(Proportion, 1), "%"))
ggplot(df_labeled, aes(x = Timepoint, y = Proportion, fill = cluster)) + geom_bar(stat = "identity", width = 0.7) + theme_minimal() + theme(strip.text = element_text(size = 12, face = "bold")) + ylim(0, 100) + scale_fill_manual(values = cluster_colors)

# FIGURE 1D
FeaturePlot(merged_integrated, features = "type1_score1", order = TRUE)
type_1 <- subset(merged_integrated, subset = cell_type == "type_1")
Idents(type_1) <- "RNA_snn_res.0.7"
VlnPlot(type_1, features = "Tcrg-V1", pt.size = 0, cols = c("#984EA3", "#66C2A5", "#A6761D"))
VlnPlot(type_1, features = "Tcrg-V3", pt.size = 0, cols = c("#984EA3", "#66C2A5", "#A6761D"))
VlnPlot(type_1, features = "Tcrg-V4", pt.size = 0, cols = c("#984EA3", "#66C2A5", "#A6761D"))
VlnPlot(type_1, features = "Tcrg-V5", pt.size = 0, cols = c("#984EA3", "#66C2A5", "#A6761D"))
VlnPlot(type_1, features = "Trdv4", pt.size = 0, cols = c("#984EA3", "#66C2A5", "#A6761D"))
VlnPlot(type_1, features = "Trav13-4-dv7", pt.size = 0, cols = c("#984EA3", "#66C2A5", "#A6761D"))
table <- table(type_1$RNA_snn_res.0.7, type_1$timepoint)
proportions <- prop.table(table, margin = 2)
df <- as.data.frame(as.table(proportions*100))
colnames(df) <- c("cluster", "Timepoint", "Proportion")
clusters_to_show <- c(3, 8, 21)
df_filtered <- df %>% filter(cluster %in% clusters_to_show)
df_labeled <- df_filtered %>% group_by(Timepoint) %>% arrange(Timepoint, desc(cluster)) %>% mutate(pos = cumsum(Proportion) - Proportion / 2, label = paste0(round(Proportion, 1), "%"))
ggplot(df_labeled, aes(x = Timepoint, y = Proportion, fill = cluster)) + geom_bar(stat = "identity", width = 0.7) + theme_minimal() + theme(strip.text = element_text(size = 12, face = "bold")) + ylim(0, 100) + scale_fill_manual(values = cluster_colors)

# FIGURE 1E
FeaturePlot(merged_integrated, features = "type3_score1", order = TRUE, cols = c("lightgrey", "#38752C"))
type_3 <- subset(merged_integrated, subset = cell_type == "type_3")
Idents(type_3) <- "RNA_snn_res.0.7"
VlnPlot(type_3, features = "Tcrg-V1", pt.size = 0, cols = c("#E41A1C", "#377EB8", "#FF7F00", "#A65628", "#F781BF", "#FC8D62", "#66A61E"))
VlnPlot(type_3, features = "Tcrg-V4", pt.size = 0, cols = c("#E41A1C", "#377EB8", "#FF7F00", "#A65628", "#F781BF", "#FC8D62", "#66A61E"))
VlnPlot(type_3, features = "Tcrg-V6", pt.size = 0, cols = c("#E41A1C", "#377EB8", "#FF7F00", "#A65628", "#F781BF", "#FC8D62", "#66A61E"))
VlnPlot(type_3, features = "Trdv2-2", pt.size = 0, cols = c("#E41A1C", "#377EB8", "#FF7F00", "#A65628", "#F781BF", "#FC8D62", "#66A61E"))
VlnPlot(type_3, features = "Trdv4", pt.size = 0, cols = c("#E41A1C", "#377EB8", "#FF7F00", "#A65628", "#F781BF", "#FC8D62", "#66A61E"))
VlnPlot(type_3, features = "Trdv5", pt.size = 0, cols = c("#E41A1C", "#377EB8", "#FF7F00", "#A65628", "#F781BF", "#FC8D62", "#66A61E"))
table <- table(type_3$RNA_snn_res.0.7, type_3$timepoint)
proportions <- prop.table(table, margin = 2)
df <- as.data.frame(as.table(proportions*100))
colnames(df) <- c("cluster", "Timepoint", "Proportion")
clusters_to_show <- c(0, 1, 4, 5, 6, 9, 19)
df_filtered <- df %>% filter(cluster %in% clusters_to_show)
df_labeled <- df_filtered %>% group_by(Timepoint) %>% arrange(Timepoint, desc(cluster)) %>% mutate(pos = cumsum(Proportion) - Proportion / 2, label = paste0(round(Proportion, 1), "%"))
ggplot(df_labeled, aes(x = Timepoint, y = Proportion, fill = cluster)) + geom_bar(stat = "identity", width = 0.7) + theme_minimal() + theme(strip.text = element_text(size = 12, face = "bold")) + ylim(0, 100) + scale_fill_manual(values = cluster_colors)

# FIGURE 1F
FeaturePlot(merged_integrated, features = "prolif_score1", order = TRUE, cols = c("lightgrey", "#FD351B"))
prolif <- subset(merged_integrated, subset = cell_type == "prolif")
Idents(prolif) <- "RNA_snn_res.0.7"
VlnPlot(prolif, features = "Tcrg-V1", pt.size = 0, cols = c("#999999", "#E78AC3", "#A6D854", "#E5C494", "#B3B3B3","#1B9E77"))
VlnPlot(prolif, features = "Tcrg-V4", pt.size = 0, cols = c("#999999", "#E78AC3", "#A6D854", "#E5C494", "#B3B3B3","#1B9E77"))
VlnPlot(prolif, features = "Tcrg-V6", pt.size = 0, cols = c("#999999", "#E78AC3", "#A6D854", "#E5C494", "#B3B3B3","#1B9E77"))
VlnPlot(prolif, features = "Trdv2-2", pt.size = 0, cols = c("#999999", "#E78AC3", "#A6D854", "#E5C494", "#B3B3B3","#1B9E77"))
VlnPlot(prolif, features = "Trdv4", pt.size = 0, cols = c("#999999", "#E78AC3", "#A6D854", "#E5C494", "#B3B3B3","#1B9E77"))
VlnPlot(prolif, features = "Trdv5", pt.size = 0, cols = c("#999999", "#E78AC3", "#A6D854", "#E5C494", "#B3B3B3","#1B9E77"))
table <- table(prolif$RNA_snn_res.0.7, prolif$timepoint)
proportions <- prop.table(table, margin = 2)
df <- as.data.frame(as.table(proportions*100))
colnames(df) <- c("cluster", "Timepoint", "Proportion")
clusters_to_show <- c(7, 11, 12, 13, 14, 15)
df_filtered <- df %>% filter(cluster %in% clusters_to_show)
df_labeled <- df_filtered %>% group_by(Timepoint) %>% arrange(Timepoint, desc(cluster)) %>% mutate(pos = cumsum(Proportion) - Proportion / 2, label = paste0(round(Proportion, 1), "%"))
ggplot(df_labeled, aes(x = Timepoint, y = Proportion, fill = cluster)) + geom_bar(stat = "identity", width = 0.7) + theme_minimal() + theme(strip.text = element_text(size = 12, face = "bold")) + ylim(0, 100) + scale_fill_manual(values = cluster_colors)