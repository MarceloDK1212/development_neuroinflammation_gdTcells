library(Seurat)
library(tidyverse)

# download merged_integrated.rds from here: https://drive.google.com/drive/folders/1VIG-_a_Yh3WnuZCr7Q4K-DBURHkZE5SI?usp=drive_link
## figure aesthetics were further modified using Adobe Illustrator

merged_integrated <- readRDS("merged_integrated.rds")

# FIGURE S2
cluster_colors <- setNames(c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#A65628", "#F781BF", "#999999", 
                             "#66C2A5", "#FC8D62","#8DA0CB", "#E78AC3", "#A6D854", "#E5C494", "#B3B3B3","#1B9E77", "#D95F02", 
                             "#7570B3", "#E7298A", "#66A61E","#E6AB02", "#A6761D"),as.character(0:21))
unclass <- subset(merged_integrated, subset = cell_type == "unclass")
Idents(unclass) <- "RNA_snn_res.0.7"
VlnPlot(unclass, features = "Tcrg-V1", pt.size = 0, cols = c("#4DAF4A", "#8DA0CB", "#D95F02", "#7570B3"))
VlnPlot(unclass, features = "Tcrg-V4", pt.size = 0, cols = c("#4DAF4A", "#8DA0CB", "#D95F02", "#7570B3"))
VlnPlot(unclass, features = "Trdv2-2", pt.size = 0, cols = c("#4DAF4A", "#8DA0CB", "#D95F02", "#7570B3"))
VlnPlot(unclass, features = "Trdv5", pt.size = 0, cols = c("#4DAF4A", "#8DA0CB", "#D95F02", "#7570B3"))
VlnPlot(unclass, features = "Trav15d-1-dv6d-1", pt.size = 0, cols = c("#4DAF4A", "#8DA0CB", "#D95F02", "#7570B3"))

table <- table(unclass$RNA_snn_res.0.7, unclass$timepoint)
proportions <- prop.table(table, margin = 2)
df <- as.data.frame(as.table(proportions*100))
colnames(df) <- c("Cell_type", "Timepoint", "Proportion")
clusters_to_show <- c(2, 10, 16, 17)
df_filtered <- df %>% filter(Cell_type %in% clusters_to_show)
df_labeled <- df_filtered %>% group_by(Timepoint) %>% arrange(Timepoint, desc(Cell_type)) %>% mutate(pos = cumsum(Proportion) - Proportion / 2, label = paste0(round(Proportion, 1), "%"))
ggplot(df_labeled, aes(x = Timepoint, y = Proportion, fill = Cell_type)) + geom_bar(stat = "identity", width = 0.7) + theme_minimal() + theme(strip.text = element_text(size = 12, face = "bold")) + ylim(0, 100) + scale_fill_manual(values = cluster_colors)