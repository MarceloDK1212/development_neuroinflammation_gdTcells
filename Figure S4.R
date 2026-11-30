library(Seurat)
library(tidyverse)
library(ggVennDiagram)

# download merged_integrated.rds from here: https://drive.google.com/drive/folders/1VIG-_a_Yh3WnuZCr7Q4K-DBURHkZE5SI?usp=drive_link
## figure aesthetics were further modified using Adobe Illustrator

merged_integrated <- readRDS("merged_integrated.rds")

# FIGURE S4B
prolif <- subset(merged_integrated, subset = cell_type == "prolif")
prolif <- ScaleData(prolif)
chains <- c("Tcrg-V5", "Tcrg-V4", "Tcrg-V6")
expr_data <- FetchData(prolif, vars = chains)
expr_binary <- expr_data > 0
gene_sets <- lapply(chains, function(gene) {rownames(expr_binary)[expr_binary[, gene]]})
names(gene_sets) <- chains
timepoints <- unique(prolif$timepoint)
venn_plots <- list()
for (time in timepoints) {cells_subset <- WhichCells(prolif, expression = timepoint == time)
expr_data_sub <- expr_data[cells_subset, ]
expr_binary_sub <- expr_data_sub > 0
gene_sets_sub <- lapply(chains, function(gene) {
  rownames(expr_binary_sub)[expr_binary_sub[, gene]]})
names(gene_sets_sub) <- chains
venn_plot <- ggVennDiagram(gene_sets_sub, label = "percent") +
  ggtitle(paste("Co-expression of Genes at Timepoint", time)) +
  theme(plot.title = element_text(hjust = 0.5))
venn_plots[[time]] <- venn_plot}
combined_plot <- venn_plots[[7]] + venn_plots[[8]]
combined_plot & scale_fill_distiller(palette = "Reds", direction = 1)

# FIGURE S4D
brain <- subset(merged_integrated, subset = !(timepoint %in% c("thymus", "NEO", "LN0", "LN11", "LN21")))
brain <- ScaleData(brain)
  #Vg chains
chains <- c("Tcrg-V1", "Tcrg-V4", "Tcrg-V6")
expr_data <- FetchData(brain, vars = chains)
expr_binary <- expr_data > 0
gene_sets <- lapply(chains, function(gene) {rownames(expr_binary)[expr_binary[, gene]]})
names(gene_sets) <- chains
timepoints <- unique(brain$timepoint)
venn_plots <- list()
for (time in timepoints) {cells_subset <- WhichCells(brain, expression = timepoint == time)
expr_data_sub <- expr_data[cells_subset, ]
expr_binary_sub <- expr_data_sub > 0
gene_sets_sub <- lapply(chains, function(gene) {
  rownames(expr_binary_sub)[expr_binary_sub[, gene]]})
names(gene_sets_sub) <- chains
venn_plot <- ggVennDiagram(gene_sets_sub, label = "percent") +
  ggtitle(paste("Co-expression of Genes at Timepoint", time)) +
  theme(plot.title = element_text(hjust = 0.5))
venn_plots[[time]] <- venn_plot}
combined_plot <- venn_plots[[1]] + venn_plots[[2]] + venn_plots[[3]]
combined_plot & scale_fill_distiller(palette = "Reds", direction = 1)
  #Vd chains
chains <- c("Trdv5", "Trdv2-2", "Trdv4")
expr_data <- FetchData(brain, vars = chains)
expr_binary <- expr_data > 0
gene_sets <- lapply(chains, function(gene) {rownames(expr_binary)[expr_binary[, gene]]})
names(gene_sets) <- chains
timepoints <- unique(brain$timepoint)
venn_plots <- list()
for (time in timepoints) {cells_subset <- WhichCells(brain, expression = timepoint == time)
expr_data_sub <- expr_data[cells_subset, ]
expr_binary_sub <- expr_data_sub > 0
gene_sets_sub <- lapply(chains, function(gene) {
  rownames(expr_binary_sub)[expr_binary_sub[, gene]]})
names(gene_sets_sub) <- chains
venn_plot <- ggVennDiagram(gene_sets_sub, label = "percent") +
  ggtitle(paste("Co-expression of Genes at Timepoint", time)) +
  theme(plot.title = element_text(hjust = 0.5))
venn_plots[[time]] <- venn_plot}
combined_plot <- venn_plots[[1]] + venn_plots[[2]] + venn_plots[[3]]
combined_plot & scale_fill_distiller(palette = "YlGnBu", direction = 1)
