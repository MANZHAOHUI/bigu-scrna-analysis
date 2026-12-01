# ================================================================
# U03_subpopulation_proportions.R
#
# Share of each of the 21 clusters among the cells of each sample, box plots per time point and
# comparison of the time points with Welch's t-test (and the Wilcoxon test) through ggpubr.
# Used for: Fig. 2a. The same computation with `cluster = rds$major_cluster` gives the proportions
# of the major cell types (Fig. 1c-d).
# The cluster labels listed in the script were updated to the annotation of 2026-11-30 (see README).
#
# Input : <BIGU_BASE>/rename.rds
# Output: <BIGU_BASE>/upstream/U03_subpopulation_proportions/
#
# Working script of the study team, as run for the article. For this repository the file paths were
# replaced by paths relative to BIGU_BASE, the participant codes were changed to CC, LL and ZZ and
# the comments and messages were translated into English; the code is otherwise unchanged
# (see README, Upstream analyses).
# ================================================================

rm(list=ls())
base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
out.dir <- file.path(base.dir, "upstream", "U03_subpopulation_proportions")
if (!dir.exists(out.dir)) dir.create(out.dir, recursive = TRUE)
setwd(out.dir)
library(Seurat)
library(plyr)
library(ggplot2)
library(RColorBrewer)
library(gridExtra)
library(Seurat)
library(stringr)
library(ggplot2)
library(reshape2)
library(dplyr)
library(openxlsx)
library(RColorBrewer)
library(future)
GetColor <- function(lengthcol, nSet, Set){
  col.use <- c()
  lengthcol <- as.numeric(lengthcol)
  nSet <- as.numeric(nSet)
  if(lengthcol > 6){
    col.use <- colorRampPalette(brewer.pal(nSet, Set))(lengthcol)
  }else{
    col.use <- c("#1F78B4", "#33A02C", "#FF7F00", "#FDBF6F", "#6A3D9A", "#B15928")[c(1:lengthcol)]
  }

  return(col.use)
}


rds <- readRDS(file.path(base.dir, "rename.rds"))


# sample information of the cells
state1 <- data.frame(
  barcode = rownames(rds@meta.data),
  Sample = rds$stim,
  sample = rds$sampleinf,
  cluster = rds$minor_cluster
)

# --- cell numbers per time point ---
sum_group <- tapply(state1$Sample, state1$cluster, table)
matrix2 <- data.frame()
for (i in names(sum_group)) {
  tmp <- data.frame(sum_group[[i]])
  tmp$cluster <- i
  matrix2 <- rbind(matrix2, tmp)
}
colnames(matrix2) <- c("Group", "nCells", "Cluster")
matrix2$nCells <- as.numeric(as.character(matrix2$nCells))
matrix2 <- ddply(matrix2, "Group", transform, Percent = round(nCells/sum(nCells) * 100, 2))


matrix_nCells <- reshape(matrix2[, c("Group", "Cluster", "nCells")],
                        idvar = "Cluster",
                        timevar = "Group",
                        direction = "wide")
write.xlsx(matrix_nCells, file = "minor_Cluster_Group_nCells_results.xlsx")


# --- cell numbers per sample ---
sum_sample <- tapply(state1$sample, state1$cluster, table)
matrix3 <- data.frame()
for (i in names(sum_sample)) {
  tmp <- data.frame(sum_sample[[i]])
  tmp$cluster <- i
  matrix3 <- rbind(matrix3, tmp)
}
colnames(matrix3) <- c("Sample", "nCells", "Cluster")
matrix3$nCells <- as.numeric(as.character(matrix3$nCells))
matrix3 <- ddply(matrix3, "Sample", transform, Percent = round(nCells/sum(nCells) * 100, 2))

# --- common denominators ---
time_order <- c("Day0", "Day7", "Day14", "Day21")
sample_mapping <- data.frame(
  Group = rep(time_order, each = 3),
  Sample = c('CC0322', 'LL0322', 'ZZ0322',
             'CC0329', 'LL0329', 'ZZ0329',
             'CC0405', 'LL0405', 'ZZ0405',
             'CC0411', 'LL0411', 'ZZ0411')
)

# add the time point of each sample
matrix3 <- merge(matrix3, sample_mapping, by = "Sample")
matrix2$Group <- factor(matrix2$Group, levels = time_order)
matrix3$Group <- factor(matrix3$Group, levels = time_order)

sample_prefix_colors <- c("CC" = "#FE6C36",
                          "LL" = "#CF62C6",
                          "ZZ" = "#A5A3A3")


matrix3$SamplePrefix <- substr(matrix3$Sample, 1, 2)
group_colors <- c("Day0" = "#D3D3D3",
                          "Day7" = "#66c2a4",
                          "Day14" = "#FF7F50",
                          "Day21" = "#8d9fca")

matrix3$Percent <- NULL

# total number of cells of each sample (TotalCellsPerSample, the denominator)
total_cells_per_sample <- matrix3 %>%
  group_by(Group, SamplePrefix) %>%
  dplyr::summarise(TotalCellsPerSample = sum(nCells), .groups = "drop")


# join TotalCellsPerSample to the table and compute Percent
matrix3 <- matrix3 %>%
  left_join(total_cells_per_sample, by = c("Group", "SamplePrefix")) %>%
  mutate(Percent = (nCells / TotalCellsPerSample) * 100)

matrix3$Percent <- as.numeric(as.character(matrix3$Percent))
write.xlsx(matrix3, file = "minor_nCells_sample_cluster_results.xlsx")


matrix3$Sample <- paste(matrix3$Group, matrix3$SamplePrefix, sep = "_")

# reshape to wide format
matrix_result <- reshape(matrix3[, c("Cluster", "Sample", "nCells")],
                        idvar = "Cluster",
                        timevar = "Sample",
                        direction = "wide")


write.xlsx(matrix_result, file = "minor_Cluster_SampleGroup_nCells_results.xlsx")


#################################################################################################3
# load packages
library(ggplot2)
library(dplyr)
library(ggpubr)
library(rstatix)
library(patchwork)

# order of the Group column
matrix3$Group <- factor(matrix3$Group, levels = c("Day0", "Day7", "Day14", "Day21"))

# colors
group_colors <- c("Day0" = "#D3D3D3", "Day7" = "#66c2a4", "Day14" = "#FF7F50", "Day21" = "#8d9fca")
sample_prefix_colors <- c("CC" = "#FE6C36", "LL" = "#CF62C6", "ZZ" = "#A5A3A3")


 valid_comparisons <- list( c("Day0", "Day7"), c("Day7", "Day14"), c("Day14", "Day21"), c("Day0", "Day14"), c("Day7", "Day21"), c("Day0", "Day21"))


# function that draws one box plot
create_boxplot <- function(data, cluster_id = NULL, test_method, is_summary = FALSE) {

  # select the data (all clusters for the summary plot)
  if (is_summary) {
    cluster_data <- data
  } else {
    cluster_data <- data %>% filter(Cluster == cluster_id)
  }

  # check that there are enough data
  if (nrow(cluster_data) < 2 || length(unique(cluster_data$Group)) < 2) {
    message(paste("Skipping cluster", cluster_id %||% "summary", "for", test_method, ": not enough data"))
    return(NULL)
  }


# convert Group to character
# cluster_data$Group <- as.character(cluster_data$Group)
library(scales)  # load the scales package

# box plot
p <- ggplot(cluster_data, aes(x = Group, y = Percent)) +
  geom_boxplot(aes(fill = Group), outlier.shape = NA) +
  scale_fill_manual(values = group_colors) +  # fill scale of the boxes
  ggnewscale::new_scale_fill() +  # a second fill scale, for the points
  geom_point(aes(fill = SamplePrefix), colour = "white", shape = 21, size = 3) +  # points: fill gives the inner color, the border is white
  #geom_text(aes(label = SamplePrefix), vjust = -0.5, size = 3) +
  stat_compare_means(
    comparisons = valid_comparisons,
    method = test_method,
    label = "p.format",
    size = 3,  # font size of the P values (default 3.88)
    hide.ns = FALSE
  ) +
  scale_fill_manual(name = 'Sample', values = sample_prefix_colors) +  # fill scale of the points
  theme_minimal() +
  theme(
    text = element_text(size = 12, color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid.major = element_blank(),  # no major grid lines
    panel.grid.minor = element_blank()  , # no minor grid lines
    legend.position = "bottom",
    axis.ticks = element_line(color = "black"), # show the axis ticks
    legend.text = element_text(size = 8),  # smaller legend text
    legend.title = element_text(size =8)   # smaller legend title
  ) +
  labs(y = "Percent", x = "", title = cluster_id) +
  scale_y_continuous(
    limits = c(0, max(cluster_data$Percent) + 0.7 * max(cluster_data$Percent)  ),
    breaks = pretty_breaks(n = 5))  # about five axis breaks

  # facet by Cluster in the summary plot
  if (is_summary) {
    p <- p + facet_wrap(~ Cluster, scales = "free_y", ncol = 3)
  }

  return(p)
}

# all clusters
clusters <- unique(matrix3$Cluster)
# lists for the summary plots: t-test and Wilcoxon
plot_list_t <- list()
plot_list_wilcox <- list()
# one t-test and one Wilcoxon box plot per cluster

sorted_clusters <- c(
  "0.CD4_C01_CCR7|Tn4",
  "1.CD8_C01_ITGB1|Tem8",
  "2.Mono_C01_S100A8|Mono/macro",
  "3.NK_C01_KLRC2|NK",
  "4.CD4_C03_GPR183|Tcm4",
  "5.CD8_C02_GZMK|Tem8",
  "6.NK_C02_SH2D1B|NK",
  "7.Unassigned_C01",
  "8.gdT_KLRC1|gdT",
  "9.CD8_C03_LEF1|Tn8",
  "10.B_C01_TCL1A|GCB",
  "11.B_C02_OSBPL10|IB",
  "12.Megakaryocytes|Mk",
  "13.Mono_C02_FCGR3A|Mono/macro",
  "14.CD4_C06_CTLA4|Treg4",
  "15.Unassigned_C02_KLF12",
  "16.DC_C01_FCER1A|cDC",
  "17.Plasma cells|PC",
  "18.DC_C02_ITM2C|pDC",
  "19.Basophils|Baso",
  "20.Unassigned_C03"
)


for (cluster in sorted_clusters) {
  print(cluster)
  # t-test plot
  t_plot <- create_boxplot(matrix3, cluster, "t.test", is_summary = FALSE)
  if (!is.null(t_plot)) {
    safe_cluster <- gsub("[^[:alnum:]]", "_", cluster)
    ggsave(paste0("minor_boxplot_cluster_", safe_cluster, "_ttest.png"), t_plot, width =6, height =6)
    ggsave(paste0("minor_boxplot_cluster_", safe_cluster, "_ttest.pdf"), t_plot, width =6, height =6, device = "pdf")


    plot_list_t[[cluster]] <- t_plot

  }

  # Wilcoxon plot
  wilcox_plot <- create_boxplot(matrix3, cluster, "wilcox.test", is_summary = FALSE)
  if (!is.null(wilcox_plot)) {
    safe_cluster <- gsub("[^[:alnum:]]", "_", cluster)
    ggsave(paste0("minor_boxplot_cluster_", safe_cluster, "_wilcox.png"), wilcox_plot, width =6, height =6)
    ggsave(paste0("minor_boxplot_cluster_", safe_cluster, "_wilcox.pdf"), wilcox_plot, width = 6, height =6, device = "pdf")
        plot_list_wilcox[[cluster]] <- wilcox_plot

  }
}

# combine the t-test plots with patchwork
if (length(plot_list_t) > 0) {
  combined_t_plot <- wrap_plots(plot_list_t, ncol = 4) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  ggsave("minor_summary_boxplot_ttest.png", combined_t_plot, width = 13, height =20)
  ggsave("minor_summary_boxplot_ttest.pdf", combined_t_plot, width =  13, height =20, device = "pdf")
}

# combine the Wilcoxon plots with patchwork
if (length(plot_list_wilcox) > 0) {
  combined_wilcox_plot <- wrap_plots(plot_list_wilcox, ncol = 4) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  ggsave("minor_summary_boxplot_wilcox.png", combined_wilcox_plot, width =  13, height =20)
  ggsave("minor_summary_boxplot_wilcox.pdf", combined_wilcox_plot, width =  13, height =20, device = "pdf")
}
