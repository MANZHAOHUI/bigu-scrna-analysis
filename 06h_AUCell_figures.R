# ==============================================================================
# Bigu scRNA-seq - 06h_AUCell_figures.R
# PDF heatmaps (signed -log10 FDR of the block model) and participant trajectory plots of the
# AD and PD AUCell scores, for major and minor clusters.
# Participant colors: P1 #f3a69a, P2 #55b48e, P3 #9fa2cd; group mean #231f20.
#
# Inputs (relative to BIGU_BASE):
#   - 03_AUCell_timeseries/rds/biggu_AUCell_scored.rds (Seurat object with AUC_AD, AUC_PD, individual,
#     timepoint, major_cluster and minor_cluster in obj@meta.data), written by 03_AUCell_timeseries.R
#   - block-model tables 04_stats_major*.csv and 05_stats_minor*.csv written by
#     06_minor_cluster_DEG_GWAS_analysis.R
# ==============================================================================

library(ggplot2)
library(dplyr)
library(grDevices)

cat("\n======================================================\n")
cat("Rendering AUCell PDF figures...\n")
cat("======================================================\n")

graphics.off() 

# ------------------------------------------------------------------------------
# 1. Directories and statistics tables
# ------------------------------------------------------------------------------
base_dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base_dir) || !dir.exists(base_dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
out_dir  <- file.path(base_dir, "06_PDF_HighRes_Plots")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

adpd_dir <- ifelse(dir.exists(file.path(base_dir, "06_DEG_GWAS_minor_new")), 
                   file.path(base_dir, "06_DEG_GWAS_minor_new"), 
                   file.path(base_dir, "06_DEG_GWAS_minor"))

get_stats_csv <- function(search_dir, pattern) {
  files <- list.files(file.path(search_dir, "tables"), pattern = pattern, full.names = TRUE, ignore.case = TRUE)
  if (length(files) > 0) return(read.csv(files[1]))
  stop(sprintf("[ERROR] No file matching %s found.", pattern))
}

stats_major_adpd <- get_stats_csv(adpd_dir, "04_stats_major")
stats_minor_adpd <- get_stats_csv(adpd_dir, "05_stats_minor")

# ------------------------------------------------------------------------------
# 2. Participant-level trajectories (AD/PD)
# ------------------------------------------------------------------------------
obj <- readRDS(file.path(base_dir, "03_AUCell_timeseries", "rds", "biggu_AUCell_scored.rds"))

meta_df <- obj@meta.data %>% dplyr::filter(!is.na(timepoint))

pb_major_adpd <- meta_df %>%
  dplyr::group_by(individual, timepoint, major_cluster) %>%
  dplyr::summarise(AUC_AD = mean(AUC_AD, na.rm=TRUE), AUC_PD = mean(AUC_PD, na.rm=TRUE), .groups = "drop")

pb_minor_adpd <- meta_df %>%
  dplyr::group_by(individual, timepoint, minor_cluster) %>%
  dplyr::summarise(AUC_AD = mean(AUC_AD, na.rm=TRUE), AUC_PD = mean(AUC_PD, na.rm=TRUE), .groups = "drop")

# ------------------------------------------------------------------------------
# 3. Heatmaps
# ------------------------------------------------------------------------------
plot_heatmap_pdf <- function(stats.df, disease.val, title.str, out.name) {
  df <- stats.df
  if ("disease" %in% colnames(df)) { df <- df %>% dplyr::filter(disease == disease.val) }
  
  df <- df %>%
    dplyr::filter(comparison %in% c("Day7_vs_Day0", "Day14_vs_Day0", "Day21_vs_Day0", "Day21_vs_Day7")) %>%
    dplyr::mutate(
      signed_log10 = sign(estimate_block) * (-log10(pmax(fdr_block, 1e-100))),
      sig_star = dplyr::case_when(fdr_block < 0.001 ~ "***", fdr_block < 0.01  ~ "**", fdr_block < 0.05  ~ "*", TRUE ~ ""),
      comp_label = factor(comparison, 
                          levels = c("Day7_vs_Day0", "Day14_vs_Day0", "Day21_vs_Day0", "Day21_vs_Day7"),
                          labels = c("D7 vs D0", "D14 vs D0", "D21 vs D0", "D21 vs D7")) 
    )
  
  lim <- max(abs(df$signed_log10), na.rm=TRUE)
  
  p <- ggplot(df, aes(x=comp_label, y=cluster, fill=signed_log10)) +
    geom_tile(color="white", linewidth=0.5) +
    geom_text(aes(label=sig_star), size=6, fontface="bold") +
    theme_bw(base_size=16) +
    theme(axis.text.x=element_text(angle=30, hjust=1, face="bold", color="black"), 
          axis.text.y=element_text(face="bold", color="black"), 
          panel.grid=element_blank()) +
    labs(title=paste0(disease.val, " GWAS Activity ", title.str), x="", y="")
  
  if (disease.val == "PD") {
    p <- p + scale_fill_gradientn(colors=c("#5e3c99","#b2abd2","white","#fdb863","#e66101"), limits=c(-lim, lim), name="Log-Sig")
  } else if (disease.val == "AD") {
    p <- p + scale_fill_gradientn(colors=c("#4575b4","#91bfdb","white","#fc8d59","#d73027"), limits=c(-lim, lim), name="Log-Sig")
  } else {
    p <- p + scale_fill_gradientn(colors=c("#4575b4","#91bfdb","white","#74c476","#1a9850"), limits=c(-lim, lim), name="Log-Sig")
  }
  
  ggplot2::ggsave(file.path(out_dir, out.name), p, width=10, height=10, device=grDevices::cairo_pdf)
}

# ------------------------------------------------------------------------------
# 4. Trajectory (spaghetti) plots
# ------------------------------------------------------------------------------
plot_spaghetti_pdf <- function(pb.df, disease.val, cluster.col, title.str, out.name) {
  auc.col <- paste0("AUC_", disease.val)
  pb.df$timepoint <- factor(pb.df$timepoint, levels = c("Day0", "Day7", "Day14", "Day21"))
  
  # group mean with a fixed legend name
  agg <- pb.df %>%
    dplyr::group_by(.data[[cluster.col]], timepoint) %>%
    dplyr::summarise(mean_auc = mean(.data[[auc.col]], na.rm=TRUE), .groups="drop") %>%
    dplyr::mutate(legend_group = "Group Mean")
  
  pb.df$legend_group <- pb.df$individual
  
  # legend order
  legend_levels <- c("CC", "LL", "ZZ", "Group Mean")
  pb.df$legend_group <- factor(pb.df$legend_group, levels = legend_levels)
  agg$legend_group   <- factor(agg$legend_group,   levels = legend_levels)
  
  # one fixed color per participant, independent of the disease;
  # the group mean is drawn in near-black
  global_color_map <- c(
    "CC" = "#f3a69a",        # Coral Red
    "LL" = "#55b48e",        # Mint Green
    "ZZ" = "#9fa2cd",        # Periwinkle Blue
    "Group Mean" = "#231f20" # Premium Black
  )
  
  p <- ggplot() +
    # participant lines: width 0.5, alpha 0.8
    geom_line(data=pb.df, aes(x=as.numeric(timepoint), y=.data[[auc.col]], group=individual, color=legend_group), linewidth=0.5, alpha=0.8) +
    # mean line: width 1.5
    geom_line(data=agg, aes(x=as.numeric(timepoint), y=mean_auc, group=1, color=legend_group), linewidth=1.5, alpha=1) +
    
    # participant points: size 1.5
    geom_point(data=pb.df, aes(x=as.numeric(timepoint), y=.data[[auc.col]], color=legend_group), size=1.5) +
    # mean points: size 3, diamond (shape 18)
    geom_point(data=agg, aes(x=as.numeric(timepoint), y=mean_auc, color=legend_group), size=3, shape=18) +
    
    # shaded fasting and refeeding phases
    annotate("rect", xmin=1, xmax=2, ymin=-Inf, ymax=Inf, fill="#fff7bc", alpha=0.3) +
    annotate("text", x=1.5, y=Inf, label="Fasting", vjust=1.5, size=5, color="#b8860b", fontface="bold") +
    annotate("rect", xmin=2, xmax=3, ymin=-Inf, ymax=Inf, fill="#e5f5e0", alpha=0.3) +
    annotate("text", x=2.5, y=Inf, label="Refeeding", vjust=1.5, size=5, color="#31a354", fontface="bold") +
    
    scale_x_continuous(breaks=1:4, labels=c("Day0","Day7","Day14","Day21")) +
    scale_color_manual(values=global_color_map, name="Legend") +
    facet_wrap(as.formula(paste0("~", cluster.col)), scales="free_y", ncol=ifelse(cluster.col == "major_cluster", 3, 4)) +
    theme_bw(base_size=16) +
    theme(strip.text=element_text(face="bold", size=13),
          axis.text.x=element_text(angle=30, hjust=1, face="bold", color="black"),
          axis.text.y=element_text(face="bold", color="black"),
          title=element_text(face="bold"), 
          legend.position="bottom",
          panel.grid.minor=element_blank()) +
    labs(title=paste0(disease.val, " AUCell Trajectory ", title.str), y="Mean AUCell Score")
  
  ggplot2::ggsave(file.path(out_dir, out.name), p, width=ifelse(cluster.col=="major_cluster", 14, 20), 
                  height=ifelse(cluster.col=="major_cluster", 10, 16), device=grDevices::cairo_pdf)
  cat(sprintf("  [DONE] Spaghetti: %s\n", out.name))
}

# ------------------------------------------------------------------------------
# 5. Render all figures
# ------------------------------------------------------------------------------
cat("\n>>> Rendering 8 figures...\n")

# -- AD --
plot_heatmap_pdf(stats_major_adpd, "AD", "(Major)", "01_Heatmap_Major_AD.pdf")
plot_heatmap_pdf(stats_minor_adpd, "AD", "(Minor)", "02_Heatmap_Minor_AD.pdf")
plot_spaghetti_pdf(pb_major_adpd, "AD", "major_cluster", "(Major)", "03_Spaghetti_Major_AD.pdf")
plot_spaghetti_pdf(pb_minor_adpd, "AD", "minor_cluster", "(Minor)", "04_Spaghetti_Minor_AD.pdf")

# -- PD --
plot_heatmap_pdf(stats_major_adpd, "PD", "(Major)", "05_Heatmap_Major_PD.pdf")
plot_heatmap_pdf(stats_minor_adpd, "PD", "(Minor)", "06_Heatmap_Minor_PD.pdf")
plot_spaghetti_pdf(pb_major_adpd, "PD", "major_cluster", "(Major)", "07_Spaghetti_Major_PD.pdf")
plot_spaghetti_pdf(pb_minor_adpd, "PD", "minor_cluster", "(Minor)", "08_Spaghetti_Minor_PD.pdf")

cat("\n======================================================\n")
cat("All figures written.\n")
cat("======================================================\n")