# ================================================================
# 06g_weighted_evidence_figures.R
#
# Redraws five figures of 06f_NDD_weighted_evidence.R from its CSV outputs, for AD and PD;
# run after 06f_NDD_weighted_evidence.R. The analysis itself is not repeated.
#
# Changes relative to the figures written by 06f:
#   [F1] AD/PD Global Summary (08): Y-axis "%s-protective" placeholder leak
#   [F2] AD/PD Global Summary (08): Caption "NDD_direction" → disease-specific
#   [F3] AD/PD Layer 2 Waterfall (07): Subtitle "NDD_direction/NDD-protective"
#   [F4] AD/PD Heatmap (09): Subtitle/caption "NDD-protective/NDD-concerning"
#   [F5] AD/PD Heatmap (09): NA row (invalid cluster from factor level)
#   [F6] AD/PD Top Gene (10): D7/D21 beta labels missing on bars
#   [F7] Top Gene (10): percentage of total gene-level evidence could exceed 100%
#   [F8] AD/PD Layer 2 Waterfall (07): Bottom gene labels cut off (TMEM259)
#   [F9] AD/PD LOO (14): Right-side labels cut off
#
# Only the CSV results are read; the figures are redrawn.
# ================================================================

library(ggplot2)
library(dplyr)

set.seed(42)

# ---- Common theme ----
SCI_THEME <- theme_bw(base_size = 14) +
  theme(
    plot.title       = element_text(face = "bold", size = 14),
    plot.subtitle    = element_text(size = 9.5, color = "grey25", lineheight = 1.3),
    plot.caption     = element_text(size = 8, color = "grey50", lineheight = 1.2),
    panel.grid.minor = element_blank(),
    axis.text        = element_text(size = 11),
    axis.title       = element_text(size = 13, face = "bold"),
    legend.position  = "bottom"
  )
# ==============================================================================
# Write a PDF copy (cairo_pdf) next to every PNG saved with ggsave
# ==============================================================================
original_ggsave <- ggplot2::ggsave

ggsave <- function(filename, plot = ggplot2::last_plot(), device = NULL, ...) {
  # 1. save the PNG exactly as before
  original_ggsave(filename = filename, plot = plot, device = device, ...)
  
  # 2. if a .png is being saved, also write a PDF with the same name
  if (grepl("\\.png$", filename, ignore.case = TRUE)) {
    pdf_file <- sub("\\.png$", ".pdf", filename, ignore.case = TRUE)
    
    # cairo_pdf is used because the default pdf() device has problems with
    # semi-transparent (alpha) layers such as the heatmap and waterfall plots;
    # cairo_pdf keeps them as editable vector graphics.
    original_ggsave(filename = pdf_file, plot = plot, device = grDevices::cairo_pdf, ...)
  }
}
# ==============================================================================
# ================================================================
# Figure functions (AD and PD)
# ================================================================

# ---- [F1/F2] Fig 08: Global Summary ----
fix_global_summary <- function(global.csv, fig.dir, DIS, GWAS.REF) {
  gs <- read.csv(global.csv, stringsAsFactors = FALSE)
  
  LBL.P <- paste0(DIS, "-protective")
  LBL.C <- paste0(DIS, "-concerning")
  
  gs.plot <- data.frame(
    layer_short = rep(c("L1: Cluster\n(all)", "L1: Cluster\n(reliable)", "L2: Gene-level"),
                       each = 2),
    direction   = rep(c(LBL.C, LBL.P), 3),
    score       = c(gs$concerning_score[1], gs$protective_score[1],
                     gs$concerning_score[2], gs$protective_score[2],
                     gs$concerning_score[3], gs$protective_score[3]),
    stringsAsFactors = FALSE
  )
  gs.plot$layer_short <- factor(gs.plot$layer_short,
    levels = c("L1: Cluster\n(all)", "L1: Cluster\n(reliable)", "L2: Gene-level"))

  fill_vals  <- setNames(c("#b2182b", "#2166ac"), c(LBL.C, LBL.P))
  y_label    <- sprintf("Weighted Score (negative = %s-protective)", DIS)
  cap_l2     <- sprintf("Layer 2: weighted_score = %s_direction x |beta| x log2(n_clusters+1), summed per gene", DIS)
  sub_extra  <- ""
  
  p <- ggplot(gs.plot, aes(x = layer_short, y = score, fill = direction)) +
    geom_col(position = "dodge", color = "grey30", linewidth = 0.4, width = 0.6) +
    geom_hline(yintercept = 0, linewidth = 0.8) +
    scale_fill_manual(values = fill_vals, name = "Direction") +
    geom_text(aes(label = sprintf("%.1f", score),
                  vjust = ifelse(score < 0, 1.3, -0.3)),
              position = position_dodge(width = 0.6), size = 3.5, fontface = "bold") +
    labs(
      title    = sprintf("Bigu (Fasting) Effect on %s-GWAS Gene Activity: Weighted Evidence Summary", DIS),
      subtitle = paste0(
        "Two independent evidence layers\n",
        "Layer 1: AUCell pathway-level activity (strongest evidence)\n",
        "Layer 2: Direction-weighted individual gene changes",
        if (nchar(sub_extra) > 0) paste0("\n", sub_extra) else ""
      ),
      x = "Evidence Layer",
      y = y_label,
      caption = paste0(
        "Layer 1: weighted_beta = estimate x min(-log10(FDR), 10), summed per cluster\n",
        cap_l2, "\n",
        "Tier 3 caveat: all observations limited to peripheral blood PBMC | ", GWAS.REF
      )
    ) +
    SCI_THEME
  
  ggsave(file.path(fig.dir, "08_Fig_Global_summary.png"), p,
         width = 10, height = 8, dpi = 600)
  cat(sprintf("[FIXED] 08_Fig_Global_summary.png (%s)\n", DIS))
}


# ---- [F3/F8] Fig 07: Layer 2 Gene Waterfall ----
fix_L2_waterfall <- function(gene.csv, fig.dir, DIS, GWAS.REF) {
  layer2.gene <- read.csv(gene.csv, stringsAsFactors = FALSE)
  
  LBL.P <- paste0(DIS, "-protective")
  LBL.C <- paste0(DIS, "-concerning")
  
  # make sure the direction column carries the disease-specific labels
  layer2.gene$direction <- ifelse(layer2.gene$total_weighted < 0, LBL.P, LBL.C)
  
  # impact column
  impact_col <- "ndd_impact_simple"
  
  top.genes <- layer2.gene %>%
    mutate(abs_score = abs(total_weighted)) %>%
    arrange(desc(abs_score)) %>%
    slice_head(n = 30) %>%
    arrange(total_weighted)
  
  l2.protect <- sum(layer2.gene$total_weighted[layer2.gene$total_weighted < 0])
  l2.concern <- sum(layer2.gene$total_weighted[layer2.gene$total_weighted > 0])
  l2.net     <- l2.protect + l2.concern
  
  p <- ggplot(top.genes,
      aes(x = reorder(gene, total_weighted), y = total_weighted, fill = direction)) +
    geom_col(color = "grey30", linewidth = 0.3, width = 0.7) +
    geom_hline(yintercept = 0, linewidth = 0.8, color = "grey30") +
    coord_flip(clip = "off") +
    scale_fill_manual(values = setNames(c("#2166ac", "#b2182b"), c(LBL.P, LBL.C)),
                      name = "Direction") +
    # labels inside or outside the bar, so that they are not clipped
    geom_text(aes(label = sprintf("(%s, n=%d)", .data[[impact_col]], n_reliable),
                  hjust = ifelse(total_weighted < 0, 1.05, -0.05)),
              size = 2.0, color = "grey40") +
    labs(
      title    = sprintf("Layer 2: Top Gene-Level Weighted Evidence Scores (%s)", DIS),
      subtitle = paste0(
        sprintf("Weighted score = %s_direction x mean|beta| x log2(n_clusters+1)\n", DIS),
        sprintf("Negative = %s-protective gene evidence\n", DIS),
        sprintf("Positive = %s-concerning gene evidence\n", DIS),
        sprintf("Gene-level NET = %.2f (protect=%.2f, concern=%.2f)", l2.net, l2.protect, l2.concern)
      ),
      x = "Gene",
      y = sprintf("Weighted Score (direction x |beta| x log2(n_clusters+1))"),
      caption = paste0(
        "Labels: (impact category, n reliable clusters)\n",
        "Excludes Undetermined/Context-dependent genes (direction sign = 0)\n",
        "Gene roles: 06b/06c annotation | ", GWAS.REF
      )
    ) +
    SCI_THEME +
    theme(
      panel.grid.major.y = element_blank(),
      axis.text.y = element_text(size = 8),
      # wider right margin so that labels are not clipped
      plot.margin = margin(t = 10, r = 30, b = 10, l = 10, unit = "pt")
    )
  
  ht <- max(8, nrow(top.genes) * 0.35 + 3)
  ggsave(file.path(fig.dir, "07_Fig_Layer2_gene_waterfall.png"), p,
         width = 13, height = ht, dpi = 600, limitsize = FALSE)
  cat(sprintf("[FIXED] 07_Fig_Layer2_gene_waterfall.png (%s)\n", DIS))
}


# ---- [F4/F5] Fig 09: Heatmap ----
fix_heatmap <- function(layer1.csv, fig.dir, DIS, GWAS.REF, reliable) {
  layer1 <- read.csv(layer1.csv, stringsAsFactors = FALSE)
  
  # neutral labels for AD/PD
  sub_blue  <- sprintf("Blue = %s-GWAS set suppressed", DIS)
  sub_red   <- sprintf("Red = %s-GWAS set activated", DIS)
  cap_order <- "Clusters ordered by total weighted score (bottom = most suppressed)"
  
  main.comps <- c("Day7_vs_Day0", "Day14_vs_Day0", "Day21_vs_Day0")
  
  heat.data <- layer1 %>%
    filter(cluster %in% reliable, comparison %in% main.comps) %>%
    filter(!is.na(cluster), cluster != "", cluster != "NA") %>%
    mutate(
      display_val = ifelse(is_sig, weighted_beta, NA_real_),
      comp_label  = factor(comparison, levels = main.comps,
                            labels = c("Day 7", "Day 14", "Day 21"))
    )
  
  cluster.totals <- heat.data %>%
    filter(is_sig) %>%
    group_by(cluster) %>%
    summarise(total = sum(weighted_beta), .groups = "drop") %>%
    arrange(total)
  
  heat.data$cluster <- factor(heat.data$cluster, levels = cluster.totals$cluster)
  heat.data <- heat.data %>% filter(!is.na(cluster))
  
  lim.val <- max(abs(heat.data$weighted_beta), na.rm = TRUE)
  if (lim.val == 0) lim.val <- 1
  
  p <- ggplot(heat.data,
      aes(x = comp_label, y = cluster, fill = weighted_beta)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = ifelse(is_sig, sprintf("%.2f", weighted_beta), "n.s.")),
              size = 2.8,
              color = ifelse(abs(heat.data$weighted_beta) > lim.val * 0.6, "white", "grey20")) +
    scale_fill_gradient2(
      low = "#2166ac", mid = "white", high = "#b2182b",
      midpoint = 0, limits = c(-lim.val, lim.val),
      name = "Weighted beta\n(beta x -log10 FDR)"
    ) +
    labs(
      title    = sprintf("Cluster x Timepoint Weighted Evidence Map (%s)", DIS),
      subtitle = paste0(sub_blue, "\n", sub_red),
      x = "Comparison vs Day 0",
      y = "Minor Cluster (reliable, min_n >= 10)",
      caption = paste0(
        "Weighted beta = estimate_block x min(-log10(FDR), 10) | n.s. = FDR >= 0.05\n",
        cap_order, "\n",
        GWAS.REF
      )
    ) +
    SCI_THEME +
    theme(
      panel.grid    = element_blank(),
      axis.text.y   = element_text(size = 8),
      legend.position = "right"
    )
  
  n.cl <- length(unique(heat.data$cluster))
  ht <- max(7, n.cl * 0.4 + 3)
  ggsave(file.path(fig.dir, "09_Fig_Cluster_net_score_heatmap.png"), p,
         width = 9, height = ht, dpi = 600, limitsize = FALSE)
  cat(sprintf("[FIXED] 09_Fig_Cluster_net_score_heatmap.png (%s)\n", DIS))
}


# ---- [F6] Fig 10: Top Gene Contribution ----
fix_topgene <- function(gene.scores.csv, fig.dir, DIS, GWAS.REF) {
  layer2 <- read.csv(gene.scores.csv, stringsAsFactors = FALSE)
  
  # direction sign column
  sign_col <- "ndd_direction_sign"
  
  # top gene
  layer2.scored <- layer2 %>% filter(.data[[sign_col]] != 0)
  
  gene.sums <- layer2.scored %>%
    group_by(gene) %>%
    summarise(total = sum(weighted_score), .groups = "drop") %>%
    mutate(abs_total = abs(total)) %>%
    arrange(desc(abs_total))
  
  top.gene.name <- gene.sums$gene[1]
  top.gene.total <- gene.sums$total[1]
  l2.net <- sum(gene.sums$total)
  
  top.entries <- layer2.scored %>% filter(gene == top.gene.name)
  
  impact_col <- "ndd_impact_simple"
  top.impact <- unique(top.entries[[impact_col]])[1]
  top.dir <- if (top.gene.total < 0) paste0(DIS, "-protective") else paste0(DIS, "-concerning")
  fill.col <- if (top.gene.total < 0) "#2166ac" else "#922b21"
  
  # [F7] percentage: abs(total) / (abs(protect) + abs(concern)), never above 100%
  total.abs <- sum(abs(gene.sums$total))
  pct <- 100 * abs(top.gene.total) / max(total.abs, 0.001)
  
  # per-cluster breakdown
  plot.data <- top.entries %>%
    select(cluster_name, weighted_score, beta_day7, beta_day21) %>%
    arrange(weighted_score)
  
  p <- ggplot(plot.data,
      aes(x = reorder(cluster_name, weighted_score), y = weighted_score)) +
    geom_col(fill = fill.col, color = "grey30", linewidth = 0.3, width = 0.6) +
    geom_hline(yintercept = 0, linewidth = 0.6) +
    coord_flip(clip = "off") +
    # [F6] D7/D21 beta labels
    geom_text(aes(label = sprintf("D7:%.2f D21:%.2f", beta_day7, beta_day21)),
              hjust = ifelse(plot.data$weighted_score >= 0, -0.05, 1.05),
              size = 2.5, color = "grey40") +
    labs(
      title    = sprintf("%s: Weighted Contribution per Cluster (%s)", top.gene.name, DIS),
      subtitle = paste0(
        sprintf("%s is classified as %s (%s)\n", top.gene.name, top.impact, top.dir),
        "Weighted score = direction x |beta| x log2(n_reliable_clusters+1)\n",
        sprintf("Total %s score: %.2f (%.1f%% of total gene-level evidence)\n",
                top.gene.name, top.gene.total, pct),
        "Labels: D7/D21 beta from upstream ANOVA DEG"
      ),
      x = "Cluster",
      y = sprintf("Weighted Score (negative = %s-protective)", DIS),
      caption = paste0("Gene role annotation from 06c impact assessment\n", GWAS.REF)
    ) +
    SCI_THEME +
    theme(
      panel.grid.major.y = element_blank(),
      plot.margin = margin(t = 10, r = 40, b = 10, l = 10, unit = "pt")
    )
  
  ht <- max(6, nrow(plot.data) * 0.5 + 3)
  fname <- "10_Fig_Top_gene_contribution.png"
  ggsave(file.path(fig.dir, fname), p,
         width = 12, height = ht, dpi = 600, limitsize = FALSE)
  cat(sprintf("[FIXED] %s (%s, gene=%s)\n", fname, DIS, top.gene.name))
}


# ---- [F9] Fig 14: LOO (label clipping) ----
# The geom_text labels of the LOO figure were clipped;
# fixed with a wider plot.margin and coord_flip(clip = "off")
# (clip = "off" is also used in the top gene function above)
# The LOO scan data are read again
fix_LOO <- function(loo.scan.csv, gene.csv, fig.dir, DIS, GWAS.REF) {
  loo <- read.csv(loo.scan.csv, stringsAsFactors = FALSE)
  layer2.gene <- read.csv(gene.csv, stringsAsFactors = FALSE)
  l2.net <- sum(layer2.gene$total_weighted)
  
  LBL.P <- paste0(DIS, "-protective")
  LBL.C <- paste0(DIS, "-concerning")
  
  flippers <- loo %>% filter(flips_conclusion == TRUE)
  
  if (nrow(flippers) > 0) {
    # a flipping gene is present
    flip.gene <- flippers$gene[1]
    gs.loo <- layer2.gene %>% filter(gene != flip.gene)
    loo.protect <- sum(gs.loo$total_weighted[gs.loo$total_weighted < 0])
    loo.concern <- sum(gs.loo$total_weighted[gs.loo$total_weighted > 0])
    loo.net     <- loo.protect + loo.concern
    
    l2.protect <- sum(layer2.gene$total_weighted[layer2.gene$total_weighted < 0])
    l2.concern <- sum(layer2.gene$total_weighted[layer2.gene$total_weighted > 0])
    
    dir.labels <- c(LBL.P, LBL.C)
    fill_vals <- setNames(c("#2166ac", "#b2182b"), c(LBL.P, LBL.C))
    orig.dir <- ifelse(l2.net < 0, LBL.P, LBL.C)
    flip.dir <- ifelse(loo.net < 0, paste0(toupper(DIS), "-PROTECTIVE (FLIPPED)"),
                                     paste0(toupper(DIS), "-CONCERNING (FLIPPED)"))
    
    bar.data <- data.frame(
      scenario = factor(
        rep(c(sprintf("With %s\n(original)", flip.gene),
              sprintf("Without %s\n(LOO)", flip.gene)), each = 2),
        levels = c(sprintf("With %s\n(original)", flip.gene),
                   sprintf("Without %s\n(LOO)", flip.gene))
      ),
      direction = rep(dir.labels, 2),
      score = c(l2.protect, l2.concern, loo.protect, loo.concern),
      stringsAsFactors = FALSE
    )
    
    net.labels <- data.frame(
      scenario = factor(
        c(sprintf("With %s\n(original)", flip.gene),
          sprintf("Without %s\n(LOO)", flip.gene)),
        levels = c(sprintf("With %s\n(original)", flip.gene),
                   sprintf("Without %s\n(LOO)", flip.gene))
      ),
      net = c(l2.net, loo.net),
      label = c(sprintf("NET = %.1f\n(%s)", l2.net, orig.dir),
                sprintf("NET = %.1f\n(%s)", loo.net, flip.dir)),
      color = c(ifelse(l2.net < 0, "#2166ac", "#b2182b"),
                ifelse(loo.net < 0, "#2166ac", "#b2182b")),
      stringsAsFactors = FALSE
    )
    
    p <- ggplot(bar.data, aes(x = scenario, y = score, fill = direction)) +
      geom_col(position = "dodge", color = "grey30", linewidth = 0.4, width = 0.6) +
      geom_hline(yintercept = 0, linewidth = 0.8) +
      scale_fill_manual(values = fill_vals, name = "Direction") +
      geom_text(aes(label = sprintf("%.1f", score),
                    vjust = ifelse(score < 0, 1.3, -0.3)),
                position = position_dodge(width = 0.6), size = 4, fontface = "bold") +
      geom_label(data = net.labels,
                 aes(x = scenario, y = net * 0.5, label = label),
                 fill = "white", color = net.labels$color,
                 size = 3.5, fontface = "bold",
                 label.padding = unit(0.3, "lines"),
                 inherit.aes = FALSE) +
      labs(
        title = sprintf("%s Leave-One-Out: Layer 2 Conclusion Reversal (%s)", flip.gene, DIS),
        subtitle = sprintf("Removing %s alone flips Layer 2 direction\nLOO sensitivity confirms conclusion depends on single gene", flip.gene),
        x = "", y = sprintf("Weighted Score (negative = %s-protective)", DIS),
        caption = paste0("LOO: remove one gene and recalculate Layer 2 NET score\n", GWAS.REF)
      ) +
      SCI_THEME
    
  } else {
    # no flipping gene
    top.influence <- loo %>%
      arrange(desc(abs(delta_net))) %>%
      slice_head(n = 10) %>%
      mutate(net_color = ifelse(net_without < 0, LBL.P, LBL.C))
    
    p <- ggplot(top.influence,
        aes(x = reorder(gene, abs(delta_net)), y = delta_net, fill = net_color)) +
      geom_col(color = "grey30", linewidth = 0.3, width = 0.6) +
      geom_hline(yintercept = 0, linewidth = 0.6) +
      coord_flip(clip = "off") +
      scale_fill_manual(values = setNames(c("#2166ac", "#b2182b"), c(LBL.P, LBL.C)),
                        name = "Direction\n(after removal)") +
      # [F9] smaller labels and wider margin so that labels are not clipped
      geom_text(aes(label = sprintf("NET=%.1f", net_without)),
                hjust = ifelse(top.influence$delta_net < 0, 1.1, -0.1),
                size = 2.8) +
      labs(
        title = sprintf("Leave-One-Out: Top 10 Most Influential Genes (%s)", DIS),
        subtitle = sprintf("Original NET = %.2f (%s)\nNo single gene removal flips the conclusion (robust)",
                            l2.net, ifelse(l2.net < 0, LBL.P, LBL.C)),
        x = "Gene removed",
        y = "Change in NET score (delta_net)",
        caption = paste0("delta_net = NET_without_gene - NET_original\n", GWAS.REF)
      ) +
      SCI_THEME +
      theme(
        panel.grid.major.y = element_blank(),
        plot.margin = margin(t = 10, r = 30, b = 10, l = 10, unit = "pt")
      )
  }
  
  ggsave(file.path(fig.dir, "14_Fig_LOO.png"), p,
         width = 10, height = 8, dpi = 600)
  cat(sprintf("[FIXED] 14_Fig_LOO.png (%s)\n", DIS))
}


# ================================================================
# Run
# ================================================================
cat("================================================================\n")
cat("=== 06f Figure Fixes ===\n")
cat("================================================================\n\n")

base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")

# ---- Reliable clusters (shared) ----
min.cells.file <- file.path(base.dir, "05_minor_cluster_AUCell_v2",
                              "tables", "min_cells_per_cluster.csv")
min.cells <- read.csv(min.cells.file, stringsAsFactors = FALSE)
reliable  <- min.cells$minor_fixed[min.cells$min_n >= 10]

# ---- AD ----
ad.dir <- file.path(base.dir, "06_NDD_DEG_GWAS", "06f_weighted", "AD")
AD.REF <- "Bellenguez 2022 Nat Genet PMID:35379992"

cat("\n--- AD ---\n")
fix_global_summary(file.path(ad.dir, "05_Global_weighted_evidence_summary.csv"),
                   ad.dir, "AD", AD.REF)
fix_L2_waterfall(file.path(ad.dir, "04_Layer2_gene_summary.csv"),
                 ad.dir, "AD", AD.REF)
fix_heatmap(file.path(ad.dir, "01_Layer1_cluster_weighted_AUCell.csv"),
            ad.dir, "AD", AD.REF, reliable)
fix_topgene(file.path(ad.dir, "03_Layer2_gene_weighted_scores.csv"),
            ad.dir, "AD", AD.REF)
fix_LOO(file.path(ad.dir, "13b_full_gene_LOO_scan.csv"),
        file.path(ad.dir, "04_Layer2_gene_summary.csv"),
        ad.dir, "AD", AD.REF)

# ---- PD ----
pd.dir <- file.path(base.dir, "06_NDD_DEG_GWAS", "06f_weighted", "PD")
PD.REF <- "Nalls 2019 Lancet Neurol PMID:31701892"

cat("\n--- PD ---\n")
fix_global_summary(file.path(pd.dir, "05_Global_weighted_evidence_summary.csv"),
                   pd.dir, "PD", PD.REF)
fix_L2_waterfall(file.path(pd.dir, "04_Layer2_gene_summary.csv"),
                 pd.dir, "PD", PD.REF)
fix_heatmap(file.path(pd.dir, "01_Layer1_cluster_weighted_AUCell.csv"),
            pd.dir, "PD", PD.REF, reliable)
fix_topgene(file.path(pd.dir, "03_Layer2_gene_weighted_scores.csv"),
            pd.dir, "PD", PD.REF)
fix_LOO(file.path(pd.dir, "13b_full_gene_LOO_scan.csv"),
        file.path(pd.dir, "04_Layer2_gene_summary.csv"),
        pd.dir, "PD", PD.REF)

cat("\n================================================================\n")
cat("All figure fixes complete.\n")
cat("Total: 10 figures regenerated (5 per disease x 2 diseases)\n")
cat("================================================================\n")

# Remove the ggsave()/png() redirections defined above, so that scripts run later in the
# same R session use ggplot2::ggsave and grDevices::png again
rm(list = intersect(c("ggsave", "png", "original_ggsave", "original_png"), ls()))
