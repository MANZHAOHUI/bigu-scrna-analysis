# ================================================================
# Bigu scRNA-seq - 06f_NDD_weighted_evidence.R
#
# Purpose: weighted evidence score for the net direction of the Bigu effect on the AD and PD
#          GWAS gene sets. The full analysis is run separately for AD and for PD
#          (for (DIS in c("AD", "PD"))).
#
# Two layers:
#   Layer 1 (cluster level, AUCell):
#     weighted_beta = estimate_block x min(-log10(FDR), 10) for FDR < 0.05, otherwise 0
#     [cap at 10 following de Leeuw 2015 PLoS Comput Biol PMID:25885710 (MAGMA)]
#     Layer 1 uses neutral labels ("GWAS set suppressed" / "GWAS set activated"), because the
#     AUCell score does not separate the disease-promoting and protective members of a gene set.
#   Layer 2 (gene level, persistent overlap genes):
#     weighted_score = direction_sign x mean|beta| x log2(n_reliable_clusters + 1)
#     direction_sign is taken from ndd_impact_simple (06c_ndd_impact_assessment.R):
#       Protective -> -1, Concerning -> +1,
#       Immune modulation: down -> -1, up -> +1 (neuroinflammation heuristic),
#       all other classes -> 0 (excluded).
#     Only entries of the disease being analysed (impact$disease == DIS) are used.
#   Permutation null distribution (N = 10,000) [Phipson & Smyth 2010 Stat Appl Genet Mol Biol PMID:21044043]
#   Leave-one-out scan over all genes with a direction score (genes whose removal flips the conclusion)
#   Figures at 600 dpi, base_size = 14; colors #2166ac (protective) / #b2182b (concerning)
#
# References:
#   Bellenguez C et al. Nat Genet 2022;54:412-436. PMID:35379992
#     AD GWAS meta-analysis (111,326 cases)
#   Nalls MA et al. Lancet Neurol 2019;18:1091-1102. PMID:31701892
#     PD GWAS meta-analysis (37,688 cases)
#   Squair JW et al. Nat Commun 2021;12:5692. PMID:34556647
#     pseudobulk methodology
#   Aibar S et al. Nat Methods 2017;14:1083. PMID:28991892
#     AUCell algorithm
#   Mattson MP et al. Nat Rev Neurosci 2018;19:63-80. PMID:29321682
#     fasting / metabolic switching and neuroprotection
#   Barr DJ et al. J Mem Lang 2013;68:255-278.
#     fixed-effect block model
#
# Inputs (relative to BIGU_BASE):
#   06_DEG_GWAS_minor_new/rds/analysis_results.rds
#     -> stats.minor (with a disease column)
#   06_DEG_GWAS_minor_new/tables/07_persistent_genes.csv
#     -> persistent genes (with a disease column); subset Persistent/Sustained of
#        overlap.classified from 06_minor_cluster_DEG_GWAS_analysis.R
#   06_DEG_GWAS_minor_new/tables/13_persistent_genes_final_v3.csv
#     -> ndd_impact_simple, gene_role, ndd_impact, interpretation (06c_ndd_impact_assessment.R)
#   05_minor_cluster_AUCell_v2/tables/min_cells_per_cluster.csv
#     -> reliable cluster list (min_n >= 10)
#
# Output: 06_NDD_DEG_GWAS/06f_weighted/
#   one subdirectory each for AD and PD, containing:
#     01_Layer1_cluster_weighted_AUCell.csv
#     02_Layer1_cluster_summary.csv
#     03_Layer2_gene_weighted_scores.csv
#     04_Layer2_gene_summary.csv
#     05_Global_weighted_evidence_summary.csv
#     06_Fig_Layer1_waterfall.png
#     07_Fig_Layer2_gene_waterfall.png
#     08_Fig_Global_summary.png
#     09_Fig_Cluster_net_score_heatmap.png
#     10_Fig_Top_gene_contribution.png
#     13_LOO_summary.csv
#     13b_full_gene_LOO_scan.csv
#     14_Fig_LOO.png
# ================================================================

options(future.globals.maxSize = 2000 * 1024^2)

library(ggplot2)
library(dplyr)
library(tidyr)

select    <- dplyr::select
filter    <- dplyr::filter
mutate    <- dplyr::mutate
summarise <- dplyr::summarise
arrange   <- dplyr::arrange
group_by  <- dplyr::group_by

set.seed(42)

# ---- Paths ----
base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
ndd.dir  <- file.path(base.dir, "06_DEG_GWAS_minor_new")

out.base <- file.path(base.dir, "06_NDD_DEG_GWAS", "06f_weighted")
dir.create(out.base, showWarnings = FALSE, recursive = TRUE)

cat("================================================================\n")
cat("=== 06f: AD/PD Weighted Evidence Analysis ===\n")
cat("================================================================\n\n")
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
# SECTION 1: load data
# ================================================================
cat("=== [1] Loading data ===\n")

# 1a. Load the RDS (stats.minor etc.)
results.file <- file.path(ndd.dir, "rds", "analysis_results.rds")
if (!file.exists(results.file)) stop(sprintf("File not found: %s", results.file))
results <- readRDS(results.file)

stats.minor <- results$stats.minor

cat(sprintf("Stats minor: %d rows\n", nrow(stats.minor)))
cat(sprintf("  Diseases: %s\n", paste(unique(stats.minor$disease), collapse = ", ")))
cat(sprintf("  Clusters: %d unique\n", length(unique(stats.minor$cluster))))

# 1b. Reliable cluster list
# Read from the output of 05_AUCell_minor_clusters.R, otherwise recompute from pb.minor
min.cells.file <- file.path(base.dir, "05_minor_cluster_AUCell_v2",
                              "tables", "min_cells_per_cluster.csv")
if (file.exists(min.cells.file)) {
  min.cells <- read.csv(min.cells.file, stringsAsFactors = FALSE)
  reliable  <- min.cells$minor_fixed[min.cells$min_n >= 10]
  cat(sprintf("Reliable clusters from min_cells file: %d\n", length(reliable)))
} else if (!is.null(results$pb.minor)) {
  # recompute from pb.minor
  min.cells <- results$pb.minor %>%
    dplyr::group_by(minor_fixed) %>%
    dplyr::summarise(min_n = min(n_cells), .groups = "drop")
  reliable  <- min.cells$minor_fixed[min.cells$min_n >= 10]
  cat(sprintf("Reliable clusters from pb.minor: %d\n", length(reliable)))
} else {
  # last resort: use all clusters in stats.minor
  reliable <- unique(stats.minor$cluster)
  cat("WARNING: Could not find min_cells data. Using ALL clusters as reliable.\n")
}

cat(sprintf("Reliable clusters: %s\n",
            paste(sort(reliable), collapse = ", ")))

# 1c. Load the persistent genes (output of 06_minor_cluster_DEG_GWAS_analysis.R)
persist.file <- file.path(ndd.dir, "tables", "07_persistent_genes.csv")
if (!file.exists(persist.file)) {
  # fallback file
  persist.file <- file.path(ndd.dir, "tables", "03_overlap_classified.csv")
  cat(sprintf("Primary persistent file not found, trying: %s\n", persist.file))
}
persistent.raw <- read.csv(persist.file, stringsAsFactors = FALSE)

# For overlap_classified, keep the Persistent/Sustained entries
if ("pattern" %in% names(persistent.raw)) {
  persistent <- persistent.raw %>%
    dplyr::filter(grepl("Persistent|Sustained", pattern))
} else {
  persistent <- persistent.raw
}

cat(sprintf("Persistent entries: %d\n", nrow(persistent)))

# 1d. Load the impact table (output of 06c_ndd_impact_assessment.R)
impact.file <- file.path(ndd.dir, "tables", "13_persistent_genes_final_v3.csv")
if (!file.exists(impact.file)) {
  # fallback name
  impact.file <- file.path(ndd.dir, "tables", "16_persistent_NDD_impact.csv")
}
if (!file.exists(impact.file)) stop(sprintf("Impact file not found"))
impact <- read.csv(impact.file, stringsAsFactors = FALSE)

cat(sprintf("Impact entries: %d\n", nrow(impact)))
cat(sprintf("  Columns: %s\n", paste(names(impact), collapse = ", ")))

# Check that the impact table has the required columns
required.cols <- c("gene", "disease", "cluster_name", "overall_direction",
                    "ndd_impact_simple")
missing <- setdiff(required.cols, names(impact))
if (length(missing) > 0) {
  stop(sprintf("Missing columns in impact table: %s", paste(missing, collapse=", ")))
}

# If the impact table has no beta columns, merge them from the persistent table
if (!"beta_day7" %in% names(impact)) {
  impact <- impact %>%
    dplyr::left_join(
      persistent %>%
        dplyr::select(disease, cluster_name, gene,
                       beta_day7, beta_day14, beta_day21),
      by = c("disease", "cluster_name", "gene")
    )
  cat("Merged beta columns from persistent table into impact table.\n")
}

# Add the is_reliable_cluster column
impact <- impact %>%
  dplyr::mutate(
    is_reliable_cluster = cluster_name %in% reliable
  )

cat(sprintf("  Reliable entries: %d / %d\n",
            sum(impact$is_reliable_cluster), nrow(impact)))

# ================================================================
# Disease-specific gene_role -> direction_sign
#
# Direction rules (already encoded in ndd_impact_simple by 06c_ndd_impact_assessment.R):
#   gene_role: AD_promoting / AD_protective / PD_promoting / PD_protective
#     promoting gene + down = protective direction (sign = -1)
#     promoting gene + up   = concerning direction (sign = +1)
#     protective gene + up   = protective direction (sign = -1)
#     protective gene + down = concerning direction (sign = +1)
#
# Further rules:
#   - autophagy_protective genes are evaluated in both directions
#   - NDD_promoting genes (e.g. FUS) apply to both diseases
#   - context genes are excluded
#   - entries are filtered by the disease column: AD entries use AD roles, PD likewise;
#     gene_role itself carries the disease (AD_promoting vs PD_promoting)
# ================================================================

# ---- Disease-specific gene_role reference ----
# (roles are encoded in ndd_impact_simple by 06c_ndd_impact_assessment.R and reused here)
# AD analysis: AD_promoting / AD_protective are the main roles
# PD analysis: PD_promoting / PD_protective are the main roles
# Roles shared by both diseases: autophagy_protective (e.g. SQSTM1), NDD_promoting (e.g. FUS)
# context roles (e.g. FCGR3A, DGKQ) -> excluded (sign = 0)


# ================================================================
# Main loop: the full analysis is run separately for AD and PD
# ================================================================

# Global summaries of both diseases (for the final comparison)
global.results.all <- list()

for (DIS in c("AD", "PD")) {

  cat("\n\n")
  cat("################################################################\n")
  cat(sprintf("###  Processing: %s\n", DIS))
  cat("################################################################\n\n")

  # disease-specific output directory
  fig.dir <- file.path(out.base, DIS)
  dir.create(fig.dir, showWarnings = FALSE, recursive = TRUE)

  # disease-specific GWAS reference
  if (DIS == "AD") {
    GWAS.REF <- "Bellenguez 2022 Nat Genet PMID:35379992"
  } else {
    GWAS.REF <- "Nalls 2019 Lancet Neurol PMID:31701892"
  }

  # disease-specific direction labels (AD and PD are analysed as separate diseases)
  LBL.PROTECT <- paste0(DIS, "-protective")
  LBL.CONCERN <- paste0(DIS, "-concerning")

  # Layer 1 uses neutral labels (AUCell does not separate promoting and protective members)
  L1.DOWN <- "GWAS set suppressed"
  L1.UP   <- "GWAS set activated"

  # ================================================================
  # SECTION 2: Layer 1 — Cluster-level Weighted AUCell Evidence
  #
  # weighted_beta = estimate_block x (-log10(FDR))
  #   with FDR capped (see below), for disease == DIS;
  #   direction labels LBL.PROTECT / LBL.CONCERN
  # ================================================================
  cat(sprintf("=== [2] Layer 1: Cluster-level Weighted AUCell (%s) ===\n", DIS))

  # Keep the three baseline comparisons (Day21vsDay7 is auxiliary and excluded)
  main.comps <- c("Day7_vs_Day0", "Day14_vs_Day0", "Day21_vs_Day0")

  layer1 <- stats.minor %>%
    dplyr::filter(disease == DIS, comparison %in% main.comps) %>%
    dplyr::mutate(
      is_sig       = !is.na(fdr_block) & fdr_block < 0.05,
      is_reliable  = cluster %in% reliable,
      # weight: beta x -log10(FDR), FDR floored at 1e-300 to avoid Inf
      # -log10(FDR) capped at 10 so that extreme FDRs do not dominate the signal
      # [de Leeuw 2015 PLoS Comput Biol PMID:25885710 - MAGMA capping precedent]
      NEG_LOG10_FDR_CAP = 10,
      neg_log10_fdr = ifelse(is_sig,
                              pmin(-log10(pmax(fdr_block, 1e-300)),
                                   NEG_LOG10_FDR_CAP), 0),
      weighted_beta = ifelse(is_sig, estimate_block * neg_log10_fdr, 0),
      # direction label - Layer 1 uses neutral labels for AD/PD
      # the AUCell score does not separate promoting and protective members of a gene set
      # the direction is resolved at the gene level in Layer 2
      direction = dplyr::case_when(
        !is_sig ~ "n.s.",
        estimate_block < 0 ~ L1.DOWN,
        estimate_block > 0 ~ L1.UP,
        TRUE ~ "n.s."
      )
    )

  # Fix the row order of the layer-1 table.  The sign-flipping permutation in
  # section 4b pairs one stream of random signs (seed 42) with the rows of this
  # table, so the ROW ORDER determines the Monte-Carlo P value (the test itself
  # is order-free; 10,000 permutations give a Monte-Carlo SE of about 0.001).
  # The order of the original analysis - alphabetical by the cluster labels of
  # the annotation current at that time - is recorded here explicitly, so that
  # the published P values (layer 1: AD 0.0120, PD 0.0053; layer 2: AD 0.487,
  # PD 0.161) are reproduced exactly under the present cluster labels.
  PERM_CLUSTER_ORDER <- c(
    "B_C01_TCL1A", "B_C02_OSBPL10", "CD4_C01_CCR7", "NK_C01_KLRC2",
    "CD4_C03_GPR183", "NK_C02_SH2D1B", "gdT_KLRC1", "CD4_C06_CTLA4",
    "CD8_C01_ITGB1", "CD8_C02_GZMK", "CD8_C03_LEF1", "Unassigned_C02_KLF12",
    "DC_C01_FCER1A", "DC_C02_ITM2C", "Megakaryocytes", "Mono_C01_S100A8",
    "Mono_C02_FCGR3A", "Unassigned_C01", "Plasma cells", "Basophils",
    "Unassigned_C03"
  )
  if (!all(layer1$cluster %in% PERM_CLUSTER_ORDER)) {
    stop("Unknown cluster name(s) in layer 1: ",
         paste(setdiff(unique(layer1$cluster), PERM_CLUSTER_ORDER), collapse = ", "))
  }
  layer1 <- layer1 %>%
    dplyr::arrange(match(cluster, PERM_CLUSTER_ORDER), comparison)

  cat(sprintf("Total cluster x timepoint comparisons: %d\n", nrow(layer1)))
  cat(sprintf("Significant (FDR<0.05): %d\n", sum(layer1$is_sig)))
  cat(sprintf("  GWAS set suppressed (beta < 0): %d\n",
              sum(layer1$is_sig & layer1$estimate_block < 0)))
  cat(sprintf("  GWAS set activated  (beta > 0): %d\n",
              sum(layer1$is_sig & layer1$estimate_block > 0)))

  write.csv(layer1,
            file.path(fig.dir, "01_Layer1_cluster_weighted_AUCell.csv"),
            row.names = FALSE)
  cat("[SAVED] 01_Layer1_cluster_weighted_AUCell.csv\n")

  # Per-cluster summary
  layer1.summary <- layer1 %>%
    dplyr::filter(is_sig) %>%
    dplyr::group_by(cluster) %>%
    dplyr::summarise(
      n_sig_comparisons   = n(),
      sum_weighted_beta   = sum(weighted_beta),
      mean_beta           = mean(estimate_block),
      min_fdr             = min(fdr_block),
      max_neg_log10_fdr   = max(neg_log10_fdr),
      is_reliable         = any(is_reliable),
      dominant_direction  = ifelse(sum_weighted_beta < 0,
                                    L1.DOWN, L1.UP),
      .groups = "drop"
    ) %>%
    dplyr::arrange(sum_weighted_beta)

  cat(sprintf("\n=== Layer 1 Per-cluster Summary (%s) ===\n", DIS))
  print(layer1.summary, n = 30)

  # Global Layer 1 summary
  l1.total.protect <- sum(layer1.summary$sum_weighted_beta[
    layer1.summary$sum_weighted_beta < 0])
  l1.total.concern <- sum(layer1.summary$sum_weighted_beta[
    layer1.summary$sum_weighted_beta > 0])
  l1.net <- l1.total.protect + l1.total.concern

  cat(sprintf("\n=== Layer 1 Global Totals (%s) ===\n", DIS))
  cat(sprintf("  GWAS set suppressed sum: %.4f\n", l1.total.protect))
  cat(sprintf("  GWAS set activated sum:  %.4f\n", l1.total.concern))
  cat(sprintf("  NET weighted score:          %.4f\n", l1.net))
  cat(sprintf("  Ratio (protect/concern):     %.2f\n",
              ifelse(l1.total.concern != 0,
                     abs(l1.total.protect) / abs(l1.total.concern), Inf)))

  # Reliable clusters only
  l1.reliable <- layer1.summary %>% dplyr::filter(is_reliable)
  l1.rel.protect <- sum(l1.reliable$sum_weighted_beta[
    l1.reliable$sum_weighted_beta < 0])
  l1.rel.concern <- sum(l1.reliable$sum_weighted_beta[
    l1.reliable$sum_weighted_beta > 0])
  l1.rel.net <- l1.rel.protect + l1.rel.concern

  cat(sprintf("\n=== Layer 1 Reliable Clusters Only (%s) ===\n", DIS))
  cat(sprintf("  Suppressed: %.4f\n", l1.rel.protect))
  cat(sprintf("  Activated:  %.4f\n", l1.rel.concern))
  cat(sprintf("  NET:            %.4f\n", l1.rel.net))
  cat(sprintf("  Ratio:          %.2f\n",
              ifelse(l1.rel.concern != 0,
                     abs(l1.rel.protect) / abs(l1.rel.concern), Inf)))

  write.csv(layer1.summary,
            file.path(fig.dir, "02_Layer1_cluster_summary.csv"),
            row.names = FALSE)
  cat("[SAVED] 02_Layer1_cluster_summary.csv\n")


  # ================================================================
  # SECTION 3: Layer 2 — Gene-level Weighted Evidence
  #
  # Direction:
  #   gene_role x overall_direction, as encoded in ndd_impact_simple by
  #   06c_ndd_impact_assessment.R, which is used directly:
  #       Protective → sign = -1 (NDD-protective)
  #       Concerning → sign = +1 (NDD-concerning)
  #     Immune modulation -> overall_direction heuristic
  #     all other classes -> sign = 0 (excluded)
  #
  #   Only impact$disease == DIS is used (AD analysis uses AD entries only)
  #
  # Weights:
  #     weight = abs(mean_beta) × log2(n_reliable_clusters + 1)
  #     weighted_score = direction_sign × weight
  # ================================================================
  cat(sprintf("\n=== [3] Layer 2: Gene-level Weighted Evidence (%s) ===\n", DIS))

  # Impact entries of the current disease
  impact.dis <- impact %>%
    dplyr::filter(disease == DIS)

  cat(sprintf("Impact entries for %s: %d\n", DIS, nrow(impact.dis)))

  layer2 <- impact.dis %>%
    dplyr::mutate(
      # mean absolute beta (over all time points with data)
      mean_abs_beta = rowMeans(
        cbind(abs(beta_day7), abs(beta_day14), abs(beta_day21)),
        na.rm = TRUE
      ),
      # direction from ndd_impact_simple (computed by 06c from gene_role x direction),
      #   so that AD_promoting down = Protective, PD_protective down = Concerning, etc.
      ndd_direction_sign = dplyr::case_when(
        # genes with a known role: explicit direction
        ndd_impact_simple == "Protective"  ~ -1L,  # NDD-protective
        ndd_impact_simple == "Concerning"  ~ +1L,  # NDD-concerning
        # Immune modulation: direction heuristic
        #   down = anti-inflammatory direction -> NDD-protective
        #   up   = pro-inflammatory direction  -> NDD-concerning
        # rationale: neuroinflammation is a core disease mechanism in AD/PD
        # [Heneka 2015 Lancet Neurol PMID:25575971; Tansey 2022 Nat Rev Immunol PMID:35246670]
        ndd_impact_simple == "Immune modulation" &
          overall_direction == "down"      ~ -1L,
        ndd_impact_simple == "Immune modulation" &
          overall_direction == "up"        ~ +1L,
        # Cellular maintenance / Metabolic adaptation / Undetermined
        # direction undetermined, excluded
        TRUE ~ 0L
      ),
      # weight = abs(mean_beta)
      weight_beta = mean_abs_beta,
      # direction label
      direction_label = dplyr::case_when(
        ndd_direction_sign < 0 ~ LBL.PROTECT,
        ndd_direction_sign > 0 ~ LBL.CONCERN,
        TRUE ~ "Excluded (undetermined)"
      )
    )

  # Add n_reliable_clusters
  # (from the persistent table, filtered by disease)
  gene.cluster.counts <- persistent %>%
    dplyr::filter(disease == DIS, cluster_name %in% reliable) %>%
    dplyr::group_by(gene) %>%
    dplyr::summarise(
      n_reliable_clusters = n_distinct(cluster_name),
      .groups = "drop"
    )

  layer2 <- layer2 %>%
    dplyr::left_join(gene.cluster.counts, by = "gene") %>%
    dplyr::mutate(
      n_reliable_clusters = ifelse(is.na(n_reliable_clusters), 1,
                                    n_reliable_clusters),
      # cluster coverage weight compressed with log2(n + 1)
      cluster_weight = log2(n_reliable_clusters + 1),
      # final weighted score: direction x abs(beta) x log2(cluster coverage + 1)
      weighted_score = ndd_direction_sign * weight_beta * cluster_weight
    )

  # Layer 2 summary
  cat(sprintf("Total entries: %d\n", nrow(layer2)))
  cat(sprintf("  %s-protective (sign=-1): %d\n", DIS,
              sum(layer2$ndd_direction_sign == -1)))
  cat(sprintf("  %s-concerning (sign=+1): %d\n", DIS,
              sum(layer2$ndd_direction_sign == +1)))
  cat(sprintf("  Excluded       (sign= 0): %d\n",
              sum(layer2$ndd_direction_sign == 0)))

  # Per-gene summary (unique genes rather than entries)
  layer2.gene <- layer2 %>%
    dplyr::filter(ndd_direction_sign != 0) %>%
    dplyr::group_by(gene) %>%
    dplyr::summarise(
      n_entries          = n(),
      n_reliable         = max(n_reliable_clusters),
      mean_abs_beta      = mean(mean_abs_beta, na.rm = TRUE),
      direction          = unique(direction_label)[1],
      total_weighted     = sum(weighted_score),
      ndd_impact_simple  = unique(ndd_impact_simple)[1],
      gene_role          = if ("gene_role" %in% names(layer2))
                             unique(gene_role)[1] else NA_character_,
      .groups = "drop"
    ) %>%
    dplyr::arrange(total_weighted)

  cat(sprintf("\n=== Layer 2 Top %s-protective Genes (%s, weighted) ===\n", DIS, DIS))
  print(head(layer2.gene %>% dplyr::filter(total_weighted < 0), 15))

  cat(sprintf("\n=== Layer 2 Top %s-concerning Genes (%s, weighted) ===\n", DIS, DIS))
  print(head(layer2.gene %>% dplyr::filter(total_weighted > 0) %>%
               dplyr::arrange(dplyr::desc(total_weighted)), 15))

  l2.total.protect <- sum(layer2.gene$total_weighted[
    layer2.gene$total_weighted < 0])
  l2.total.concern <- sum(layer2.gene$total_weighted[
    layer2.gene$total_weighted > 0])
  l2.net <- l2.total.protect + l2.total.concern

  cat(sprintf("\n=== Layer 2 Global Totals (%s, unique genes) ===\n", DIS))
  cat(sprintf("  %s-protective weighted sum: %.4f\n", DIS, l2.total.protect))
  cat(sprintf("  %s-concerning weighted sum: %.4f\n", DIS, l2.total.concern))
  cat(sprintf("  NET weighted score:          %.4f\n", l2.net))
  cat(sprintf("  Ratio (protect/concern):     %.2f\n",
              ifelse(l2.total.concern != 0,
                     abs(l2.total.protect) / abs(l2.total.concern), Inf)))

  write.csv(layer2,
            file.path(fig.dir, "03_Layer2_gene_weighted_scores.csv"),
            row.names = FALSE)
  write.csv(layer2.gene,
            file.path(fig.dir, "04_Layer2_gene_summary.csv"),
            row.names = FALSE)
  cat("[SAVED] 03_Layer2_gene_weighted_scores.csv\n")
  cat("[SAVED] 04_Layer2_gene_summary.csv\n")


  # ================================================================
  # SECTION 4: global evidence summary table
  # ================================================================
  cat(sprintf("\n=== [4] Global Evidence Summary (%s) ===\n", DIS))

  global.summary <- data.frame(
    disease = DIS,
    layer = c(paste0("Layer 1: AUCell cluster-level (all) [", DIS, "]"),
              paste0("Layer 1: AUCell cluster-level (reliable only) [", DIS, "]"),
              paste0("Layer 2: Gene-level weighted [", DIS, "]")),
    protective_score  = c(l1.total.protect, l1.rel.protect, l2.total.protect),
    concerning_score  = c(l1.total.concern, l1.rel.concern, l2.total.concern),
    net_score         = c(l1.net, l1.rel.net, l2.net),
    protect_concern_ratio = c(
      ifelse(l1.total.concern != 0, abs(l1.total.protect)/abs(l1.total.concern), Inf),
      ifelse(l1.rel.concern  != 0, abs(l1.rel.protect)/abs(l1.rel.concern), Inf),
      ifelse(l2.total.concern != 0, abs(l2.total.protect)/abs(l2.total.concern), Inf)
    ),
    interpretation = c(
      ifelse(l1.net < 0,
             paste0(DIS, "-GWAS gene set suppressed across clusters (direction-neutral)"),
             paste0(DIS, "-GWAS gene set activated across clusters (direction-neutral)")),
      ifelse(l1.rel.net < 0,
             "GWAS set suppressed (reliable clusters only)",
             "GWAS set activated (reliable clusters only)"),
      ifelse(l2.net < 0,
             paste0("NET ", DIS, "-protective: direction-weighted gene evidence"),
             paste0("NET ", DIS, "-concerning: direction-weighted gene evidence"))
    ),
    stringsAsFactors = FALSE
  )

  cat(sprintf("\n========================================\n"))
  cat(sprintf("  %s GLOBAL WEIGHTED EVIDENCE SUMMARY\n", DIS))
  cat(sprintf("========================================\n"))
  print(global.summary[, -1], row.names = FALSE)  # hide disease column in print

  write.csv(global.summary,
            file.path(fig.dir, "05_Global_weighted_evidence_summary.csv"),
            row.names = FALSE)
  cat("[SAVED] 05_Global_weighted_evidence_summary.csv\n")

  # store for the final comparison of the two diseases
  global.results.all[[DIS]] <- global.summary


  # ================================================================
  # SECTION 4b: Permutation Null Distribution
  # ================================================================
  cat(sprintf("\n=== [4b] Permutation Null Distribution (%s, v2) ===\n", DIS))

  N_PERM <- 10000

  # --- Layer 1 permutation ---
  l1.sig.betas <- layer1 %>%
    dplyr::filter(is_sig, is_reliable) %>%
    dplyr::pull(weighted_beta)

  if (length(l1.sig.betas) > 1) {
    l1.abs <- abs(l1.sig.betas)
    l1.perm.nets <- replicate(N_PERM, {
      signs <- sample(c(-1, 1), length(l1.abs), replace = TRUE)
      sum(signs * l1.abs)
    })
    l1.perm.p <- (sum(abs(l1.perm.nets) >= abs(l1.rel.net)) + 1) / (N_PERM + 1)
    cat(sprintf("Layer 1 permutation (N=%d, reliable):\n", N_PERM))
    cat(sprintf("  Observed NET = %.4f | Empirical p = %.4f\n",
                l1.rel.net, l1.perm.p))
  } else {
    l1.perm.p <- NA_real_
    l1.perm.nets <- NULL
    cat("Layer 1: insufficient significant observations for permutation.\n")
  }

  # --- Layer 2 permutation ---
  l2.scored <- layer2.gene %>% dplyr::filter(total_weighted != 0)
  if (nrow(l2.scored) > 1) {
    l2.abs.weights <- abs(l2.scored$total_weighted)
    l2.perm.nets <- replicate(N_PERM, {
      signs <- sample(c(-1, 1), length(l2.abs.weights), replace = TRUE)
      sum(signs * l2.abs.weights)
    })
    l2.perm.p <- (sum(abs(l2.perm.nets) >= abs(l2.net)) + 1) / (N_PERM + 1)
    cat(sprintf("Layer 2 permutation (N=%d, genes):\n", N_PERM))
    cat(sprintf("  Observed NET = %.4f | Empirical p = %.4f\n",
                l2.net, l2.perm.p))
  } else {
    l2.perm.p <- NA_real_
    l2.perm.nets <- NULL
    cat("Layer 2: insufficient scored genes for permutation.\n")
  }

  perm.summary <- data.frame(
    disease = DIS,
    layer = c("Layer 1 (reliable clusters)", "Layer 2 (gene-level)"),
    observed_net = c(l1.rel.net, l2.net),
    null_mean    = c(ifelse(!is.null(l1.perm.nets), mean(l1.perm.nets), NA),
                      ifelse(!is.null(l2.perm.nets), mean(l2.perm.nets), NA)),
    null_sd      = c(ifelse(!is.null(l1.perm.nets), sd(l1.perm.nets), NA),
                      ifelse(!is.null(l2.perm.nets), sd(l2.perm.nets), NA)),
    empirical_p  = c(l1.perm.p, l2.perm.p),
    n_perm       = N_PERM,
    stringsAsFactors = FALSE
  )
  write.csv(perm.summary,
            file.path(fig.dir, "05b_permutation_null_summary.csv"),
            row.names = FALSE)
  cat("[SAVED] 05b_permutation_null_summary.csv\n")


  # ================================================================
  # SECTION 5: Figure 1 - Layer 1 Waterfall Plot (net effect per cluster)
  # ================================================================
  cat(sprintf("\n=== [5] Figure 1: Layer 1 Waterfall (%s) ===\n", DIS))

  plot.l1 <- layer1.summary %>%
    dplyr::mutate(
      cluster_label = ifelse(is_reliable, cluster,
                              paste0(cluster, " *")),
      fill_color    = ifelse(sum_weighted_beta < 0,
                              L1.DOWN, L1.UP),
      border_color  = ifelse(is_reliable, "black", "grey60")
    )

  p.waterfall1 <- ggplot(plot.l1,
      aes(x = reorder(cluster, sum_weighted_beta),
          y = sum_weighted_beta, fill = fill_color)) +
    geom_col(aes(color = ifelse(is_reliable, "Reliable", "Unreliable")),
             linewidth = 0.6, width = 0.7) +
    geom_hline(yintercept = 0, linewidth = 0.8, color = "grey30") +
    coord_flip() +
    scale_fill_manual(
      values = setNames(c("#2166ac", "#b2182b"), c(L1.DOWN, L1.UP)),
      name = "Direction"
    ) +
    scale_color_manual(
      values = c("Reliable"   = "black",
                 "Unreliable" = "grey60"),
      name = "Cluster reliability"
    ) +
    geom_text(aes(label = sprintf("%.2f", sum_weighted_beta),
                  hjust = ifelse(sum_weighted_beta < 0, 1.1, -0.1)),
              size = 2.8) +
    labs(
      title    = sprintf("Layer 1: Cluster-Level Weighted AUCell Evidence (%s)", DIS),
      subtitle = paste0(
        sprintf("Weighted beta = estimate x min(-log10(FDR), 10) | Summed across Day7/14/21 vs Day0\n"),
        sprintf("Negative = %s-GWAS gene set suppressed | Positive = gene set activated\n", DIS),
        "Layer 1 measures overall GWAS gene set activity (direction-neutral)\n",
        sprintf("NET score = %.2f | Suppressed/Activated ratio = %.1f:1",
                l1.rel.net,
                ifelse(l1.rel.concern != 0,
                       abs(l1.rel.protect)/abs(l1.rel.concern), Inf))
      ),
      x = "Minor Cluster",
      y = "Sum of Weighted beta (estimate x -log10(FDR))",
      caption = paste0(
        sprintf("Only FDR<0.05 comparisons contribute | Block model: AUC_%s ~ timepoint + individual\n", DIS),
        "* = cluster with min_n < 10 (unreliable) | ", GWAS.REF,
        "\nNote: AUCell does not distinguish promoting vs protective genes within the GWAS set"
      )
    ) +
    theme_bw(base_size = 14) +
    theme(
      plot.title    = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 9.5, color = "grey25",
                                    lineheight = 1.3),
      plot.caption  = element_text(size = 8, color = "grey50",
                                    lineheight = 1.2),
      panel.grid.minor   = element_blank(),
      panel.grid.major.y = element_blank(),
      legend.position    = "bottom",
      axis.text          = element_text(size = 11),
      axis.title         = element_text(size = 13, face = "bold")
    )

  n.clusters.plotted <- nrow(plot.l1)
  ht1 <- max(7, n.clusters.plotted * 0.45 + 3)
  ggsave(file.path(fig.dir, "06_Fig_Layer1_waterfall.png"),
         p.waterfall1, width = 12, height = ht1, dpi = 600,
         limitsize = FALSE)
  cat("[SAVED] 06_Fig_Layer1_waterfall.png\n")


  # ================================================================
  # SECTION 6: Figure 2 - Layer 2 Gene Waterfall Plot
  # ================================================================
  cat(sprintf("\n=== [6] Figure 2: Layer 2 Gene Waterfall (%s) ===\n", DIS))

  top.genes <- layer2.gene %>%
    dplyr::mutate(abs_score = abs(total_weighted)) %>%
    dplyr::arrange(dplyr::desc(abs_score)) %>%
    dplyr::slice_head(n = 30) %>%
    dplyr::arrange(total_weighted)

  p.waterfall2 <- ggplot(top.genes,
      aes(x = reorder(gene, total_weighted),
          y = total_weighted, fill = direction)) +
    geom_col(color = "grey30", linewidth = 0.3, width = 0.7) +
    geom_hline(yintercept = 0, linewidth = 0.8, color = "grey30") +
    coord_flip() +
    scale_fill_manual(
      values = setNames(c("#2166ac", "#b2182b"), c(LBL.PROTECT, LBL.CONCERN)),
      name = "Direction"
    ) +
    geom_text(aes(label = sprintf("(%s, n=%d)",
                                   ndd_impact_simple, n_reliable),
                  hjust = ifelse(total_weighted < 0, 1.05, -0.05)),
              size = 2.2, color = "grey40") +
    labs(
      title    = sprintf("Layer 2: Top Gene-Level Weighted Evidence Scores (%s)", DIS),
      subtitle = paste0(
        "Weighted score = NDD_direction x mean|beta| x log2(n_clusters+1)\n",
        "Negative = NDD-protective gene evidence\n",
        "Positive = NDD-concerning gene evidence\n",
        sprintf("Gene-level NET = %.2f (protect=%.2f, concern=%.2f)",
                l2.net, l2.total.protect, l2.total.concern)
      ),
      x = "Gene",
      y = "Weighted Score (direction x |beta| x log2(n_clusters+1))",
      caption = paste0(
        "Labels: (impact category, n reliable clusters)\n",
        "Excludes Undetermined/Context-dependent genes (direction sign = 0)\n",
        "Gene roles: 06b/06c annotation | ", GWAS.REF
      )
    ) +
    theme_bw(base_size = 14) +
    theme(
      plot.title    = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 9.5, color = "grey25",
                                    lineheight = 1.3),
      plot.caption  = element_text(size = 8, color = "grey50",
                                    lineheight = 1.2),
      panel.grid.minor   = element_blank(),
      panel.grid.major.y = element_blank(),
      legend.position    = "bottom",
      axis.text.y        = element_text(size = 8),
      axis.text.x        = element_text(size = 11),
      axis.title         = element_text(size = 13, face = "bold")
    )

  ht2 <- max(8, nrow(top.genes) * 0.35 + 3)
  ggsave(file.path(fig.dir, "07_Fig_Layer2_gene_waterfall.png"),
         p.waterfall2, width = 12, height = ht2, dpi = 600,
         limitsize = FALSE)
  cat("[SAVED] 07_Fig_Layer2_gene_waterfall.png\n")


  # ================================================================
  # SECTION 7: Figure 3 - global summary (bar chart comparing the two layers)
  # ================================================================
  cat(sprintf("\n=== [7] Figure 3: Global Summary (%s) ===\n", DIS))

  gs.plot <- global.summary %>%
    dplyr::select(layer, protective_score, concerning_score) %>%
    tidyr::pivot_longer(cols = c(protective_score, concerning_score),
                        names_to = "direction", values_to = "score") %>%
    dplyr::mutate(
      direction = ifelse(grepl("protective", direction),
                          LBL.PROTECT, LBL.CONCERN),
      layer_short = dplyr::case_when(
        grepl("all\\)", layer)      ~ "L1: Cluster\n(all)",
        grepl("reliable", layer)    ~ "L1: Cluster\n(reliable)",
        grepl("Gene", layer)        ~ "L2: Gene-level"
      )
    )

  p.global <- ggplot(gs.plot,
      aes(x = layer_short, y = score, fill = direction)) +
    geom_col(position = "dodge", color = "grey30",
             linewidth = 0.4, width = 0.6) +
    geom_hline(yintercept = 0, linewidth = 0.8) +
    scale_fill_manual(
      values = setNames(c("#2166ac", "#b2182b"), c(LBL.PROTECT, LBL.CONCERN)),
      name = "Direction"
    ) +
    geom_text(aes(label = sprintf("%.1f", score),
                  vjust = ifelse(score < 0, 1.3, -0.3)),
              position = position_dodge(width = 0.6),
              size = 3.5, fontface = "bold") +
    labs(
      title    = sprintf("Bigu (Fasting) Effect on %s-GWAS Gene Activity: Weighted Evidence Summary", DIS),
      subtitle = paste0(
        "Two independent evidence layers\n",
        "Layer 1: AUCell pathway-level activity (strongest evidence)\n",
        "Layer 2: Direction-weighted individual gene changes"
      ),
      x = "Evidence Layer",
      y = "Weighted Score (negative = %s-protective)",
      caption = paste0(
        "Layer 1: weighted_beta = estimate x min(-log10(FDR), 10), summed per cluster\n",
        "Layer 2: weighted_score = NDD_direction x |beta| x log2(n_clusters+1), summed per gene\n",
        "Tier 3 caveat: all observations limited to peripheral blood PBMC | ", GWAS.REF
      )
    ) +
    theme_bw(base_size = 14) +
    theme(
      plot.title    = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10, color = "grey25",
                                    lineheight = 1.3),
      plot.caption  = element_text(size = 8, color = "grey50",
                                    lineheight = 1.2),
      panel.grid.minor  = element_blank(),
      legend.position   = "bottom",
      axis.text         = element_text(size = 11),
      axis.title        = element_text(size = 13, face = "bold")
    )

  ggsave(file.path(fig.dir, "08_Fig_Global_summary.png"),
         p.global, width = 10, height = 8, dpi = 600)
  cat("[SAVED] 08_Fig_Global_summary.png\n")


  # ================================================================
  # SECTION 8: Figure 4 - Cluster x Timepoint heatmap
  # (disease == DIS)
  # ================================================================
  cat(sprintf("\n=== [8] Figure 4: Cluster x Timepoint Heatmap (%s) ===\n", DIS))

  heat.data <- layer1 %>%
    dplyr::filter(cluster %in% reliable) %>%
    dplyr::mutate(
      display_val = ifelse(is_sig, weighted_beta, NA_real_),
      comp_label  = factor(comparison,
                            levels = main.comps,
                            labels = c("Day 7", "Day 14", "Day 21"))
    )

  # Order by the total weighted score of the Layer 1 summary
  cluster.order <- layer1.summary %>%
    dplyr::filter(is_reliable) %>%
    dplyr::arrange(sum_weighted_beta) %>%
    dplyr::pull(cluster)

  if (length(cluster.order) > 0) {
    heat.data$cluster <- factor(heat.data$cluster, levels = cluster.order)

    # symmetric color scale
    lim.val <- max(abs(heat.data$weighted_beta), na.rm = TRUE)
    if (lim.val == 0) lim.val <- 1  # avoid a zero range

    p.heat <- ggplot(heat.data,
        aes(x = comp_label, y = cluster, fill = weighted_beta)) +
      geom_tile(color = "white", linewidth = 0.5) +
      geom_text(aes(label = ifelse(is_sig,
                                     sprintf("%.2f", weighted_beta), "n.s.")),
                size = 2.8,
                color = ifelse(abs(heat.data$weighted_beta) > lim.val * 0.6,
                                "white", "grey20")) +
      scale_fill_gradient2(
        low      = "#2166ac",
        mid      = "white",
        high     = "#b2182b",
        midpoint = 0,
        limits   = c(-lim.val, lim.val),
        name     = "Weighted beta\n(beta x -log10 FDR)"
      ) +
      labs(
        title    = sprintf("Cluster x Timepoint Weighted Evidence Map (%s)", DIS),
        subtitle = paste0(
          "Blue = NDD-protective (GWAS set suppressed)\n",
          "Red = NDD-concerning (GWAS set activated)"
        ),
        x = "Comparison vs Day 0",
        y = "Minor Cluster (reliable, min_n >= 10)",
        caption = paste0(
          "Weighted beta = estimate_block x min(-log10(FDR), 10) | n.s. = FDR >= 0.05\n",
          "Clusters ordered by total weighted score (bottom = most NDD-protective)\n",
          GWAS.REF
        )
      ) +
      theme_bw(base_size = 14) +
      theme(
        plot.title    = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 9.5, color = "grey25",
                                      lineheight = 1.3),
        plot.caption  = element_text(size = 8, color = "grey50",
                                      lineheight = 1.2),
        panel.grid    = element_blank(),
        axis.text.y   = element_text(size = 8),
        axis.text.x   = element_text(size = 11),
        axis.title    = element_text(size = 13, face = "bold"),
        legend.position = "right"
      )

    n.rel <- length(cluster.order)
    ht.heat <- max(7, n.rel * 0.4 + 3)
    ggsave(file.path(fig.dir, "09_Fig_Cluster_net_score_heatmap.png"),
           p.heat, width = 9, height = ht.heat, dpi = 600,
           limitsize = FALSE)
    cat("[SAVED] 09_Fig_Cluster_net_score_heatmap.png\n")
  } else {
    cat("WARNING: No reliable clusters with significant results for heatmap.\n")
  }


  # ================================================================
  # SECTION 9: Figure 5 - Top Influential Gene Contribution
  # The gene with the largest |weighted_score| in Layer 2 is identified automatically
  # and its per-cluster contributions are shown
  # ================================================================
  cat(sprintf("\n=== [9] Figure 5: Top Gene Contribution (%s) ===\n", DIS))

  if (nrow(layer2.gene) > 0) {
    # gene with the largest absolute score
    top.gene.name <- layer2.gene %>%
      dplyr::mutate(abs_w = abs(total_weighted)) %>%
      dplyr::arrange(dplyr::desc(abs_w)) %>%
      dplyr::slice_head(n = 1) %>%
      dplyr::pull(gene)

    top.gene.entries <- layer2 %>%
      dplyr::filter(gene == top.gene.name, ndd_direction_sign != 0)

    if (nrow(top.gene.entries) > 0) {
      top.gene.total <- sum(top.gene.entries$weighted_score)
      other.total    <- l2.net - top.gene.total
      top.gene.dir   <- unique(top.gene.entries$direction_label)[1]
      top.gene.impact <- unique(top.gene.entries$ndd_impact_simple)[1]

      # Per-cluster breakdown
      top.gene.per.cluster <- top.gene.entries %>%
        dplyr::select(cluster_name, weighted_score, beta_day7, beta_day21,
                       ndd_impact_simple) %>%
        dplyr::arrange(weighted_score)

      cat(sprintf("Top influential gene: %s\n", top.gene.name))
      cat(sprintf("  Total weighted score: %.4f\n", top.gene.total))
      cat(sprintf("  All other genes total: %.4f\n", other.total))
      cat(sprintf("  Contribution to net: %.1f%%\n",
                  100 * abs(top.gene.total) /
                    max(abs(top.gene.total) + abs(other.total), 0.001)))

      # Bar plot: fill color based on direction
      fill.col <- ifelse(top.gene.dir == LBL.PROTECT, "#2166ac", "#922b21")

      p.topgene <- ggplot(top.gene.per.cluster,
          aes(x = reorder(cluster_name, weighted_score),
              y = weighted_score)) +
        geom_col(fill = fill.col, color = "grey30",
                 linewidth = 0.3, width = 0.6) +
        geom_hline(yintercept = 0, linewidth = 0.6) +
        coord_flip() +
        geom_text(aes(label = sprintf("D7:%.2f D21:%.2f",
                                       beta_day7, beta_day21)),
                  hjust = ifelse(top.gene.per.cluster$weighted_score < 0,
                                  1.05, -0.05),
                  size = 2.5,
                  color = ifelse(abs(top.gene.per.cluster$weighted_score) > 
                                   max(abs(top.gene.per.cluster$weighted_score)) * 0.3,
                                  "white", "grey30")) +
        labs(
          title    = sprintf("%s: Weighted Contribution per Cluster (%s)", 
                              top.gene.name, DIS),
          subtitle = paste0(
            sprintf("%s is classified as %s (%s)\n",
                    top.gene.name, top.gene.impact, top.gene.dir),
            sprintf("Weighted score = direction x |beta| x log2(n_reliable_clusters+1)\n"),
            sprintf("Total %s score: %.2f (%.1f%% of all gene-level evidence)\n",
                    top.gene.name, top.gene.total,
                    100 * abs(top.gene.total) / max(abs(l2.net), 0.001)),
            "Labels: D7/D21 beta from upstream ANOVA DEG"
          ),
          x = "Cluster",
          y = sprintf("Weighted Score (negative = %s-protective)", DIS),
          caption = paste0(
            "Gene role annotation from 06c NDD impact assessment\n",
            GWAS.REF
          )
        ) +
        theme_bw(base_size = 14) +
        theme(
          plot.title    = element_text(face = "bold", size = 14),
          plot.subtitle = element_text(size = 9.5, color = "grey25",
                                        lineheight = 1.3),
          plot.caption  = element_text(size = 8, color = "grey50",
                                        lineheight = 1.2),
          panel.grid.minor   = element_blank(),
          panel.grid.major.y = element_blank(),
          axis.text          = element_text(size = 11),
          axis.title         = element_text(size = 13, face = "bold")
        )

      ht.top <- max(6, nrow(top.gene.per.cluster) * 0.5 + 3)
      ggsave(file.path(fig.dir, "10_Fig_Top_gene_contribution.png"),
             p.topgene, width = 11, height = ht.top, dpi = 600,
             limitsize = FALSE)
      cat("[SAVED] 10_Fig_Top_gene_contribution.png\n")
    } else {
      cat(sprintf("WARNING: Top gene %s has no scored entries.\n", top.gene.name))
    }
  } else {
    cat("WARNING: No genes with direction scores.\n")
  }


  # ================================================================
  # SECTION 10: Leave-One-Out scan over all genes
  #   - every gene with a direction score is removed in turn (no gene is preselected)
  #   - direction-flipping genes are identified automatically
  #   - generic LOO figure
  # ================================================================
  cat(sprintf("\n=== [10] Leave-One-Out Sensitivity Analysis (%s) ===\n", DIS))

  if (nrow(layer2.gene) > 1) {
    loo.results <- lapply(seq_len(nrow(layer2.gene)), function(i) {
      g <- layer2.gene$gene[i]
      gs.loo <- layer2.gene[-i, ]
      net.loo <- sum(gs.loo$total_weighted)
      data.frame(
        gene             = g,
        original_score   = layer2.gene$total_weighted[i],
        net_without      = net.loo,
        direction_without = ifelse(net.loo < 0, LBL.PROTECT,
                                    LBL.CONCERN),
        flips_conclusion = (l2.net > 0 & net.loo < 0) |
                           (l2.net < 0 & net.loo > 0),
        delta_net        = net.loo - l2.net,
        stringsAsFactors = FALSE
      )
    }) %>% dplyr::bind_rows()

    # which genes flip the conclusion when removed?
    flippers <- loo.results %>% dplyr::filter(flips_conclusion)
    cat(sprintf("Genes whose removal flips Layer 2 conclusion: %d\n",
                nrow(flippers)))
    if (nrow(flippers) > 0) {
      print(flippers[, c("gene", "original_score", "net_without",
                           "direction_without")])
    }

    # Top 10 most influential genes
    top.influence <- loo.results %>%
      dplyr::arrange(dplyr::desc(abs(delta_net))) %>%
      dplyr::slice_head(n = 10)
    cat(sprintf("\nTop 10 most influential genes (%s, by |delta_net|):\n", DIS))
    print(top.influence[, c("gene", "original_score", "net_without",
                              "direction_without", "flips_conclusion")])

    # ---- Summary table ----
    # build the LOO summary
    loo.summary.rows <- list(
      data.frame(
        scenario = "Original (all genes)",
        protect_score = l2.total.protect,
        concern_score = l2.total.concern,
        net_score = l2.net,
        conclusion = ifelse(l2.net < 0, LBL.PROTECT, LBL.CONCERN),
        stringsAsFactors = FALSE
      )
    )

    # if there are flipping genes, add their LOO results
    if (nrow(flippers) > 0) {
      for (fi in seq_len(nrow(flippers))) {
        fg <- flippers$gene[fi]
        gs.loo.tmp <- layer2.gene %>% dplyr::filter(gene != fg)
        loo.protect <- sum(gs.loo.tmp$total_weighted[gs.loo.tmp$total_weighted < 0])
        loo.concern <- sum(gs.loo.tmp$total_weighted[gs.loo.tmp$total_weighted > 0])
        loo.net.tmp <- loo.protect + loo.concern

        loo.summary.rows[[length(loo.summary.rows) + 1]] <- data.frame(
          scenario = sprintf("Without %s", fg),
          protect_score = loo.protect,
          concern_score = loo.concern,
          net_score = loo.net.tmp,
          conclusion = ifelse(loo.net.tmp < 0,
                             paste0(DIS, "-protective (FLIPPED)"),
                             paste0(DIS, "-concerning (FLIPPED)")),
          stringsAsFactors = FALSE
        )
      }
    }

    loo.summary <- dplyr::bind_rows(loo.summary.rows)

    write.csv(loo.summary,
              file.path(fig.dir, "13_LOO_summary.csv"),
              row.names = FALSE)
    write.csv(loo.results,
              file.path(fig.dir, "13b_full_gene_LOO_scan.csv"),
              row.names = FALSE)
    cat("[SAVED] 13_LOO_summary.csv\n")
    cat("[SAVED] 13b_full_gene_LOO_scan.csv\n")


    # ---- LOO figure ----
    cat(sprintf("\n=== Plotting LOO figure (%s) ===\n", DIS))

    if (nrow(flippers) > 0) {
      # flipping gene present: original vs LOO
      flip.gene <- flippers$gene[1]  # the most important one
      gs.loo.flip <- layer2.gene %>% dplyr::filter(gene != flip.gene)
      loo.flip.protect <- sum(gs.loo.flip$total_weighted[gs.loo.flip$total_weighted < 0])
      loo.flip.concern <- sum(gs.loo.flip$total_weighted[gs.loo.flip$total_weighted > 0])
      loo.flip.net     <- loo.flip.protect + loo.flip.concern

      bar.data <- data.frame(
        scenario  = factor(
          rep(c(sprintf("With %s\n(original)", flip.gene),
                sprintf("Without %s\n(LOO)", flip.gene)), each = 2),
          levels = c(sprintf("With %s\n(original)", flip.gene),
                     sprintf("Without %s\n(LOO)", flip.gene))
        ),
        direction = rep(c(LBL.PROTECT, LBL.CONCERN), 2),
        score     = c(l2.total.protect, l2.total.concern,
                       loo.flip.protect, loo.flip.concern),
        stringsAsFactors = FALSE
      )

      net.labels <- data.frame(
        scenario = factor(
          c(sprintf("With %s\n(original)", flip.gene),
            sprintf("Without %s\n(LOO)", flip.gene)),
          levels = c(sprintf("With %s\n(original)", flip.gene),
                     sprintf("Without %s\n(LOO)", flip.gene))
        ),
        net   = c(l2.net, loo.flip.net),
        label = c(
          sprintf("NET = %.1f\n(%s)", l2.net,
                  ifelse(l2.net < 0, LBL.PROTECT, LBL.CONCERN)),
          sprintf("NET = %.1f\n(%s)", loo.flip.net,
                  ifelse(loo.flip.net < 0,
                          paste0(toupper(DIS), "-PROTECTIVE (FLIPPED)"),
                          paste0(toupper(DIS), "-CONCERNING (FLIPPED)")))
        ),
        color = c(
          ifelse(l2.net < 0, "#2166ac", "#b2182b"),
          ifelse(loo.flip.net < 0, "#2166ac", "#b2182b")
        ),
        stringsAsFactors = FALSE
      )

      p.loo <- ggplot(bar.data,
          aes(x = scenario, y = score, fill = direction)) +
        geom_col(position = "dodge", color = "grey30",
                 linewidth = 0.4, width = 0.6) +
        geom_hline(yintercept = 0, linewidth = 0.8) +
        scale_fill_manual(
          values = setNames(c("#2166ac", "#b2182b"), c(LBL.PROTECT, LBL.CONCERN)),
          name = "Direction"
        ) +
        geom_text(aes(label = sprintf("%.1f", score),
                      vjust = ifelse(score < 0, 1.3, -0.3)),
                  position = position_dodge(width = 0.6),
                  size = 4, fontface = "bold") +
        geom_label(data = net.labels,
                   aes(x = scenario, y = net * 0.5, label = label),
                   fill = "white", color = net.labels$color,
                   size = 3.5, fontface = "bold",
                   label.padding = unit(0.3, "lines"),
                   inherit.aes = FALSE) +
        labs(
          title = sprintf("%s Leave-One-Out: Layer 2 Conclusion Reversal (%s)",
                           flip.gene, DIS),
          subtitle = paste0(
            sprintf("Removing %s alone flips Layer 2 direction\n", flip.gene),
            sprintf("This sensitivity analysis demonstrates the influence of a single gene")
          ),
          x = "",
          y = "Weighted Score (negative = %s-protective)",
          caption = paste0(
            "LOO: remove one gene and recalculate Layer 2 NET score\n",
            GWAS.REF
          )
        ) +
        theme_bw(base_size = 14) +
        theme(
          plot.title    = element_text(face = "bold", size = 14),
          plot.subtitle = element_text(size = 10, color = "grey25",
                                        lineheight = 1.3),
          plot.caption  = element_text(size = 8.5, color = "grey50",
                                        lineheight = 1.2),
          panel.grid.minor  = element_blank(),
          legend.position   = "bottom",
          axis.text         = element_text(size = 11),
          axis.title        = element_text(size = 13, face = "bold")
        )

    } else {
      # no flipping gene: bar plot of the top 10 LOO influences
      top.influence$net_color <- ifelse(top.influence$net_without < 0,
                                         LBL.PROTECT, LBL.CONCERN)

      p.loo <- ggplot(top.influence,
          aes(x = reorder(gene, abs(delta_net)),
              y = delta_net, fill = net_color)) +
        geom_col(color = "grey30", linewidth = 0.3, width = 0.6) +
        geom_hline(yintercept = 0, linewidth = 0.6) +
        coord_flip() +
        scale_fill_manual(
          values = setNames(c("#2166ac", "#b2182b"), c(LBL.PROTECT, LBL.CONCERN)),
          name = "Direction\n(after removal)"
        ) +
        geom_text(aes(label = sprintf("NET=%.1f", net_without)),
                  hjust = ifelse(top.influence$delta_net < 0, 1.1, -0.1),
                  size = 3) +
        labs(
          title = sprintf("Leave-One-Out: Top 10 Most Influential Genes (%s)", DIS),
          subtitle = paste0(
            sprintf("Original NET = %.2f (%s)\n", l2.net,
                    ifelse(l2.net < 0, LBL.PROTECT, LBL.CONCERN)),
            "No single gene removal flips the conclusion (robust)"
          ),
          x = "Gene removed",
          y = "Change in NET score (delta_net)",
          caption = paste0(
            "delta_net = NET_without_gene - NET_original\n",
            GWAS.REF
          )
        ) +
        theme_bw(base_size = 14) +
        theme(
          plot.title    = element_text(face = "bold", size = 14),
          plot.subtitle = element_text(size = 10, color = "grey25",
                                        lineheight = 1.3),
          plot.caption  = element_text(size = 8.5, color = "grey50",
                                        lineheight = 1.2),
          panel.grid.minor   = element_blank(),
          panel.grid.major.y = element_blank(),
          legend.position    = "bottom",
          axis.text          = element_text(size = 11),
          axis.title         = element_text(size = 13, face = "bold")
        )
    }

    ggsave(file.path(fig.dir, "14_Fig_LOO.png"),
           p.loo, width = 10, height = 8, dpi = 600)
    cat("[SAVED] 14_Fig_LOO.png\n")

  } else {
    cat("WARNING: Fewer than 2 genes with direction scores. LOO skipped.\n")
  }


  # ================================================================
  # SECTION 11: summary report (per disease)
  # ================================================================
  cat("\n")
  cat("================================================================\n")
  cat(sprintf("%s WEIGHTED EVIDENCE ANALYSIS COMPLETE\n", DIS))
  cat("================================================================\n")
  cat("\n--- KEY FINDINGS ---\n")
  cat(sprintf("Layer 1 (AUCell, reliable clusters, %s):\n", DIS))
  cat(sprintf("  GWAS set suppressed: %.4f | GWAS set activated: %.4f\n",
              l1.rel.protect, l1.rel.concern))
  cat(sprintf("  NET: %.4f | Suppressed/Activated ratio: %.1f:1\n",
              l1.rel.net,
              ifelse(l1.rel.concern != 0,
                     abs(l1.rel.protect)/abs(l1.rel.concern), Inf)))
  cat("  (Layer 1 is direction-neutral: AUCell does not distinguish promoting vs protective genes)\n")

  cat(sprintf("\nLayer 2 (Gene-level, %s):\n", DIS))
  cat(sprintf("  %s-protective: %.4f | %s-concerning: %.4f\n",
              DIS, l2.total.protect, DIS, l2.total.concern))
  cat(sprintf("  NET: %.4f | Protect/Concern ratio: %.1f:1\n",
              l2.net,
              ifelse(l2.total.concern != 0,
                     abs(l2.total.protect)/abs(l2.total.concern), Inf)))

  cat("\n--- CONCLUSION ---\n")
  if (l1.rel.net < 0 && l2.net < 0) {
    cat(sprintf("Layer 1: GWAS gene set suppressed; Layer 2: %s-protective (%s)\n", DIS, DIS))
    cat(sprintf("Interpretation: Bigu fasting suppresses %s-GWAS gene set activity\n", DIS))
    cat(sprintf("and gene-level analysis confirms net %s-protective direction.\n", DIS))
  } else if (l1.rel.net >= 0 && l2.net < 0) {
    cat(sprintf("Layer 1: GWAS gene set ACTIVATED (p significant); Layer 2: %s-protective (%s)\n", DIS, DIS))
    cat(sprintf("Interpretation: Bigu fasting activates %s-GWAS gene set,\n", DIS))
    cat(sprintf("but gene-level direction analysis shows protective > concerning (ratio %.1f:1).\n",
                abs(l2.total.protect)/max(abs(l2.total.concern), 0.001)))
    cat(sprintf("The GWAS set activation reflects overall pathway engagement,\n"))
    cat(sprintf("with net effect biased toward %s-protective direction.\n", DIS))
  } else if (l1.rel.net < 0 && l2.net >= 0) {
    cat(sprintf("Layer 1: GWAS gene set suppressed; Layer 2: %s-concerning (%s)\n", DIS, DIS))
    cat("Gene-level direction shows mixed signals despite overall suppression.\n")
  } else {
    cat(sprintf("Layer 1: GWAS gene set activated; Layer 2: %s-concerning (%s)\n", DIS, DIS))
    cat("Both layers suggest gene set activation with concerning gene-level balance.\n")
  }

  cat("\n--- MANDATORY CAVEATS ---\n")
  cat("1. n=3, no control group: exploratory, not confirmatory\n")
  cat("2. All observations limited to peripheral blood PBMC\n")
  cat(sprintf("3. '%s-protective' = peripheral gene set direction,\n", DIS))
  cat("   NOT equivalent to clinical neuroprotection\n")
  cat("4. Layer 1 (AUCell) does NOT distinguish promoting vs protective genes;\n")
  cat("   gene set activation ≠ disease promotion. Direction judgment requires Layer 2.\n")
  cat("5. Layer 2 excludes Undetermined genes (potential bias)\n")
  cat("6. Weighted scoring system is exploratory — no established\n")
  cat("   benchmark exists for this type of integrative analysis\n")

  cat(sprintf("\n--- OUTPUT FILES (%s) ---\n", DIS))
  cat(sprintf("Directory: %s\n", fig.dir))
  cat("Tables:\n")
  cat("  01_Layer1_cluster_weighted_AUCell.csv\n")
  cat("  02_Layer1_cluster_summary.csv\n")
  cat("  03_Layer2_gene_weighted_scores.csv\n")
  cat("  04_Layer2_gene_summary.csv\n")
  cat("  05_Global_weighted_evidence_summary.csv\n")
  cat("  05b_permutation_null_summary.csv\n")
  cat("  13_LOO_summary.csv\n")
  cat("  13b_full_gene_LOO_scan.csv\n")
  cat("Figures:\n")
  cat("  06_Fig_Layer1_waterfall.png\n")
  cat("  07_Fig_Layer2_gene_waterfall.png\n")
  cat("  08_Fig_Global_summary.png\n")
  cat("  09_Fig_Cluster_net_score_heatmap.png\n")
  cat("  10_Fig_Top_gene_contribution.png\n")
  cat("  14_Fig_LOO.png\n")
  cat("================================================================\n")

}  # END for DIS loop


# ================================================================
# SECTION 12: comparison of the two diseases
# ================================================================
cat("\n\n")
cat("################################################################\n")
cat("###  CROSS-DISEASE COMPARISON                                ###\n")
cat("################################################################\n\n")

cross.summary <- dplyr::bind_rows(global.results.all)
write.csv(cross.summary,
          file.path(out.base, "00_Cross_disease_weighted_evidence_summary.csv"),
          row.names = FALSE)
cat("[SAVED] 00_Cross_disease_weighted_evidence_summary.csv\n")

cat("\n========================================\n")
cat("  AD vs PD WEIGHTED EVIDENCE COMPARISON\n")
cat("========================================\n")
print(cross.summary[, c("disease", "layer", "net_score",
                          "protect_concern_ratio", "interpretation")],
      row.names = FALSE)

cat("\n================================================================\n")
cat("06f WEIGHTED EVIDENCE ANALYSIS (AD + PD) COMPLETE\n")
cat("================================================================\n")
cat(sprintf("Output directory: %s\n", out.base))
cat("Sub-directories: AD/ and PD/ with parallel file structure\n")
cat("Cross-disease summary: 00_Cross_disease_weighted_evidence_summary.csv\n")
cat("================================================================\n")

# Remove the ggsave()/png() redirections defined above, so that scripts run later in the
# same R session use ggplot2::ggsave and grDevices::png again
rm(list = intersect(c("ggsave", "png", "original_ggsave", "original_png"), ls()))
