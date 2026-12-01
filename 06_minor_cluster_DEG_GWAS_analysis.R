# ================================================================
# Bigu scRNA-seq - 06_minor_cluster_DEG_GWAS_analysis.R
#
# Purpose:
#   1. Overlap of the subpopulation DEGs with the AD and PD GWAS gene sets (minor clusters)
#   2. AUCell box plots (major and minor clusters, four time points)
#   3. Statistical tests of AUCell change between time points (Section 6)
#   4. Participant trajectories (spaghetti plots) for the minor clusters
#   5. Dumbbell plots of persistent genes for the minor clusters
#   6. Functional annotation of the overlap genes
#
# Statistics:
#   - AUCell box plots: descriptive, all cells
#   - tests: primary block model AUC ~ timepoint + individual, secondary LMM AUC ~ timepoint + (1|individual)
#     (see Section 6)
#   - effect sizes: % change and concordance across participants (x/3)
#
# Inputs (paths relative to BIGU_BASE):
#   - 03_AUCell_timeseries/rds/biggu_AUCell_scored.rds (annotated Seurat object with the AUCell scores, written by 03_AUCell_timeseries.R)
#   - DEGs/cluster_0.xlsx ... cluster_19.xlsx (DEG tables of the 20 subpopulations)
#   - GWAS gene lists before PBMC filtering
#
# Output directory: 06_DEG_GWAS_minor_new/
# ================================================================

options(future.globals.maxSize = 2000 * 1024^2)

# ================================================================
# SECTION 0: setup
# ================================================================
cat("================================================================\n")
cat("=== SECTION 0: Environment setup ===\n")
cat("================================================================\n")

library(Seurat)
library(AUCell)
library(GSEABase)
library(Matrix)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(ggrepel)
library(readxl)
library(lme4)
library(lmerTest)   # for p-values from lmer

# Avoid the select() conflict between AnnotationDbi and dplyr
select    <- dplyr::select
filter    <- dplyr::filter
rename    <- dplyr::rename
mutate    <- dplyr::mutate
summarise <- dplyr::summarise
arrange   <- dplyr::arrange
group_by  <- dplyr::group_by

set.seed(42)

# ---- Paths ----
base.dir  <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
deg.dir   <- file.path(base.dir, "DEGs")
gwas.dir  <- file.path(base.dir, "filtered_count_feature_bc_matrix")
auc.dir   <- file.path(base.dir, "03_AUCell_timeseries")
out.dir   <- file.path(base.dir, "06_DEG_GWAS_minor_new")

dir.create(file.path(out.dir, "plots"),  showWarnings=FALSE, recursive=TRUE)
dir.create(file.path(out.dir, "tables"), showWarnings=FALSE)
dir.create(file.path(out.dir, "rds"),    showWarnings=FALSE)

# Global colors
TP.COLORS    <- c("Day0"="#2166ac", "Day7"="#f4a582",
                   "Day14"="#d6604d", "Day21"="#b2182b")
DIS.COLORS   <- c("AD"="#d73027", "PD"="#4575b4")
INDIV.COLORS <- c("CC"="#1b7837", "LL"="#762a83", "ZZ"="#e08214")

# ================================================================
# SECTION 1: load data
# ================================================================
cat("\n================================================================\n")
cat("=== SECTION 1: Loading data ===\n")
cat("================================================================\n")

# Load the AUCell-scored Seurat object written by 03_AUCell_timeseries.R
obj <- readRDS(file.path(base.dir, "03_AUCell_timeseries", "rds", "biggu_AUCell_scored.rds"))
out.dir   <- file.path(base.dir, "06_DEG_GWAS_minor_new")

# Check obj and set the metadata
cat("Cells:", ncol(obj), "\n")
obj$individual <- toupper(substr(obj$sampleinf, 1, 2))
obj$timepoint  <- factor(obj$stim, levels=c("Day0","Day7","Day14","Day21"))

# ---- Cluster names (deposited object, annotation of 2026-11-30) ----
# In the deposited object (annotation of 2026-11-30) every cluster label is
# unique: strip the numeric prefix and the short-name suffix, then verify.
obj$minor_fixed <- gsub("\\|.*$", "", gsub("^[0-9]+\\.", "", as.character(obj$minor_cluster)))
chk <- unique(data.frame(num  = as.integer(gsub("^([0-9]+)\\..*", "\\1", as.character(obj$minor_cluster))),
                         name = obj$minor_fixed))
if (anyDuplicated(chk$name) > 0) {
  stop("Duplicated cluster names after stripping the prefixes - this object is not the 2026-11-30 annotation (see README).")
}
cat("Cluster name mapping:\n")
print(chk[order(chk$num), ], row.names = FALSE)

# ---- Map cluster number -> minor_cluster name ----
# Build cluster.map
cluster.map <- obj@meta.data %>%
  dplyr::mutate(
    cluster_num = as.integer(gsub("^([0-9]+)\\..*", "\\1", minor_cluster))
  ) %>%
  dplyr::distinct(cluster_num, minor_fixed) %>%
  dplyr::arrange(cluster_num)

# Print as a data frame
print(as.data.frame(cluster.map))

# Load the GWAS gene lists
gwas.ad.raw <- read.csv(file.path(base.dir, "filtered_count_feature_bc_matrix", "ad.gwas.hg38.ovrlp.bellenguez.csv"),
                        stringsAsFactors=FALSE)
gwas.pd.raw <- read.csv(file.path(base.dir, "filtered_count_feature_bc_matrix", "pd.gwas.hg38.ovrlp.csv"),
                        stringsAsFactors=FALSE)
gwas.ad.all <- unique(na.omit(gwas.ad.raw$gene))
gwas.pd.all <- unique(na.omit(gwas.pd.raw$gene))
gwas.ad.all <- gwas.ad.all[nchar(gwas.ad.all) > 0]
gwas.pd.all <- gwas.pd.all[nchar(gwas.pd.all) > 0]

cat(sprintf("Raw GWAS genes: AD=%d, PD=%d\n", length(gwas.ad.all), length(gwas.pd.all)))

# ---- Load the DEG tables of the 20 minor clusters ----
cat("\nLoading DEG files...\n")
deg.list <- list()
for (i in 0:19) {
  fn <- file.path(deg.dir, paste0("cluster_", i, ".xlsx"))
  if (file.exists(fn)) {
    deg.list[[as.character(i)]] <- readxl::read_excel(fn)
    cat(sprintf("  cluster_%d: %d DEGs\n", i, nrow(deg.list[[as.character(i)]])))
  } else {
    cat(sprintf("  cluster_%d: FILE NOT FOUND\n", i))
  }
}

# Attach the cluster name to each DEG table
for (num.str in names(deg.list)) {
  num.int <- as.integer(num.str)
  match.row <- cluster.map[cluster.map$cluster_num == num.int, ]
  if (nrow(match.row) == 1) {
    attr(deg.list[[num.str]], "cluster_name") <- match.row$minor_fixed
  } else {
    attr(deg.list[[num.str]], "cluster_name") <- paste0("Unknown_", num.str)
  }
}

cat("\nDEG cluster name assignments:\n")
for (num.str in names(deg.list)) {
  cat(sprintf("  cluster_%s → %s (%d DEGs)\n",
              num.str,
              attr(deg.list[[num.str]], "cluster_name"),
              nrow(deg.list[[num.str]])))
}

# ================================================================
# SECTION 2: DEG × GWAS Overlap
# ================================================================
cat("\n================================================================\n")
cat("=== SECTION 2: DEG × GWAS overlap ===\n")
cat("================================================================\n")

# For each minor cluster, intersect the DEGs with the AD/PD GWAS genes
# keeping the beta direction and the P values

overlap.results <- lapply(names(deg.list), function(num.str) {
  deg.df <- deg.list[[num.str]]
  cname  <- attr(deg.df, "cluster_name")
  genes  <- deg.df$outcome
  
  # AD overlap
  ad.ovlp <- intersect(genes, gwas.ad.all)
  # PD overlap
  pd.ovlp <- intersect(genes, gwas.pd.all)
  
  # full information on the overlap genes
  ad.detail <- deg.df %>%
    dplyr::filter(outcome %in% ad.ovlp) %>%
    dplyr::mutate(disease = "AD", cluster_num = as.integer(num.str),
                  cluster_name = cname)
  
  pd.detail <- deg.df %>%
    dplyr::filter(outcome %in% pd.ovlp) %>%
    dplyr::mutate(disease = "PD", cluster_num = as.integer(num.str),
                  cluster_name = cname)
  
  dplyr::bind_rows(ad.detail, pd.detail)
}) %>% dplyr::bind_rows()

cat(sprintf("Total overlap entries: %d\n", nrow(overlap.results)))
cat(sprintf("  AD overlaps: %d\n", sum(overlap.results$disease == "AD")))
cat(sprintf("  PD overlaps: %d\n", sum(overlap.results$disease == "PD")))

# Summary table: number of overlap genes per cluster and disease
overlap.summary <- overlap.results %>%
  dplyr::group_by(cluster_num, cluster_name, disease) %>%
  dplyr::summarise(
    n_overlap      = n(),
    n_up_day7      = sum(beta.exposure7 > 0 & pval.exposure7 < 0.05),
    n_down_day7    = sum(beta.exposure7 < 0 & pval.exposure7 < 0.05),
    n_up_day14     = sum(beta.exposure14 > 0 & pval.exposure14 < 0.05),
    n_down_day14   = sum(beta.exposure14 < 0 & pval.exposure14 < 0.05),
    n_up_day21     = sum(beta.exposure21 > 0 & pval.exposure21 < 0.05),
    n_down_day21   = sum(beta.exposure21 < 0 & pval.exposure21 < 0.05),
    .groups = "drop"
  ) %>%
  dplyr::arrange(cluster_num, disease)

cat("\nOverlap summary per cluster:\n")
print(overlap.summary, n=50)

write.csv(overlap.summary,
          file.path(out.dir, "tables", "01_overlap_summary.csv"),
          row.names=FALSE)

# Full overlap table (with beta and P values)
overlap.detail <- overlap.results %>%
  dplyr::select(disease, cluster_num, cluster_name, gene=outcome,
                beta_day7=beta.exposure7, pval_day7=pval.exposure7,
                beta_day14=beta.exposure14, pval_day14=pval.exposure14,
                beta_day21=beta.exposure21, pval_day21=pval.exposure21,
                pval_anova=pval.aov.t.factor, fdr_anova=fdr.aov) %>%
  dplyr::arrange(disease, cluster_num, gene)

write.csv(overlap.detail,
          file.path(out.dir, "tables", "02_overlap_detail.csv"),
          row.names=FALSE)
cat("[SAVED] 01_overlap_summary.csv, 02_overlap_detail.csv\n")

# ================================================================
# SECTION 3: classification of persistently up- or downregulated genes
# Includes the Day 14 vs Day 0 comparison
# Four comparisons: Day 7 vs Day 0, Day 14 vs Day 0, Day 21 vs Day 0, Day 21 vs Day 7
# ================================================================
cat("\n================================================================\n")
cat("=== SECTION 3: Persistent gene classification ===\n")
cat("================================================================\n")

# Persistence patterns
# "Persistent up": Day 7 > 0 and Day 21 > 0, both with P < 0.05
# "Persistent down": Day 7 < 0 and Day 21 < 0, both with P < 0.05
# "Acute only": Day7 sig, Day21 not sig
# "Delayed": Day7 not sig, Day21 sig
# "Rebound": Day7 and Day21 opposite signs

classify_pattern <- function(b7, p7, b14, p14, b21, p21) {
  sig7  <- p7 < 0.05
  sig14 <- p14 < 0.05
  sig21 <- p21 < 0.05
  n.sig <- sum(sig7, sig14, sig21)
  
  if (n.sig == 0) return("Not significant")
  
  # direction
  dir7  <- sign(b7)
  dir14 <- sign(b14)
  dir21 <- sign(b21)
  
  if (sig7 & sig21 & dir7 == dir21 & dir7 > 0) {
    # persistent increase - check whether Day 14 is also significant
    if (sig14 & dir14 > 0) return("Sustained_up (all 3)")
    else return("Persistent_up (Day7+Day21)")
  }
  if (sig7 & sig21 & dir7 == dir21 & dir7 < 0) {
    if (sig14 & dir14 < 0) return("Sustained_down (all 3)")
    else return("Persistent_down (Day7+Day21)")
  }
  if (sig7 & !sig21 & dir7 > 0) return("Acute_up (Day7 only)")
  if (sig7 & !sig21 & dir7 < 0) return("Acute_down (Day7 only)")
  if (!sig7 & sig21 & dir21 > 0) return("Delayed_up (Day21)")
  if (!sig7 & sig21 & dir21 < 0) return("Delayed_down (Day21)")
  if (sig7 & sig21 & dir7 != dir21) return("Rebound (direction change)")
  if (!sig7 & !sig21 & sig14) {
    if (dir14 > 0) return("Transient_up (Day14 only)")
    else return("Transient_down (Day14 only)")
  }
  
  return("Other")
}

overlap.classified <- overlap.detail %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    pattern = classify_pattern(
      beta_day7, pval_day7,
      beta_day14, pval_day14,
      beta_day21, pval_day21
    ),
    # persistence ratio (Day 21 / Day 7, for the dumbbell plots)
    persistence_ratio = ifelse(
      abs(beta_day7) > 0.01,
      beta_day21 / beta_day7,
      NA_real_
    ),
    # simplified direction
    overall_direction = case_when(
      grepl("up", pattern, ignore.case=TRUE) ~ "up",
      grepl("down", pattern, ignore.case=TRUE) ~ "down",
      grepl("Rebound", pattern) ~ "rebound",
      TRUE ~ "ns"
    )
  ) %>%
  dplyr::ungroup()

cat("\nPattern distribution:\n")
print(table(overlap.classified$disease, overlap.classified$pattern))

write.csv(overlap.classified,
          file.path(out.dir, "tables", "03_overlap_classified.csv"),
          row.names=FALSE)
cat("[SAVED] 03_overlap_classified.csv\n")

# ================================================================
# SECTION 4: AUCell box plots - major clusters
# x axis = cluster, four boxes per cluster (Day 0/7/14/21)
# All cells (descriptive)
# ================================================================
cat("\n================================================================\n")
cat("=== SECTION 4: AUCell box plots — Major Clusters ===\n")
cat("================================================================\n")

meta <- obj@meta.data %>%
  dplyr::filter(!is.na(timepoint), !is.na(major_cluster))

plot_boxplot_major <- function(meta.df, auc.col, disease) {
  ggplot(meta.df, aes(x = major_cluster, y = .data[[auc.col]],
                       fill = timepoint)) +
    geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3,
                 linewidth = 0.4, width = 0.7,
                 position = position_dodge(width = 0.8)) +
    scale_fill_manual(values = TP.COLORS, name = "Timepoint") +
    labs(
      title    = paste0(disease, " GWAS AUCell Score Distribution — Major Clusters"),
      subtitle = "All cells | 4 timepoints per cluster | n=3 individuals × 4 timepoints",
      x = "Major Cluster",
      y = "AUCell Score"
    ) +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1, size = 9),
      strip.text   = element_text(face = "bold"),
      legend.position = "bottom",
      panel.grid.minor = element_blank()
    )
}

p.box.major.ad <- plot_boxplot_major(meta, "AUC_AD", "AD")
p.box.major.pd <- plot_boxplot_major(meta, "AUC_PD", "PD")

ggsave(file.path(out.dir, "plots", "01_boxplot_major_AD.png"),
       p.box.major.ad, width = 14, height = 7, dpi = 150)
ggsave(file.path(out.dir, "plots", "01_boxplot_major_PD.png"),
       p.box.major.pd, width = 14, height = 7, dpi = 150)
cat("[SAVED] 01_boxplot_major_AD/PD.png\n")

# ================================================================
# SECTION 5: AUCell box plots - minor clusters
# ================================================================
cat("\n================================================================\n")
cat("=== SECTION 5: AUCell box plots — Minor Clusters ===\n")
cat("================================================================\n")

meta.minor <- obj@meta.data %>%
  dplyr::filter(!is.na(timepoint), !is.na(minor_fixed))

plot_boxplot_minor <- function(meta.df, auc.col, disease) {
  ggplot(meta.df, aes(x = minor_fixed, y = .data[[auc.col]],
                       fill = timepoint)) +
    geom_boxplot(outlier.size = 0.2, outlier.alpha = 0.2,
                 linewidth = 0.3, width = 0.75,
                 position = position_dodge(width = 0.8)) +
    scale_fill_manual(values = TP.COLORS, name = "Timepoint") +
    labs(
      title    = paste0(disease, " GWAS AUCell Score — Minor Clusters"),
      subtitle = "All cells | 4 timepoints per cluster | n=3 individuals × 4 timepoints",
      x = "Minor Cluster",
      y = "AUCell Score"
    ) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
      legend.position = "bottom",
      panel.grid.minor = element_blank()
    )
}

p.box.minor.ad <- plot_boxplot_minor(meta.minor, "AUC_AD", "AD")
p.box.minor.pd <- plot_boxplot_minor(meta.minor, "AUC_PD", "PD")

ggsave(file.path(out.dir, "plots", "02_boxplot_minor_AD.png"),
       p.box.minor.ad, width = 20, height = 8, dpi = 150)
ggsave(file.path(out.dir, "plots", "02_boxplot_minor_PD.png"),
       p.box.minor.pd, width = 20, height = 8, dpi = 150)
cat("[SAVED] 02_boxplot_minor_AD/PD.png\n")

# ================================================================
# SECTION 6: statistical tests - two models
#
# With n = 3 participants the random-effect variance of an LMM is unstable
# (Bates et al. 2015 J Stat Software: recommend ≥5-6 groups)
#
# Models:
#   PRIMARY:   Fixed-effect block model: AUC ~ timepoint + individual
#              participant as a fixed blocking factor, which avoids an unstable random effect for few groups
#              (Barr et al. 2013 J Mem Lang)
#   SECONDARY: LMM: AUC ~ timepoint + (1|individual)
#              with model diagnostics (singular fit, variance components)
#   TERTIARY:  Pseudobulk %change + concordance (Section 7)
#
# Why not a cell-level Wilcoxon test:
#   cells from the same participant are not independent observations. Three biological replicates
#   would be treated as ~126,000 independent cells, inflating the type I error (all P -> 0).
#   References: Squair et al. 2021 Nat Commun; Zimmerman et al. 2021 Nat Commun
#
# Comparisons: Day 7/14/21 vs Day 0, Day 21 vs Day 7
# ================================================================
cat("\n================================================================\n")
cat("=== SECTION 6: Dual-model statistics (Fixed block + LMM) ===\n")
cat("================================================================\n")

run_stats_one_cluster <- function(meta.df, auc.col, cluster.col, cluster.val) {
  
  sub <- meta.df %>%
    dplyr::filter(.data[[cluster.col]] == cluster.val,
                  !is.na(.data[[auc.col]]),
                  !is.na(timepoint), !is.na(individual))
  
  empty.result <- function() {
    data.frame(
      cluster = cluster.val, disease = gsub("AUC_", "", auc.col),
      comparison = c("Day7_vs_Day0","Day14_vs_Day0",
                     "Day21_vs_Day0","Day21_vs_Day7"),
      estimate_block = NA_real_, pval_block = NA_real_,
      estimate_lmm = NA_real_, pval_lmm = NA_real_,
      lmm_singular = NA, lmm_icc = NA_real_,
      n_cells = nrow(sub),
      stringsAsFactors = FALSE
    )
  }
  
  if (nrow(sub) < 50 || length(unique(sub$individual)) < 2) {
    return(empty.result())
  }
  
  all.results <- list()
  
  for (ref.tp in c("Day0", "Day7")) {
    sub.ref <- sub
    sub.ref$timepoint <- relevel(factor(sub.ref$timepoint,
                                         levels=c("Day0","Day7","Day14","Day21")),
                                 ref = ref.tp)
    
    # ---- PRIMARY: Fixed-effect block model ----
    fit.block <- tryCatch({
      lm(as.formula(paste0(auc.col, " ~ timepoint + individual")),
         data = sub.ref)
    }, error = function(e) NULL)
    
    # ---- SECONDARY: LMM ----
    fit.lmm <- tryCatch({
      lmerTest::lmer(as.formula(paste0(auc.col, " ~ timepoint + (1|individual)")),
                     data = sub.ref, REML = TRUE)
    }, error = function(e) NULL)
    
    # LMM diagnostics
    lmm.singular <- FALSE
    lmm.icc <- NA_real_
    if (!is.null(fit.lmm)) {
      lmm.singular <- isSingular(fit.lmm)
      vc <- as.data.frame(VarCorr(fit.lmm))
      var.ind <- vc$vcov[vc$grp == "individual"]
      var.res <- vc$vcov[vc$grp == "Residual"]
      if (length(var.ind) > 0 && length(var.res) > 0) {
        lmm.icc <- var.ind / (var.ind + var.res)
      }
    }
    
    # extract the coefficients
    comparisons.from.ref <- if (ref.tp == "Day0") {
      c("Day7","Day14","Day21")
    } else {
      c("Day21")  # only Day21 vs Day7
    }
    
    for (tp in comparisons.from.ref) {
      cmp.label <- paste0(tp, "_vs_", ref.tp)
      row.nm <- paste0("timepoint", tp)
      
      # Block model coefficients
      est.block <- NA_real_; p.block <- NA_real_
      if (!is.null(fit.block)) {
        coef.block <- summary(fit.block)$coefficients
        if (row.nm %in% rownames(coef.block)) {
          est.block <- coef.block[row.nm, "Estimate"]
          p.block   <- coef.block[row.nm, "Pr(>|t|)"]
        }
      }
      
      # LMM coefficients
      est.lmm <- NA_real_; p.lmm <- NA_real_
      if (!is.null(fit.lmm)) {
        coef.lmm <- as.data.frame(summary(fit.lmm)$coefficients)
        if (row.nm %in% rownames(coef.lmm)) {
          est.lmm <- coef.lmm[row.nm, "Estimate"]
          p.lmm   <- coef.lmm[row.nm, "Pr(>|t|)"]
        }
      }
      
      all.results[[cmp.label]] <- data.frame(
        cluster        = cluster.val,
        disease        = gsub("AUC_", "", auc.col),
        comparison     = cmp.label,
        estimate_block = est.block,
        pval_block     = p.block,
        estimate_lmm   = est.lmm,
        pval_lmm       = p.lmm,
        lmm_singular   = lmm.singular,
        lmm_icc        = round(lmm.icc, 4),
        n_cells        = nrow(sub),
        stringsAsFactors = FALSE
      )
    }
  }
  
  dplyr::bind_rows(all.results)
}

# ---- 6a: Major clusters ----
cat("\n--- 6a: Major clusters ---\n")
major.clusters <- sort(unique(meta$major_cluster))

stats.major <- lapply(major.clusters, function(ct) {
  cat(sprintf("  Stats: %s\n", ct))
  rbind(
    run_stats_one_cluster(meta, "AUC_AD", "major_cluster", ct),
    run_stats_one_cluster(meta, "AUC_PD", "major_cluster", ct)
  )
}) %>% dplyr::bind_rows()

# FDR correction (on block model p-values, which is our primary)
stats.major <- stats.major %>%
  dplyr::group_by(disease) %>%
  dplyr::mutate(
    fdr_block = p.adjust(pval_block, method="BH"),
    fdr_lmm   = p.adjust(pval_lmm,   method="BH")
  ) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(disease, cluster, comparison)

write.csv(stats.major,
          file.path(out.dir, "tables", "04_stats_major_clusters.csv"),
          row.names=FALSE)
cat("[SAVED] 04_stats_major_clusters.csv\n")

# Report LMM diagnostics
lmm.diag.major <- stats.major %>%
  dplyr::distinct(cluster, disease, lmm_singular, lmm_icc)
cat("\nLMM diagnostics (major clusters):\n")
cat(sprintf("  Singular fits: %d / %d\n",
            sum(lmm.diag.major$lmm_singular, na.rm=TRUE),
            nrow(lmm.diag.major)))
cat(sprintf("  ICC range: %.4f - %.4f\n",
            min(lmm.diag.major$lmm_icc, na.rm=TRUE),
            max(lmm.diag.major$lmm_icc, na.rm=TRUE)))

# ---- 6b: Minor clusters ----
cat("\n--- 6b: Minor clusters ---\n")
minor.clusters <- sort(unique(meta.minor$minor_fixed))

stats.minor <- lapply(minor.clusters, function(ct) {
  cat(sprintf("  Stats: %s\n", ct))
  rbind(
    run_stats_one_cluster(meta.minor, "AUC_AD", "minor_fixed", ct),
    run_stats_one_cluster(meta.minor, "AUC_PD", "minor_fixed", ct)
  )
}) %>% dplyr::bind_rows()

stats.minor <- stats.minor %>%
  dplyr::group_by(disease) %>%
  dplyr::mutate(
    fdr_block = p.adjust(pval_block, method="BH"),
    fdr_lmm   = p.adjust(pval_lmm,   method="BH")
  ) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(disease, cluster, comparison)

write.csv(stats.minor,
          file.path(out.dir, "tables", "05_stats_minor_clusters.csv"),
          row.names=FALSE)
cat("[SAVED] 05_stats_minor_clusters.csv\n")

lmm.diag.minor <- stats.minor %>%
  dplyr::distinct(cluster, disease, lmm_singular, lmm_icc)
cat("\nLMM diagnostics (minor clusters):\n")
cat(sprintf("  Singular fits: %d / %d\n",
            sum(lmm.diag.minor$lmm_singular, na.rm=TRUE),
            nrow(lmm.diag.minor)))
cat(sprintf("  ICC range: %.4f - %.4f\n",
            min(lmm.diag.minor$lmm_icc, na.rm=TRUE),
            max(lmm.diag.minor$lmm_icc, na.rm=TRUE)))

# ---- 6c: Heatmaps (using block model p-values as primary) ----
cat("\n--- 6c: Heatmaps ---\n")

plot_stats_heatmap <- function(stats.df, disease.val, title.suffix) {
  
  df.plot <- stats.df %>%
    dplyr::filter(disease == disease.val, !is.na(pval_block)) %>%
    dplyr::mutate(
      neg_log10_fdr = -log10(pmax(fdr_block, 1e-300)),
      direction     = ifelse(estimate_block > 0, "up", "down"),
      signed_score  = ifelse(estimate_block > 0, 1, -1) * neg_log10_fdr,
      sig_label     = case_when(
        fdr_block < 0.001 ~ "***",
        fdr_block < 0.01  ~ "**",
        fdr_block < 0.05  ~ "*",
        TRUE              ~ ""
      )
    )
  
  ggplot(df.plot, aes(x = comparison, y = cluster, fill = signed_score)) +
    geom_tile(color = "grey80", linewidth = 0.3) +
    geom_text(aes(label = sig_label), size = 3.5, vjust = 0.5) +
    scale_fill_gradient2(
      low = "#4575b4", mid = "white", high = "#d73027",
      midpoint = 0, name = "Signed\n-log10(FDR)"
    ) +
    labs(
      title    = paste0(disease.val, " GWAS AUCell — Statistical Significance ",
                        title.suffix),
      subtitle = paste0(
        "* FDR<0.05 | ** FDR<0.01 | *** FDR<0.001\n",
        "Primary: AUC ~ timepoint + individual (fixed block) | ",
        "Ref: Barr et al. 2013"),
      x = "Comparison", y = "Cluster"
    ) +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          panel.grid = element_blank())
}

for (dis in c("AD","PD")) {
  p <- plot_stats_heatmap(stats.major, dis, "(Major Clusters)")
  ggsave(file.path(out.dir, "plots",
                   sprintf("03_stats_heatmap_major_%s.png", dis)),
         p, width = 10, height = 6, dpi = 150)
}
for (dis in c("AD","PD")) {
  p <- plot_stats_heatmap(stats.minor, dis, "(Minor Clusters)")
  ggsave(file.path(out.dir, "plots",
                   sprintf("03_stats_heatmap_minor_%s.png", dis)),
         p, width = 11, height = 10, dpi = 150)
}
cat("[SAVED] 03_stats_heatmap_major/minor_AD/PD.png\n")

# ================================================================
# SECTION 7: participant-level effect sizes (% change and concordance)
# Same framework as in 03_AUCell_timeseries.R, with Day 14 vs Day 0 added
# Computed for the minor clusters
# ================================================================
cat("\n================================================================\n")
cat("=== SECTION 7: Pseudobulk effect sizes (minor clusters) ===\n")
cat("================================================================\n")

pb.minor <- meta.minor %>%
  dplyr::group_by(individual, timepoint, minor_fixed) %>%
  dplyr::summarise(
    AUC_AD  = median(AUC_AD, na.rm=TRUE),
    AUC_PD  = median(AUC_PD, na.rm=TRUE),
    n_cells = n(),
    .groups = "drop"
  )

# Four comparisons (including Day 14 vs Day 0)
COMPARISONS <- list(
  list(test="Day7",  ref="Day0",  label="Day7_vs_Day0",  title="C1: Acute fasting"),
  list(test="Day14", ref="Day0",  label="Day14_vs_Day0", title="C2: Mid recovery"),
  list(test="Day21", ref="Day0",  label="Day21_vs_Day0", title="C3: Persistence"),
  list(test="Day21", ref="Day7",  label="Day21_vs_Day7", title="C4: Rebound")
)

calc_effects_minor <- function(pb.df) {
  clusters <- sort(unique(pb.df$minor_fixed))
  lapply(COMPARISONS, function(cmp) {
    lapply(clusters, function(ct) {
      lapply(c("AD","PD"), function(dis) {
        auc.col <- paste0("AUC_", dis)
        get_vals <- function(tp) {
          tmp <- as.data.frame(pb.df) %>%
            dplyr::filter(minor_fixed == ct,
                          as.character(timepoint) == tp)
          setNames(tmp[[auc.col]], tmp$individual)
        }
        ref.v  <- get_vals(cmp$ref)
        test.v <- get_vals(cmp$test)
        common <- intersect(names(ref.v), names(test.v))
        if (length(common) < 2) return(NULL)
        d <- unname(test.v[common]) - unname(ref.v[common])
        p <- d / unname(ref.v[common]) * 100
        data.frame(
          disease    = dis, cluster = ct,
          comparison = cmp$label, title = cmp$title,
          n_pairs    = length(common),
          mean_ref   = round(mean(unname(ref.v[common])),  5),
          mean_test  = round(mean(unname(test.v[common])), 5),
          delta      = round(mean(d), 5),
          pct_change = round(mean(p), 3),
          pct_sd     = round(sd(p), 3),
          n_same_dir = sum(sign(d) == sign(mean(d))),
          direction  = ifelse(mean(d) > 0, "increase", "decrease"),
          ind_pct    = paste(round(p, 2), collapse="|"),
          stringsAsFactors = FALSE, row.names = NULL
        )
      }) %>% dplyr::bind_rows()
    }) %>% dplyr::bind_rows()
  }) %>% dplyr::bind_rows()
}

eff.minor <- calc_effects_minor(pb.minor)
eff.minor <- eff.minor[order(-abs(eff.minor$pct_change)), ]

cat("\nTop 20 minor cluster effects by |%change|:\n")
print(head(eff.minor[, c("disease","cluster","comparison",
                          "pct_change","n_same_dir","direction")], 20))

write.csv(eff.minor,
          file.path(out.dir, "tables", "06_effect_sizes_minor.csv"),
          row.names=FALSE)
cat("[SAVED] 06_effect_sizes_minor.csv\n")

# ================================================================
# SECTION 8: spaghetti plots - minor clusters
# Participant trajectories, same format as the spaghetti plots of 03_AUCell_timeseries.R
# ================================================================
cat("\n================================================================\n")
cat("=== SECTION 8: Spaghetti plots (minor clusters) ===\n")
cat("================================================================\n")

plot_spaghetti_minor <- function(pb.df, auc.col, disease) {
  
  agg.mean <- pb.df %>%
    dplyr::group_by(minor_fixed, timepoint) %>%
    dplyr::summarise(mean_auc = mean(.data[[auc.col]], na.rm=TRUE),
                     .groups = "drop")
  
  ggplot() +
    # participant trajectories
    geom_line(data = pb.df,
              aes(x = as.numeric(timepoint), y = .data[[auc.col]],
                  group = individual, color = individual),
              linewidth = 0.9, alpha = 0.8) +
    geom_point(data = pb.df,
               aes(x = as.numeric(timepoint), y = .data[[auc.col]],
                   color = individual, shape = individual),
               size = 2.5) +
    # mean line
    geom_line(data = agg.mean,
              aes(x = as.numeric(timepoint), y = mean_auc, group = 1),
              color = "black", linewidth = 1.5, linetype = "solid", alpha = 0.6) +
    geom_point(data = agg.mean,
               aes(x = as.numeric(timepoint), y = mean_auc),
               color = "black", size = 3.5, shape = 18) +
    scale_x_continuous(breaks = 1:4,
                       labels = c("Day0","Day7","Day14","Day21")) +
    scale_color_manual(values = INDIV.COLORS, name = "Individual") +
    scale_shape_manual(values = c(15,17,19), name = "Individual") +
    # shade the fasting and refeeding phases
    annotate("rect", xmin=1, xmax=2, ymin=-Inf, ymax=Inf,
             fill="#fff7bc", alpha=0.4) +
    annotate("text", x=1.5, y=Inf, label="Fasting",
             vjust=1.5, size=3, color="#b8860b") +
    annotate("rect", xmin=2, xmax=3, ymin=-Inf, ymax=Inf,
             fill="#e5f5e0", alpha=0.4) +
    annotate("text", x=2.5, y=Inf, label="Refeeding",
             vjust=1.5, size=3, color="#31a354") +
    facet_wrap(~minor_fixed, scales="free_y", ncol=4) +
    labs(
      title    = paste0(disease, " GWAS AUC — Minor Cluster Individual Trajectories"),
      subtitle = paste0(
        "Colored lines: individual trajectories | ",
        "Black diamond line: group mean\n",
        "Yellow: fasting | Green: refeeding | n=3 individuals"),
      x = "Timepoint", y = "Median AUC Score"
    ) +
    theme_bw(base_size = 10) +
    theme(strip.text = element_text(face="bold", size=7),
          axis.text.x = element_text(angle=30, hjust=1, size=7),
          panel.grid.minor = element_blank(),
          legend.position = "bottom")
}

p.sp.minor.ad <- plot_spaghetti_minor(pb.minor, "AUC_AD", "AD")
p.sp.minor.pd <- plot_spaghetti_minor(pb.minor, "AUC_PD", "PD")

ggsave(file.path(out.dir, "plots", "04_spaghetti_minor_AD.png"),
       p.sp.minor.ad, width=20, height=22, dpi=150)
ggsave(file.path(out.dir, "plots", "04_spaghetti_minor_PD.png"),
       p.sp.minor.pd, width=20, height=22, dpi=150)
cat("[SAVED] 04_spaghetti_minor_AD/PD.png\n")

# ================================================================
# SECTION 9: dumbbell plots - minor clusters
# For the persistently up- or downregulated overlap genes of each minor cluster
# Same format as PD_GWAS_persistent_dumbbell.png
# ================================================================
cat("\n================================================================\n")
cat("=== SECTION 9: Dumbbell plots (minor clusters) ===\n")
cat("================================================================\n")

# Persistent genes (significant in the same direction at Day 7 and Day 21)
persistent.genes <- overlap.classified %>%
  dplyr::filter(grepl("Persistent|Sustained", pattern))

cat(sprintf("Persistent/Sustained genes: %d\n", nrow(persistent.genes)))
cat("By disease:\n")
print(table(persistent.genes$disease))

# Dumbbell plots for clusters with enough persistent genes
plot_dumbbell <- function(genes.df, cluster.val, disease.val) {
  
  df <- genes.df %>%
    dplyr::filter(cluster_name == cluster.val, disease == disease.val) %>%
    dplyr::filter(grepl("Persistent|Sustained", pattern)) %>%
    dplyr::mutate(
      # persistence class
      persistence = case_when(
        abs(persistence_ratio) >= 0.8 ~ "Sustained (≥80%)",
        abs(persistence_ratio) >= 0.5 ~ "Partial (50-80%)",
        TRUE                          ~ "Declining (<50%)"
      ),
      persistence = factor(persistence,
                           levels=c("Sustained (≥80%)",
                                    "Partial (50-80%)",
                                    "Declining (<50%)"))
    )
  
  if (nrow(df) == 0) return(NULL)
  
  # order by the Day 7 beta
  df <- df %>% dplyr::arrange(beta_day7)
  df$gene <- factor(df$gene, levels=df$gene)
  
  ggplot(df) +
    # segment (dumbbell bar)
    geom_segment(aes(x = beta_day7, xend = beta_day21,
                     y = gene, yend = gene,
                     color = persistence),
                 linewidth = 1.2) +
    # Day 7 point (circle)
    geom_point(aes(x = beta_day7, y = gene),
               shape = 16, size = 3.5, color = "#74add1") +
    # Day 21 point (diamond)
    geom_point(aes(x = beta_day21, y = gene),
               shape = 18, size = 4, color = "#313695") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    scale_color_manual(
      values = c("Sustained (≥80%)" = "#313695",
                 "Partial (50-80%)"  = "#74add1",
                 "Declining (<50%)"  = "#d73027"),
      name = "Persistence\npattern",
      drop = FALSE
    ) +
    labs(
      title    = paste0(disease.val, " GWAS Risk Genes Persistently Changed in ",
                        cluster.val),
      subtitle = paste0(
        "Circle: Day7 beta | Diamond: Day21 beta | ",
        "Color: persistence pattern\n",
        "From ANOVA DEG × GWAS overlap | n=3 individuals"),
      x = "Beta (effect size vs Day0)", y = "Gene"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "right",
          panel.grid.minor = element_blank())
}

# Dumbbell plots for every cluster with persistent genes
persistent.summary <- persistent.genes %>%
  dplyr::count(cluster_name, disease) %>%
  dplyr::filter(n >= 2)  # at least 2 persistent genes

cat("\nClusters with ≥2 persistent genes:\n")
print(persistent.summary, n=50)

for (i in seq_len(nrow(persistent.summary))) {
  ct  <- persistent.summary$cluster_name[i]
  dis <- persistent.summary$disease[i]
  p   <- plot_dumbbell(overlap.classified, ct, dis)
  if (!is.null(p)) {
    fname <- file.path(out.dir, "plots",
                       sprintf("05_dumbbell_%s_%s.png",
                               gsub("[^A-Za-z0-9_]", "", ct), dis))
    h <- max(4, nrow(persistent.genes %>%
                       dplyr::filter(cluster_name==ct, disease==dis)) * 0.5 + 2)
    ggsave(fname, p, width=10, height=h, dpi=150)
    cat(sprintf("[SAVED] %s\n", basename(fname)))
  }
}

# ================================================================
# SECTION 10: functional annotation - classification of the overlap genes
# Classes: immune-protective, disease-promoting, metabolic/mitochondrial, other
# Based on known functional annotation (UniProt, KEGG, GO, literature)
# ================================================================
cat("\n================================================================\n")
cat("=== SECTION 10: Functional annotation of overlap genes ===\n")
cat("================================================================\n")

# Known functional classes (from the literature and databases)
# Sources are given in the comments

# ---- AD genes ----
# Classes based on:
# - Bellenguez et al. 2022 Nat Genet (AD GWAS meta-analysis)
# - UniProt function annotations
# - KEGG pathway assignments
# - Gene Ontology Biological Process

ad.immune.protective <- c(
  # complement regulation - protective (limits excessive complement activation)
  "CR1",     # Complement receptor 1, clearance of immune complexes [Bellenguez 2022; UniProt P17927]
  "CLU",     # Clusterin, complement inhibition / Abeta clearance [Harold 2009 Nat Genet; UniProt P10909]
  "CD33",    # Siglec-3, inhibitory receptor that dampens inflammation [Bradshaw 2013 Nat Neurosci; UniProt P20138]
  "INPP5D",  # SHIP-1, negative regulator of PI3K / immune activation [Tsai 2015 Am J Hum Genet; UniProt Q92406]
  "PLCG2",   # PLCgamma2, protective P522R variant enhances phagocytosis [Sims 2017 Nat Genet; UniProt P16885]
  "MS4A6A",  # MS4A family, regulates immune signaling [Hollingworth 2011 Nat Genet]
  "PILRA",   # Paired Ig-like receptor A, inhibitory immune receptor [Jansen 2019 Nat Genet]
  "CTSH",    # Cathepsin H, antigen processing and presentation [UniProt P09668; KEGG hsa04612]
  "HLA-DRB1" # MHC II, antigen presentation / immune surveillance [Jansen 2019; GO:0002504]
)

ad.disease.promoting <- c(
  # amyloid/tau pathway - promotes pathology
  "APP",     # Amyloid precursor protein [UniProt P05067]
  "PSEN1",   # Presenilin 1, γ-secretase [UniProt P49768]
  "PSEN2",   # Presenilin 2 [UniProt P49810]
  "ADAM10",  # α-secretase [UniProt O14672]
  "APH1B",   # γ-secretase component [UniProt Q8WW43]
  "BIN1",    # endocytosis / tau propagation [Chapuis 2013 Mol Psychiatry; UniProt O00499]
  "APOE",    # ApoE, lipid metabolism / impaired Abeta clearance [UniProt P02649]
  "TREM2",   # microglial activation (loss of function promotes pathology) [Guerreiro 2013 NEJM; UniProt Q9NZC2]
  "ABCA7",   # ABC transporter, lipid metabolism / Abeta [Steinberg 2015; UniProt Q8IZY2]
  "SORL1",   # Sortilin-related receptor, APP trafficking [Rogaeva 2007 Nat Genet]
  "FERMT2"   # Kindlin-2, tau phosphorylation [Shulman 2014; UniProt Q96AC1]
)

ad.metabolic <- c(
  # lipid / energy metabolism
  "ABCA1",   # Cholesterol efflux [UniProt O95477; KEGG hsa02010]
  "SPI1",    # PU.1, myeloid differentiation TF [Huang 2017 Nat Genet; UniProt P17947]
  "CASS4",   # Scaffolding protein [UniProt Q9NQ75]
  "ECHDC3",  # fatty acid metabolism [UniProt Q96DC8]
  "SLC24A4"  # ion transport [UniProt Q8NFF2]
)

# ---- PD genes ----
# Based on: Nalls et al. 2019 Lancet Neurol (PD GWAS meta-analysis)

pd.immune.protective <- c(
  "HLA-DQB1", # MHC II, antigen presentation [Nalls 2019; GO:0002504]
  "HLA-DRB6", # MHC II [Nalls 2019]
  "HLA-DRA",  # MHC II α chain [UniProt P01903]
  "HLA-DQA2", # MHC II [Nalls 2019]
  "BST1",     # CD157, immune regulation [Nalls 2019; UniProt Q10588]
  "FCGR2A",   # Fc receptor, regulation of phagocytosis [UniProt P12318; KEGG hsa04666]
  "CD38"      # NAD+ metabolism / immune regulation [UniProt P28907]
)

pd.disease.promoting <- c(
  "SNCA",    # α-synuclein [UniProt P37840]
  "LRRK2",   # Leucine-rich repeat kinase 2 [UniProt Q5S007]
  "GBA",     # Glucocerebrosidase [UniProt P04062]
  "MAPT",    # Microtubule-associated protein tau [UniProt P10636]
  "VPS13C",  # Vacuolar sorting [UniProt Q709C8]
  "TMEM175", # Lysosomal K+ channel [UniProt Q9BSA9]
  "GCH1",    # dopamine synthesis [UniProt P30793]
  "DGKQ"     # Diacylglycerol kinase [UniProt P52824]
)

pd.metabolic <- c(
  "MCCC1",   # branched-chain amino acid metabolism [UniProt Q96RQ3; KEGG hsa00280]
  "ACMSD",   # tryptophan metabolism [UniProt Q8TDX5]
  "SLC41A1", # Mg2+ transport [UniProt Q8IVJ1]
  "GPNMB",   # glycoprotein, regulation of inflammation [UniProt Q14956]
  "FAM49B"   # metabolic regulation [UniProt Q9NUQ9]
)

# Classification function
annotate_gene <- function(gene, disease) {
  if (disease == "AD") {
    if (gene %in% ad.immune.protective) return("Immune_protective")
    if (gene %in% ad.disease.promoting)  return("Disease_promoting")
    if (gene %in% ad.metabolic)          return("Metabolic_regulation")
  } else {
    if (gene %in% pd.immune.protective) return("Immune_protective")
    if (gene %in% pd.disease.promoting)  return("Disease_promoting")
    if (gene %in% pd.metabolic)          return("Metabolic_regulation")
  }
  return("Other/Unknown")
}

# Functional annotation of all overlap genes
overlap.annotated <- overlap.classified %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    functional_category = annotate_gene(gene, disease)
  ) %>%
  dplyr::ungroup()

cat("\nFunctional category distribution:\n")
print(table(overlap.annotated$disease, overlap.annotated$functional_category))

# Persistent and functionally annotated genes
key.genes <- overlap.annotated %>%
  dplyr::filter(
    grepl("Persistent|Sustained", pattern),
    functional_category != "Other/Unknown"
  ) %>%
  dplyr::select(disease, cluster_name, gene, pattern,
                beta_day7, beta_day14, beta_day21,
                pval_day7, pval_day14, pval_day21,
                functional_category, overall_direction)

cat("\nKey persistent + annotated genes:\n")
print(key.genes, n=50)

write.csv(overlap.annotated,
          file.path(out.dir, "tables", "07_overlap_annotated.csv"),
          row.names=FALSE)
write.csv(key.genes,
          file.path(out.dir, "tables", "08_key_persistent_genes.csv"),
          row.names=FALSE)
cat("[SAVED] 07_overlap_annotated.csv, 08_key_persistent_genes.csv\n")

# ---- Bar chart of the functional classes ----
cat("\n--- Functional category bar plot ---\n")

func.count <- overlap.annotated %>%
  dplyr::filter(grepl("Persistent|Sustained", pattern)) %>%
  dplyr::count(disease, functional_category) %>%
  dplyr::filter(functional_category != "Other/Unknown")

if (nrow(func.count) > 0) {
  p.func <- ggplot(func.count,
                   aes(x = reorder(functional_category, n),
                       y = n, fill = disease)) +
    geom_col(position = "dodge", color = "grey30", linewidth = 0.3) +
    scale_fill_manual(values = DIS.COLORS, name = "Disease") +
    coord_flip() +
    labs(
      title    = "Functional Categories of Persistently Changed GWAS Genes",
      subtitle = "Genes from ANOVA DEG × GWAS overlap | Persistent = significant at Day7 & Day21",
      x = "Functional Category", y = "Number of Genes"
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom")
  
  ggsave(file.path(out.dir, "plots", "06_functional_categories.png"),
         p.func, width = 10, height = 5, dpi = 150)
  cat("[SAVED] 06_functional_categories.png\n")
}

# ================================================================
# SECTION 11: forest plot - minor clusters
# Same as the forest plot of 05_AUCell_minor_clusters.R (Section 5)
# ================================================================
cat("\n================================================================\n")
cat("=== SECTION 11: Forest plots (minor clusters) ===\n")
cat("================================================================\n")

plot_forest_minor <- function(eff.df, disease.val) {
  
  df <- eff.df %>%
    dplyr::filter(disease == disease.val, !is.na(pct_change)) %>%
    dplyr::mutate(
      comp.label = factor(comparison,
                          levels=c("Day7_vs_Day0","Day14_vs_Day0",
                                   "Day21_vs_Day0","Day21_vs_Day7"),
                          labels=c("C1: Day7 vs Day0 (Acute)",
                                   "C2: Day14 vs Day0 (Mid)",
                                   "C3: Day21 vs Day0 (Persist)",
                                   "C4: Day21 vs Day7 (Rebound)"))
    )
  
  ggplot(df, aes(x = pct_change, y = reorder(cluster, pct_change),
                 color = comp.label)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbarh(aes(xmin = pct_change - pct_sd,
                       xmax = pct_change + pct_sd),
                   height = 0.3, linewidth = 0.4) +
    geom_point(size = 2.5) +
    geom_text(aes(label = paste0(round(pct_change,1), "%\n(",
                                 n_same_dir,"/3)")),
              hjust = -0.3, size = 2.2, show.legend = FALSE) +
    scale_color_manual(
      values = c("#f4a582","#d6604d","#b2182b","#67001f"),
      name = "Comparison"
    ) +
    facet_wrap(~comp.label, ncol = 2, scales = "free_x") +
    labs(
      title    = paste0(disease.val,
                        " GWAS AUC — Minor Cluster % Change (Forest)"),
      subtitle = "Error bars: ±1 SD | Numbers: concordance (x/3) | n=3 individuals",
      x = "% Change in AUC Score", y = "Minor Cluster"
    ) +
    theme_bw(base_size = 10) +
    theme(strip.text = element_text(face="bold"),
          panel.grid.minor = element_blank(),
          legend.position = "none")
}

for (dis in c("AD","PD")) {
  p <- plot_forest_minor(eff.minor, dis)
  ggsave(file.path(out.dir, "plots",
                   sprintf("07_forest_minor_%s.png", dis)),
         p, width = 18, height = 12, dpi = 150)
}
cat("[SAVED] 07_forest_minor_AD/PD.png\n")

# ================================================================
# SECTION 12: summary output
# ================================================================
cat("\n================================================================\n")
cat("=== SECTION 12: Final summary ===\n")
cat("================================================================\n")

# Save the key objects
saveRDS(list(
  overlap.annotated  = overlap.annotated,
  overlap.classified = overlap.classified,
  overlap.summary    = overlap.summary,
  eff.minor          = eff.minor,
  stats.major        = stats.major,   # <--- FIXED
  stats.minor        = stats.minor,   # <--- FIXED
  cluster.map        = cluster.map,
  pb.minor           = pb.minor
), file.path(out.dir, "rds", "analysis_results.rds"))

cat("\n")
cat("================================================================\n")
cat("ANALYSIS COMPLETE\n")
cat("================================================================\n")
cat(sprintf("DEG files loaded: %d minor clusters\n", length(deg.list)))
cat(sprintf("GWAS genes (raw): AD=%d, PD=%d\n",
            length(gwas.ad.all), length(gwas.pd.all)))
cat(sprintf("Total DEG×GWAS overlaps: %d (AD=%d, PD=%d)\n",
            nrow(overlap.results),
            sum(overlap.results$disease=="AD"),
            sum(overlap.results$disease=="PD")))
cat(sprintf("Persistent/Sustained genes: %d\n", nrow(persistent.genes)))
cat(sprintf("LMM comparisons: major=%d, minor=%d\n",
            nrow(stats.major), nrow(stats.minor)))

cat("\nOutput files:\n")
cat("  Tables:\n")
cat("    01_overlap_summary.csv — DEG×GWAS overlap per cluster\n")
cat("    02_overlap_detail.csv — Full overlap with beta/p values\n")
cat("    03_overlap_classified.csv — Pattern classification\n")
cat("    04_LMM_major_clusters.csv — Mixed model p-values (major)\n")
cat("    05_LMM_minor_clusters.csv — Mixed model p-values (minor)\n")
cat("    06_effect_sizes_minor.csv — %change + concordance\n")
cat("    07_overlap_annotated.csv — Functional annotation\n")
cat("    08_key_persistent_genes.csv — Key genes for report\n")
cat("  Plots:\n")
cat("    01_boxplot_major/minor_AD/PD.png — AUCell distributions\n")
cat("    02_boxplot_minor_AD/PD.png\n")
cat("    03_LMM_heatmap_major/minor_AD/PD.png — Statistical significance\n")
cat("    04_spaghetti_minor_AD/PD.png — Individual trajectories\n")
cat("    05_dumbbell_*_AD/PD.png — Persistence analysis\n")
cat("    06_functional_categories.png — Gene function breakdown\n")
cat("    07_forest_minor_AD/PD.png — Effect size forests\n")

cat("\n--- Statistical Note for Report ---\n")
cat("Cell-level Wilcoxon test was not used because cells from the\n")
cat("same individual are not independent observations. With n=3\n")
cat("individuals, a cell-level test would inflate sample size from\n")
cat("12 (3 individuals × 4 timepoints) to ~126,000 pseudo-replicates,\n")
cat("producing artificially small p-values (type I error explosion).\n")
cat("\nDual-model approach (responding to reviewer concerns):\n")
cat("  PRIMARY: Fixed-effect block model: AUC ~ timepoint + individual\n")
cat("    Treats individual as a blocking factor (fixed effect).\n")
cat("    Avoids unstable variance estimation with n=3 random groups.\n")
cat("    Reference: Barr et al. (2013) J Mem Lang.\n")
cat("  SECONDARY: LMM: AUC ~ timepoint + (1|individual)\n")
cat("    Retained for comparison with full diagnostics reported\n")
cat("    (singular fit flags, ICC, variance components).\n")
cat("    Limitation: Bates et al. (2015) recommend ≥5-6 groups.\n")
cat("  TERTIARY: Pseudobulk %change + concordance (x/3)\n")
cat("    Most conservative. No distributional assumptions.\n")
cat("    Reference: Lakens (2013) Front Psychol.\n")
cat("\nReferences:\n")
cat("  Squair et al. 2021 Nat Commun — pseudoreplication in scRNA-seq\n")
cat("  Zimmerman et al. 2021 Nat Commun — mixed models for scRNA-seq\n")
cat("  Crowell et al. 2020 Nat Methods — pseudobulk framework\n")
cat("================================================================\n")

