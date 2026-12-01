# ================================================================
# Bigu scRNA-seq - 03_AUCell_timeseries.R
#
# AUCell scoring of the refined AD and PD GWAS gene sets in every cell, followed by descriptive
# summaries for three comparisons:
#   1. Day 7  vs Day 0  - end of the fasting phase
#   2. Day 21 vs Day 0  - persistence at the end of recovery
#   3. Day 21 vs Day 7  - reversal after refeeding
#
# Summaries in this script:
#   - unit of analysis: participant (n = 3, participant-level summaries)
#   - effect sizes: Hedges' g with 95% bootstrap CI (B = 1000), then absolute and relative change
#   - no P values are computed here (with n = 3, a paired rank test cannot fall below P = 0.25)
#
# References:
#   - Aibar et al. (2017) Nature Methods — AUCell
#   - Lakens (2013) Front Psychol — effect size for small n
#   - Lun et al. (2016) Genome Biol — pseudobulk principle
#   - Hollander & Wolfe (1999) — nonparametric stats, n=3 limits
# ================================================================

# ---- Paths ----
base.dir  <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
gs.dir    <- file.path(base.dir, "02_geneset_refinement")
out.dir   <- file.path(base.dir, "03_AUCell_timeseries")
rds.file  <- file.path(base.dir, "rename.rds")

for (d in file.path(out.dir, c("plots", "tables", "rds"))) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  if (!dir.exists(d)) stop("Cannot create output folder: ", d)
}

for (p in c("AUCell", "GSEABase")) {
  if (!requireNamespace(p, quietly = TRUE))
    stop("Package ", p, " is required; install it with BiocManager::install(\"", p, "\")")
}

library(Seurat)
library(AUCell)
library(GSEABase)
library(Matrix)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(ggrepel)
# Avoid the select() conflict between AnnotationDbi and dplyr
select    <- dplyr::select
filter    <- dplyr::filter
rename    <- dplyr::rename
mutate    <- dplyr::mutate
summarise <- dplyr::summarise
set.seed(42)

# Global colors
TP.COLORS <- c("Day0"="#2166ac", "Day7"="#f4a582",
               "Day14"="#d6604d", "Day21"="#b2182b")
DIS.COLORS <- c("AD"="#d73027", "PD"="#4575b4")

# ================================================================
# SECTION 1: load the object and metadata
# ================================================================
cat("=== [1] Loading object ===\n")
obj <- readRDS(rds.file)
obj$individual <- toupper(substr(obj$sampleinf, 1, 2))
obj$timepoint  <- factor(obj$stim,
                         levels=c("Day0","Day7","Day14","Day21"))

cat("Cells:", ncol(obj), "\n")
print(table(obj$individual, obj$timepoint))

# ================================================================
# SECTION 2: load the refined gene sets and run AUCell
# ================================================================
cat("\n=== [2] AUCell scoring ===\n")

gs.ad <- readRDS(file.path(gs.dir, "geneset_AD_PBMC_refined.rds"))
gs.pd <- readRDS(file.path(gs.dir, "geneset_PD_PBMC_refined.rds"))
cat(sprintf("AD gene set: %d | PD gene set: %d\n",
            length(gs.ad), length(gs.pd)))

DefaultAssay(obj) <- "RNA"
expr.mat <- GetAssayData(obj, layer="counts")

geneSets <- GeneSetCollection(list(
  GeneSet(gs.ad, setName="AD_GWAS"),
  GeneSet(gs.pd, setName="PD_GWAS")
))

# AUCell is run in consecutive blocks of 5,000 cells. Ranking one cell uses only that cell's
# counts, and ties are broken with the random-number stream in cell order (set.seed(42) above),
# so the blocks give exactly the same AUC values as a single AUCell_buildRankings() call on all
# cells, without holding the full gene x cell ranking matrix (about 13 GB) in memory.
# aucMaxRank is 5% of the number of genes, as in the single-call form.
auc.cache <- file.path(out.dir, "rds", "cells_AUC.rds")
if (file.exists(auc.cache)) {
  cat("Loading cached AUC...\n")
  auc.mat <- readRDS(auc.cache)
} else {
  block.size <- 5000
  starts <- seq(1, ncol(expr.mat), by = block.size)
  auc.list <- vector("list", length(starts))
  cat(sprintf("AUCell in %d blocks of up to %d cells...\n", length(starts), block.size))
  for (b in seq_along(starts)) {
    idx <- starts[b]:min(starts[b] + block.size - 1, ncol(expr.mat))
    rk <- AUCell_buildRankings(expr.mat[, idx, drop = FALSE], plotStats = FALSE, verbose = FALSE)
    auc.list[[b]] <- getAUC(AUCell_calcAUC(geneSets, rk, aucMaxRank = nrow(expr.mat) * 0.05,
                                           verbose = FALSE))
    rm(rk)
    if (b %% 5 == 0 || b == length(starts)) cat(sprintf("  block %d / %d done\n", b, length(starts)))
  }
  auc.mat <- do.call(cbind, auc.list)
  rm(auc.list); invisible(gc())
  if (!identical(colnames(auc.mat), colnames(expr.mat))) stop("AUC matrix columns do not match the cells")
  saveRDS(auc.mat, auc.cache)
}
obj$AUC_AD <- as.numeric(auc.mat["AD_GWAS", colnames(obj)])
obj$AUC_PD <- as.numeric(auc.mat["PD_GWAS", colnames(obj)])

saveRDS(obj, file.path(out.dir, "rds", "biggu_AUCell_scored.rds"))
cat("[SAVED] biggu_AUCell_scored.rds\n")

# ================================================================
# SECTION 3: participant-level (pseudobulk) aggregation
# individual × timepoint × major_cluster → median AUC
# ================================================================
cat("\n=== [3] Pseudobulk aggregation ===\n")

meta <- obj@meta.data %>%
  filter(!is.na(timepoint), !is.na(major_cluster))

pb <- meta %>%
  group_by(individual, timepoint, major_cluster) %>%
  summarise(
    AUC_AD  = median(AUC_AD, na.rm=TRUE),
    AUC_PD  = median(AUC_PD, na.rm=TRUE),
    n_cells = n(),
    .groups = "drop"
  ) %>%
  filter(n_cells >= 20)

write.csv(pb, file.path(out.dir, "tables", "pseudobulk_AUC.csv"),
          row.names=FALSE)
cat("Pseudobulk rows:", nrow(pb), "\n")

# ================================================================
# SECTION 4: effect sizes for the three comparisons
#
# Comparisons:
#   C1: Day 7  vs Day 0  - end of the fasting phase
#   C2: Day 21 vs Day 0  - persistence
#   C3: Day 21 vs Day 7  - reversal after refeeding
#
# Statistic: Hedges' g (Cohen's d with small-sample correction)
# Uncertainty: bootstrap 95% CI (B = 1000)
# ================================================================
cat("\n=== [4] Effect size calculation (three comparisons) ===\n")

# Hedges' g, robust to degenerate input
hedges.g <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  n1 <- length(x); n2 <- length(y)
  if (n1 < 2 || n2 < 2) return(NA_real_)
  v1 <- var(x); v2 <- var(y)
  if (is.na(v1) || is.na(v2)) return(NA_real_)
  pool.sd <- sqrt(((n1-1)*v1 + (n2-1)*v2) / (n1+n2-2))
  if (!is.finite(pool.sd) || pool.sd == 0) return(NA_real_)
  d <- (mean(x) - mean(y)) / pool.sd
  J <- 1 - 3 / (4*(n1+n2-2) - 1)
  g <- d * J
  if (!is.finite(g)) return(NA_real_)
  return(g)
}

# Bootstrap CI, robust to degenerate input
boot.ci <- function(x, y, B=1000) {
  obs <- hedges.g(x, y)
  if (is.na(obs)) return(c(lower=NA_real_, upper=NA_real_))
  
  boot.stats <- tryCatch({
    replicate(B, {
      x.b <- sample(x, replace=TRUE)
      y.b <- sample(y, replace=TRUE)
      hedges.g(x.b, y.b)
    })
  }, error=function(e) return(rep(NA_real_, B)))
  
  boot.stats <- boot.stats[is.finite(boot.stats)]
  if (length(boot.stats) < 10) {
    return(c(lower=NA_real_, upper=NA_real_))
  }
  
  qi <- quantile(boot.stats, c(0.025, 0.975), na.rm=TRUE)
  c(lower=qi[1], upper=qi[2])
}

# Comparison definitions
COMPARISONS <- list(
  list(test="Day7",  ref="Day0",  label="Day7_vs_Day0",
       question="Acute fasting effect"),
  list(test="Day21", ref="Day0",  label="Day21_vs_Day0",
       question="Long-term persistence"),
  list(test="Day21", ref="Day7",  label="Day21_vs_Day7",
       question="Post-refeeding rebound")
)

cell.types <- sort(unique(pb$major_cluster))
diseases   <- c("AD", "PD")
# Bind the dplyr verbs explicitly; AnnotationDbi (attached with GSEABase) also exports select()
select    <- dplyr::select
filter    <- dplyr::filter
rename    <- dplyr::rename
mutate    <- dplyr::mutate
summarise <- dplyr::summarise
arrange   <- dplyr::arrange

# get.vals() written without select()
get.vals <- function(tp) {
  tmp <- pb[pb$major_cluster == ct & pb$timepoint == tp, ]
  tmp <- tmp[order(tmp$individual), ]
  data.frame(
    individual = tmp$individual,
    val        = tmp[[auc.col]],
    stringsAsFactors = FALSE
  )
}
# effect.results computed with base R to avoid the conflicts
effect.results <- lapply(COMPARISONS, function(cmp) {
  lapply(cell.types, function(ct) {
    lapply(diseases, function(dis) {
      
      auc.col <- paste0("AUC_", dis)
      
      # base R only, no dplyr::select
      get.paired <- function(tp) {
        rows <- pb$major_cluster == ct & as.character(pb$timepoint) == tp
        tmp  <- as.data.frame(pb)[rows, c("individual", auc.col)]
        colnames(tmp) <- c("individual", "val")
        tmp$val <- as.numeric(tmp$val)
        tmp[order(tmp$individual), ]
      }
      
      ref.df  <- get.paired(cmp$ref)
      test.df <- get.paired(cmp$test)
      common  <- intersect(ref.df$individual, test.df$individual)
      
      if (length(common) < 2) {
        return(data.frame(
          disease=dis, cell_type=ct,
          comparison=cmp$label, question=cmp$question,
          ref_tp=cmp$ref, test_tp=cmp$test,
          n_pairs=length(common),
          mean_ref=NA_real_, mean_test=NA_real_,
          hedges_g=NA_real_, ci_lower=NA_real_, ci_upper=NA_real_,
          direction=NA_character_, magnitude=NA_character_,
          stringsAsFactors=FALSE, row.names=NULL
        ))
      }
      
      ref.v  <- ref.df[ref.df$individual  %in% common, "val"]
      test.v <- test.df[test.df$individual %in% common, "val"]
      
      g  <- hedges.g(test.v, ref.v)
      ci <- boot.ci(test.v, ref.v, B=1000)
      
      # drop the names of ci to avoid row-name problems
      ci.lower <- unname(ci[1])
      ci.upper <- unname(ci[2])
      
      mag <- if (is.na(g))       "NA" else
        if (abs(g) < 0.2)   "negligible" else
          if (abs(g) < 0.5)   "small" else
            if (abs(g) < 0.8)   "medium" else "large"
      
      data.frame(
        disease    = dis,
        cell_type  = ct,
        comparison = cmp$label,
        question   = cmp$question,
        ref_tp     = cmp$ref,
        test_tp    = cmp$test,
        n_pairs    = length(common),
        mean_ref   = round(mean(ref.v),  6),
        mean_test  = round(mean(test.v), 6),
        hedges_g   = round(g,            4),
        ci_lower   = round(ci.lower,     4),
        ci_upper   = round(ci.upper,     4),
        direction  = ifelse(!is.na(g),
                            ifelse(g > 0, "increase", "decrease"),
                            NA_character_),
        magnitude  = mag,
        stringsAsFactors = FALSE,
        row.names  = NULL
      )
    }) %>% dplyr::bind_rows()
  }) %>% dplyr::bind_rows()
}) %>% dplyr::bind_rows()

effect.results <- effect.results[order(-abs(effect.results$hedges_g)), ]

cat("\nTop 15 effects:\n")
print(head(effect.results[, c("disease","cell_type","comparison",
                              "hedges_g","ci_lower","ci_upper",
                              "direction","magnitude")], 15))

write.csv(effect.results,
          file.path(out.dir, "tables", "effect_sizes_all_comparisons.csv"),
          row.names=FALSE)
# Second summary: absolute and relative change instead of Hedges' g
effect.results2 <- lapply(COMPARISONS, function(cmp) {
  lapply(cell.types, function(ct) {
    lapply(diseases, function(dis) {
      
      auc.col <- paste0("AUC_", dis)
      
      get.paired <- function(tp) {
        rows <- pb$major_cluster == ct &
          as.character(pb$timepoint) == tp
        tmp  <- as.data.frame(pb)[rows, c("individual", auc.col)]
        colnames(tmp) <- c("individual", "val")
        tmp$val <- as.numeric(tmp$val)
        tmp[order(tmp$individual), ]
      }
      
      ref.df  <- get.paired(cmp$ref)
      test.df <- get.paired(cmp$test)
      common  <- intersect(ref.df$individual, test.df$individual)
      
      if (length(common) < 2) return(NULL)
      
      ref.v  <- ref.df[ref.df$individual   %in% common, "val"]
      test.v <- test.df[test.df$individual %in% common, "val"]
      
      # per-participant differences
      delta.v <- test.v - ref.v
      
      # relative change (%)
      pct.change.v <- (test.v - ref.v) / ref.v * 100
      
      # summary statistics
      data.frame(
        disease       = dis,
        cell_type     = ct,
        comparison    = cmp$label,
        question      = cmp$question,
        ref_tp        = cmp$ref,
        test_tp       = cmp$test,
        n_pairs       = length(common),
        # per-participant values (reported for transparency)
        mean_ref      = round(mean(ref.v),  5),
        mean_test     = round(mean(test.v), 5),
        # absolute difference
        delta_mean    = round(mean(delta.v),  5),
        delta_sd      = round(sd(delta.v),    5),
        # relative change
        pct_change    = round(mean(pct.change.v), 3),
        pct_change_sd = round(sd(pct.change.v),   3),
        # direction consistency (whether all 3 participants change in the same direction)
        n_same_dir    = sum(sign(delta.v) == sign(mean(delta.v))),
        direction     = ifelse(mean(delta.v) > 0, "increase", "decrease"),
        # per-participant details (comma-separated, for checking)
        ind_deltas    = paste(round(delta.v, 5), collapse="|"),
        ind_pct       = paste(round(pct.change.v, 2), collapse="|"),
        stringsAsFactors = FALSE,
        row.names = NULL
      )
    }) %>% dplyr::bind_rows()
  }) %>% dplyr::bind_rows()
}) %>% dplyr::bind_rows()

# Sort by absolute relative change
effect.results2 <- effect.results2[order(-abs(effect.results2$pct_change)), ]

cat("\nTop 15 effects by |% change|:\n")
print(head(effect.results2[, c("disease","cell_type","comparison",
                               "mean_ref","mean_test","delta_mean",
                               "pct_change","n_same_dir","direction")], 15))
# Day 21 vs Day 0 results
print(effect.results2[effect.results2$comparison == "Day21_vs_Day0",
                      c("disease","cell_type","pct_change",
                        "n_same_dir","direction")])
write.csv(effect.results2,
          file.path(out.dir, "tables", "effect_sizes_pct_change.csv"),
          row.names=FALSE)
cat("[SAVED] effect_sizes_pct_change.csv\n")
write.csv(effect.results2,
          file.path(out.dir, "tables", "effect_sizes_pct_change.csv"),
          row.names=FALSE)
saveRDS(effect.results2,
        file.path(out.dir, "rds", "effect_results_final.rds"))

# Cell types with the largest Day 7 vs Day 0 effect (summary table)
top.for.de <- effect.results2 %>%
  dplyr::filter(comparison=="Day7_vs_Day0") %>%
  dplyr::arrange(-abs(pct_change)) %>%
  dplyr::slice_head(n=4) %>%
  dplyr::pull(cell_type) %>%
  unique()

cat("Top cell types for FindMarkers:\n")
print(top.for.de)

saveRDS(list(
  top.celltypes      = top.for.de,
  effect.results     = effect.results2
), file.path(out.dir, "rds", "summary_for_step04.rds"))
# ================================================================
# SECTION 5: visualization 1 - UMAP colored by AUC, four time points side by side
# Common color scale for direct comparison between time points
# ================================================================
cat("\n=== [5] UMAP plots ===\n")

for (dis in diseases) {
  auc.col   <- paste0("AUC_", dis)
  auc.range <- quantile(obj@meta.data[[auc.col]], c(0.02, 0.98), na.rm=TRUE)

  p <- FeaturePlot(
    obj, features=auc.col, reduction="umap",
    split.by="timepoint", pt.size=0.05, raster=FALSE,
    min.cutoff=auc.range[1], max.cutoff=auc.range[2],
    cols=c("lightgrey", DIS.COLORS[dis])
  ) &
    theme(legend.position="right",
          plot.title=element_text(size=10, face="bold"),
          strip.text=element_text(size=9))

  fname <- file.path(out.dir, "plots",
                     sprintf("01_UMAP_%s_4timepoints.png", dis))
  ggsave(fname, p, width=28, height=7, dpi=120)
  cat("[SAVED]", basename(fname), "\n")
}

# UMAP: cell type reference + timepoint
p.ref.ct <- DimPlot(obj, reduction="umap", group.by="major_cluster",
                    label=TRUE, label.size=3, repel=TRUE,
                    pt.size=0.05, raster=FALSE) +
  ggtitle("Cell Types") + NoLegend()
p.ref.tp <- DimPlot(obj, reduction="umap", group.by="timepoint",
                    cols=TP.COLORS, pt.size=0.05, raster=FALSE) +
  ggtitle("Timepoint")
ggsave(file.path(out.dir, "plots", "01b_UMAP_reference.png"),
       p.ref.ct | p.ref.tp, width=18, height=7, dpi=150)

# ================================================================
# SECTION 6: visualization 2 - time-series line plots (all cell types)
# Each point = one participant, line = mean, band = range
# ================================================================
cat("\n=== [6] Time series line plots ===\n")

plot.timeseries <- function(pb.df, auc.col, disease, line.col) {

  agg <- pb.df %>%
    group_by(major_cluster, timepoint) %>%
    summarise(mean_auc=mean(.data[[auc.col]], na.rm=TRUE),
              min_auc =min( .data[[auc.col]], na.rm=TRUE),
              max_auc =max( .data[[auc.col]], na.rm=TRUE),
              .groups="drop")

  ggplot() +
    geom_ribbon(data=agg,
                aes(x=as.numeric(timepoint),
                    ymin=min_auc, ymax=max_auc, group=1),
                fill=line.col, alpha=0.15) +
    geom_line(data=agg,
              aes(x=as.numeric(timepoint), y=mean_auc, group=1),
              color=line.col, linewidth=1.0) +
    geom_point(data=agg,
               aes(x=as.numeric(timepoint), y=mean_auc),
               color=line.col, size=2.8, shape=18) +
    geom_point(data=pb.df,
               aes(x=as.numeric(timepoint), y=.data[[auc.col]],
                   shape=individual),
               color=line.col, size=1.8, alpha=0.7) +
    # mark the three comparison intervals
    annotate("segment", x=1, xend=2, y=-Inf, yend=-Inf,
             color="#e08214", linewidth=1.5, alpha=0.6) +
    annotate("segment", x=1, xend=4, y=-Inf, yend=-Inf,
             color="#542788", linewidth=1.5, alpha=0.6) +
    scale_x_continuous(breaks=1:4,
                       labels=c("Day0","Day7","Day14","Day21")) +
    scale_shape_manual(values=c(15,17,19),
                       name="Individual") +
    facet_wrap(~major_cluster, scales="free_y", ncol=3) +
    labs(
      title    = paste0(disease,
                        " GWAS Risk Gene AUC — Longitudinal Trajectory"),
      subtitle = paste0(
        "Gene set: ", ifelse(disease=="AD", length(gs.ad), length(gs.pd)),
        " PBMC-expressed GWAS genes | ",
        "Diamond: mean of 3 individuals | Ribbon: individual range\n",
        "Orange underline: Comparison 1 (Day7 vs Day0) | ",
        "Purple underline: Comparison 2 (Day21 vs Day0)"),
      x="Timepoint", y="Median AUC Score (per individual)"
    ) +
    theme_bw(base_size=12) +
    theme(strip.text=element_text(face="bold", size=10),
          axis.text.x=element_text(angle=30, hjust=1),
          panel.grid.minor=element_blank(),
          legend.position="bottom")
}

p.ts.ad <- plot.timeseries(pb, "AUC_AD", "AD", DIS.COLORS["AD"])
p.ts.pd <- plot.timeseries(pb, "AUC_PD", "PD", DIS.COLORS["PD"])

ggsave(file.path(out.dir, "plots", "02_timeseries_AD.png"),
       p.ts.ad, width=16, height=14, dpi=150)
ggsave(file.path(out.dir, "plots", "02_timeseries_PD.png"),
       p.ts.pd, width=16, height=14, dpi=150)
cat("[SAVED] 02_timeseries_AD/PD.png\n")

# ================================================================
# Section 7: forest plot of pct_change
# ================================================================
plot.forest.3comp <- function(eff.df, disease, dot.col) {
  
  df <- eff.df %>%
    dplyr::filter(disease == !!disease, !is.na(pct_change)) %>%
    dplyr::mutate(
      comp.label = dplyr::recode(comparison,
                                 "Day7_vs_Day0"  = "C1: Day7 vs Day0\n(Acute fasting)",
                                 "Day21_vs_Day0" = "C2: Day21 vs Day0\n(Long-term persistence)",
                                 "Day21_vs_Day7" = "C3: Day21 vs Day7\n(Post-refeeding rebound)"
      ),
      comp.label = factor(comp.label, levels=c(
        "C1: Day7 vs Day0\n(Acute fasting)",
        "C2: Day21 vs Day0\n(Long-term persistence)",
        "C3: Day21 vs Day7\n(Post-refeeding rebound)"
      )),
      # pct_change_sd as the uncertainty measure
      ci_lo = pct_change - pct_change_sd,
      ci_hi = pct_change + pct_change_sd
    )
  
  ggplot(df, aes(x=pct_change,
                 y=reorder(cell_type, pct_change, FUN=median))) +
    annotate("rect", xmin=-2,  xmax=2,
             ymin=-Inf, ymax=Inf, fill="grey90", alpha=0.5) +
    annotate("rect", xmin=-5,  xmax=-2,
             ymin=-Inf, ymax=Inf, fill="#d1e5f0", alpha=0.4) +
    annotate("rect", xmin=2,   xmax=5,
             ymin=-Inf, ymax=Inf, fill="#fddbc7", alpha=0.4) +
    annotate("rect", xmin=-Inf, xmax=-5,
             ymin=-Inf, ymax=Inf, fill="#92c5de", alpha=0.4) +
    annotate("rect", xmin=5,   xmax=Inf,
             ymin=-Inf, ymax=Inf, fill="#f4a582", alpha=0.4) +
    geom_vline(xintercept=0, color="grey40", linewidth=0.6) +
    geom_vline(xintercept=c(-5,-2,2,5),
               linetype="dashed", color="grey60", linewidth=0.4) +
    geom_errorbarh(aes(xmin=ci_lo, xmax=ci_hi),
                   height=0.35, linewidth=0.9,
                   color=dot.col, alpha=0.8) +
    geom_point(size=3.5, color=dot.col) +
    # mark direction consistency
    geom_text(aes(label=paste0(n_same_dir, "/3")),
              hjust=-0.3, size=2.8, color="grey30") +
    facet_wrap(~comp.label, ncol=3) +
    labs(
      title    = paste0(disease, " GWAS AUC — % Change by Cell Type"),
      subtitle = paste0(
        "% change from reference timepoint | ",
        "Error bars: ±1 SD across individuals\n",
        "Numbers: individual concordance (x/3) | n=3 individuals"),
      x = "% Change in AUC Score (positive = increase from reference)",
      y = "Cell Type"
    ) +
    theme_bw(base_size=12) +
    theme(strip.text=element_text(face="bold", size=10),
          panel.grid.minor=element_blank())
}

p.forest.ad <- plot.forest.3comp(effect.results2, "AD", DIS.COLORS["AD"])
p.forest.pd <- plot.forest.3comp(effect.results2, "PD", DIS.COLORS["PD"])

ggsave(file.path(out.dir, "plots", "03_forest_AD_3comparisons.png"),
       p.forest.ad, width=18, height=9, dpi=150)
ggsave(file.path(out.dir, "plots", "03_forest_PD_3comparisons.png"),
       p.forest.pd, width=18, height=9, dpi=150)
cat("[SAVED] 03_forest_AD/PD_3comparisons.png\n")

# ================================================================
# Section 8: heatmap of pct_change
# ================================================================
plot.heatmap.g <- function(eff.df, disease, col.high) {
  
  df <- eff.df %>%
    dplyr::filter(disease==!!disease, !is.na(pct_change)) %>%
    dplyr::mutate(
      comparison = factor(comparison,
                          levels=c("Day7_vs_Day0",
                                   "Day21_vs_Day0",
                                   "Day21_vs_Day7"))
    )
  
  g.range <- max(abs(df$pct_change), na.rm=TRUE) * 1.05
  
  ggplot(df, aes(x=comparison,
                 y=reorder(cell_type, pct_change, FUN=mean),
                 fill=pct_change)) +
    geom_tile(color="white", linewidth=0.6) +
    geom_text(aes(label=paste0(round(pct_change,1), "%\n(",
                               n_same_dir, "/3)")),
              size=3.0,
              color=ifelse(abs(df$pct_change) > g.range*0.5,
                           "white", "grey20")) +
    scale_fill_gradient2(
      low="#4575b4", mid="white", high=col.high,
      midpoint=0, limits=c(-g.range, g.range),
      name="% Change"
    ) +
    scale_x_discrete(labels=c(
      "Day7_vs_Day0"  = "C1\nDay7 vs Day0\n(Acute)",
      "Day21_vs_Day0" = "C2\nDay21 vs Day0\n(Persistence)",
      "Day21_vs_Day7" = "C3\nDay21 vs Day7\n(Rebound)"
    )) +
    labs(
      title    = paste0(disease, " GWAS AUC — % Change Heatmap"),
      subtitle = "Values: % change (concordance x/3) | Blue=decrease | Red=increase",
      x=NULL, y="Cell Type"
    ) +
    theme_bw(base_size=12) +
    theme(axis.text.x=element_text(size=10, face="bold"),
          axis.text.y=element_text(size=10),
          panel.grid=element_blank())
}

p.hm.ad <- plot.heatmap.g(effect.results2, "AD", DIS.COLORS["AD"])
p.hm.pd <- plot.heatmap.g(effect.results2, "PD", DIS.COLORS["PD"])

ggsave(file.path(out.dir, "plots", "04_heatmap_AD.png"),
       p.hm.ad, width=10, height=8, dpi=150)
ggsave(file.path(out.dir, "plots", "04_heatmap_PD.png"),
       p.hm.pd, width=10, height=8, dpi=150)
cat("[SAVED] 04_heatmap_AD/PD.png\n")

# ================================================================
# SECTION 9: visualization 5 - violin/box plots of the cell-level distribution
# For displaying the shape of the distribution only, not for inference
# Colored by participant to show consistency between participants
# ================================================================
cat("\n=== [9] Violin plots ===\n")

plot.violin.indiv <- function(meta.df, auc.col, disease) {

  df <- meta.df %>%
    filter(!is.na(timepoint), !is.na(major_cluster)) %>%
    # three key time points only (Day 14 is the transition)
    filter(timepoint %in% c("Day0","Day7","Day21"))

  ggplot(df, aes(x=timepoint, y=.data[[auc.col]])) +
    geom_violin(aes(fill=timepoint), scale="width",
                trim=TRUE, alpha=0.7) +
    geom_boxplot(width=0.08, outlier.size=0.2,
                 fill="white", alpha=0.8, linewidth=0.5) +
    # overlay participant medians (lines show the pairing)
    stat_summary(aes(color=individual, group=individual),
                 fun=median, geom="point", size=2.5,
                 position=position_dodge(0)) +
    scale_fill_manual(values=TP.COLORS[c("Day0", "Day7", "Day21")]) +
    scale_color_manual(values=c("CC"="#1b7837",
                                 "LL"="#762a83",
                                 "ZZ"="#e08214"),
                       name="Individual") +
    facet_wrap(~major_cluster, scales="free_y", ncol=3) +
    labs(
      title    = paste0(disease, " GWAS AUC Distribution"),
      subtitle = paste0(
        "Day0 (baseline) | Day7 (fasting) | Day21 (recovery)\n",
        "Colored dots: per-individual median | ",
        "For visualization only — statistical unit is individual"),
      x="Timepoint", y="AUC Score", fill="Timepoint"
    ) +
    theme_bw(base_size=12) +
    theme(strip.text=element_text(face="bold", size=9),
          axis.text.x=element_text(angle=30, hjust=1),
          legend.position="bottom")
}

p.vln.ad <- plot.violin.indiv(meta, "AUC_AD", "AD")
p.vln.pd <- plot.violin.indiv(meta, "AUC_PD", "PD")

ggsave(file.path(out.dir, "plots", "05_violin_AD.png"),
       p.vln.ad, width=16, height=14, dpi=150)
ggsave(file.path(out.dir, "plots", "05_violin_PD.png"),
       p.vln.pd, width=16, height=14, dpi=150)
cat("[SAVED] 05_violin_AD/PD.png\n")

# ================================================================
# SECTION 10: visualization 6 - participant trajectories (spaghetti plot)
# Each line = one participant, to show consistency between participants
# With n = 3 the direction is convincing only if all three lines agree
# ================================================================
cat("\n=== [10] Individual trajectory plots (spaghetti) ===\n")

INDIV.COLORS <- c("CC"="#1b7837", "LL"="#762a83", "ZZ"="#e08214")

plot.spaghetti <- function(pb.df, auc.col, disease, dot.col) {

  agg.mean <- pb.df %>%
    group_by(major_cluster, timepoint) %>%
    summarise(mean_auc=mean(.data[[auc.col]], na.rm=TRUE), .groups="drop")

  ggplot() +
    # participant trajectories
    geom_line(data=pb.df,
              aes(x=as.numeric(timepoint), y=.data[[auc.col]],
                  group=individual, color=individual),
              linewidth=0.9, alpha=0.8) +
    geom_point(data=pb.df,
               aes(x=as.numeric(timepoint), y=.data[[auc.col]],
                   color=individual, shape=individual),
               size=2.5) +
    # mean line (bold black)
    geom_line(data=agg.mean,
              aes(x=as.numeric(timepoint), y=mean_auc, group=1),
              color="black", linewidth=1.5, linetype="solid", alpha=0.6) +
    geom_point(data=agg.mean,
               aes(x=as.numeric(timepoint), y=mean_auc),
               color="black", size=3.5, shape=18) +
    scale_x_continuous(breaks=1:4,
                       labels=c("Day0","Day7","Day14","Day21")) +
    scale_color_manual(values=INDIV.COLORS, name="Individual") +
    scale_shape_manual(values=c(15,17,19), name="Individual") +
    # shade the fasting phase
    annotate("rect", xmin=1, xmax=2, ymin=-Inf, ymax=Inf,
             fill="#fff7bc", alpha=0.4) +
    annotate("text", x=1.5, y=Inf, label="Fasting",
             vjust=1.5, size=3, color="#b8860b") +
    annotate("rect", xmin=2, xmax=3, ymin=-Inf, ymax=Inf,
             fill="#e5f5e0", alpha=0.4) +
    annotate("text", x=2.5, y=Inf, label="Refeeding",
             vjust=1.5, size=3, color="#31a354") +
    facet_wrap(~major_cluster, scales="free_y", ncol=3) +
    labs(
      title    = paste0(disease, " GWAS AUC — Individual Trajectories"),
      subtitle = paste0(
        "Colored lines: individual trajectories | ",
        "Black diamond line: group mean\n",
        "Yellow background: fasting period | ",
        "Green background: refeeding period"),
      x="Timepoint", y="Median AUC Score"
    ) +
    theme_bw(base_size=12) +
    theme(strip.text=element_text(face="bold", size=9),
          axis.text.x=element_text(angle=30, hjust=1),
          panel.grid.minor=element_blank(),
          legend.position="bottom")
}

p.sp.ad <- plot.spaghetti(pb, "AUC_AD", "AD", DIS.COLORS["AD"])
p.sp.pd <- plot.spaghetti(pb, "AUC_PD", "PD", DIS.COLORS["PD"])

ggsave(file.path(out.dir, "plots", "06_spaghetti_AD.png"),
       p.sp.ad, width=16, height=14, dpi=150)
ggsave(file.path(out.dir, "plots", "06_spaghetti_PD.png"),
       p.sp.pd, width=16, height=14, dpi=150)
cat("[SAVED] 06_spaghetti_AD/PD.png\n")

# ================================================================
# Section 11: AD vs PD scatter of pct_change
# ================================================================
plot.ad.pd.scatter <- function(eff.df, comparison.label) {
  
  df.wide <- eff.df %>%
    dplyr::filter(comparison==comparison.label, !is.na(pct_change)) %>%
    dplyr::select(disease, cell_type, pct_change) %>%
    tidyr::pivot_wider(names_from=disease, values_from=pct_change) %>%
    dplyr::filter(!is.na(AD), !is.na(PD))
  
  g.lim <- max(abs(c(df.wide$AD, df.wide$PD)), na.rm=TRUE) * 1.15
  
  ggplot(df.wide, aes(x=AD, y=PD, label=cell_type)) +
    annotate("rect", xmin=0, xmax=Inf, ymin=0, ymax=Inf,
             fill="#fee8c8", alpha=0.3) +
    annotate("rect", xmin=-Inf, xmax=0, ymin=-Inf, ymax=0,
             fill="#d4e6f1", alpha=0.3) +
    annotate("text", x= g.lim*0.6, y= g.lim*0.9,
             label="Both increase", color="#e08214", size=3.2) +
    annotate("text", x=-g.lim*0.6, y=-g.lim*0.9,
             label="Both decrease", color="#2980b9", size=3.2) +
    geom_hline(yintercept=0, linetype="dashed", color="grey50") +
    geom_vline(xintercept=0, linetype="dashed", color="grey50") +
    geom_abline(slope=1, intercept=0, linetype="dotted",
                color="grey70", linewidth=0.5) +
    geom_point(size=3.5, color="#555555") +
    ggrepel::geom_text_repel(size=3.2, max.overlaps=20,
                             box.padding=0.4, color="#333333") +
    coord_fixed(xlim=c(-g.lim, g.lim), ylim=c(-g.lim, g.lim)) +
    labs(
      title    = paste0("AD vs PD: % AUC Change — ",
                        gsub("_"," ", comparison.label)),
      subtitle = "Each point = one cell type | Diagonal: equal AD and PD effect",
      x="AD GWAS % Change", y="PD GWAS % Change"
    ) +
    theme_bw(base_size=12) +
    theme(panel.grid.minor=element_blank())
}

for (cmp.label in c("Day7_vs_Day0","Day21_vs_Day0","Day21_vs_Day7")) {
  p.sc <- plot.ad.pd.scatter(effect.results2, cmp.label)
  fname <- file.path(out.dir, "plots",
                     paste0("07_AD_vs_PD_", cmp.label, ".png"))
  ggsave(fname, p.sc, width=9, height=9, dpi=150)
  cat("[SAVED]", basename(fname), "\n")
}

# ================================================================
# Section 12: save summary_for_step04
# ================================================================
top.for.de <- effect.results2 %>%
  dplyr::filter(comparison=="Day7_vs_Day0") %>%
  dplyr::arrange(-abs(pct_change)) %>%
  dplyr::slice_head(n=4) %>%
  dplyr::pull(cell_type) %>%
  unique()

cat("\nTop cell types for FindMarkers:\n")
print(top.for.de)

saveRDS(list(
  top.celltypes  = top.for.de,
  effect.results = effect.results2
), file.path(out.dir, "rds", "summary_for_step04.rds"))

cat("[SAVED] summary_for_step04.rds\n")

cat("\n")
cat("================================================================\n")
cat("AUCell TIME SERIES COMPLETE\n")
cat("================================================================\n")
cat(sprintf("AD gene set: %d | PD gene set: %d PBMC-expressed GWAS genes\n",
            length(gs.ad), length(gs.pd)))
cat(sprintf("Comparisons: %d (Day7vDay0, Day21vDay0, Day21vDay7)\n", 3))
cat(sprintf("Cell types:  %d\n", length(cell.types)))
cat("\nPlots generated:\n")
cat("  01 UMAP (4 timepoints, unified scale)\n")
cat("  02 Time series line plots (all cell types)\n")
cat("  03 Forest plots (three comparisons side-by-side)\n")
cat("  04 Effect size heatmap\n")
cat("  05 Violin plots (Day0/Day7/Day21, individual dots)\n")
cat("  06 Spaghetti plots (individual trajectories)\n")
cat("  07 AD vs PD scatter (per comparison)\n")
cat("\nTop cell types for mechanistic analysis (Day7 vs Day0):\n")
cat(paste(" ", top.for.de, collapse="\n"), "\n")
cat("================================================================\n")
cat("Next: run 05_AUCell_minor_clusters.R\n")

