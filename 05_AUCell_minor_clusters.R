# ================================================================
# Bigu scRNA-seq - 05_AUCell_minor_clusters.R
#
# AUCell summaries for the 20 refined subpopulations (minor clusters).
#   Cluster labels follow the deposited object (annotation of 2026-11-30); every
#   label is unique, so the names are used directly after stripping the prefixes.
# ================================================================

options(future.globals.maxSize = 2000 * 1024^2)

library(Seurat)
library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)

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
auc.dir  <- file.path(base.dir, "03_AUCell_timeseries")
out.dir  <- file.path(base.dir, "05_minor_cluster_AUCell_v2")
rds.file <- file.path(auc.dir, "rds", "biggu_AUCell_scored.rds")

dir.create(file.path(out.dir, "plots"),  showWarnings=FALSE, recursive=TRUE)
dir.create(file.path(out.dir, "tables"), showWarnings=FALSE)
dir.create(file.path(out.dir, "rds"),    showWarnings=FALSE)

# Colors
TP.COLORS    <- c("Day0"="#2166ac","Day7"="#f4a582","Day14"="#d6604d","Day21"="#b2182b")
DIS.COLORS   <- c("AD"="#d73027","PD"="#4575b4")
INDIV.COLORS <- c("CC"="#1b7837","LL"="#762a83","ZZ"="#e08214")

# ================================================================
# SECTION 1: load data and make the minor_cluster names unique
# ================================================================
cat("=== [1] Loading & fixing cluster names ===\n")

obj <- readRDS(rds.file)
obj$individual <- toupper(substr(obj$sampleinf, 1, 2))
obj$timepoint  <- factor(obj$stim, levels=c("Day0","Day7","Day14","Day21"))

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

cat("\nAll unique minor_fixed clusters:\n")
cluster.counts <- sort(table(obj$minor_fixed), decreasing=TRUE)
print(cluster.counts)

# ================================================================
# SECTION 2: participant-level (pseudobulk) aggregation
# ================================================================
cat("\n=== [2] Pseudobulk aggregation ===\n")

meta <- as.data.frame(obj@meta.data) %>%
  filter(!is.na(timepoint), !is.na(minor_fixed))

pb <- meta %>%
  group_by(individual, timepoint, minor_fixed) %>%
  summarise(
    AUC_AD  = median(AUC_AD,  na.rm=TRUE),
    AUC_PD  = median(AUC_PD,  na.rm=TRUE),
    n_cells = n(),
    .groups = "drop"
  )

# Minimum number of cells per cluster
min.cells <- pb %>%
  group_by(minor_fixed) %>%
  summarise(min_n  = min(n_cells),
            mean_n = round(mean(n_cells)),
            .groups = "drop") %>%
  arrange(min_n)

cat("\nMin cells per cluster × sample:\n")
print(min.cells, n=25)

# Threshold: min_n >= 10
MINCELL <- 10
reliable <- min.cells %>% filter(min_n >= MINCELL) %>% pull(minor_fixed)
cat(sprintf("\nReliable clusters (min >= %d): %d\n", MINCELL, length(reliable)))

# Reliability of clusters 9 and 15 (identically labelled in earlier annotations)
cat("\nClusters 9 and 15 (CD8_C03_LEF1 / Unassigned_C02_KLF12):\n")
print(min.cells %>% filter(minor_fixed %in% c("CD8_C03_LEF1", "Unassigned_C02_KLF12")))

pb.rel <- pb %>% filter(minor_fixed %in% reliable)

write.csv(pb, file.path(out.dir, "tables", "pseudobulk_minor_AUC_v2.csv"),
          row.names=FALSE)
write.csv(min.cells, file.path(out.dir, "tables", "min_cells_per_cluster.csv"),
          row.names=FALSE)

# ================================================================
# SECTION 3: effect sizes for the three comparisons
# ================================================================
cat("\n=== [3] Effect size calculation ===\n")

COMPARISONS <- list(
  list(test="Day7",  ref="Day0",  label="Day7_vs_Day0",  title="C1: Acute fasting"),
  list(test="Day21", ref="Day0",  label="Day21_vs_Day0", title="C2: Persistence"),
  list(test="Day21", ref="Day7",  label="Day21_vs_Day7", title="C3: Rebound")
)

calc_effects <- function(pb.df) {
  clusters <- sort(unique(pb.df$minor_fixed))
  lapply(COMPARISONS, function(cmp) {
    lapply(clusters, function(ct) {
      lapply(c("AD","PD"), function(dis) {
        auc.col <- paste0("AUC_", dis)
        get_vals <- function(tp) {
          tmp <- as.data.frame(pb.df) %>%
            filter(minor_fixed == ct,
                   as.character(timepoint) == tp) %>%
            dplyr::select(individual, !!auc.col) %>%
            arrange(individual)
          setNames(tmp[[auc.col]], tmp$individual)
        }
        ref.v  <- get_vals(cmp$ref)
        test.v <- get_vals(cmp$test)
        common <- intersect(names(ref.v), names(test.v))
        if (length(common) < 2) {
          return(data.frame(disease=dis, cluster=ct,
                            comparison=cmp$label, title=cmp$title,
                            n_pairs=length(common),
                            mean_ref=NA_real_, mean_test=NA_real_,
                            delta=NA_real_, pct_change=NA_real_,
                            pct_sd=NA_real_, n_same_dir=NA_integer_,
                            stringsAsFactors=FALSE, row.names=NULL))
        }
        d <- unname(test.v[common]) - unname(ref.v[common])
        p <- d / unname(ref.v[common]) * 100
        data.frame(disease=dis, cluster=ct,
                   comparison=cmp$label, title=cmp$title,
                   n_pairs=length(common),
                   mean_ref =round(mean(unname(ref.v[common])),  5),
                   mean_test=round(mean(unname(test.v[common])), 5),
                   delta    =round(mean(d), 5),
                   pct_change=round(mean(p), 3),
                   pct_sd   =round(sd(p), 3),
                   n_same_dir=sum(sign(d) == sign(mean(d))),
                   stringsAsFactors=FALSE, row.names=NULL)
      }) %>% dplyr::bind_rows()
    }) %>% dplyr::bind_rows()
  }) %>% dplyr::bind_rows()
}

eff <- calc_effects(pb.rel)

# Clusters 9 and 15 - effect sizes (identically labelled in earlier annotations)
cat("\nClusters 9 and 15 - effect sizes:\n")
print(eff %>% filter(cluster %in% c("CD8_C03_LEF1", "Unassigned_C02_KLF12")) %>%
        dplyr::select(disease, cluster, comparison, pct_change, n_same_dir) %>%
        arrange(cluster, disease, comparison))

# Global check of n_same_dir (must not exceed 3)
bad <- eff %>% filter(!is.na(n_same_dir), n_same_dir > 3)
if (nrow(bad) > 0) {
  cat("\nWARNING: n_same_dir > 3 found:\n"); print(bad)
} else {
  cat("\nAll n_same_dir <= 3. Data integrity OK.\n")
}

write.csv(eff, file.path(out.dir, "tables", "effect_sizes_v2.csv"),
          row.names=FALSE)

cat("\nTop 20 effects:\n")
print(head(eff %>% arrange(-abs(pct_change)) %>%
             dplyr::select(disease, cluster, comparison,
                           pct_change, n_same_dir), 20))

# ================================================================
# SECTION 4: visualization - heatmap of all subpopulations (three comparisons)
# ================================================================
cat("\n=== [4] Heatmap ===\n")

plot_heatmap <- function(eff.df, disease, cmp.label, col.high) {
  df <- eff.df %>%
    filter(disease == !!disease, comparison == cmp.label, !is.na(pct_change)) %>%
    arrange(pct_change) %>%
    mutate(cluster = factor(cluster, levels = cluster),
           label   = paste0(round(pct_change, 1), "%\n(", n_same_dir, "/3)"))
  g.range <- max(abs(df$pct_change), na.rm=TRUE) * 1.05
  ggplot(df, aes(x=1, y=cluster, fill=pct_change)) +
    geom_tile(color="white", linewidth=0.5) +
    geom_text(aes(label=label), size=2.6,
              color=ifelse(abs(df$pct_change) > g.range*0.5, "white","grey20")) +
    scale_fill_gradient2(low=DIS.COLORS["PD"], mid="white", high=col.high,
                         midpoint=0, limits=c(-g.range, g.range), name="% Change") +
    scale_x_continuous(breaks=NULL) +
    labs(title=paste0(disease, " GWAS AUC — ", gsub("_"," ",cmp.label)),
         subtitle="% change from reference | (concordance x/3)",
         x=NULL, y="Minor Cluster") +
    theme_bw(base_size=10) +
    theme(axis.text.x=element_blank(), axis.ticks.x=element_blank(),
          panel.grid=element_blank())
}

for (dis in c("AD","PD")) {
  col.h <- DIS.COLORS[dis]
  plots <- lapply(c("Day7_vs_Day0","Day21_vs_Day0","Day21_vs_Day7"),
                  function(cmp) plot_heatmap(eff, dis, cmp, col.h))
  p.all <- plots[[1]] | plots[[2]] | plots[[3]]
  fname <- file.path(out.dir, "plots",
                     sprintf("01_heatmap_minor_%s_3comp_v2.png", dis))
  ggsave(fname, p.all, width=16, height=11, dpi=150)
  cat("[SAVED]", basename(fname), "\n")
}

# ================================================================
# SECTION 5: visualization - forest plot of all subpopulations
# ================================================================
cat("\n=== [5] Forest plots ===\n")

plot_forest <- function(eff.df, disease) {
  df <- eff.df %>%
    filter(disease == !!disease, !is.na(pct_change)) %>%
    mutate(comp.label = factor(comparison,
             levels=c("Day7_vs_Day0","Day21_vs_Day0","Day21_vs_Day7"),
             labels=c("C1: Acute\n(Day7 vs Day0)",
                      "C2: Persistence\n(Day21 vs Day0)",
                      "C3: Rebound\n(Day21 vs Day7)")))
  ggplot(df, aes(x=pct_change,
                 y=reorder(cluster, pct_change, FUN=median),
                 color=comp.label)) +
    geom_vline(xintercept=0, color="grey40", linewidth=0.5) +
    geom_vline(xintercept=c(-5,5), linetype="dashed",
               color="grey70", linewidth=0.3) +
    geom_errorbarh(aes(xmin=pct_change - pct_sd,
                       xmax=pct_change + pct_sd),
                   height=0.3, linewidth=0.6) +
    geom_point(size=3.0) +
    geom_text(aes(label=paste0(n_same_dir,"/3")),
              hjust=-0.4, size=2.4, color="grey30") +
    scale_color_manual(
      values=c("C1: Acute\n(Day7 vs Day0)"      = "#fdae61",
               "C2: Persistence\n(Day21 vs Day0)"= DIS.COLORS[disease],
               "C3: Rebound\n(Day21 vs Day7)"    = "#74add1"),
      name="Comparison") +
    facet_wrap(~comp.label, ncol=3) +
    labs(title=paste0(disease, " GWAS AUC — All Minor Clusters (% Change)"),
         subtitle="Error bars: ±1 SD | Numbers: concordance (x/3) | n=3 individuals",
         x="% Change in AUC Score", y="Minor Cluster") +
    theme_bw(base_size=10) +
    theme(strip.text=element_text(face="bold"),
          panel.grid.minor=element_blank(),
          legend.position="none")
}

for (dis in c("AD","PD")) {
  p <- plot_forest(eff, dis)
  fname <- file.path(out.dir, "plots",
                     sprintf("02_forest_all_minor_%s_v2.png", dis))
  ggsave(fname, p, width=19, height=11, dpi=150)
  cat("[SAVED]", basename(fname), "\n")
}

# ================================================================
# SECTION 6: visualization - comparison of the monocyte subpopulations
# ================================================================
cat("\n=== [6] Myeloid subtype plots ===\n")

mono.clusters <- c("Mono_C01_S100A8","Mono_C02_FCGR3A")
pb.mono <- pb.rel %>% filter(minor_fixed %in% mono.clusters)

plot_mono_traj <- function(pb.df, auc.col, disease, col.line) {
  agg <- pb.df %>%
    group_by(minor_fixed, timepoint) %>%
    summarise(mean_auc=mean(.data[[auc.col]], na.rm=TRUE),
              min_auc =min(.data[[auc.col]],  na.rm=TRUE),
              max_auc =max(.data[[auc.col]],  na.rm=TRUE),
              .groups="drop")
  ggplot() +
    geom_ribbon(data=agg, aes(x=as.numeric(timepoint),
                               ymin=min_auc, ymax=max_auc, group=1),
                fill=col.line, alpha=0.12) +
    geom_line(data=agg, aes(x=as.numeric(timepoint), y=mean_auc, group=1),
              color=col.line, linewidth=1.0) +
    geom_point(data=agg, aes(x=as.numeric(timepoint), y=mean_auc),
               color=col.line, size=3, shape=18) +
    geom_point(data=pb.df,
               aes(x=as.numeric(timepoint), y=.data[[auc.col]],
                   shape=individual, color=individual),
               size=2.0, alpha=0.8) +
    annotate("rect", xmin=1, xmax=2, ymin=-Inf, ymax=Inf,
             fill="#fff7bc", alpha=0.4) +
    annotate("rect", xmin=2, xmax=3, ymin=-Inf, ymax=Inf,
             fill="#e5f5e0", alpha=0.4) +
    scale_x_continuous(breaks=1:4, labels=c("Day0","Day7","Day14","Day21")) +
    scale_shape_manual(values=c(15,17,19), name="Individual") +
    scale_color_manual(values=INDIV.COLORS, name="Individual") +
    facet_wrap(~minor_fixed, scales="free_y", ncol=2) +
    labs(title=paste0(disease, " GWAS AUC — Monocyte Subtype Trajectories"),
         x="Timepoint", y="Median AUC Score (per individual)") +
    theme_bw(base_size=12) +
    theme(strip.text=element_text(face="bold", size=9),
          axis.text.x=element_text(angle=30, hjust=1),
          panel.grid.minor=element_blank(),
          legend.position="bottom")
}

p.mono.ad <- plot_mono_traj(pb.mono, "AUC_AD", "AD", DIS.COLORS["AD"])
p.mono.pd <- plot_mono_traj(pb.mono, "AUC_PD", "PD", DIS.COLORS["PD"])
ggsave(file.path(out.dir,"plots","03_myeloid_subtypes_AD_v2.png"),
       p.mono.ad, width=12, height=8, dpi=150)
ggsave(file.path(out.dir,"plots","03_myeloid_subtypes_PD_v2.png"),
       p.mono.pd, width=12, height=8, dpi=150)

# Acute vs Persistent bar
eff.mono.c1c2 <- eff %>%
  filter(cluster %in% mono.clusters,
         comparison %in% c("Day7_vs_Day0","Day21_vs_Day0")) %>%
  mutate(comp.label=ifelse(comparison=="Day7_vs_Day0",
                           "C1: Acute","C2: Persistence"))
p.mono.bar <- ggplot(eff.mono.c1c2,
    aes(x=reorder(cluster,pct_change), y=pct_change,
        fill=disease, alpha=comp.label)) +
  geom_col(position="dodge", color="grey30", linewidth=0.3) +
  geom_text(aes(label=paste0(round(pct_change,1),"%\n(",n_same_dir,"/3)")),
            position=position_dodge(0.9),
            vjust=ifelse(eff.mono.c1c2$pct_change>=0,-0.3,1.1), size=2.5) +
  scale_fill_manual(values=DIS.COLORS, name="Disease") +
  scale_alpha_manual(values=c(0.6,1.0), name="Comparison") +
  geom_hline(yintercept=0, color="grey40", linewidth=0.5) +
  facet_wrap(~disease, ncol=2) + coord_flip() +
  labs(title="Monocyte Subtype: Acute vs. Persistent Effects",
       x="Minor Cluster", y="% Change in AUC Score") +
  theme_bw(base_size=11) +
  theme(strip.text=element_text(face="bold"),
        panel.grid.minor=element_blank(),
        legend.position="bottom")
ggsave(file.path(out.dir,"plots","04_myeloid_acute_vs_persistent_v2.png"),
       p.mono.bar, width=14, height=7, dpi=150)
cat("[SAVED] Myeloid subtype plots\n")

# ================================================================
# SECTION 7: clusters 9 and 15 (identically labelled in earlier annotations)
# ================================================================
cat("\n=== [7] Clusters 9 and 15 analysis ===\n")

cd8.clusters <- c("CD8_C03_LEF1","Unassigned_C02_KLF12")   # clusters 9 and 15
cd8.available <- intersect(cd8.clusters, reliable)
cat("Clusters 9/15 in reliable set:", paste(cd8.available, collapse=", "), "\n")

if (length(cd8.available) >= 1) {
  pb.cd8 <- pb.rel %>% filter(minor_fixed %in% cd8.available)
  eff.cd8 <- eff %>% filter(cluster %in% cd8.available)

  cat("\nEffect sizes for clusters 9 and 15:\n")
  print(eff.cd8 %>%
          dplyr::select(disease, cluster, comparison, pct_change, n_same_dir) %>%
          arrange(cluster, disease, comparison))

  # trajectory plots of the two subsets
  plot_cd8_traj <- function(auc.col, disease, col.line) {
    agg <- pb.cd8 %>%
      group_by(minor_fixed, timepoint) %>%
      summarise(mean_auc=mean(.data[[auc.col]], na.rm=TRUE), .groups="drop")
    ggplot() +
      geom_line(data=agg, aes(x=as.numeric(timepoint), y=mean_auc,
                               group=minor_fixed, color=minor_fixed),
                linewidth=1.0) +
      geom_point(data=agg, aes(x=as.numeric(timepoint), y=mean_auc,
                                color=minor_fixed), size=3, shape=18) +
      geom_point(data=pb.cd8,
                 aes(x=as.numeric(timepoint), y=.data[[auc.col]],
                     shape=individual, color=minor_fixed),
                 size=1.8, alpha=0.7) +
      annotate("rect",xmin=1,xmax=2,ymin=-Inf,ymax=Inf,fill="#fff7bc",alpha=0.35) +
      annotate("rect",xmin=2,xmax=3,ymin=-Inf,ymax=Inf,fill="#e5f5e0",alpha=0.35) +
      scale_x_continuous(breaks=1:4, labels=c("Day0","Day7","Day14","Day21")) +
      scale_shape_manual(values=c(15,17,19), name="Individual") +
      scale_color_manual(
        values=c("CD8_C03_LEF1"="#1f78b4",
                 "Unassigned_C02_KLF12"="#e31a1c"),
        name="Cluster") +
      labs(title=paste0(disease, " GWAS AUC — clusters 9 and 15"),
           subtitle="CD8_C03_LEF1 (9): n=6,367 cells | Unassigned_C02_KLF12 (15): n=1,813 cells | n=3 individuals",
           x="Timepoint", y="Median AUC Score (per individual)") +
      theme_bw(base_size=12) +
      theme(axis.text.x=element_text(angle=30,hjust=1),
            legend.position="bottom")
  }
  p.cd8.ad <- plot_cd8_traj("AUC_AD","AD", DIS.COLORS["AD"])
  p.cd8.pd <- plot_cd8_traj("AUC_PD","PD", DIS.COLORS["PD"])
  ggsave(file.path(out.dir,"plots","05_CD8_C03_LEF1_subsets_AD_v2.png"),
         p.cd8.ad, width=10, height=7, dpi=150)
  ggsave(file.path(out.dir,"plots","05_CD8_C03_LEF1_subsets_PD_v2.png"),
         p.cd8.pd, width=10, height=7, dpi=150)
  cat("[SAVED] CD8_C03_LEF1 subset plots\n")
}

# ================================================================
# SECTION 8: Treg and megakaryocyte (platelet) clusters
# ================================================================
cat("\n=== [8] Treg & Megakaryocytes ===\n")
special <- eff %>%
  filter(cluster %in% c("CD4_C06_CTLA4","Megakaryocytes")) %>%
  dplyr::select(disease, cluster, comparison, pct_change, n_same_dir)
cat("\nTreg (CD4_C06_CTLA4):\n")
print(special %>% filter(cluster=="CD4_C06_CTLA4") %>% arrange(disease,comparison))
cat("\nMegakaryocytes:\n")
print(special %>% filter(cluster=="Megakaryocytes") %>% arrange(disease,comparison))

# ================================================================
# SECTION 9: save the results
# ================================================================
saveRDS(list(pb=pb, pb.rel=pb.rel, eff=eff,
             reliable=reliable, min.cells=min.cells),
        file.path(out.dir,"rds","minor_results_v2.rds"))

cat("\n")
cat("================================================================\n")
cat("ANALYSIS COMPLETE\n")
cat("================================================================\n")
cat(sprintf("Total clusters with unique names: %d\n",
            length(unique(obj$minor_fixed))))
cat(sprintf("Reliable clusters (min >= %d): %d\n",
            MINCELL, length(reliable)))
cat(sprintf("CD8_C03_LEF1 (cluster 9) in reliable: %s\n",
            "CD8_C03_LEF1" %in% reliable))
cat(sprintf("Unassigned_C02_KLF12 (cluster 15) in reliable: %s\n",
            "Unassigned_C02_KLF12" %in% reliable))
cat("\nKey check — n_same_dir range:", 
    range(eff$n_same_dir, na.rm=TRUE), "\n")
cat("================================================================\n")

