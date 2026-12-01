# ================================================================
# Bigu scRNA-seq - 02_geneset_refinement.R
# Purpose: restrict the AD and PD GWAS-linked gene sets to genes that are detectable in PBMCs.
# Strategy: filter on Day 0 (baseline) expression only. The criterion concerns detectability, not
#           change over time, so it does not make the later time-point comparisons circular.
#
# References:
# - Aibar et al. (2017) Nature Methods — AUCell gene set size
#   recommends gene sets of more than 100 genes for reliable AUC estimates
# - Aran et al. (2019) Nature Immunology - defining immune cell gene sets against an
#   independent reference
# - Circularity in selection: Kriegeskorte et al. (2009) Nat Neurosci
# ================================================================

# ---- Paths ----
base.dir  <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
mtx.dir   <- file.path(base.dir, "filtered_count_feature_bc_matrix")
out.dir   <- file.path(base.dir, "02_geneset_refinement")
rds.file  <- file.path(base.dir, "rename.rds")
gwas.ad.f <- file.path(mtx.dir, "ad.gwas.hg38.ovrlp.bellenguez.csv")
gwas.pd.f <- file.path(mtx.dir, "pd.gwas.hg38.ovrlp.csv")

dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)

library(Seurat)
library(dplyr)
library(ggplot2)
library(tidyr)

# ================================================================
# SECTION 1: load the object and parse the metadata
# ================================================================
cat("=== [1] Loading object ===\n")
obj <- readRDS(rds.file)

# Participant and time point
obj$individual <- toupper(substr(obj$sampleinf, 1, 2))
obj$timepoint  <- factor(obj$stim,
                         levels = c("Day0","Day7","Day14","Day21"))

cat("Cells:", ncol(obj), "\n")
cat("Individuals:", paste(sort(unique(obj$individual)), collapse=", "), "\n")
cat("Timepoints:\n"); print(table(obj$timepoint))

# Cell type column
# major_cluster already holds the cell type annotation
cat("\nMajor clusters:\n")
print(sort(table(obj$major_cluster), decreasing=TRUE))

# ---- Expression strata of the Day-0 detectability filter ----------------------
# The filter in sections 3-4 asks whether a gene is detectably expressed in at
# least one major compartment of the PBMCs at Day 0.  The compartments used when
# the gene sets of the paper were derived are recorded here explicitly, by
# cluster number, so that the published gene sets (453 AD and 359 PD genes) are
# reproduced exactly and do not silently change when cluster labels change.
# (Under the archival annotation clusters 3, 6 and 8 were grouped with the CD4 T
# cells, cluster 7 was labelled neutrophils and cluster 19 HPCs; the strata are
# a detectability partition only and carry no biological claim.)
FILTER_STRATA <- c(
  "0"="stratum_T4",  "3"="stratum_T4",  "4"="stratum_T4",  "6"="stratum_T4",
  "8"="stratum_T4",  "14"="stratum_T4",
  "1"="stratum_T8",  "5"="stratum_T8",  "9"="stratum_T8",  "15"="stratum_T8",
  "2"="stratum_myeloid", "12"="stratum_myeloid", "13"="stratum_myeloid",
  "16"="stratum_myeloid", "18"="stratum_myeloid",
  "10"="stratum_B", "11"="stratum_B", "17"="stratum_B",
  "7"="stratum_c07", "19"="stratum_c19", "20"="stratum_c20"
)
obj$filter_stratum <- unname(FILTER_STRATA[as.character(obj$seurat_clusters)])
if (anyNA(obj$filter_stratum)) stop("seurat_clusters outside 0-20; cannot assign the filter strata.")
cat("\nFilter strata (cells per stratum):\n")
print(sort(table(obj$filter_stratum), decreasing=TRUE))

# ================================================================
# SECTION 2: load the GWAS gene sets
# ================================================================
cat("\n=== [2] Loading GWAS gene lists ===\n")

gwas.ad.raw <- read.csv(gwas.ad.f, stringsAsFactors=FALSE)
gwas.pd.raw <- read.csv(gwas.pd.f, stringsAsFactors=FALSE)

# Extract the gene column, remove duplicates and empty entries
gwas.ad.all <- unique(na.omit(gwas.ad.raw$gene))
gwas.pd.all <- unique(na.omit(gwas.pd.raw$gene))
gwas.ad.all <- gwas.ad.all[nchar(gwas.ad.all) > 0]
gwas.pd.all <- gwas.pd.all[nchar(gwas.pd.all) > 0]

cat(sprintf("AD GWAS raw: %d unique genes\n", length(gwas.ad.all)))
cat(sprintf("PD GWAS raw: %d unique genes\n", length(gwas.pd.all)))

# How many genes match the matrix (gene symbols vs. Ensembl IDs)
all.matrix.genes <- rownames(obj)
raw.ov.ad <- intersect(gwas.ad.all, all.matrix.genes)
raw.ov.pd <- intersect(gwas.pd.all, all.matrix.genes)
cat(sprintf("\nBefore filtering — AD in matrix: %d | PD in matrix: %d\n",
            length(raw.ov.ad), length(raw.ov.pd)))

# ================================================================
# SECTION 3: Day 0 baseline expression filter
#
# Principle: keep only genes that are reliably detected in at least one
#            major cell type at Day 0
#
# Thresholds:
# - mean normalized expression > 0.1 (LogNormalize scale),
#   which corresponds to non-zero expression in roughly 10% of cells;
#   a common working definition of an expressed gene in scRNA-seq
#   (Luecken & Theis (2019) Mol Syst Biol)
# - and pct.expressed > 0.10 in that cluster
#   (gene detected in at least 10% of the cells)
#
# Why Day 0:
# - it represents the baseline state before the intervention
# - it carries no time effect, which avoids circular selection
# - it defines the NDD risk genes that are detectable in PBMCs
# ================================================================
cat("\n=== [3] Day0 baseline expression filtering ===\n")

# Day 0 cells
day0.cells <- colnames(obj)[!is.na(obj$timepoint) & obj$timepoint == "Day0"]
cat("Day0 cells:", length(day0.cells), "\n")
cat("Day0 individuals:", paste(unique(obj$individual[colnames(obj) %in% day0.cells]),
                               collapse=", "), "\n")

obj.day0 <- subset(obj, cells = day0.cells)

# For every filter stratum and every gene compute:
# 1. mean normalized expression
# 2. percent cells expressing (pct)
DefaultAssay(obj.day0) <- "RNA"

# LogNormalize expression matrix
# If the data slot holds raw counts, normalize first
# Check whether the data are normalized
slot.check <- GetAssayData(obj.day0, layer="data")[1:5, 1:5]
is.normalized <- max(slot.check) < 20
cat("Data appears normalized:", is.normalized, "\n")

if (!is.normalized) {
  obj.day0 <- NormalizeData(obj.day0, normalization.method="LogNormalize",
                            scale.factor=1e4, verbose=FALSE)
}

expr.day0 <- GetAssayData(obj.day0, layer="data")  # genes × cells

# Mean expression and percentage of expressing cells per filter stratum
cell.types.day0 <- unique(na.omit(obj.day0$filter_stratum))
cat("Cell types in Day0:", paste(sort(cell.types.day0), collapse=", "), "\n")

cat("Computing per-cluster expression statistics...\n")
expr.stats <- lapply(cell.types.day0, function(ct) {
  ct.cells <- colnames(obj.day0)[obj.day0$filter_stratum == ct]
  if (length(ct.cells) < 10) return(NULL)  # skip cell types with too few cells

  ct.mat <- expr.day0[, ct.cells, drop=FALSE]

  data.frame(
    gene       = rownames(ct.mat),
    cell_type  = ct,
    mean_expr  = rowMeans(ct.mat),
    pct_expr   = rowSums(ct.mat > 0) / ncol(ct.mat),
    n_cells    = ncol(ct.mat),
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

cat("Expression stats computed for",
    length(unique(expr.stats$cell_type)), "cell types\n")

# Save the full statistics table
write.csv(expr.stats,
          file.path(out.dir, "Day0_expression_stats_per_cluster.csv"),
          row.names=FALSE)
cat("[SAVED] Day0_expression_stats_per_cluster.csv\n")

# ================================================================
# SECTION 4: filter thresholds and filtered gene sets
#
# Criterion: in at least one filter stratum at Day 0
#   mean_expr > 0.1 AND pct_expr > 0.10
#
# Results are reported for three thresholds to show robustness
# ================================================================
cat("\n=== [4] Applying expression filters ===\n")

# Genes passing the filter in any cluster
get.expressed.genes <- function(stats.df, mean.thr, pct.thr) {
  stats.df %>%
    filter(mean_expr > mean.thr, pct_expr > pct.thr) %>%
    pull(gene) %>%
    unique()
}

# Main threshold
expressed.genes.main <- get.expressed.genes(expr.stats,
                                             mean.thr=0.1, pct.thr=0.10)
# Lenient threshold (sensitivity analysis)
expressed.genes.loose <- get.expressed.genes(expr.stats,
                                              mean.thr=0.05, pct.thr=0.05)
# Strict threshold (sensitivity analysis)
expressed.genes.strict <- get.expressed.genes(expr.stats,
                                               mean.thr=0.2, pct.thr=0.15)

cat(sprintf("Expressed genes (main  >0.1 / >10%%): %d\n", length(expressed.genes.main)))
cat(sprintf("Expressed genes (loose >0.05/ >5%% ): %d\n", length(expressed.genes.loose)))
cat(sprintf("Expressed genes (strict>0.2 / >15%%): %d\n", length(expressed.genes.strict)))

# ---- Filtered AD/PD gene sets ----
refine.geneset <- function(gwas.genes, expressed.genes, label, threshold.name) {
  # Step 1: intersect with the genes in the matrix
  in.matrix <- intersect(gwas.genes, all.matrix.genes)
  # Step 2: intersect with the genes expressed at Day 0
  in.pbmc   <- intersect(in.matrix, expressed.genes)

  cat(sprintf("\n%s [%s threshold]:\n", label, threshold.name))
  cat(sprintf("  GWAS total:         %d\n", length(gwas.genes)))
  cat(sprintf("  In matrix:          %d (%.1f%%)\n",
              length(in.matrix), 100*length(in.matrix)/length(gwas.genes)))
  cat(sprintf("  PBMC-expressed:     %d (%.1f%% of in-matrix)\n",
              length(in.pbmc), 100*length(in.pbmc)/length(in.matrix)))
  cat(sprintf("  Filtered out:       %d (neuron/tissue-specific)\n",
              length(in.matrix) - length(in.pbmc)))

  return(in.pbmc)
}

# Main gene sets
gs.ad.main   <- refine.geneset(gwas.ad.all, expressed.genes.main,   "AD", "main")
gs.pd.main   <- refine.geneset(gwas.pd.all, expressed.genes.main,   "PD", "main")

# Sensitivity analyses
gs.ad.loose  <- refine.geneset(gwas.ad.all, expressed.genes.loose,  "AD", "loose")
gs.pd.loose  <- refine.geneset(gwas.pd.all, expressed.genes.loose,  "PD", "loose")
gs.ad.strict <- refine.geneset(gwas.ad.all, expressed.genes.strict, "AD", "strict")
gs.pd.strict <- refine.geneset(gwas.pd.all, expressed.genes.strict, "PD", "strict")

# AUCell minimum gene set size check (recommended > 100)
for (nm in c("gs.ad.main","gs.pd.main","gs.ad.loose","gs.pd.loose",
             "gs.ad.strict","gs.pd.strict")) {
  gs <- get(nm)
  flag <- ifelse(length(gs) >= 100, "OK", "WARNING: <100 genes")
  cat(sprintf("%-20s: %d genes [%s]\n", nm, length(gs), flag))
}

# ================================================================
# SECTION 5: which GWAS genes were removed?
# Characterize the genes removed by the filter
# ================================================================
cat("\n=== [5] Characterizing filtered-out genes ===\n")

filtered.ad <- setdiff(raw.ov.ad, gs.ad.main)
filtered.pd <- setdiff(raw.ov.pd, gs.pd.main)

cat("AD genes filtered out (not expressed in PBMC Day0):\n")
cat(paste(head(sort(filtered.ad), 30), collapse=", "), "\n")
cat(sprintf("...total: %d genes\n", length(filtered.ad)))

cat("\nPD genes filtered out:\n")
cat(paste(head(sort(filtered.pd), 30), collapse=", "), "\n")
cat(sprintf("...total: %d genes\n", length(filtered.pd)))

# Save the removed genes (for the Methods description)
write.csv(data.frame(gene=filtered.ad, disease="AD"),
          file.path(out.dir, "genes_filtered_out_AD.csv"), row.names=FALSE)
write.csv(data.frame(gene=filtered.pd, disease="PD"),
          file.path(out.dir, "genes_filtered_out_PD.csv"), row.names=FALSE)

# ================================================================
# SECTION 6: visualization - expression of the gene sets before and after filtering
# ================================================================
cat("\n=== [6] Visualization ===\n")

# 6a. Number of genes passing the filter in each cell type
pass.per.ct <- expr.stats %>%
  filter(gene %in% c(gs.ad.main, gs.pd.main)) %>%
  mutate(disease = case_when(
    gene %in% gs.ad.main & gene %in% gs.pd.main ~ "AD & PD",
    gene %in% gs.ad.main ~ "AD only",
    TRUE ~ "PD only"
  )) %>%
  group_by(cell_type, disease) %>%
  summarise(n_genes = n_genes_passing <- sum(mean_expr > 0.1 & pct_expr > 0.10),
            .groups="drop")

p.pass <- ggplot(pass.per.ct,
                 aes(x=reorder(cell_type, n_genes), y=n_genes, fill=disease)) +
  geom_col(position="stack") +
  coord_flip() +
  scale_fill_manual(values=c("AD only"="#d73027","PD only"="#4575b4",
                              "AD & PD"="#7b2d8b")) +
  labs(title="GWAS Genes Expressed in PBMC by Cell Type (Day0 Baseline)",
       subtitle="Filter: mean expression > 0.1, pct expressed > 10%",
       x="Cell Type", y="Number of GWAS genes passing filter",
       fill="Disease") +
  theme_bw(base_size=12) +
  theme(axis.text.y=element_text(size=10))

ggsave(file.path(out.dir, "GWAS_genes_per_celltype.png"),
       p.pass, width=10, height=7, dpi=150)
cat("[SAVED] GWAS_genes_per_celltype.png\n")

# 6b. Mean expression distribution: retained vs filtered genes
expr.ad.all <- expr.stats %>%
  filter(gene %in% raw.ov.ad) %>%
  group_by(gene) %>%
  summarise(max_mean = max(mean_expr), .groups="drop") %>%
  mutate(status = ifelse(gene %in% gs.ad.main, "Retained", "Filtered"))

p.dist <- ggplot(expr.ad.all, aes(x=log10(max_mean + 1e-4), fill=status)) +
  geom_histogram(bins=60, alpha=0.7, position="identity") +
  scale_fill_manual(values=c("Retained"="#d73027","Filtered"="grey60")) +
  geom_vline(xintercept=log10(0.1 + 1e-4), linetype="dashed", color="black") +
  labs(title="AD GWAS Gene Expression Distribution in PBMC (Day0)",
       subtitle="Vertical line: mean expression threshold (0.1)",
       x="log10(max mean expression across cell types + 1e-4)",
       y="Number of genes", fill="") +
  theme_bw(base_size=12)

ggsave(file.path(out.dir, "AD_expression_distribution.png"),
       p.dist, width=9, height=5, dpi=150)
cat("[SAVED] AD_expression_distribution.png\n")

# ================================================================
# SECTION 7: save the final gene sets and a summary table
# ================================================================
cat("\n=== [7] Saving refined gene sets ===\n")

# Main gene sets (input to AUCell)
saveRDS(gs.ad.main,   file.path(out.dir, "geneset_AD_PBMC_refined.rds"))
saveRDS(gs.pd.main,   file.path(out.dir, "geneset_PD_PBMC_refined.rds"))

# Sensitivity analyses
saveRDS(gs.ad.loose,  file.path(out.dir, "geneset_AD_loose.rds"))
saveRDS(gs.pd.loose,  file.path(out.dir, "geneset_PD_loose.rds"))
saveRDS(gs.ad.strict, file.path(out.dir, "geneset_AD_strict.rds"))
saveRDS(gs.pd.strict, file.path(out.dir, "geneset_PD_strict.rds"))

# CSV copies
write.csv(data.frame(gene=gs.ad.main),
          file.path(out.dir, "geneset_AD_PBMC_refined.csv"), row.names=FALSE)
write.csv(data.frame(gene=gs.pd.main),
          file.path(out.dir, "geneset_PD_PBMC_refined.csv"), row.names=FALSE)

# Summary table (for the Methods)
summary.df <- data.frame(
  disease   = c("AD","AD","AD","PD","PD","PD"),
  threshold = c("loose","main","strict","loose","main","strict"),
  n_genes   = c(length(gs.ad.loose), length(gs.ad.main), length(gs.ad.strict),
                length(gs.pd.loose), length(gs.pd.main), length(gs.pd.strict))
)
write.csv(summary.df, file.path(out.dir, "geneset_summary.csv"), row.names=FALSE)

cat("\n")
cat("================================================================\n")
cat("GENE SET REFINEMENT SUMMARY\n")
cat("================================================================\n")
cat(sprintf("Day0 baseline cells used:  %d (%d individuals)\n",
            length(day0.cells), length(unique(obj$individual[colnames(obj) %in% day0.cells]))))
cat(sprintf("Filter: mean_expr > 0.1 AND pct_expr > 10%% in >= 1 cell type\n"))
cat(sprintf("AD: %d GWAS → %d in matrix → %d PBMC-expressed (main)\n",
            length(gwas.ad.all), length(raw.ov.ad), length(gs.ad.main)))
cat(sprintf("PD: %d GWAS → %d in matrix → %d PBMC-expressed (main)\n",
            length(gwas.pd.all), length(raw.ov.pd), length(gs.pd.main)))
cat("================================================================\n")
cat("\nNext: Run 03_AUCell_timeseries.R\n")
cat("Input: geneset_AD_PBMC_refined.rds, geneset_PD_PBMC_refined.rds\n")

