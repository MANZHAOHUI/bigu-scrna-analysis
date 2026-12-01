#!/usr/bin/env Rscript
# ================================================================
# U01_preprocess_integrate_cluster.R
#
# Quality control, normalisation, Harmony integration and clustering of the 12 samples.
# Used for: the integrated object with 21 clusters (126,509 cells), the basis of all single-cell analyses.
#
# Condensed version of the pipeline script of the run, prepared by the study team for release
# (file name there: Seurat5.0.1_merge_harmony.r). Options of the run for the article:
#   --mito MT --species hsa --resolution 0.6   (other options at their defaults)
# Output used downstream: <output>/results/Summary_files/all.combined.rds (see U02_annotate_clusters.R)
# ================================================================
# Single-cell RNA-seq preprocessing, Harmony integration and clustering
# Seurat version: 5.0.1
# Input: a headered, whitespace-delimited table with three to six columns:
# Sample, Matrix (10x directory or gene-by-cell counts CSV), Group,
# and optional Group1, Group2, Group3 (in this order).
# Example: Rscript Seurat5.0.1_merge_harmony.r -i samples.tsv -o results
# Required R packages: Seurat, SeuratObject, harmony, Matrix, ggplot2,
# cowplot, clustree, getopt. Use the original package versions for replication.

library(Seurat)
library(Matrix)
library(harmony)
library(ggplot2)
library(cowplot)
library(clustree)
library(getopt)

options(Seurat.object.assay.version = "v5")
if (packageVersion("Seurat") != package_version("5.0.1")) {
  warning("This script was prepared for Seurat 5.0.1; installed version: ",
          packageVersion("Seurat"))
}

spec <- matrix(c(
  "help",       "h",  0, "logical",
  "input",      "i",  1, "character",
  "output",     "o",  1, "character",
  "mito",       "m",  1, "character",
  "mtp",        "p",  1, "numeric",
  "species",    "s",  1, "character",
  "cellcycle",  "e",  0, "logical",
  "resolution", "r",  1, "numeric",
  "correction", "b",  1, "character",
  "thread",     "t",  1, "integer"
), byrow = TRUE, ncol = 4)
opt <- getopt(spec)

if (isTRUE(opt$help)) {
  cat(getopt(spec, usage = TRUE))
  cat("\nExample: Rscript Seurat5.0.1_merge_harmony.r -i samples.tsv -o results\n",
      "--mtp: mitochondrial percentage cutoff (default 25)\n",
      "--mito: mitochondrial gene list with header, or gene prefix (e.g. MT)\n",
      "--resolution: clustering resolution (default 0.6)\n",
      "--species: hsa or mmu; enables optional QC metrics\n",
      "--cellcycle: optional S/G2M score regression; requires --species\n",
      "--correction: harmony only\n",
      "--thread: accepted for compatibility; no parallel backend is enabled\n", sep = "")
  quit(status = 0)
}
if (is.null(opt$input) || !file.exists(opt$input) || is.null(opt$output)) {
  stop("Provide --input (existing sample table) and --output. See --help.")
}
if (is.null(opt$mtp)) opt$mtp <- 25
if (is.null(opt$resolution)) opt$resolution <- 0.6
if (is.null(opt$correction)) opt$correction <- "harmony"
if (!is.finite(opt$mtp) || opt$mtp <= 0 || opt$mtp > 100) stop("Invalid --mtp.")
if (!is.finite(opt$resolution) || opt$resolution < 0) stop("Invalid --resolution.")
if (opt$correction != "harmony") stop("This script supports Harmony integration only.")
if (!is.null(opt$species) && !opt$species %in% c("hsa", "mmu")) stop("Use hsa or mmu for --species.")
if (isTRUE(opt$cellcycle) && is.null(opt$species)) stop("--cellcycle requires --species.")
if (!is.null(opt$thread)) message("--thread does not configure parallel processing in this script.")

od <- opt$output
od1 <- file.path(od, "results", "1.Expression")
od2 <- file.path(od, "results", "2.PCA_analysis")
od3 <- file.path(od, "results", "3.Cluster_and_diff")
sumfiles <- file.path(od, "results", "Summary_files")
for (d in c(od1, od2, od3, sumfiles)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# 1. Read count matrices and perform sample-level quality control.
files <- read.table(opt$input, header = TRUE, comment.char = "#",
                    check.names = FALSE, colClasses = "character")
if (nrow(files) < 2 || ncol(files) < 3 || ncol(files) > 6) {
  stop("Harmony integration requires at least two samples and 3-6 input columns.")
}
if (anyNA(files) || any(!nzchar(as.matrix(files))) || anyDuplicated(files[, 1])) {
  stop("Sample names must be unique, and input fields must not be empty.")
}

mtgene <- NULL
if (!is.null(opt$mito)) {
  if (file.exists(opt$mito)) {
    mtgene <- as.character(read.table(opt$mito, header = TRUE,
                                      comment.char = "#", check.names = FALSE)[, 1])
  } else {
    mtgene <- paste0("^", opt$mito, "-")
  }
}

count.list <- vector("list", nrow(files))
metadata.list <- vector("list", nrow(files))
for (i in seq_len(nrow(files))) {
  path <- files[i, 2]
  if (dir.exists(path)) {
    matrixi <- Read10X(path)
    if (is.list(matrixi)) matrixi <- matrixi[["Gene Expression"]]
  } else if (file.exists(path)) {
    matrixi <- as.matrix(read.csv(path, header = TRUE, row.names = 1,
                                 check.names = FALSE, comment.char = "#"))
    if (!is.numeric(matrixi)) stop("Non-numeric count matrix: ", path)
    matrixi <- Matrix(matrixi, sparse = TRUE)
  } else {
    stop("Input matrix not found: ", path)
  }
  if (is.null(matrixi) || ncol(matrixi) == 0) stop("Empty gene expression matrix: ", path)

  obj <- CreateSeuratObject(counts = matrixi, min.cells = 3)
  obj$stim <- files[i, 3]
  obj$sampleinf <- files[i, 1]
  extra.groups <- character(0)
  if (ncol(files) > 3) {
    for (j in 4:ncol(files)) {
      g <- paste0("Group", j - 3)
      obj[[g]] <- rep(files[i, j], ncol(obj))
      extra.groups <- c(extra.groups, g)
    }
  }

  if (is.null(opt$mito)) {
    obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
    if (max(obj$percent.mt) == 0) {
      obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^mt-")
    }
  } else if (file.exists(opt$mito)) {
    obj[["percent.mt"]] <- PercentageFeatureSet(obj, features = intersect(mtgene, rownames(obj)))
  } else {
    obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = mtgene)
  }

  qc.metrics <- "percent.mt"
  if (!is.null(opt$species)) {
    if (opt$species == "hsa") {
      redgene <- c("HBQ1", "HBP1", "HBZ", "HBA2", "HBG2", "HBA1", "HBM", "HBE1", "HBG1", "HBD", "HBB")
    } else {
      redgene <- c("Hba-a1", "Hba-a2", "Hba-x", "Hbb-bh1", "Hbb-bs", "Hbb-bt", "Hbb-y")
    }
    obj[["percent.hb"]] <- PercentageFeatureSet(obj, features = intersect(redgene, rownames(obj)))
    ribo.genes <- grep("^RP[SL]", rownames(obj), ignore.case = TRUE, value = TRUE)
    obj[["percent.ribo"]] <- PercentageFeatureSet(obj, features = ribo.genes)
    qc.metrics <- c(qc.metrics, "percent.ribo", "percent.hb")
  }

  # No upper UMI quantile filter or doublet detection is performed here.
  keep <- rownames(obj[[]])[which(obj$nFeature_RNA > 200 & obj$percent.mt < opt$mtp)]
  if (!length(keep)) stop("No cells passed QC for sample: ", files[i, 1])
  obj <- subset(obj, cells = keep)
  count.list[[i]] <- LayerData(obj, assay = "RNA", layer = "counts")
  old.barcodes <- colnames(count.list[[i]])
  # Preserve the original sample-index barcode convention for standard 10x data.
  if (sub(".*-", "", old.barcodes[1]) == "1") {
    new.barcodes <- gsub("-1", paste0("-", i), old.barcodes)
  } else {
    new.barcodes <- paste0(old.barcodes, "-", i)
  }
  colnames(count.list[[i]]) <- new.barcodes
  samplemeta <- obj[[]][old.barcodes, c(qc.metrics, "sampleinf", "stim", extra.groups), drop = FALSE]
  rownames(samplemeta) <- new.barcodes
  metadata.list[[i]] <- samplemeta
}

names(count.list) <- paste0("counts.", files[, 1])
all.barcodes <- unlist(lapply(count.list, colnames), use.names = FALSE)
if (anyDuplicated(all.barcodes)) stop("Duplicate cell barcodes after sample renaming.")
metadata <- do.call(rbind, metadata.list)
stopifnot(identical(rownames(metadata), all.barcodes))
combined <- CreateSeuratObject(counts = count.list, meta.data = metadata)
rm(count.list, metadata.list, metadata, obj, matrixi)

# 2. Normalize, select variable genes and regress mitochondrial percentage.
combined <- NormalizeData(combined, verbose = FALSE)
combined <- FindVariableFeatures(combined, selection.method = "vst", nfeatures = 2000)
combined <- ScaleData(combined, vars.to.regress = "percent.mt",
                      display.progress = FALSE, block.size = 500)

# Optional cell-cycle regression. In Seurat 5.0.1, scoring requires a joined
# data layer. Score on a temporary joined copy, preserving the sample layers
# in the object used for Harmony integration.
if (isTRUE(opt$cellcycle)) {
  gene_s <- cc.genes$s.genes
  gene_g2m <- cc.genes$g2m.genes
  if (opt$species == "mmu") {
    mouse_case <- function(x) paste0(toupper(substr(x, 1, 1)), tolower(substring(x, 2)))
    gene_s <- mouse_case(gene_s)
    gene_g2m <- mouse_case(gene_g2m)
  }
  gene_s <- intersect(gene_s, rownames(combined))
  gene_g2m <- intersect(gene_g2m, rownames(combined))
  if (!length(gene_s) || !length(gene_g2m)) stop("Cell-cycle marker genes not found.")
  scoring.object <- JoinLayers(combined, assay = "RNA")
  scoring.object <- CellCycleScoring(scoring.object, s.features = gene_s,
                                      g2m.features = gene_g2m, set.ident = TRUE)
  combined <- AddMetaData(combined, scoring.object[[]][, c("S.Score", "G2M.Score", "Phase")])
  rm(scoring.object)
  combined <- ScaleData(combined, vars.to.regress = c("percent.mt", "S.Score", "G2M.Score"),
                        display.progress = FALSE, block.size = 500)
}

# 3. PCA and Harmony integration of the sample-specific layers.
combined <- RunPCA(combined, npcs = 50, verbose = FALSE)
if (ncol(Embeddings(combined, "pca")) < 30) stop("At least 30 PCs are required.")
combined <- IntegrateLayers(object = combined, method = HarmonyIntegration,
                            orig.reduction = "pca", new.reduction = "harmony",
                            verbose = FALSE)

# 4. Dimensionality reduction and clustering using the first 30 Harmony dimensions.
combined <- RunUMAP(combined, reduction = "harmony", dims = 1:30)
combined <- RunTSNE(combined, reduction = "harmony", dims = 1:30)
combined <- FindNeighbors(combined, reduction = "harmony", dims = 1:30)
res <- opt$resolution
resolutions <- sort(unique(c(round(seq(0, 1.2, 0.1), 1), res)))
combined <- FindClusters(combined, resolution = resolutions)
cluster.column <- paste0("RNA_snn_res.", res)
if (!cluster.column %in% colnames(combined[[]])) stop("Clustering resolution not found: ", res)
Idents(combined) <- cluster.column
cluster.labels <- levels(Idents(combined))
Idents(combined) <- factor(Idents(combined), levels = as.character(sort(as.numeric(cluster.labels))))
combined$seurat_clusters <- Idents(combined)
combined <- AddMetaData(combined, Embeddings(combined, "umap"))
combined <- AddMetaData(combined, Embeddings(combined, "tsne"))
combined <- JoinLayers(combined, assay = "RNA")

# 5. Save the analysis object and cell-level results.
saveRDS(combined, file.path(sumfiles, "all.combined.rds"))
writeLines(capture.output(sessionInfo()), file.path(sumfiles, "sessionInfo.txt"))
writeLines(capture.output(dput(opt)), file.path(sumfiles, "analysis_parameters.txt"))
meta <- combined[[]]
umap <- Embeddings(combined, "umap")
tsne <- Embeddings(combined, "tsne")
write.table(data.frame(barcode = rownames(meta), umap, tsne, cluster = combined$seurat_clusters),
            file.path(od3, "Cluster_info.xls"), sep = "\t", quote = FALSE, row.names = FALSE)
write.csv(data.frame(Barcode = rownames(meta), Cluster = combined$seurat_clusters),
          file.path(od3, "seurat_cluster.csv"), row.names = FALSE, quote = FALSE)
write.csv(data.frame(Barcode = rownames(umap), `UMAP-1` = umap[, 1], `UMAP-2` = umap[, 2], check.names = FALSE),
          file.path(od3, "UMAP_projection.csv"), row.names = FALSE, quote = FALSE)
write.csv(data.frame(Barcode = rownames(tsne), `TSNE-1` = tsne[, 1], `TSNE-2` = tsne[, 2], check.names = FALSE),
          file.path(od3, "TSNE_projection.csv"), row.names = FALSE, quote = FALSE)
qc <- data.frame(barcode = rownames(meta))
if ("Phase" %in% colnames(meta)) qc$Phase <- meta$Phase
qc$nGene <- meta$nFeature_RNA
qc$nUMI <- meta$nCount_RNA
qc$percent.mito <- meta$percent.mt
for (g in intersect(c("percent.hb", "percent.ribo"), colnames(meta))) qc[[g]] <- meta[[g]]
write.table(qc, file.path(od1, "1.nGene_nUMI_percent.mito.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
cluster.count <- as.data.frame(table(combined$seurat_clusters))
colnames(cluster.count) <- c("cluster", "number")
write.table(cluster.count, file.path(od3, "Cluster_num_stat.xls"), sep = "\t", quote = FALSE, row.names = FALSE)
for (g in c("sampleinf", "stim", intersect(c("Group1", "Group2", "Group3"), colnames(meta)))) {
  counts <- table(meta[[g]], combined$seurat_clusters)
  percentages <- round(prop.table(counts, margin = 1) * 100, 2)
  suffix <- switch(g, sampleinf = "Sample", stim = "Group", g)
  group.table <- function(x) {
    out <- data.frame(rownames(x), as.matrix(x), check.names = FALSE, row.names = NULL)
    names(out)[1] <- suffix
    out
  }
  write.table(group.table(counts), file.path(od3, paste0("nCells_per_Cluster_per_", suffix, ".txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(group.table(percentages), file.path(od3, paste0("Percentage_per_Cluster_per_", suffix, ".txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# 6. Standard QC and clustering plots using public R functions only.
save_plot <- function(plot, filename, width, height) {
  pdf(filename, width = width, height = height)
  on.exit(dev.off())
  print(plot)
}
features <- intersect(c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.hb", "percent.ribo"), colnames(meta))
save_plot(VlnPlot(combined, features = features, group.by = "sampleinf", pt.size = 0, ncol = 3),
          file.path(od1, "1.nGene_nUMI_percent.mito.pdf"), 15, 6)
p1 <- FeatureScatter(combined, feature1 = "nCount_RNA", feature2 = "percent.mt", group.by = "sampleinf")
p2 <- FeatureScatter(combined, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", group.by = "sampleinf")
save_plot(plot_grid(p1, p2), file.path(od1, "2.percent.mito_and_nGene_associate_with_nUMI.pdf"), 16, 6)
save_plot(ElbowPlot(combined, ndims = 50), file.path(od2, "6.pc50_sd.pdf"), 7, 7)
save_plot(clustree(meta, prefix = "RNA_snn_res."), file.path(od3, "clustree.pdf"), 12, 12)
for (reduction in c("umap", "tsne")) {
  label <- if (reduction == "umap") "UMAP" else "TSNE"
  p1 <- DimPlot(combined, reduction = reduction, group.by = "stim")
  p2 <- DimPlot(combined, reduction = reduction, group.by = "seurat_clusters", label = TRUE)
  save_plot(plot_grid(p1, p2), file.path(od3, paste0("Cell_cluster_resolution.", res, "_by", label, ".pdf")), 16, 7)
  for (g in c("sampleinf", "stim", intersect(c("Group1", "Group2", "Group3"), colnames(meta)))) {
    n <- length(unique(meta[[g]]))
    nc <- min(n, 4)
    suffix <- switch(g, sampleinf = "sample", stim = "group", tolower(g))
    p <- DimPlot(combined, reduction = reduction, group.by = "seurat_clusters",
                 split.by = g, label = TRUE, ncol = nc)
    save_plot(p, file.path(od3, paste0("Cell_cluster_with_", suffix, "_by", label, ".pdf")),
              5 * nc, 5 * ceiling(n / nc))
  }
}
message("Analysis complete. Seurat object: ", file.path(sumfiles, "all.combined.rds"))
