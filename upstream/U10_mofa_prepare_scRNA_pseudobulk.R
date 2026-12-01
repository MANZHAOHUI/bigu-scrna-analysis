#!/usr/bin/env Rscript
# ================================================================
# U10_mofa_prepare_scRNA_pseudobulk.R
#
# Pseudobulk transcriptome for the multi-omics factor analysis: raw counts summed over all cells of
# each sample, expression filter, TMM normalisation, log2 counts per million, the 1,000 most variable
# genes, z-score per gene.
# Used for: the transcriptome layer of the MOFA2 / MEFISTO model (Fig. 7, Fig. S6).
#
# Input : <BIGU_BASE>/rename.rds
# Output: <BIGU_BASE>/upstream/U10_mofa_prepare_scRNA_pseudobulk/
#
# Working script of the study team, as run for the article. For this repository the file paths were
# replaced by paths relative to BIGU_BASE, the participant codes were changed to CC, LL and ZZ and
# the comments and messages were translated into English; the code is otherwise unchanged
# (see README, Upstream analyses).
# ================================================================

## Sum the raw single-cell RNA counts over the cells of each sample (pseudobulk),
## filter low expression, apply TMM + log2CPM, select by variance and z-score the rows,
## and write the result as the scRNA_bulk view of MOFA2.

suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
  library(edgeR)
  library(readr)
})

## -------------------- 1. Paths and parameters --------------------
base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
file_path <- file.path(base.dir, "rename.rds")
outdir <- file.path(base.dir, "upstream", "U10_mofa_prepare_scRNA_pseudobulk")

ASSAY_NAME <- "RNA"
SAMPLE_COL <- "sampleinf"
VIEW_NAME <- "scRNA_bulk"

MIN_COUNT_IN_ANY_SAMPLE <- 100L
MIN_DETECTED_SAMPLE_FRACTION <- 0.25
MAX_FEATURES_SC_RNA <- 1000L
LOGCPM_PRIOR_COUNT <- 2
DO_FEATURE_ZSCORE <- TRUE

for (d in c("01_intermediate", "02_mofa_input")) {
  dir.create(file.path(outdir, d), recursive = TRUE, showWarnings = FALSE)
}

## -------------------- 2. Sample names --------------------
sample_map <- c(
  CC0322 = "CC_Day0",
  CC0329 = "CC_Day7",
  CC0405 = "CC_Day14",
  CC0411 = "CC_Day21",
  ZZ0322 = "ZZ_Day0",
  ZZ0329 = "ZZ_Day7",
  ZZ0405 = "ZZ_Day14",
  ZZ0411 = "ZZ_Day21",
  LL0322 = "LL_Day0",
  LL0329 = "LL_Day7",
  LL0405 = "LL_Day14",
  LL0411 = "LL_Day21"
)
all_samples <- unname(sample_map)

## -------------------- 3. Helper functions --------------------
write_matrix_tsv <- function(mat, file) {
  out <- data.frame(
    feature = rownames(mat),
    mat,
    check.names = FALSE
  )
  readr::write_tsv(out, file)
}

zscore_rows <- function(mat) {
  mu <- rowMeans(mat)
  s <- apply(mat, 1, sd)
  keep <- is.finite(mu) & is.finite(s) & s > 0

  mat <- mat[keep, , drop = FALSE]
  sweep(sweep(mat, 1, mu[keep], "-"), 1, s[keep], "/")
}

sum_duplicate_gene_rows <- function(mat) {
  gene_names <- rownames(mat)

  if (is.null(gene_names) || anyNA(gene_names) || any(gene_names == "")) {
    stop("The RNA count matrix has missing or empty gene names.")
  }

  if (!anyDuplicated(gene_names)) {
    return(mat)
  }

  unique_genes <- unique(gene_names)
  row_aggregation <- Matrix::sparseMatrix(
    i = match(gene_names, unique_genes),
    j = seq_along(gene_names),
    x = 1,
    dims = c(length(unique_genes), length(gene_names))
  )

  out <- row_aggregation %*% mat
  rownames(out) <- unique_genes
  colnames(out) <- colnames(mat)
  out
}

## Works with the Seurat v4 Assay and the Seurat v5 Assay5.
get_raw_counts <- function(object, assay_name) {
  if (!assay_name %in% SeuratObject::Assays(object)) {
    stop("Assay not found in the Seurat object: ", assay_name)
  }

  assay_obj <- object[[assay_name]]

  if (inherits(assay_obj, "Assay5")) {
    layer_names <- SeuratObject::Layers(assay_obj)
    count_layers <- grep("^counts($|\\.)", layer_names, value = TRUE)

    if (length(count_layers) == 0) {
      stop("No counts layer found in the RNA assay.")
    }

    if (!(length(count_layers) == 1 && identical(count_layers, "counts"))) {
      object <- SeuratObject::JoinLayers(
        object,
        assay = assay_name,
        layers = count_layers,
        new = "counts"
      )
    }

    counts <- SeuratObject::LayerData(
      object,
      assay = assay_name,
      layer = "counts"
    )
  } else {
    counts <- SeuratObject::GetAssayData(
      object,
      assay = assay_name,
      slot = "counts"
    )
  }

  if (!inherits(counts, "Matrix")) {
    counts <- Matrix::Matrix(counts, sparse = TRUE)
  }
  counts@x <- as.double(counts@x)

  counts
}

## -------------------- 4. Read the object and map the samples --------------------
if (!file.exists(file_path)) {
  stop("Seurat RDS file not found: ", file_path)
}

seurat_obj <- readRDS(file_path)
meta <- seurat_obj@meta.data

if (!SAMPLE_COL %in% colnames(meta)) {
  stop("Column missing in the Seurat metadata: ", SAMPLE_COL)
}

sample_original <- trimws(as.character(meta[[SAMPLE_COL]]))
sample_name <- unname(sample_map[sample_original])

if (anyNA(sample_name)) {
  stop(
    "sampleinf values not defined in sample_map: ",
    paste(unique(sample_original[is.na(sample_name)]), collapse = ", ")
  )
}

missing_samples <- setdiff(all_samples, unique(sample_name))
if (length(missing_samples) > 0) {
  stop("Expected samples missing in the Seurat object: ", paste(missing_samples, collapse = ", "))
}

cell_names <- rownames(meta)

## -------------------- 5. Pseudobulk over all cells --------------------
counts <- get_raw_counts(seurat_obj, ASSAY_NAME)

missing_cells <- setdiff(cell_names, colnames(counts))
if (length(missing_cells) > 0) {
  stop("Some cells of the metadata are not in the RNA counts.")
}

counts <- counts[, cell_names, drop = FALSE]
counts <- sum_duplicate_gene_rows(counts)

sample_index <- match(sample_name, all_samples)
aggregation_design <- Matrix::sparseMatrix(
  i = seq_along(cell_names),
  j = sample_index,
  x = 1,
  dims = c(length(cell_names), length(all_samples)),
  dimnames = list(cell_names, all_samples)
)

raw_pseudobulk <- as.matrix(counts %*% aggregation_design)
rownames(raw_pseudobulk) <- rownames(counts)
colnames(raw_pseudobulk) <- all_samples

if (any(colSums(raw_pseudobulk) <= 0)) {
  stop("The pseudobulk library size of at least one sample is 0.")
}

saveRDS(
  raw_pseudobulk,
  file.path(outdir, "01_intermediate", "scRNA_bulk_raw_pseudobulk_counts.rds")
)

## -------------------- 6. Low-expression filter --------------------
min_detected_samples <- max(
  1L,
  ceiling(MIN_DETECTED_SAMPLE_FRACTION * ncol(raw_pseudobulk))
)

keep_expression <-
  apply(raw_pseudobulk, 1, max) >= MIN_COUNT_IN_ANY_SAMPLE &
  rowSums(raw_pseudobulk > 0) >= min_detected_samples

filtered_counts <- raw_pseudobulk[keep_expression, , drop = FALSE]
if (nrow(filtered_counts) == 0) {
  stop("No gene left after the low-expression filter.")
}

## -------------------- 7. TMM + log2CPM --------------------
dge <- edgeR::DGEList(counts = filtered_counts)
dge <- edgeR::calcNormFactors(dge, method = "TMM")

mat_t <- edgeR::cpm(
  dge,
  log = TRUE,
  prior.count = LOGCPM_PRIOR_COUNT
)

## -------------------- 8. Variance filter and top 1000 --------------------
rv <- apply(mat_t, 1, var, na.rm = TRUE)
keep_var <- is.finite(rv) & rv > 0
mat_t <- mat_t[keep_var, , drop = FALSE]
rv <- rv[keep_var]

if (nrow(mat_t) == 0) {
  stop("No gene left after removing the genes with zero variance.")
}

ordered_features <- names(sort(rv, decreasing = TRUE))
if (length(ordered_features) > MAX_FEATURES_SC_RNA) {
  ordered_features <- ordered_features[seq_len(MAX_FEATURES_SC_RNA)]
}

mat_t <- mat_t[ordered_features, , drop = FALSE]
rv <- rv[ordered_features]

logcpm_mat <- mat_t
final_mat <- if (DO_FEATURE_ZSCORE) zscore_rows(logcpm_mat) else logcpm_mat

if (nrow(final_mat) == 0) {
  stop("The final MOFA2 input matrix has no gene left.")
}

## -------------------- 9. Save the output --------------------
saveRDS(
  logcpm_mat,
  file.path(outdir, "01_intermediate", "scRNA_bulk_logCPM_matrix.rds")
)

write_matrix_tsv(
  final_mat,
  file.path(outdir, "02_mofa_input", "scRNA_bulk_mofa_input.tsv")
)

saveRDS(
  final_mat,
  file.path(outdir, "02_mofa_input", "scRNA_bulk_mofa_input_matrix.rds")
)

saveRDS(
  setNames(list(final_mat), VIEW_NAME),
  file.path(outdir, "02_mofa_input", "scRNA_bulk_mofa_input_matrices.rds")
)

feature_metadata <- data.frame(
  view = VIEW_NAME,
  feature = rownames(final_mat),
  check.names = FALSE
)

readr::write_tsv(
  feature_metadata,
  file.path(outdir, "02_mofa_input", "feature_metadata.tsv")
)

summary_table <- data.frame(
  view = VIEW_NAME,
  samples = ncol(final_mat),
  raw_genes = nrow(raw_pseudobulk),
  genes_after_expression_filter = nrow(filtered_counts),
  final_features = nrow(final_mat),
  normalization = "edgeR_TMM_log2CPM",
  feature_selection = "remove_zero_variance_then_top_variance",
  final_zscore = DO_FEATURE_ZSCORE
)

readr::write_tsv(
  summary_table,
  file.path(outdir, "02_mofa_input", "preprocessing_summary.tsv")
)

message("Finished: ", file.path(outdir, "02_mofa_input"))
