# ================================================================
# U02_annotate_clusters.R
#
# Add the cell type labels to the 21 clusters of the integrated object (output of U01): the metadata
# columns major_cluster and minor_cluster are filled by cluster number, and the object is saved as
# rename.rds. The clusters (seurat_clusters) are not changed.
# Used for: the labels of all single-cell analyses and figures (annotation of 2026-11-30).
#
# The object of the article was labelled in two steps (a first annotation, then the revision of
# 2026-11-30 that renamed clusters 3, 6, 7, 8, 15, 18, 19 and 20), and the participant codes in its
# sample names were then replaced by CC, LL and ZZ. This script assigns the final labels in one step.
#
# Input : <BIGU_BASE>/upstream_input/all.combined.rds (metadata column seurat_clusters with the values 0 to 20)
# Output: <BIGU_BASE>/rename.rds
# ================================================================

suppressPackageStartupMessages(library(Seurat))

base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
in.rds  <- file.path(base.dir, "upstream_input", "all.combined.rds")
out.rds <- file.path(base.dir, "rename.rds")
if (!file.exists(in.rds)) stop("Integrated object not found: ", in.rds)
if (file.exists(out.rds)) stop("The output file exists and is not overwritten: ", out.rds)

# ---- annotation table (cluster number, subpopulation label, major cell type) ----
anno <- data.frame(
  cluster = 0:20,
  minor_cluster = c(
    "0.CD4_C01_CCR7|Tn4", "1.CD8_C01_ITGB1|Tem8", "2.Mono_C01_S100A8|Mono/macro", "3.NK_C01_KLRC2|NK",
    "4.CD4_C03_GPR183|Tcm4", "5.CD8_C02_GZMK|Tem8", "6.NK_C02_SH2D1B|NK", "7.Unassigned_C01",
    "8.gdT_KLRC1|gdT", "9.CD8_C03_LEF1|Tn8", "10.B_C01_TCL1A|GCB", "11.B_C02_OSBPL10|IB",
    "12.Megakaryocytes|Mk", "13.Mono_C02_FCGR3A|Mono/macro", "14.CD4_C06_CTLA4|Treg4", "15.Unassigned_C02_KLF12",
    "16.DC_C01_FCER1A|cDC", "17.Plasma cells|PC", "18.DC_C02_ITM2C|pDC",
    "19.Basophils|Baso", "20.Unassigned_C03"),
  major_cluster = c(
    "CD4 + T cells", "CD8 + T cells", "Monocytes", "NK cells", "CD4 + T cells", "CD8 + T cells",
    "NK cells", "Unassigned", "CD4 + T cells", "CD8 + T cells", "B lymphocytes", "B lymphocytes",
    "Platelets", "Monocytes", "CD4 + T cells", "Unassigned", "Monocytes", "B lymphocytes", "Monocytes",
    "Basophils", "Unassigned"),
  stringsAsFactors = FALSE
)

obj <- readRDS(in.rds)
if (!"seurat_clusters" %in% colnames(obj@meta.data)) stop("The metadata have no column seurat_clusters.")
cl <- as.integer(as.character(obj@meta.data$seurat_clusters))
idx <- match(cl, anno$cluster)
if (anyNA(idx)) stop("seurat_clusters has values other than 0 to 20.")

obj@meta.data$minor_cluster <- anno$minor_cluster[idx]
obj@meta.data$major_cluster <- anno$major_cluster[idx]

n.cells <- table(factor(cl, levels = anno$cluster))
print(data.frame(anno, n_cells = as.integer(n.cells)))

saveRDS(obj, out.rds)
if (!file.exists(out.rds)) stop("The object was not saved: ", out.rds)
message("Annotated object written to ", out.rds)
