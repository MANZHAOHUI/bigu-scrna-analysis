# ==============================================================================
# 17_00_config.R
# Bigu scRNA-seq: validation in public fasting datasets - common configuration
#
# Defines paths, datasets and the pre-specified analysis parameters only; no computation.
# Every other 17_* script sources this file at each run (the configuration is not cached).
#
# Requirements: R >= 4.2; Windows (RStudio) or Linux.
# Packages: data.table, readxl, openxlsx, limma, edgeR, AUCell, GSEABase, MASS, ggplot2, patchwork
# ==============================================================================

# ---- 1. Paths ----------------------------------------------------------------
# Project data directory: set the environment variable BIGU_BASE before running (see README).
BASE_DIR <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(BASE_DIR) || !dir.exists(BASE_DIR)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")

OUT_DIR <- file.path(BASE_DIR, "17_public_validation")
DIR_RAW <- file.path(OUT_DIR, "data_public")   # downloaded public data
DIR_RDS <- file.path(OUT_DIR, "rds")           # intermediate results
DIR_TAB <- file.path(OUT_DIR, "tables")        # result tables
DIR_FIG <- file.path(OUT_DIR, "figures")       # figures
DIR_LOG <- file.path(OUT_DIR, "logs")          # run logs
DIR_BIGU <- file.path(OUT_DIR, "data_bigu")    # Bigu Metascape enrichment tables (one per trajectory, 8 in total; Result 4)

for (d in c(OUT_DIR, DIR_RAW, DIR_RDS, DIR_TAB, DIR_FIG, DIR_LOG)) {
  if (!dir.exists(d)) {
    ok <- dir.create(d, recursive = TRUE)
    if (!ok) stop("Could not create directory: ", d)
  }
}

# Bigu results (read only)
DEG_DIR <- file.path(BASE_DIR, "DEGs")                                   # cluster_0..19.xlsx
WE_DIR  <- file.path(BASE_DIR, "06_NDD_DEG_GWAS", "06f_weighted")        # Layer 1 / Layer 2 results
GS_DIR  <- file.path(BASE_DIR, "02_geneset_refinement")                  # GWAS gene sets used for AUCell

PATTERNS <- c("UUU", "UUD", "UDU", "UDD", "DUU", "DUD", "DDU", "DDD")       # the 8 trajectory patterns

BIGU_INPUTS <- c(
  file.path(DEG_DIR, paste0("cluster_", 0:19, ".xlsx")),
  file.path(DIR_BIGU, paste0("metascape_", PATTERNS, "_FINAL_GO.csv")),
  file.path(WE_DIR, "AD", "01_Layer1_cluster_weighted_AUCell.csv"),
  file.path(WE_DIR, "PD", "01_Layer1_cluster_weighted_AUCell.csv"),
  file.path(WE_DIR, "AD", "03_Layer2_gene_weighted_scores.csv"),
  file.path(WE_DIR, "PD", "03_Layer2_gene_weighted_scores.csv"),
  file.path(WE_DIR, "AD", "04_Layer2_gene_summary.csv"),
  file.path(WE_DIR, "PD", "04_Layer2_gene_summary.csv"),
  file.path(GS_DIR, "geneset_AD_PBMC_refined.csv"),
  file.path(GS_DIR, "geneset_PD_PBMC_refined.csv")
)

# ---- 2. Cluster numbers and manuscript names (Table 1) ------------------------
CLUSTER_NAMES <- c(
  "0" = "CD4_C01_CCR7",    "1" = "CD8_C01_ITGB1",   "2" = "Mono_C01_S100A8",
  "3" = "NK_C01_KLRC2",    "4" = "CD4_C03_GPR183",  "5" = "CD8_C02_GZMK",
  "6" = "NK_C02_SH2D1B",   "7" = "Unassigned_C01",  "8" = "gdT_KLRC1",
  "9" = "CD8_C03_LEF1",    "10" = "B_C01_TCL1A",    "11" = "B_C02_OSBPL10",
  "12" = "Platelets",      "13" = "Mono_C02_FCGR3A", "14" = "CD4_C06_CTLA4",
  "15" = "Unassigned_C02_KLF12", "16" = "DC_C01_FCER1A", "17" = "Plasma cells",
  "18" = "DC_C02_ITM2C",   "19" = "Basophils"
)
# The Layer 1 / Layer 2 tables (06f_weighted) use the object labels; only the platelet cluster differs from the manuscript name
WE_NAME_MAP <- c("Megakaryocytes" = "Platelets")


# ---- 3. Public data files ----------------------------------------------------
geo_url <- function(gse, kind, file) {
  stub <- paste0(substr(gse, 1, nchar(gse) - 3), "nnn")
  sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/%s/%s", stub, gse, kind, file)
}

DOWNLOADS <- data.frame(
  id = c("GSE165149_expr", "GSE165149_meta",
         "GSE173241_expr", "GSE173241_meta",
         "GSE164461_expr", "GSE164461_meta",
         "GSE236731_expr", "GSE236731_meta",
         "GSE252872_expr", "GSE252872_meta",
         "GSE252873_expr", "GSE252873_meta",
         "HGNC", "MGI_HOM", "MGI_MRK", "ABIS_SIG"),
  file = c("GSE165149_Gene_fpkm_fast_refed_baseline.csv.gz", "GSE165149_series_matrix.txt.gz",
           "GSE173241_normalized_gene_counts.txt.gz", "GSE173241_series_matrix.txt.gz",
           "GSE164461_FPKM.xlsx", "GSE164461_series_matrix.txt.gz",
           "GSE236731_deseq_normalized_counts.txt.gz", "GSE236731_series_matrix.txt.gz",
           "GSE252872_RNAseq_fasting_asyn.csv.gz", "GSE252872_series_matrix.txt.gz",
           "GSE252873_RNAseq_fasting_sham.csv.gz", "GSE252873_series_matrix.txt.gz",
           "hgnc_complete_set.txt", "HOM_MouseHumanSequence.rpt",
           "MRK_List2.rpt", "ABIS_sigmatrixRNAseq.txt"),
  url = c(geo_url("GSE165149", "suppl", "GSE165149_Gene_fpkm_fast_refed_baseline.csv.gz"),
          geo_url("GSE165149", "matrix", "GSE165149_series_matrix.txt.gz"),
          geo_url("GSE173241", "suppl", "GSE173241_normalized_gene_counts.txt.gz"),
          geo_url("GSE173241", "matrix", "GSE173241_series_matrix.txt.gz"),
          geo_url("GSE164461", "suppl", "GSE164461_FPKM.xlsx"),
          geo_url("GSE164461", "matrix", "GSE164461_series_matrix.txt.gz"),
          geo_url("GSE236731", "suppl", "GSE236731_deseq_normalized_counts.txt.gz"),
          geo_url("GSE236731", "matrix", "GSE236731_series_matrix.txt.gz"),
          geo_url("GSE252872", "suppl", "GSE252872_RNAseq_fasting_asyn.csv.gz"),
          geo_url("GSE252872", "matrix", "GSE252872_series_matrix.txt.gz"),
          geo_url("GSE252873", "suppl", "GSE252873_RNAseq_fasting_sham.csv.gz"),
          geo_url("GSE252873", "matrix", "GSE252873_series_matrix.txt.gz"),
          "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
          "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt",
          "https://www.informatics.jax.org/downloads/reports/MRK_List2.rpt",
          "https://raw.githubusercontent.com/giannimonaco/ABIS/master/data/sigmatrixRNAseq.txt"),
  stringsAsFactors = FALSE
)
DOWNLOADS$path <- file.path(DIR_RAW, DOWNLOADS$file)
raw_path <- function(id) {
  p <- DOWNLOADS$path[DOWNLOADS$id == id]
  if (length(p) != 1) stop("Unknown download entry: ", id)
  if (!file.exists(p)) stop("Public data file missing: ", p, "; run 17_01_download.R first")
  p
}

# ---- 4. Pre-specified analysis parameters (fixed before the results were seen) --
P_DEG_BIGU    <- 0.05    # nominal significance cutoff for Day 7 vs Day 0 in the Bigu DEG tables (as in the manuscript)
MIN_SET_SIZE  <- 10      # gene sets with fewer detectable genes in a public dataset are not tested
AUC_TOP_FRAC  <- 0.05    # AUCell aucMaxRank = 5% of the genes (as in Layer 1 of the manuscript)
SEED          <- 20261116   # only for ties in the AUCell ranking
EXPR_MIN_PROP <- 0.5     # a gene must be expressed (FPKM/count above cutoff) in at least half of the samples to enter the linear model
FPKM_MIN      <- 1       # expression cutoff for FPKM tables
COUNT_MIN     <- 10      # expression cutoff for count tables

# ---- 5. Pathway panels (the 15 named in Result 4 and Fig. 4b, 4c; none selected from the public data) --
# Members = Metascape hit genes of the term pooled over the 8 trajectories and all clusters (the pooled hit-gene sets of Fig. 4b);
# the mitochondrial core is the union of the three terms listed in the manuscript; Generic starvation is the reference of Fig. 4b.
PANELS <- data.frame(
  panel = c("Parkinson disease (KEGG)", "Alzheimer disease (KEGG)", "Huntington disease (KEGG)",
            "Amyotrophic lateral sclerosis (KEGG)", "Prion disease (KEGG)", "Pathways of neurodegeneration (KEGG)",
            "Mitochondrial core",
            "Ubiquitin-proteasome", "Autophagy-lysosome", "DNA damage repair",
            "Vesicular and endo-lysosomal trafficking", "Neurodevelopment and axon guidance",
            "Neuroinflammation", "Oxidative stress",
            "Generic starvation response"),
  group = c(rep("KEGG neurodegeneration pathway", 6), "Shared mitochondrial core",
            rep("Neurodegeneration-related program", 7), "Reference"),
  terms = c("hsa05012", "hsa05010", "hsa05016", "hsa05014", "hsa05020", "hsa05022",
            "WP111|R-HSA-1428517|GO:0009060",
            "GO:0006511", "GO:0006914", "R-HSA-73894", "R-HSA-5653656", "R-HSA-422475",
            "GO:0043122", "GO:0006979",
            "R-HSA-9711097"),
  stringsAsFactors = FALSE
)
P_REPL <- 0.05           # gene-level count: same direction as in Bigu and two-sided P < 0.05 in the dataset (2.5% expected by chance)

# ---- 6. Helpers ---------------------------------------------------------------
log_msg <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ", ..., "\n", sep = "")
}
check_inputs <- function() {
  miss <- BIGU_INPUTS[!file.exists(BIGU_INPUTS)]
  if (length(miss) > 0) stop("Bigu result files missing:\n", paste(miss, collapse = "\n"))
  invisible(TRUE)
}
