# ================================================================
# Bigu scRNA-seq - 06e_DEG_to_Metascape_8patterns.R
#
# Purpose:
#   Sort the ANOVA DEGs of the 20 minor clusters by the shape of their trajectory (up or down
#   in each consecutive interval) into 8 patterns (2^3) and write one Metascape
#   "Multiple Gene List" input file per pattern (one gene list per cluster).
#
# The 8 patterns (order = three consecutive intervals D0->D7 . D7->D14 . D14->D21; U = up, D = down):
#   interval changes (all betas are relative to Day 0, so the Day 0 level is 0):
#     seg1 = b7  - 0    (D0->D7)
#     seg2 = b14 - b7   (D7->D14)
#     seg3 = b21 - b14  (D14->D21)
#   pattern = paste0(sign(seg1), sign(seg2), sign(seg3)), e.g.
#   UUU up-up-up      UUD up-up-down    UDU up-down-up    UDD up-down-down
#   DUU down-up-up    DUD down-up-down  DDU down-down-up  DDD down-down-down
#   (UUD = up, up, then down, i.e. peak at Day 14)
#
# Note: the pattern uses only the sign of each interval change (no gating by per-time-point P values),
#   so every DEG falls into exactly one of the 8 bins; DEG status is given by the input file itself
#   (pre-filtered) or by the optional fdr.aov cutoff. An interval change of exactly 0 or a missing beta -> no direction, dropped.
#
# At most 3000 genes per cluster and pattern (Metascape limit per list):
#   above 3000, the top 3000 by mean effect size avg_abs_beta = mean(|b7|,|b14|,|b21|)
#   (mean absolute deviation from Day 0) are kept.
#   The pattern defines the shape and avg_abs_beta the magnitude; the two are kept separate.
#
# Conventions (checked against 06_minor_cluster_DEG_GWAS_analysis.R):
#   - DEG files: DEGs/cluster_0.xlsx ... cluster_19.xlsx (relative to BIGU_BASE)
#   - gene column: outcome
#   - direction columns: beta.exposure7/14/21 (relative to Day 0; positive = upregulated)
#   - minor_fixed names follow the same rule as in 06_minor_cluster_DEG_GWAS_analysis.R
#   - cluster_i.xlsx corresponds to the minor_cluster with numeric prefix i
#
# No .RData needed: the map is rebuilt from rename.rds (in BIGU_BASE) when available,
#   otherwise taken from 06_DEG_GWAS_minor_new/rds/analysis_results.rds$cluster.map.
#
# Outputs (in out.dir):
#   Metascape_UUU_up_up_up.txt ... Metascape_DDD_down_down_down.txt (8 files)
#   metascape_8pattern_count_matrix.csv     - genes per cluster x pattern (wide table)
#   metascape_8pattern_gene_long.csv        - one row per gene (with pattern / rank / kept)
#   metascape_8pattern_heatmap.png          - heatmap of counts per cluster x pattern (base_size = 14)
# ================================================================

suppressWarnings(suppressMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
}))

# ================================================================
# CONFIG
# ================================================================
base.dir       <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
deg.dir        <- file.path(base.dir, "DEGs")
seurat.rds     <- file.path(base.dir, "rename.rds")
fallback.map   <- file.path(base.dir, "06_DEG_GWAS_minor_new", "rds", "analysis_results.rds")
out.dir        <- file.path(base.dir, "06_DEG_GWAS_minor_new", "metascape_8pattern")

CLUSTER_IDS    <- 0:19        # cluster_0 .. cluster_19 (20 minor clusters)
GENE_COL       <- "outcome"

MAX_PER_LIST   <- 3000        # Metascape limit per list; longer lists per cluster and pattern are truncated
FDR_CUTOFF     <- NA          # DEG cutoff on fdr.aov. NA = every row counts as a DEG (as in script 06)

# The 8 patterns (Day 7 . Day 14 . Day 21)
PATTERNS <- c("UUU","UUD","UDU","UDD","DUU","DUD","DDU","DDD")
pat_label <- function(p) paste(c(U="up", D="down")[strsplit(p, "")[[1]]], collapse = "-")

dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)

# ================================================================
# Helper functions
# ================================================================
# minor_fixed names (same rule as in script 06)
make_minor_fixed <- function(x) {
  # Deposited object (annotation of 2026-11-30): all labels unique after stripping
  gsub("\\|.*$", "", gsub("^[0-9]+\\.", "", as.character(x)))
}
# Clean the Metascape list names (Name column only, genes unchanged)
safe_name <- function(x) gsub("_+$", "", gsub("[^A-Za-z0-9_]+", "_", x))
# beta sign -> U/D (0 or NA -> NA, gene not assigned to any of the 8 bins)
sgn_ud <- function(b) dplyr::case_when(is.na(b) ~ NA_character_, b > 0 ~ "U", b < 0 ~ "D", TRUE ~ NA_character_)

# ================================================================
# SECTION 1: build the cluster_num -> minor_fixed map
# ================================================================
cat("================================================================\n")
cat("=== SECTION 1: build cluster_num -> minor_fixed map ===\n")
cat("================================================================\n")

build_map_from_seurat <- function(rds.path) {
  if (!file.exists(rds.path)) return(NULL)
  cat(sprintf("Loading Seurat object: %s ...\n", rds.path))
  obj <- readRDS(rds.path)
  md  <- tryCatch(obj@meta.data, error = function(e) NULL)
  if (is.null(md) || !"minor_cluster" %in% colnames(md)) {
    cat("  [WARN] rename.rds has no 'minor_cluster' column.\n"); return(NULL)
  }
  data.frame(minor_cluster = as.character(md$minor_cluster), stringsAsFactors = FALSE) %>%
    dplyr::mutate(
      cluster_num = suppressWarnings(as.integer(gsub("^([0-9]+)\\..*", "\\1", minor_cluster))),
      minor_fixed = make_minor_fixed(minor_cluster)
    ) %>%
    dplyr::filter(!is.na(cluster_num)) %>%
    dplyr::distinct(cluster_num, minor_fixed) %>%
    dplyr::arrange(cluster_num)
}
build_map_from_fallback <- function(rds.path) {
  if (!file.exists(rds.path)) return(NULL)
  cat(sprintf("Falling back to saved cluster.map: %s ...\n", rds.path))
  res <- tryCatch(readRDS(rds.path), error = function(e) NULL)
  cm  <- res$cluster.map
  if (is.null(cm)) return(NULL)
  cm %>% dplyr::distinct(cluster_num, minor_fixed) %>% dplyr::arrange(cluster_num)
}

cluster.map <- build_map_from_seurat(seurat.rds)
if (is.null(cluster.map)) cluster.map <- build_map_from_fallback(fallback.map)
if (is.null(cluster.map)) stop("Could not build the cluster_num -> minor_fixed map: check rename.rds or analysis_results.rds.")
if (anyDuplicated(cluster.map$minor_fixed) > 0) {
  stop("Duplicated cluster names after stripping the prefixes - this object is not the 2026-11-30 annotation (see README).")
}

cat("\ncluster_num -> minor_fixed:\n")
print(as.data.frame(cluster.map), row.names = FALSE)

# ================================================================
# SECTION 2: read the DEG files and assign each gene to one of the 8 patterns
# ================================================================
cat("\n================================================================\n")
cat("=== SECTION 2: read DEG files & assign 8 segment-patterns ===\n")
cat("================================================================\n")

req.cols <- c(GENE_COL,
              "beta.exposure7", "beta.exposure14", "beta.exposure21")

all.rows <- list()
for (i in CLUSTER_IDS) {
  fn <- file.path(deg.dir, paste0("cluster_", i, ".xlsx"))
  if (!file.exists(fn)) { cat(sprintf("  cluster_%d: FILE NOT FOUND — skipped\n", i)); next }

  df <- readxl::read_excel(fn)
  miss <- setdiff(req.cols, colnames(df))
  if (length(miss) > 0) {
    cat(sprintf("  cluster_%d: [WARN] missing columns: %s — skipped\n", i, paste(miss, collapse = ", ")))
    next
  }

  cname <- cluster.map$minor_fixed[cluster.map$cluster_num == i]
  cname <- if (length(cname) == 1) cname else paste0("Unknown_", i)

  d <- df %>%
    dplyr::transmute(
      cluster_num = i,
      minor_fixed = cname,
      gene = trimws(as.character(.data[[GENE_COL]])),
      b7  = suppressWarnings(as.numeric(beta.exposure7)),
      b14 = suppressWarnings(as.numeric(beta.exposure14)),
      b21 = suppressWarnings(as.numeric(beta.exposure21)),
      fdr.aov = if ("fdr.aov" %in% colnames(df)) suppressWarnings(as.numeric(fdr.aov)) else NA_real_
    ) %>%
    dplyr::filter(!is.na(gene), gene != "")

  n.raw <- nrow(d)

  # optional: FDR filter for DEG status
  if (!is.na(FDR_CUTOFF) && "fdr.aov" %in% colnames(df)) {
    d <- dplyr::filter(d, !is.na(fdr.aov) & fdr.aov < FDR_CUTOFF)
  }

  # remove duplicates within each cluster
  d <- d %>% dplyr::distinct(gene, .keep_all = TRUE)

  # 8-pattern (shape of the interval changes) + mean effect size (absolute deviation from Day 0)
  d <- d %>%
    dplyr::mutate(
      seg1 = b7,          # D0->D7  (Day 0 level is 0, so = b7)
      seg2 = b14 - b7,    # D7->D14
      seg3 = b21 - b14,   # D14->D21
      s1 = sgn_ud(seg1),
      s2 = sgn_ud(seg2),
      s3 = sgn_ud(seg3),
      avg_abs_beta = rowMeans(cbind(abs(b7), abs(b14), abs(b21)), na.rm = TRUE),
      pattern = ifelse(is.na(s1) | is.na(s2) | is.na(s3), NA_character_, paste0(s1, s2, s3))
    )

  n.drop <- sum(is.na(d$pattern))
  cat(sprintf("  cluster_%-2d -> %-22s | rows=%d used=%d  (no direction, dropped %d)\n",
              i, cname, n.raw, nrow(d), n.drop))
  all.rows[[as.character(i)]] <- d
}

if (length(all.rows) == 0) stop("No DEG file could be read; check the deg.dir path and file names.")
deg.long <- dplyr::bind_rows(all.rows)

# Rank by mean effect size within each group (used for the 3000 cutoff); single source of truth
deg.long <- deg.long %>%
  dplyr::group_by(cluster_num, pattern) %>%
  dplyr::mutate(
    rank_in_group = ifelse(is.na(pattern), NA_integer_,
                           rank(-avg_abs_beta, ties.method = "first")),
    kept_in_list  = !is.na(pattern) & rank_in_group <= MAX_PER_LIST
  ) %>%
  dplyr::ungroup()

# Overall pattern distribution
cat("\n8-pattern overall distribution (genes without direction removed):\n")
print(table(factor(deg.long$pattern[!is.na(deg.long$pattern)], levels = PATTERNS)))

# ================================================================
# SECTION 3: write the 8 Metascape multiple-list files
# ================================================================
cat("\n================================================================\n")
cat("=== SECTION 3: write 8 Metascape multi-list files ===\n")
cat("================================================================\n")

clu.order <- cluster.map %>%
  dplyr::filter(cluster_num %in% unique(deg.long$cluster_num)) %>%
  dplyr::arrange(cluster_num)

write_pattern_file <- function(p) {
  lines   <- c("#Name\tGenes")
  n_lists <- 0L
  capped  <- character(0)
  for (k in seq_len(nrow(clu.order))) {
    cnum  <- clu.order$cluster_num[k]
    cname <- clu.order$minor_fixed[k]

    grp <- deg.long %>% dplyr::filter(cluster_num == cnum, pattern == p)
    if (nrow(grp) == 0) next
    if (nrow(grp) > MAX_PER_LIST) capped <- c(capped, sprintf("%s(%d)", cname, nrow(grp)))

    genes <- grp %>% dplyr::filter(kept_in_list) %>% dplyr::pull(gene) %>% unique()
    genes <- genes[!is.na(genes) & genes != ""]
    if (length(genes) == 0) next

    lines   <- c(lines, paste0(safe_name(cname), "\t", paste(genes, collapse = ",")))
    n_lists <- n_lists + 1L
  }
  out.path <- file.path(out.dir, sprintf("Metascape_%s_%s.txt", p, gsub("-", "_", pat_label(p))))
  writeLines(lines, out.path, useBytes = TRUE)
  cat(sprintf("[SAVED] %-34s (%s | %d clusters%s)\n",
              basename(out.path), pat_label(p), n_lists,
              if (length(capped)) paste0(" | capped@", MAX_PER_LIST, ": ", paste(capped, collapse = ", ")) else ""))
  invisible(n_lists)
}

for (p in PATTERNS) write_pattern_file(p)

# ================================================================
# SECTION 4: QC - count matrix / per-gene table / heatmap
# ================================================================
cat("\n================================================================\n")
cat("=== SECTION 4: QC ===\n")
cat("================================================================\n")

# Counts per cluster x pattern (wide table, all 8 columns present)
count.long <- deg.long %>%
  dplyr::filter(!is.na(pattern)) %>%
  dplyr::count(cluster_num, minor_fixed, pattern, name = "n")

count.wide <- count.long %>%
  tidyr::pivot_wider(names_from = pattern, values_from = n, values_fill = 0)
for (p in PATTERNS) if (!p %in% colnames(count.wide)) count.wide[[p]] <- 0L
count.wide <- count.wide %>%
  dplyr::mutate(total = rowSums(dplyr::across(dplyr::all_of(PATTERNS)))) %>%
  dplyr::select(cluster_num, minor_fixed, dplyr::all_of(PATTERNS), total) %>%
  dplyr::arrange(cluster_num)

cat("\nGenes per cluster x 8-pattern (counts before truncation):\n")
print(as.data.frame(count.wide), row.names = FALSE)

n.drop.total <- sum(is.na(deg.long$pattern))
cat(sprintf("\nOverall: assignable gene entries=%d | dropped (no direction)=%d | cluster x pattern lists truncated at 3000=%d\n",
            sum(!is.na(deg.long$pattern)), n.drop.total,
            deg.long %>% dplyr::filter(!is.na(pattern)) %>%
              dplyr::count(cluster_num, pattern) %>%
              dplyr::filter(n > MAX_PER_LIST) %>% nrow()))

write.csv(count.wide,
          file.path(out.dir, "metascape_8pattern_count_matrix.csv"), row.names = FALSE)
write.csv(
  deg.long %>% dplyr::select(cluster_num, minor_fixed, gene,
                             b7, b14, b21,
                             seg1, seg2, seg3, avg_abs_beta,
                             pattern, rank_in_group, kept_in_list),
  file.path(out.dir, "metascape_8pattern_gene_long.csv"), row.names = FALSE)
cat("[SAVED] metascape_8pattern_count_matrix.csv, metascape_8pattern_gene_long.csv\n")

# Heatmap: cluster x pattern (counts before truncation)
hm <- count.long
hm$pattern <- factor(hm$pattern, levels = PATTERNS,
                     labels = paste0(PATTERNS, "\n", vapply(PATTERNS, pat_label, character(1))))
p.hm <- ggplot(hm, aes(x = pattern, y = reorder(minor_fixed, cluster_num), fill = n)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = n), size = 3) +
  scale_fill_gradient(low = "#f2f4fb", high = "#1D2A5E", name = "#DEGs") +
  labs(
    title    = "DEG counts per minor cluster × trajectory shape",
    subtitle = "8 segment-patterns of (D0\u2192D7 \u00b7 D7\u2192D14 \u00b7 D14\u2192D21) | Bigu fasting time-course",
    x = "Pattern (D0\u2192D7 \u00b7 D7\u2192D14 \u00b7 D14\u2192D21)", y = "Minor cluster (minor_fixed)"
  ) +
  theme_bw(base_size = 14) +
  theme(
    axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 10),
    axis.title  = element_text(size = 13, face = "bold"),
    panel.grid  = element_blank()
  )
ggsave(file.path(out.dir, "metascape_8pattern_heatmap.png"),
       p.hm, width = 12, height = 9, dpi = 300)
cat("[SAVED] metascape_8pattern_heatmap.png\n")

# ================================================================
cat("\n================================================================\n")
cat("DONE. 8 Metascape files written to:\n")
cat(sprintf("  %s\n", out.dir))
for (p in PATTERNS)
  cat(sprintf("  Metascape_%s_%s.txt  (%s)\n", p, gsub("-", "_", pat_label(p)), pat_label(p)))
cat("Use each file as a Multiple Gene List input in Metascape.\n")
cat("================================================================\n")

