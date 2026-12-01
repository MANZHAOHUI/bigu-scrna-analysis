#!/usr/bin/env Rscript
# ================================================================
# U13_microbiome_function_enrichment.R
#
# Functional annotation of factor 5: the unigenes assigned to the 30 genera with the highest and the
# 30 genera with the lowest weights are compared with all other annotated unigenes by Fisher's exact
# test for each KEGG pathway; further descriptive analyses of the genus-level pathway proportions and
# of the KEGG abundance tables.
# Used for: Table S5, Fig. 7b (factor 5).
# Run: Rscript U13_microbiome_function_enrichment.R <input folder> <output folder>
#
# Input : the list of the selected genera of factor 5 and the KEGG annotation tables of the
#         metagenome (file names in section 1 of the script)
# Output: <output folder>/results, <output folder>/figures
#
# The block that wrote a README file in Chinese to the output folder was removed.
#
# Working script of the study team, as run for the article. For this repository the file paths were
# replaced by paths relative to BIGU_BASE, the participant codes were changed to CC, LL and ZZ and
# the comments and messages were translated into English; the code is otherwise unchanged
# (see README, Upstream analyses).
# ================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(ggplot2)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
base_dir <- if (length(args) >= 1) normalizePath(args[[1]], mustWork = TRUE) else getwd()
output_root <- if (length(args) >= 2) args[[2]] else file.path(base_dir, "microbiome_function_analysis")
results_dir <- file.path(output_root, "results")
figures_dir <- file.path(output_root, "figures")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

options(stringsAsFactors = FALSE)

message("Base directory: ", base_dir)
message("Output directory: ", normalizePath(output_root, mustWork = FALSE))

extract_genus <- function(x) {
  out <- rep(NA_character_, length(x))
  ok <- !is.na(x) & grepl(";g__", x, fixed = TRUE)
  out[ok] <- sub(";.*", "", sub(".*;g__", "", x[ok]))
  out[out == "" | out == "Unclassified"] <- NA_character_
  out
}

normalize_map_id <- function(x) sub("^ko", "map", x)

safe_fisher_greater <- function(a, b, c, d) {
  if (any(c(a, b, c, d) < 0) || (a + b == 0) || (c + d == 0)) return(NA_real_)
  fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE), alternative = "greater")$p.value
}

safe_wilcox <- function(x, y) {
  if (length(x) < 2 || length(y) < 2 || length(unique(c(x, y))) < 2) return(NA_real_)
  suppressWarnings(wilcox.test(x, y, alternative = "two.sided", exact = FALSE)$p.value)
}

safe_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 5 || length(unique(x[ok])) < 2 || length(unique(y[ok])) < 2) {
    return(c(rho = NA_real_, pvalue = NA_real_))
  }
  z <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  c(rho = unname(z$estimate), pvalue = z$p.value)
}

safe_kruskal <- function(values, groups) {
  ok <- is.finite(values)
  values <- values[ok]
  groups <- groups[ok]
  if (length(values) < 4 || length(unique(values)) < 2 || length(unique(groups)) < 2) return(NA_real_)
  suppressWarnings(kruskal.test(values ~ groups)$p.value)
}

safe_trend <- function(values, days) {
  ok <- is.finite(values)
  if (sum(ok) < 5 || length(unique(values[ok])) < 2) return(c(rho = NA_real_, pvalue = NA_real_))
  z <- suppressWarnings(cor.test(values[ok], days[ok], method = "spearman", exact = FALSE))
  c(rho = unname(z$estimate), pvalue = z$p.value)
}

write_csv <- function(x, filename) {
  fwrite(x, file.path(results_dir, filename), bom = TRUE, na = "")
}

# -----------------------------------------------------------------------------
# 1. Inputs and selected genera
# -----------------------------------------------------------------------------
factor_file <- file.path(base_dir, "Factor5_Microbiome_N30_selected_features.xlsx")
top_file <- file.path(base_dir, "top_microbio_KO_ID.txt")
bottom_file <- file.path(base_dir, "bottom_microbio_KO_ID.txt")
kegg_tax_file <- file.path(base_dir, "KEGG", "Anno", "Unigenes.KEGG.tax.xls")
kegg_align_file <- file.path(base_dir, "KEGG", "Anno", "Unigenes.filter.xls")
level3_sample_file <- file.path(base_dir, "KEGG", "Relative", "Unigenes.sample.relative.level3.xls")
level3_group_file <- file.path(base_dir, "KEGG", "Relative", "Unigenes.group1.relative.level3.xls")
module_sample_file <- file.path(base_dir, "KEGG", "Relative", "Unigenes.sample.relative.module.xls")
module_group_file <- file.path(base_dir, "KEGG", "Relative", "Unigenes.group1.relative.module.xls")
ko_sample_file <- file.path(base_dir, "KEGG", "Relative", "Unigenes.sample.relative.ko.xls")
ko_group_file <- file.path(base_dir, "KEGG", "Relative", "Unigenes.group1.relative.ko.xls")

required_files <- c(
  factor_file, top_file, bottom_file, kegg_tax_file, kegg_align_file,
  level3_sample_file, level3_group_file, module_sample_file, module_group_file,
  ko_sample_file, ko_group_file
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) stop("Missing required files:\n", paste(missing_files, collapse = "\n"))

read_factor_sheet <- function(sheet, direction_label) {
  x <- as.data.table(read_excel(factor_file, sheet = sheet))
  x[, genus_name := extract_genus(genus)]
  x[, .(
    genus_name,
    direction = direction_label,
    factor_loading = as.numeric(value),
    selected_taxonomy = taxonomy,
    feature
  )]
}

selected <- rbindlist(list(
  read_factor_sheet("TOP", "TOP"),
  read_factor_sheet("BOTTOM", "BOTTOM")
), use.names = TRUE)
if (nrow(selected) != 60L || uniqueN(selected$genus_name) != 60L) {
  stop("Expected 60 unique selected genera; found ", uniqueN(selected$genus_name))
}

# Existing subset files are retained for comparison only. They omit species-level
# descendants because they match taxonomy strings that terminate at genus rank.
read_existing_subset <- function(path, direction) {
  x <- fread(path, sep = "\t", header = TRUE, na.strings = c("", "NA"), quote = "")
  x[, genus_name := extract_genus(Taxonomy)]
  x <- x[!is.na(Gene_ID) & !is.na(KO_ID) & !is.na(Map_ID)]
  x[, direction := direction]
  unique(x, by = c("genus_name", "Gene_ID", "KO_ID", "Map_ID"))
}

legacy_top <- read_existing_subset(top_file, "TOP")
legacy_bottom <- read_existing_subset(bottom_file, "BOTTOM")
legacy <- rbindlist(list(legacy_top, legacy_bottom), use.names = TRUE, fill = TRUE)
legacy_genus <- legacy[, .(
  legacy_exact_genes = uniqueN(Gene_ID),
  legacy_exact_kos = uniqueN(KO_ID),
  legacy_exact_pathways = uniqueN(Map_ID)
), by = .(genus_name, direction)]

# -----------------------------------------------------------------------------
# 2. Full lineage-aware gene-taxonomy-KO mapping and alignment QC
# -----------------------------------------------------------------------------
message("Reading full KEGG taxonomy mapping...")
kegg_tax <- fread(
  kegg_tax_file,
  sep = "\t",
  header = TRUE,
  na.strings = c("", "-", "NA"),
  quote = "",
  showProgress = FALSE
)
kegg_tax[, genus_name := extract_genus(Taxonomy)]
kegg_tax <- kegg_tax[
  !is.na(Gene_ID) & !is.na(KO_ID) & !is.na(Map_ID) &
    !is.na(genus_name) & startsWith(Taxonomy, "k__Bacteria")
]
kegg_tax[, Map_ID := normalize_map_id(Map_ID)]
kegg_tax <- unique(kegg_tax, by = c("genus_name", "Gene_ID", "KO_ID", "Map_ID"))

message("Reading KEGG alignment-quality table...")
alignment <- fread(
  kegg_align_file,
  sep = "\t",
  header = TRUE,
  select = c("Query_id", "Identity", "Align_length", "E-value", "Score"),
  showProgress = FALSE
)
setnames(alignment, c("Query_id", "E-value"), c("Gene_ID", "Evalue"))
alignment <- unique(alignment, by = "Gene_ID")
alignment[, high_confidence :=
  is.finite(Evalue) & Evalue <= 1e-5 &
    is.finite(Identity) & Identity >= 30 &
    is.finite(Align_length) & Align_length >= 50
]

kegg_tax <- merge(kegg_tax, alignment, by = "Gene_ID", all.x = TRUE)
kegg_tax[, high_confidence := fifelse(is.na(high_confidence), FALSE, high_confidence)]

# Primary results use conservative sequence-alignment QC. The upstream pipeline
# already uses best-hit DIAMOND e<=1e-5; identity and alignment-length filters add
# a transparent sensitivity safeguard.
primary_tax <- kegg_tax[high_confidence == TRUE]
selected_primary <- primary_tax[genus_name %chin% selected$genus_name]

# Map pathway IDs to human-readable KEGG Level-3 descriptions.
level3_names <- fread(level3_sample_file, nrows = Inf, showProgress = FALSE)[, .(
  Map_ID = normalize_map_id(KO_Pathway_Level3),
  pathway_description = Description
)]
level3_names <- unique(level3_names, by = "Map_ID")

selected_genus_summary <- selected_primary[, .(
  lineage_genes = uniqueN(Gene_ID),
  lineage_kos = uniqueN(KO_ID),
  lineage_pathways = uniqueN(Map_ID),
  median_identity = as.numeric(median(Identity, na.rm = TRUE)),
  median_align_length = as.numeric(median(Align_length, na.rm = TRUE)),
  min_evalue = as.numeric(min(Evalue, na.rm = TRUE))
), by = genus_name]

coverage <- merge(selected, selected_genus_summary, by = "genus_name", all.x = TRUE)
coverage <- merge(coverage, legacy_genus, by = c("genus_name", "direction"), all.x = TRUE)
for (j in c("lineage_genes", "lineage_kos", "lineage_pathways", "legacy_exact_genes", "legacy_exact_kos", "legacy_exact_pathways")) {
  set(coverage, which(is.na(coverage[[j]])), j, 0)
}
coverage[, genes_recovered_by_lineage := lineage_genes - legacy_exact_genes]
coverage[, lineage_to_legacy_ratio := fifelse(legacy_exact_genes > 0, lineage_genes / legacy_exact_genes, NA_real_)]
coverage[, annotation_status := fifelse(
  lineage_genes == 0, "no_KEGG_gene",
  fifelse(lineage_genes < 20, "low_gene_count_<20", "eligible_for_genus_comparison")
)]
setorder(coverage, direction, -lineage_genes)
write_csv(coverage, "01_genus_annotation_coverage.csv")

selected_alignment_qc <- unique(selected_primary[, .(
  genus_name, Gene_ID, Identity, Align_length, Evalue, Score
)], by = c("genus_name", "Gene_ID"))
selected_alignment_qc <- merge(
  selected_alignment_qc,
  selected[, .(genus_name, direction, factor_loading)],
  by = "genus_name",
  all.x = TRUE
)
write_csv(selected_alignment_qc, "02_selected_gene_alignment_qc.csv")

# -----------------------------------------------------------------------------
# 3. Gene-level pathway enrichment against the measured internal background
# -----------------------------------------------------------------------------
gene_universe <- unique(primary_tax[, .(Gene_ID, genus_name)])
gene_path <- unique(primary_tax[, .(Gene_ID, genus_name, Map_ID)])
all_genes <- unique(gene_universe$Gene_ID)

run_gene_enrichment <- function(direction_name) {
  genera <- selected[direction == direction_name, genus_name]
  query_genes <- unique(gene_universe[genus_name %chin% genera, Gene_ID])
  rest_genes <- setdiff(all_genes, query_genes)
  q_path <- gene_path[Gene_ID %chin% query_genes, .(query_in_pathway = uniqueN(Gene_ID)), by = Map_ID]
  r_path <- gene_path[Gene_ID %chin% rest_genes, .(rest_in_pathway = uniqueN(Gene_ID)), by = Map_ID]
  out <- merge(q_path, r_path, by = "Map_ID", all = TRUE)
  out[is.na(query_in_pathway), query_in_pathway := 0L]
  out[is.na(rest_in_pathway), rest_in_pathway := 0L]
  out[, `:=`(
    query_total = length(query_genes),
    rest_total = length(rest_genes),
    direction = direction_name
  )]
  out[, pvalue := mapply(
    safe_fisher_greater,
    query_in_pathway,
    query_total - query_in_pathway,
    rest_in_pathway,
    rest_total - rest_in_pathway
  )]
  out[, enrichment_ratio :=
    (query_in_pathway / query_total) /
      fifelse(rest_in_pathway > 0, rest_in_pathway / rest_total, NA_real_)
  ]
  out[, odds_ratio_haldane :=
    ((query_in_pathway + 0.5) * (rest_total - rest_in_pathway + 0.5)) /
      ((query_total - query_in_pathway + 0.5) * (rest_in_pathway + 0.5))
  ]
  out[, fdr := p.adjust(pvalue, method = "BH")]
  out[, neglog10_fdr := -log10(pmax(fdr, .Machine$double.xmin))]
  out <- merge(out, level3_names, by = "Map_ID", all.x = TRUE)
  out[, pathway_description := fifelse(is.na(pathway_description), Map_ID, pathway_description)]
  setorder(out, fdr, -enrichment_ratio)
  out
}

top_enrichment <- run_gene_enrichment("TOP")
bottom_enrichment <- run_gene_enrichment("BOTTOM")
write_csv(top_enrichment, "03_top_gene_pathway_enrichment.csv")
write_csv(bottom_enrichment, "04_bottom_gene_pathway_enrichment.csv")

# -----------------------------------------------------------------------------
# 4. Genus-level pathway proportions and Factor-loading association
# -----------------------------------------------------------------------------
eligible_genera <- coverage[annotation_status == "eligible_for_genus_comparison", genus_name]
eligible_selected <- selected[genus_name %chin% eligible_genera]

genus_totals <- unique(selected_primary[genus_name %chin% eligible_genera, .(genus_name, Gene_ID)])[
  , .(genus_total_genes = uniqueN(Gene_ID)), by = genus_name
]
genus_path_counts <- unique(selected_primary[genus_name %chin% eligible_genera, .(genus_name, Map_ID, Gene_ID)])[
  , .(pathway_genes = uniqueN(Gene_ID)), by = .(genus_name, Map_ID)
]
pathways_for_genus <- sort(unique(genus_path_counts$Map_ID))
genus_path <- CJ(genus_name = eligible_genera, Map_ID = pathways_for_genus, unique = TRUE)
genus_path <- merge(genus_path, genus_path_counts, by = c("genus_name", "Map_ID"), all.x = TRUE)
genus_path[is.na(pathway_genes), pathway_genes := 0L]
genus_path <- merge(genus_path, genus_totals, by = "genus_name", all.x = TRUE)
genus_path <- merge(
  genus_path,
  eligible_selected[, .(genus_name, direction, factor_loading)],
  by = "genus_name",
  all.x = TRUE
)
genus_path[, pathway_fraction := pathway_genes / genus_total_genes]

compare_one_pathway <- function(pid) {
  d <- genus_path[Map_ID == pid]
  xt <- d[direction == "TOP", pathway_fraction]
  xb <- d[direction == "BOTTOM", pathway_fraction]
  sp <- safe_spearman(d$pathway_fraction, d$factor_loading)
  data.table(
    Map_ID = pid,
    n_top_genera = length(xt),
    n_bottom_genera = length(xb),
    present_top_genera = sum(xt > 0),
    present_bottom_genera = sum(xb > 0),
    median_top_fraction = median(xt),
    median_bottom_fraction = median(xb),
    median_difference_top_minus_bottom = median(xt) - median(xb),
    mean_top_fraction = mean(xt),
    mean_bottom_fraction = mean(xb),
    wilcoxon_pvalue = safe_wilcox(xt, xb),
    loading_spearman_rho = sp[["rho"]],
    loading_spearman_pvalue = sp[["pvalue"]]
  )
}

genus_comparison <- rbindlist(lapply(pathways_for_genus, compare_one_pathway))
genus_comparison[, wilcoxon_fdr := p.adjust(wilcoxon_pvalue, method = "BH")]
genus_comparison[, loading_spearman_fdr := p.adjust(loading_spearman_pvalue, method = "BH")]
genus_comparison[, direction_by_median := fifelse(
  median_difference_top_minus_bottom > 0, "TOP",
  fifelse(median_difference_top_minus_bottom < 0, "BOTTOM", "equal")
)]
genus_comparison <- merge(genus_comparison, level3_names, by = "Map_ID", all.x = TRUE)
genus_comparison[, pathway_description := fifelse(is.na(pathway_description), Map_ID, pathway_description)]
setorder(genus_comparison, wilcoxon_fdr, loading_spearman_fdr)
write_csv(genus_comparison, "05_genus_level_pathway_comparison.csv")

write_csv(genus_path, "06_genus_pathway_proportions_long.csv")

# -----------------------------------------------------------------------------
# 5. Sample-level time-course analysis (no pairing assumed without metadata)
# -----------------------------------------------------------------------------
analyze_timecourse <- function(sample_file, group_file, id_col, feature_type) {
  sample_dt <- fread(sample_file, showProgress = FALSE)
  group_dt <- fread(group_file, showProgress = FALSE)

  # The fasting-phase stool group is labelled Day3 in the vendor's group file; it is renamed to Day7, the label of the fasting phase used in this study
  if ("Day3" %chin% names(group_dt)) {
    setnames(group_dt, "Day3", "Day7")
  }

  desc_col <- if ("Description" %chin% names(sample_dt)) "Description" else NULL
  sample_cols <- setdiff(names(sample_dt), c(id_col, desc_col))
  group_cols <- setdiff(names(group_dt), c(id_col, desc_col))
  if (length(group_cols) < 2 || length(sample_cols) %% length(group_cols) != 0) {
    stop("Cannot infer equal group sizes for ", feature_type)
  }
  n_per_group <- length(sample_cols) / length(group_cols)
  sample_group <- rep(group_cols, each = n_per_group)
  day_lookup <- setNames(c(0, 7, 14, 21)[seq_along(group_cols)], group_cols)
  sample_day <- unname(day_lookup[sample_group])
  if (any(is.na(sample_day))) stop("Unexpected group labels in ", feature_type)

  # Validate that the provided group table equals the means of contiguous sample blocks.
  common_ids <- intersect(sample_dt[[id_col]], group_dt[[id_col]])
  s_valid <- sample_dt[get(id_col) %chin% common_ids]
  g_valid <- group_dt[get(id_col) %chin% common_ids]
  setkeyv(s_valid, id_col)
  setkeyv(g_valid, id_col)
  validation_diffs <- numeric(length(group_cols))
  for (i in seq_along(group_cols)) {
    cols_i <- sample_cols[((i - 1) * n_per_group + 1):(i * n_per_group)]
    computed <- rowMeans(as.matrix(s_valid[, ..cols_i]), na.rm = TRUE)
    provided <- g_valid[[group_cols[[i]]]]
    validation_diffs[[i]] <- max(abs(computed - provided), na.rm = TRUE)
  }

  result_rows <- vector("list", nrow(sample_dt))
  for (i in seq_len(nrow(sample_dt))) {
    vals <- as.numeric(sample_dt[i, ..sample_cols])
    group_means <- vapply(group_cols, function(g) mean(vals[sample_group == g], na.rm = TRUE), numeric(1))
    positive <- vals[is.finite(vals) & vals > 0]
    pseudo <- if (length(positive)) min(positive) / 2 else 1e-12
    trend <- safe_trend(vals, sample_day)
    result_rows[[i]] <- data.table(
      feature_type = feature_type,
      feature_id = as.character(sample_dt[[id_col]][[i]]),
      description = if (!is.null(desc_col)) as.character(sample_dt[[desc_col]][[i]]) else "",
      prevalence_n = sum(vals > 0, na.rm = TRUE),
      mean_Day0 = group_means[["Day0"]],
      mean_Day7 = group_means[["Day7"]],
      mean_Day14 = group_means[["Day14"]],
      mean_Day21 = group_means[["Day21"]],
      log2FC_Day7_vs_Day0 = log2((group_means[["Day7"]] + pseudo) / (group_means[["Day0"]] + pseudo)),
      log2FC_Day14_vs_Day0 = log2((group_means[["Day14"]] + pseudo) / (group_means[["Day0"]] + pseudo)),
      log2FC_Day21_vs_Day0 = log2((group_means[["Day21"]] + pseudo) / (group_means[["Day0"]] + pseudo)),
      kruskal_pvalue = safe_kruskal(vals, sample_group),
      trend_spearman_rho = trend[["rho"]],
      trend_pvalue = trend[["pvalue"]],
      pseudocount_used = pseudo
    )
  }
  out <- rbindlist(result_rows)
  out[, kruskal_fdr := p.adjust(kruskal_pvalue, method = "BH")]
  out[, trend_fdr := p.adjust(trend_pvalue, method = "BH")]
  setorder(out, kruskal_fdr, trend_fdr)

  mapping <- data.table(
    feature_type = feature_type,
    sample = sample_cols,
    group = sample_group,
    day = sample_day
  )
  validation <- data.table(
    feature_type = feature_type,
    group = group_cols,
    samples_per_group = n_per_group,
    max_abs_difference_from_provided_group_mean = validation_diffs
  )
  list(results = out, mapping = mapping, validation = validation)
}

tc_level3 <- analyze_timecourse(level3_sample_file, level3_group_file, "KO_Pathway_Level3", "KEGG_Level3")
tc_module <- analyze_timecourse(module_sample_file, module_group_file, "Module", "KEGG_Module")
tc_ko <- analyze_timecourse(ko_sample_file, ko_group_file, "KO_ID", "KEGG_KO")

write_csv(tc_level3$results, "07_timecourse_level3.csv")
write_csv(tc_module$results, "08_timecourse_module.csv")
write_csv(tc_ko$results, "09_timecourse_ko.csv")
write_csv(rbindlist(list(tc_level3$mapping, tc_module$mapping, tc_ko$mapping)), "10_sample_group_mapping.csv")
write_csv(rbindlist(list(tc_level3$validation, tc_module$validation, tc_ko$validation)), "11_group_mean_validation.csv")

key_pattern <- paste(c(
  "glycolysis", "pyruvate", "propanoate", "propionate", "butanoate", "butyrate",
  "acetate", "acetyl-CoA", "lactate", "citrate cycle", "TCA cycle",
  "oxidative phosphorylation", "ATP synthase", "fatty acid", "starch and sucrose",
  "pentose phosphate", "carbon metabolism"
), collapse = "|")
key_metabolism <- rbindlist(list(tc_level3$results, tc_module$results), fill = TRUE)
key_metabolism <- key_metabolism[grepl(key_pattern, description, ignore.case = TRUE)]
setorder(key_metabolism, feature_type, kruskal_fdr, trend_fdr)
write_csv(key_metabolism, "12_key_metabolic_timecourse.csv")

# -----------------------------------------------------------------------------
# 6. Figures
# -----------------------------------------------------------------------------
plot_enrich <- rbindlist(list(
  top_enrichment[query_in_pathway >= 5][order(fdr)][1:min(.N, 15)],
  bottom_enrichment[query_in_pathway >= 5][order(fdr)][1:min(.N, 15)]
), fill = TRUE)
plot_enrich[, short_name := sub("^[^;]+;[^;]+;\\s*", "", pathway_description)]
plot_enrich[, short_name := substr(short_name, 1, 70)]
plot_enrich[, label := paste0(short_name, " [", Map_ID, "]")]
plot_enrich[, label := factor(label, levels = rev(unique(label[order(direction, fdr)])))]

p1 <- ggplot(plot_enrich, aes(x = log2(pmax(enrichment_ratio, 1e-12)), y = label)) +
  geom_vline(xintercept = 0, linewidth = 0.35, color = "grey55") +
  geom_point(aes(size = query_in_pathway, color = neglog10_fdr), alpha = 0.9) +
  facet_wrap(~direction, scales = "free_y", ncol = 2) +
  scale_color_gradient(low = "#7DA7B8", high = "#9E3D38") +
  labs(
    title = "Measured-gene KEGG pathway enrichment of Factor 5 genera",
    subtitle = "Lineage-aware genus assignment; internal measured-gene background; conservative alignment QC",
    x = "log2 enrichment ratio", y = NULL, size = "Query genes", color = "-log10(FDR)"
  ) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), legend.position = "bottom")
ggsave(file.path(figures_dir, "01_top_bottom_gene_pathway_enrichment.png"), p1, width = 13, height = 9, dpi = 300, bg = "white")

coverage_plot <- copy(coverage)
coverage_plot[, genus_name := factor(genus_name, levels = coverage_plot[order(lineage_genes), genus_name])]
p2 <- ggplot(coverage_plot, aes(x = lineage_genes + 1, y = genus_name, color = direction)) +
  geom_segment(aes(x = legacy_exact_genes + 1, xend = lineage_genes + 1, yend = genus_name), color = "grey75", linewidth = 0.6) +
  geom_point(aes(x = legacy_exact_genes + 1), shape = 1, size = 2) +
  geom_point(size = 2.2) +
  scale_x_log10() +
  scale_color_manual(values = c(TOP = "#B5655D", BOTTOM = "#52788C")) +
  facet_wrap(~direction, scales = "free_y", ncol = 2) +
  labs(
    title = "Genus-level KEGG gene coverage after lineage-aware recovery",
    subtitle = "Open circle: original exact-genus subset; filled circle: full lineage assignment",
    x = "Unique KEGG-annotated genes (+1, log10 scale)", y = NULL, color = "Factor pole"
  ) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), legend.position = "bottom")
ggsave(file.path(figures_dir, "02_genus_annotation_coverage.png"), p2, width = 12, height = 10, dpi = 300, bg = "white")

heat_dt <- tc_level3$results[order(kruskal_pvalue)][1:min(.N, 20)]
heat_long <- melt(
  heat_dt,
  id.vars = c("feature_id", "description"),
  measure.vars = c("mean_Day0", "mean_Day7", "mean_Day14", "mean_Day21"),
  variable.name = "group", value.name = "mean_abundance"
)
heat_long[, group := factor(sub("mean_", "", group), levels = c("Day0", "Day7", "Day14", "Day21"))]
heat_long[, zscore := {
  s <- sd(mean_abundance)
  if (is.finite(s) && s > 0) (mean_abundance - mean(mean_abundance)) / s else rep(0, .N)
}, by = feature_id]
heat_long[, pathway_name := sub("^.*;\\s*", "", description)]
heat_long[nchar(pathway_name) > 50, pathway_name := paste0(substr(pathway_name, 1, 47), "...")]
heat_long[, label := paste0(feature_id, " | ", pathway_name)]
heat_long[, label := factor(label, levels = rev(unique(label)))]
p3 <- ggplot(heat_long, aes(x = group, y = label, fill = zscore)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = "#52788C", mid = "white", high = "#B5655D", midpoint = 0) +
  labs(
    title = "Top-varying KEGG Level-3 pathways across time",
    subtitle = "Group means shown as within-pathway z-scores; ranking by Kruskal-Wallis p-value",
    x = NULL, y = NULL, fill = "Z-score"
  ) +
  theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(), legend.position = "bottom")
ggsave(file.path(figures_dir, "03_level3_timecourse_heatmap.png"), p3, width = 10, height = 8, dpi = 300, bg = "white")

key_plot <- key_metabolism[feature_type == "KEGG_Level3"][order(kruskal_pvalue)][1:min(.N, 10)]
if (nrow(key_plot)) {
  key_long <- melt(
    key_plot,
    id.vars = c("feature_id", "description"),
    measure.vars = c("mean_Day0", "mean_Day7", "mean_Day14", "mean_Day21"),
    variable.name = "group", value.name = "mean_abundance"
  )
  key_long[, day := c(Day0 = 0, Day7 = 7, Day14 = 14, Day21 = 21)[sub("mean_", "", group)]]
  key_long[, scaled_abundance := {
    s <- sd(mean_abundance)
    if (is.finite(s) && s > 0) (mean_abundance - mean(mean_abundance)) / s else rep(0, .N)
  }, by = feature_id]
  key_long[, pathway_name := sub("^.*;\\s*", "", description)]
  key_long[nchar(pathway_name) > 38, pathway_name := paste0(substr(pathway_name, 1, 35), "...")]
  key_long[, label := paste0(feature_id, " | ", pathway_name)]
  p4 <- ggplot(key_long, aes(x = day, y = scaled_abundance, group = label, color = label)) +
    geom_line(linewidth = 0.8) + geom_point(size = 2) +
    scale_x_continuous(breaks = c(0, 7, 14, 21)) +
    labs(
      title = "Key metabolic KEGG pathways across fasting time points",
      subtitle = "Within-pathway standardized group means; descriptive because n=3 samples per group",
      x = "Day", y = "Within-pathway z-score", color = "Pathway"
    ) +
    theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank(), legend.position = "right")
  ggsave(file.path(figures_dir, "04_key_metabolic_timecourse.png"), p4, width = 12, height = 7, dpi = 300, bg = "white")
}

# -----------------------------------------------------------------------------
# 7. Summary, methods note, and workbook payload
# -----------------------------------------------------------------------------
summary_metrics <- data.table(
  metric = c(
    "selected_genera_TOP", "selected_genera_BOTTOM",
    "lineage_annotated_genera_TOP", "lineage_annotated_genera_BOTTOM",
    "eligible_genera_ge20genes_TOP", "eligible_genera_ge20genes_BOTTOM",
    "legacy_exact_genes_TOP", "legacy_exact_genes_BOTTOM",
    "lineage_high_conf_genes_TOP", "lineage_high_conf_genes_BOTTOM",
    "internal_background_high_conf_genes",
    "top_pathways_FDR_lt_0.05", "bottom_pathways_FDR_lt_0.05",
    "genus_comparison_pathways_FDR_lt_0.05",
    "level3_features_FDR_lt_0.05", "module_features_FDR_lt_0.05", "KO_features_FDR_lt_0.05",
    "sample_count", "groups", "samples_per_group"
  ),
  value = as.character(c(
    selected[direction == "TOP", .N], selected[direction == "BOTTOM", .N],
    coverage[direction == "TOP" & lineage_genes > 0, .N], coverage[direction == "BOTTOM" & lineage_genes > 0, .N],
    coverage[direction == "TOP" & lineage_genes >= 20, .N], coverage[direction == "BOTTOM" & lineage_genes >= 20, .N],
    sum(coverage[direction == "TOP", legacy_exact_genes]), sum(coverage[direction == "BOTTOM", legacy_exact_genes]),
    uniqueN(selected_primary[genus_name %chin% selected[direction == "TOP", genus_name], Gene_ID]),
    uniqueN(selected_primary[genus_name %chin% selected[direction == "BOTTOM", genus_name], Gene_ID]),
    length(all_genes),
    top_enrichment[fdr < 0.05, .N], bottom_enrichment[fdr < 0.05, .N],
    genus_comparison[wilcoxon_fdr < 0.05, .N],
    tc_level3$results[kruskal_fdr < 0.05, .N], tc_module$results[kruskal_fdr < 0.05, .N], tc_ko$results[kruskal_fdr < 0.05, .N],
    uniqueN(tc_level3$mapping$sample), paste(unique(tc_level3$mapping$group), collapse = ", "),
    unique(tc_level3$validation$samples_per_group)[1]
  ))
)
write_csv(summary_metrics, "00_analysis_summary_metrics.csv")

# (a block that wrote a README file to the output folder was removed here)

top_enrichment_export <- top_enrichment[1:min(.N, 100)]
bottom_enrichment_export <- bottom_enrichment[1:min(.N, 100)]
genus_comparison_export <- genus_comparison[1:min(.N, 150)]
ko_export <- tc_ko$results[1:min(.N, 500)]

payload <- list(
  summary_metrics = summary_metrics,
  genus_coverage = coverage,
  top_enrichment = top_enrichment_export,
  bottom_enrichment = bottom_enrichment_export,
  genus_comparison = genus_comparison_export,
  timecourse_level3 = tc_level3$results,
  timecourse_module = tc_module$results,
  timecourse_ko_top500 = ko_export,
  key_metabolism = key_metabolism,
  sample_mapping = unique(tc_level3$mapping)
)
write_json(payload, file.path(results_dir, "workbook_payload.json"), dataframe = "rows", na = "null", pretty = FALSE, auto_unbox = TRUE)

message("Analysis complete.")
message("Results: ", normalizePath(results_dir, mustWork = TRUE))
message("Figures: ", normalizePath(figures_dir, mustWork = TRUE))
