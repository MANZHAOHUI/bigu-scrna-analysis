#!/usr/bin/env Rscript
# ================================================================
# U12_mofa_factor_KEGG_enrichment.R
#
# KEGG over-representation analysis (clusterProfiler) of the features with the highest and the
# lowest weights of each factor in each data layer, for the 10 to 50 top features; the article
# reports the analysis of the 30 top features in the dominant layer of factors 1 to 4.
# Used for: Tables S1-S4, Fig. 7b.
#
# Input : <BIGU_BASE>/MOFA2/03_tables/top50_positive_negative_weights.tsv (output of U11)
# Output: <BIGU_BASE>/upstream/U12_mofa_factor_KEGG_enrichment/
#
# Working script of the study team, as run for the article. For this repository the file paths were
# replaced by paths relative to BIGU_BASE, the participant codes were changed to CC, LL and ZZ and
# the comments and messages were translated into English; the code is otherwise unchanged
# (see README, Upstream analyses).
# ================================================================

# MOFA2 factor-specific TOP/BOTTOM KEGG enrichment
# Enrichment: clusterProfiler::enricher
# ID mapping: AnnotationDbi + org.Hs.eg.db
# KEGG annotation: KEGGREST

## 1. Paths and parameters -------------------------------------------------------
base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
input_file <- file.path(base.dir, "MOFA2", "03_tables", "top50_positive_negative_weights.tsv")
outdir <- file.path(base.dir, "upstream", "U12_mofa_factor_KEGG_enrichment")
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

setwd(outdir)
RANK_N_SET <- c(10, 20, 30, 40, 50)
PADJ_CUTOFF <- 0.05
PLOT_CATEGORY_N <- 20
MIN_GS_SIZE <- 2
MAX_GS_SIZE <- 500
RESET_OUTPUT <- TRUE

weight_colors <- c("Negative" = "#52788C", "Positive" = "#B5655D")

## 2. Packages -------------------------------------------------------------------
cran_pkgs <- c(
  "readr", "dplyr", "tidyr", "stringr", "tibble",
  "ggplot2", "forcats", "openxlsx"
)
bioc_pkgs <- c("clusterProfiler", "AnnotationDbi", "org.Hs.eg.db", "KEGGREST")
missing_pkgs <- c(cran_pkgs, bioc_pkgs)[
  !vapply(c(cran_pkgs, bioc_pkgs), requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_pkgs) > 0) {
  stop("Missing packages: ", paste(missing_pkgs, collapse = ", "))
}

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(forcats)
  library(openxlsx)
})

## 3. Output folders -------------------------------------------------------------
feature_dir <- file.path(outdir, "01_selected_features")
table_dir <- file.path(outdir, "02_KEGG_tables")
plot_dir <- file.path(outdir, "03_KEGG_plots")
summary_dir <- file.path(outdir, "04_pathway_occurrence")
cache_dir <- file.path(outdir, "00_KEGG_cache")

if (RESET_OUTPUT) {
  invisible(lapply(
    c(feature_dir, table_dir, plot_dir, summary_dir),
    function(x) if (dir.exists(x)) unlink(x, recursive = TRUE, force = TRUE)
  ))
}
invisible(lapply(
  c(feature_dir, table_dir, plot_dir, summary_dir, cache_dir),
  dir.create,
  recursive = TRUE,
  showWarnings = FALSE
))

## 4. Input ----------------------------------------------------------------------
if (!file.exists(input_file)) stop("Input file does not exist: ", input_file)

weights <- readr::read_tsv(
  input_file,
  show_col_types = FALSE,
  na = c("", "NA", "NaN")
)
required_cols <- c("feature", "factor", "value", "view")
if (!all(required_cols %in% colnames(weights))) {
  stop("Missing columns: ", paste(setdiff(required_cols, colnames(weights)), collapse = ", "))
}

weights <- weights %>%
  dplyr::mutate(
    feature = as.character(feature),
    factor = as.character(factor),
    view = as.character(view),
    value = suppressWarnings(as.numeric(value))
  ) %>%
  dplyr::filter(!is.na(feature), feature != "", !is.na(value))

factor_plan <- tibble::tribble(
  ~factor,   ~view,          ~omics_type,
  "Factor1", "Protein",      "protein",
  "Factor2", "scRNA_bulk",   "rna",
  "Factor3", "scRNA_bulk",   "rna",
  "Factor4", "Metabolome",   "metabolite",
  "Factor5", "Microbiome",   "microbiome"
)

missing_plan <- factor_plan %>%
  dplyr::anti_join(weights %>% dplyr::distinct(factor, view), by = c("factor", "view"))
if (nrow(missing_plan) > 0) {
  stop(
    "Missing factor/view combinations:\n",
    paste0(missing_plan$factor, " / ", missing_plan$view, collapse = "\n")
  )
}

## 5. Helpers --------------------------------------------------------------------
clean_id <- function(x) {
  x <- stringr::str_trim(as.character(x))
  x[x %in% c("", "-", "--", "NA", "NaN")] <- NA_character_
  x
}

safe_min <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) NA_real_ else min(x)
}

parse_protein_symbol <- function(x) {
  out <- ifelse(
    stringr::str_detect(x, "\\([^()]+\\)$"),
    stringr::str_match(x, "\\(([^()]+)\\)$")[, 2],
    x
  )
  clean_id(out)
}

select_features <- function(dat, n, selection) {
  dat <- if (selection == "TOP") {
    dat %>% dplyr::arrange(dplyr::desc(value))
  } else {
    dat %>% dplyr::arrange(value)
  }

  dat %>%
    dplyr::distinct(feature, .keep_all = TRUE) %>%
    dplyr::slice_head(n = n) %>%
    dplyr::mutate(
      selection = selection,
      requested_n = n,
      rank_in_selection = dplyr::row_number()
    )
}

status_table <- function(factor, view, omics, selection, n, status, reason) {
  tibble::tibble(
    factor, view, omics_type = omics, selection,
    requested_n = n, status, reason
  )
}

write_two_sheet_xlsx <- function(top_df, bottom_df, path) {
  wb <- openxlsx::createWorkbook()
  for (sheet in c("TOP", "BOTTOM")) {
    dat <- if (sheet == "TOP") top_df else bottom_df
    if (is.null(dat) || nrow(dat) == 0 || ncol(dat) == 0) {
      dat <- tibble::tibble(status = "empty")
    }
    openxlsx::addWorksheet(wb, sheet)
    openxlsx::writeData(wb, sheet, as.data.frame(dat), withFilter = TRUE)
    openxlsx::freezePane(wb, sheet, firstRow = TRUE)
    openxlsx::setColWidths(wb, sheet, seq_len(ncol(dat)), widths = "auto")
  }
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
}

write_summary_xlsx <- function(all_df, occurrence_df, path) {
  wb <- openxlsx::createWorkbook()
  for (sheet in c("all_enrichment", "occurrence_all")) {
    dat <- if (sheet == "all_enrichment") all_df else occurrence_df
    openxlsx::addWorksheet(wb, sheet)
    openxlsx::writeData(wb, sheet, as.data.frame(dat), withFilter = TRUE)
    openxlsx::freezePane(wb, sheet, firstRow = TRUE)
    openxlsx::setColWidths(wb, sheet, seq_len(ncol(dat)), widths = "auto")
  }
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
}

placeholder_plot <- function(title, message) {
  ggplot2::ggplot() +
    ggplot2::annotate("text", 0, 0.12, label = title, fontface = "bold", size = 5) +
    ggplot2::annotate(
      "text", 0, -0.10,
      label = stringr::str_wrap(message, 85), size = 4
    ) +
    ggplot2::xlim(-1, 1) +
    ggplot2::ylim(-0.4, 0.4) +
    ggplot2::theme_void()
}

save_plot_both <- function(p, stem, output_dir = plot_dir, width = 11, height = 10) {
  ggplot2::ggsave(file.path(output_dir, paste0(stem, ".pdf")), p, width = width, height = height)
  ggplot2::ggsave(
    file.path(output_dir, paste0(stem, ".png")),
    p,
    width = width,
    height = height,
    dpi = 300
  )
}

## 6. Human ID mapping -----------------------------------------------------------
# This keeps the standard org.Hs.eg.db workflow. A malformed local SQLite
# database can still cause "database disk image is malformed".
valid_ensembl <- AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "ENSEMBL")
valid_symbol <- AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "SYMBOL")

map_human_features <- function(selected_df, omics_type) {
  ids <- if (omics_type == "protein") {
    gene_col <- if ("Gene" %in% colnames(selected_df)) clean_id(selected_df$Gene) else NA_character_
    fallback <- parse_protein_symbol(selected_df$feature)
    if (length(gene_col) == 1 && is.na(gene_col)) fallback else {
      gene_col[is.na(gene_col)] <- fallback[is.na(gene_col)]
      gene_col
    }
  } else {
    clean_id(selected_df$feature)
  }

  ids <- unique(stats::na.omit(stringr::str_remove(ids, "\\.\\d+$")))
  input <- tibble::tibble(
    input_id = ids,
    input_type = dplyr::if_else(
      stringr::str_detect(ids, "^ENSG[0-9]+$"), "ENSEMBL", "SYMBOL"
    )
  )

  mapped <- list()
  ensembl_ids <- intersect(input$input_id[input$input_type == "ENSEMBL"], valid_ensembl)
  symbol_ids <- intersect(input$input_id[input$input_type == "SYMBOL"], valid_symbol)

  if (length(ensembl_ids) > 0) {
    mapped[["ENSEMBL"]] <- suppressMessages(
      AnnotationDbi::select(
        org.Hs.eg.db::org.Hs.eg.db,
        keys = ensembl_ids,
        keytype = "ENSEMBL",
        columns = c("ENSEMBL", "SYMBOL", "ENTREZID")
      )
    ) %>%
      tibble::as_tibble() %>%
      dplyr::transmute(input_id = ENSEMBL, SYMBOL, ENTREZID)
  }

  if (length(symbol_ids) > 0) {
    mapped[["SYMBOL"]] <- suppressMessages(
      AnnotationDbi::select(
        org.Hs.eg.db::org.Hs.eg.db,
        keys = symbol_ids,
        keytype = "SYMBOL",
        columns = c("SYMBOL", "ENTREZID")
      )
    ) %>%
      tibble::as_tibble() %>%
      dplyr::transmute(input_id = SYMBOL, SYMBOL, ENTREZID)
  }

  mapped_df <- if (length(mapped) > 0) {
    dplyr::bind_rows(mapped) %>%
      dplyr::filter(!is.na(ENTREZID), ENTREZID != "") %>%
      dplyr::distinct(input_id, ENTREZID, .keep_all = TRUE)
  } else {
    tibble::tibble(
      input_id = character(0),
      SYMBOL = character(0),
      ENTREZID = character(0)
    )
  }

  mapping <- input %>%
    dplyr::left_join(mapped_df, by = "input_id") %>%
    dplyr::mutate(
      mapping_status = dplyr::if_else(
        !is.na(ENTREZID),
        "mapped_to_ENTREZID",
        "unmapped_in_org.Hs.eg.db"
      )
    )

  list(
    ids = unique(stats::na.omit(mapping$ENTREZID)),
    mapping = mapping
  )
}

extract_compound_ids <- function(selected_df) {
  if (!"cpd_ID" %in% colnames(selected_df)) return(character(0))
  ids <- clean_id(selected_df$cpd_ID)
  ids <- unlist(stringr::str_split(stats::na.omit(ids), "[,;|\\s]+"), use.names = FALSE)
  ids <- stringr::str_remove(stringr::str_trim(ids), "^cpd:")
  unique(ids[stringr::str_detect(ids, "^C[0-9]{5}$")])
}

## 7. KEGG resources and enrichment --------------------------------------------
make_term2gene <- function(link_result, item_prefix, pathway_prefix) {
  nm <- names(link_result)
  val <- unname(link_result)

  if (all(stringr::str_detect(nm, paste0("^", item_prefix, ":")))) {
    item <- nm
    pathway <- val
  } else if (all(stringr::str_detect(val, paste0("^", item_prefix, ":")))) {
    item <- val
    pathway <- nm
  } else {
    stop("Unexpected KEGG link format: ", item_prefix)
  }

  tibble::tibble(
    term = stringr::str_remove(pathway, "^path:"),
    gene = stringr::str_remove(item, paste0("^", item_prefix, ":"))
  ) %>%
    dplyr::filter(stringr::str_detect(term, paste0("^", pathway_prefix, "[0-9]{5}$"))) %>%
    dplyr::distinct(term, gene)
}

get_kegg_resources <- function() {
  cache_file <- file.path(cache_dir, "kegg_resources.rds")
  if (file.exists(cache_file)) {
    message("Using cached KEGG annotation: ", cache_file)
    return(readRDS(cache_file))
  }

  message("Downloading current KEGG gene/compound pathway annotations...")
  human_names <- KEGGREST::keggList("pathway", "hsa")
  global_names <- KEGGREST::keggList("pathway")

  out <- list(
    human_t2g = make_term2gene(KEGGREST::keggLink("pathway", "hsa"), "hsa", "hsa"),
    human_t2n = tibble::tibble(
      term = stringr::str_remove(names(human_names), "^path:"),
      name = stringr::str_remove(unname(human_names), " - Homo sapiens \\(human\\)$")
    ) %>% dplyr::distinct(term, .keep_all = TRUE),
    compound_t2g = make_term2gene(
      KEGGREST::keggLink("pathway", "compound"), "cpd", "map"
    ),
    compound_t2n = tibble::tibble(
      term = stringr::str_remove(names(global_names), "^path:"),
      name = unname(global_names)
    ) %>% dplyr::distinct(term, .keep_all = TRUE)
  )
  saveRDS(out, cache_file)
  out
}

run_ora <- function(ids, term2gene, term2name) {
  ids <- intersect(unique(stats::na.omit(clean_id(ids))), unique(term2gene$gene))
  if (length(ids) == 0) return(NULL)

  suppressMessages(
    clusterProfiler::enricher(
      gene = ids,
      universe = unique(term2gene$gene),
      TERM2GENE = term2gene,
      TERM2NAME = term2name,
      pvalueCutoff = 1,
      pAdjustMethod = "BH",
      qvalueCutoff = 1,
      minGSSize = MIN_GS_SIZE,
      maxGSSize = MAX_GS_SIZE
    )
  )
}

kegg_res <- get_kegg_resources()

## 8. Plotting -------------------------------------------------------------------
plot_theme <- function() {
  ggplot2::theme_minimal(base_size = 11.5) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.title = ggplot2::element_text(
        face = "bold", size = 14, colour = "#22324A",
        margin = ggplot2::margin(b = 5)
      ),
      plot.subtitle = ggplot2::element_text(
        size = 9.5, colour = "#667085",
        margin = ggplot2::margin(b = 10)
      ),
      plot.caption = ggplot2::element_text(size = 8.5, colour = "#667085", hjust = 0),
      axis.title.x = ggplot2::element_text(face = "bold", colour = "#344054"),
      axis.text = ggplot2::element_text(colour = "#344054"),
      axis.text.y = ggplot2::element_text(size = 8.7),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(colour = "#E7EAF0", linewidth = 0.4),
      strip.background = ggplot2::element_rect(fill = "#F2F4F7", colour = NA),
      strip.text = ggplot2::element_text(face = "bold", colour = "#344054"),
      legend.position = "top",
      legend.title = ggplot2::element_blank(),
      panel.spacing = grid::unit(0.9, "lines")
    )
}

plot_enrichment_data <- function(tab, selection) {
  if (is.null(tab) || nrow(tab) == 0 || !"p.adjust" %in% colnames(tab)) {
    return(tibble::tibble())
  }

  dat <- tab %>%
    dplyr::filter(!is.na(p.adjust), !is.na(Description)) %>%
    dplyr::mutate(
      direction = dplyr::recode(selection, "TOP" = "Positive", "BOTTOM" = "Negative"),
      score = -log10(pmax(p.adjust, .Machine$double.xmin))
    )

  sig <- dat %>% dplyr::filter(p.adjust < PADJ_CUTOFF)
  if (nrow(sig) > 0) {
    sig %>%
      dplyr::arrange(p.adjust, dplyr::desc(Count)) %>%
      dplyr::slice_head(n = PLOT_CATEGORY_N) %>%
      dplyr::mutate(plot_status = paste0("FDR < ", PADJ_CUTOFF))
  } else {
    dat %>%
      dplyr::arrange(p.adjust, dplyr::desc(Count)) %>%
      dplyr::slice_head(n = PLOT_CATEGORY_N) %>%
      dplyr::mutate(plot_status = "No FDR-significant pathway; lowest FDR shown")
  }
}

make_enrichment_plot <- function(top_tab, bottom_tab, title) {
  plot_df <- dplyr::bind_rows(
    plot_enrichment_data(top_tab, "TOP"),
    plot_enrichment_data(bottom_tab, "BOTTOM")
  )
  if (nrow(plot_df) == 0) {
    return(placeholder_plot(title, "No KEGG pathway was returned."))
  }

  note <- paste(unique(paste0(plot_df$direction, ": ", plot_df$plot_status)), collapse = "  |  ")
  plot_df <- plot_df %>%
    dplyr::mutate(
      direction = factor(direction, levels = c("Positive", "Negative")),
      plot_label = forcats::fct_reorder(
        paste(direction, Description, sep = "___"), score
      )
    )

  ggplot2::ggplot(plot_df, ggplot2::aes(score, plot_label, fill = direction)) +
    ggplot2::geom_col(width = 0.72, colour = "white", linewidth = 0.25) +
    ggplot2::geom_vline(
      xintercept = -log10(PADJ_CUTOFF),
      linetype = "dashed",
      colour = "#98A2B3",
      linewidth = 0.55
    ) +
    ggplot2::facet_grid(direction ~ ., scales = "free_y", space = "free_y") +
    ggplot2::scale_fill_manual(values = weight_colors) +
    ggplot2::scale_y_discrete(labels = function(x) sub("^(Positive|Negative)___", "", x)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.08))) +
    ggplot2::labs(
      title = title,
      subtitle = note,
      caption = "Dashed line: FDR = 0.05",
      x = expression(-log[10](FDR)),
      y = NULL
    ) +
    plot_theme()
}

make_microbiome_plot <- function(top_df, bottom_df, title) {
  plot_df <- dplyr::bind_rows(top_df, bottom_df) %>%
    dplyr::mutate(
      direction = dplyr::recode(selection, "TOP" = "Positive", "BOTTOM" = "Negative"),
      direction = factor(direction, levels = c("Positive", "Negative")),
      plot_label = forcats::fct_reorder(paste(direction, feature, sep = "___"), value)
    )

  ggplot2::ggplot(plot_df, ggplot2::aes(value, plot_label, fill = direction)) +
    ggplot2::geom_col(width = 0.72, colour = "white", linewidth = 0.25) +
    ggplot2::geom_vline(xintercept = 0, colour = "#98A2B3", linewidth = 0.55) +
    ggplot2::facet_grid(direction ~ ., scales = "free_y", space = "free_y") +
    ggplot2::scale_fill_manual(values = weight_colors) +
    ggplot2::scale_y_discrete(labels = function(x) sub("^(Positive|Negative)___", "", x)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.06, 0.06))) +
    ggplot2::labs(
      title = title,
      subtitle = "",
      x = "MOFA feature weight",
      y = NULL
    ) +
    plot_theme()
}

build_recurrence <- function(enrichment_df, significant_only = FALSE) {
  dat <- enrichment_df
  if (significant_only) dat <- dat %>% dplyr::filter(significant %in% TRUE)
  if (nrow(dat) == 0) return(list(detail = tibble::tibble(), spectrum = tibble::tibble()))

  detail <- dat %>%
    dplyr::distinct(factor, selection, requested_n, canonical_pathway_id, Description) %>%
    dplyr::mutate(
      direction = dplyr::recode(selection, "TOP" = "Positive", "BOTTOM" = "Negative")
    ) %>%
    dplyr::group_by(factor, direction, canonical_pathway_id, Description) %>%
    dplyr::summarise(recurrence_n = dplyr::n_distinct(requested_n), .groups = "drop")

  spectrum <- detail %>%
    dplyr::count(direction, recurrence_n, name = "pathway_signatures") %>%
    tidyr::complete(
      direction = c("Negative", "Positive"),
      recurrence_n = seq_along(RANK_N_SET),
      fill = list(pathway_signatures = 0L)
    ) %>%
    dplyr::mutate(
      direction = factor(direction, levels = c("Negative", "Positive")),
      recurrence_n = factor(recurrence_n, levels = seq_along(RANK_N_SET))
    )

  list(detail = detail, spectrum = spectrum)
}

make_recurrence_plot <- function(obj, title, subtitle) {
  if (nrow(obj$spectrum) == 0) {
    return(placeholder_plot(title, "No pathway was available for recurrence assessment."))
  }

  stable_cutoff <- length(RANK_N_SET) - 1L
  stable_n <- sum(obj$detail$recurrence_n >= stable_cutoff)
  total_n <- nrow(obj$detail)
  stable_pct <- if (total_n > 0) 100 * stable_n / total_n else 0
  max_y <- max(obj$spectrum$pathway_signatures)

  ggplot2::ggplot(
    obj$spectrum,
    ggplot2::aes(recurrence_n, pathway_signatures, fill = direction)
  ) +
    ggplot2::geom_col(
      position = ggplot2::position_dodge(width = 0.78),
      width = 0.68,
      colour = "white",
      linewidth = 0.3
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = ifelse(pathway_signatures > 0, pathway_signatures, "")),
      position = ggplot2::position_dodge(width = 0.78),
      vjust = -0.35,
      size = 3.5,
      colour = "#344054"
    ) +
    ggplot2::annotate(
      "label",
      x = length(RANK_N_SET) - 0.25,
      y = max_y * 1.08,
      label = paste0(
        "Stable tail (>=", stable_cutoff, "/", length(RANK_N_SET), ")\n",
        stable_n, " signatures (", sprintf("%.1f", stable_pct), "%)"
      ),
      colour = "#22324A",
      fill = "#F8FAFC",
      size = 3.6,
      label.size = 0.25
    ) +
    ggplot2::scale_fill_manual(values = weight_colors) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.18))) +
    ggplot2::labs(
      title = title,
      subtitle = paste0(subtitle, " Pathways are tracked within the same Factor and weight direction."),
      caption = paste0(
        "Recurrence across N = ", paste(RANK_N_SET, collapse = ", "),
        ". A larger right-hand tail indicates stable enrichment across rank cutoffs."
      ),
      x = paste0("Number of rank thresholds in which a pathway recurs (of ", length(RANK_N_SET), ")"),
      y = "Number of pathway signatures"
    ) +
    plot_theme() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(face = "bold"),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(colour = "#E7EAF0", linewidth = 0.4)
    )
}

## 9. Main analysis --------------------------------------------------------------
all_enrichment <- list()

for (i in seq_len(nrow(factor_plan))) {
  factor_i <- factor_plan$factor[i]
  view_i <- factor_plan$view[i]
  omics_i <- factor_plan$omics_type[i]
  factor_data <- weights %>% dplyr::filter(factor == factor_i, view == view_i)

  message("\nProcessing ", factor_i, " / ", view_i, " / ", omics_i)

  for (n_i in RANK_N_SET) {
    selected <- list(
      TOP = select_features(factor_data, n_i, "TOP"),
      BOTTOM = select_features(factor_data, n_i, "BOTTOM")
    )
    stem <- paste(factor_i, view_i, paste0("N", n_i), sep = "_")

    write_two_sheet_xlsx(
      selected$TOP,
      selected$BOTTOM,
      file.path(feature_dir, paste0(stem, "_selected_features.xlsx"))
    )

    if (omics_i == "microbiome") {
      reason <- ""
      #write_two_sheet_xlsx(status_table(factor_i, view_i, omics_i, "TOP", n_i, "not_run", reason), status_table(factor_i, view_i, omics_i, "BOTTOM", n_i, "not_run", reason), file.path(table_dir, paste0(stem, "_KEGG_enrichment.xlsx")))
      save_plot_both(
        make_microbiome_plot(selected$TOP, selected$BOTTOM, paste0(factor_i, " / ", view_i, " / N=", n_i)),
        paste0(stem, "_TOP_BOTTOM_genus_weight_barplot")
      )
      next
    }

    mapping <- list()
    enrichment <- list()

    for (selection_i in c("TOP", "BOTTOM")) {
      selected_i <- selected[[selection_i]]

      if (omics_i %in% c("protein", "rna")) {
        mapped <- map_human_features(selected_i, omics_i)
        mapping[[selection_i]] <- mapped$mapping
        ora <- run_ora(mapped$ids, kegg_res$human_t2g, kegg_res$human_t2n)
      } else {
        compound_ids <- extract_compound_ids(selected_i)
        mapping[[selection_i]] <- tibble::tibble(compound_id = compound_ids)
        ora <- run_ora(compound_ids, kegg_res$compound_t2g, kegg_res$compound_t2n)
      }

      tab <- if (is.null(ora)) tibble::tibble() else tibble::as_tibble(as.data.frame(ora))

      if (nrow(tab) == 0) {
        enrichment[[selection_i]] <- status_table(
          factor_i, view_i, omics_i, selection_i, n_i,
          "no_enrichment_result",
          "No selected ID overlapped a KEGG pathway or passed the minimum gene-set size."
        )
      } else {
        tab <- tab %>%
          dplyr::mutate(
            factor = factor_i,
            view = view_i,
            omics_type = omics_i,
            selection = selection_i,
            requested_n = n_i,
            analysis_id = paste(factor_i, view_i, selection_i, paste0("N", n_i), sep = "_"),
            significant = !is.na(p.adjust) & p.adjust < PADJ_CUTOFF,
            canonical_pathway_id = stringr::str_extract(ID, "[0-9]{5}$")
          ) %>%
          dplyr::relocate(
            factor, view, omics_type, selection, requested_n,
            analysis_id, significant, canonical_pathway_id
          )
        enrichment[[selection_i]] <- tab
        all_enrichment[[length(all_enrichment) + 1]] <- tab
      }
    }

    write_two_sheet_xlsx(
      mapping$TOP,
      mapping$BOTTOM,
      file.path(feature_dir, paste0(stem, "_ID_mapping.xlsx"))
    )
    write_two_sheet_xlsx(
      enrichment$TOP,
      enrichment$BOTTOM,
      file.path(table_dir, paste0(stem, "_KEGG_enrichment.xlsx"))
    )
    save_plot_both(
      make_enrichment_plot(
        enrichment$TOP,
        enrichment$BOTTOM,
        paste0(factor_i, " / ", view_i, " / N=", n_i, " KEGG enrichment")
      ),
      paste0(stem, "_KEGG_TOP_BOTTOM_barplot")
    )
  }
}

## 10. Summary workbook and stability plots -------------------------------------
all_enrichment_df <- dplyr::bind_rows(all_enrichment)

if (nrow(all_enrichment_df) > 0) {
  occurrence_all <- all_enrichment_df %>%
    dplyr::distinct(analysis_id, canonical_pathway_id, Description, .keep_all = TRUE) %>%
    dplyr::group_by(canonical_pathway_id, Description) %>%
    dplyr::summarise(
      occurrence_all = dplyr::n(),
      occurrence_significant = sum(significant %in% TRUE),
      factor_count = dplyr::n_distinct(factor),
      factors = paste(sort(unique(factor)), collapse = ";"),
      directions = paste(
        sort(unique(dplyr::recode(selection, "TOP" = "Positive", "BOTTOM" = "Negative"))),
        collapse = ";"
      ),
      min_p_adjust = safe_min(p.adjust),
      .groups = "drop"
    ) %>%
    dplyr::arrange(
      dplyr::desc(occurrence_significant),
      dplyr::desc(occurrence_all),
      min_p_adjust
    )
} else {
  all_enrichment_df <- tibble::tibble(
    status = "no_enrichment_result",
    reason = "No KEGG pathway was returned for any analysis."
  )
  occurrence_all <- all_enrichment_df
}

write_summary_xlsx(
  all_enrichment_df,
  occurrence_all,
  file.path(summary_dir, "MOFA2_KEGG_summary.xlsx")
)

if ("analysis_id" %in% colnames(all_enrichment_df)) {
  p_all <- make_recurrence_plot(
    build_recurrence(all_enrichment_df, significant_only = FALSE),
    "KEGG pathway recurrence across rank thresholds",
    "All pathways returned by clusterProfiler."
  )
  p_sig <- make_recurrence_plot(
    build_recurrence(all_enrichment_df, significant_only = TRUE),
    "Significant KEGG pathway recurrence across rank thresholds",
    paste0("Only pathways with BH-adjusted P < ", PADJ_CUTOFF, ".")
  )
} else {
  p_all <- placeholder_plot("KEGG pathway recurrence", "No KEGG pathway was returned.")
  p_sig <- p_all
}

save_plot_both(p_all, "pathway_occurrence_all", summary_dir, 11, 7.2)
save_plot_both(p_sig, "pathway_occurrence_significant", summary_dir, 11, 7.2)

message("\nFinished. Results written to: ", outdir)
