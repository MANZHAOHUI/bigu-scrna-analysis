# ==============================================================================
# 17_07_supp_tables.R
# Collect the result tables in tables/ into one supplementary workbook (Tables S6-S12, 13 sheets) with readable English headers.
# No statistics are computed here; columns are only selected, renamed and formatted.
# Output: tables/Supplementary_Tables_S6-S12_public_data_validation.xlsx
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})
if (!requireNamespace("openxlsx", quietly = TRUE)) stop("Package openxlsx is required: install.packages(\"openxlsx\")")

SCRIPT_DIR <- Sys.getenv("BIGU_SCRIPT_DIR")   # folder containing the scripts, see README
if (!nzchar(SCRIPT_DIR) || !dir.exists(SCRIPT_DIR)) stop("Set the environment variable BIGU_SCRIPT_DIR to the folder containing the scripts (see README).")
source(file.path(SCRIPT_DIR, "17_00_config.R"), encoding = "UTF-8")
log_msg("17_07 start: supplementary tables")

rd <- function(f) fread(file.path(DIR_TAB, f))
ds   <- rd("TableS_PV0_datasets.csv")
gs   <- rd("TableS_PV1_gene_sets.csv")
prim <- rd("TableS_PV2_primary_set_tests.csv")
sec  <- rd("TableS_PV6_secondary_control_animals.csv")
bycl <- rd("TableS_PV3_DEG_by_subpopulation.csv")
strat <- rd("TableS_PV4_DEG_consensus_by_support.csv")
gene <- rd("TableS_PV5_Fig5e_6e_genes.csv")
frac <- rd("TableS_PV7_cell_fractions.csv")
adj  <- rd("TableS_PV8_composition_adjusted.csv")
pdef <- rd("TableS_PV9_pathway_panel_definitions.csv")
ptst <- rd("TableS_PV10_pathway_panel_tests.csv")
gsum <- rd("TableS_PV11_gene_replication_summary.csv")
ggen <- rd("TableS_PV12_gene_replication_genes.csv")
robu <- rd("TableS_PV13_robustness.csv")

# ---- Table S6: datasets --------------------------------------------------------
s6 <- ds[, .(`GEO accession` = dataset, Species = species, Tissue = tissue, Study = study,
             `Data provided` = data_type, Contrast = contrast, `Role in this study` = role,
             `Samples in model` = n_samples_in_model, `n, numerator group` = n_numerator_group,
             `n, denominator group` = n_denominator_group, `Normalization and model` = model,
             `Genes tested` = n_genes_tested, `Genes with FDR < 0.05` = n_fdr_0.05,
             `Genes with nominal P < 0.05` = n_nominal_p_0.05,
             `Genes with positive log2 fold change (%)` = round(pct_genes_logFC_positive, 1))]

# ---- Table S7a: gene sets -------------------------------------------------------
s7 <- gs[, .(`Gene set` = set, Definition = source, `Genes` = n_genes, `Up in Bigu at Day 7` = n_up,
             `Down in Bigu at Day 7` = n_down)]

# ---- Table S8a: gene set tests (main + secondary) --------------------------------
fmt_set <- function(x, analysis) {
  x[, .(Analysis = analysis, Question = question, `GEO accession` = dataset, `Dataset and contrast` = dataset_label,
        `Gene set` = set, `Genes in set` = n_set, `Genes detected` = n_detected,
        `Genes in predicted direction` = n_concordant, `Concordance (%)` = round(pct_concordant, 1),
        `95% CI low` = round(ci_low, 1), `95% CI high` = round(ci_high, 1),
        `Mean signed moderated t` = signif(mean_signed_t, 3), `fry direction` = fry_direction,
        `fry P (two-sided)` = signif(fry_p, 3))]
}
s8a <- fmt_set(prim, "primary")
s8a[, `:=`(`camera P (GWAS sets only)` = signif(prim$camera_p, 3),
           `AUCell mean, baseline` = signif(prim$auc_mean_low, 4), `AUCell mean, fasted` = signif(prim$auc_mean_high, 4),
           `AUCell mean paired difference` = signif(prim$auc_mean_diff, 3),
           `AUCell difference 95% CI low` = signif(prim$auc_ci_low, 3), `AUCell difference 95% CI high` = signif(prim$auc_ci_high, 3),
           `Participants with increase` = prim$n_increase, `AUCell paired t-test P` = signif(prim$auc_p, 3),
           `Primary test` = prim$primary_test, `Primary P` = signif(prim$primary_p, 3),
           `Supported (predicted direction and P < 0.05)` = prim$supported,
           `Specified before the public data were analyzed` = prim$prespecified,
           `BH FDR across the 13 tests specified in advance` = signif(prim$fdr_prespecified, 3))]
s8b <- fmt_set(sec, "secondary (control animals)")
s8 <- rbind(s8a, s8b, fill = TRUE)

# ---- Table S7b: definition of the pathway panels ---------------------------------
s7b <- pdef[, .(`Pathway panel` = panel, Group = group, `Metascape term ID(s)` = gsub("|", "; ", terms, fixed = TRUE),
                `Term name(s)` = term_names, `Trajectories in which the term(s) were enriched (of 8)` = n_patterns,
                `Pooled hit genes` = n_pooled_hit_genes, `Consensus fasting DEGs among them (tested)` = n_fasting_consensus_DEGs,
                `Up in Bigu at Day 7` = n_up, `Down in Bigu at Day 7` = n_down)]

# ---- Table S8b / S8c: cell composition sensitivity analysis ----------------------
s8b <- adj[, .(`GEO accession` = dataset, `Gene set` = set, Test = test, `Estimate unit` = estimate_unit,
               `Unadjusted estimate` = signif(unadjusted_estimate, 4), `Unadjusted direction` = unadjusted_direction,
               `Unadjusted P` = signif(unadjusted_p, 3),
               `Estimate adjusted for monocyte and T cell fractions` = signif(adjusted_estimate, 4),
               `Adjusted direction` = adjusted_direction, `Adjusted P` = signif(adjusted_p, 3))]
s8c <- frac[, .(`GEO accession` = dataset, Lineage = lineage, Pairs = n_pairs,
                `Mean estimate, baseline` = round(mean_low, 2), `Mean estimate, fasted` = round(mean_high, 2),
                `Mean paired difference` = round(mean_diff, 2), `95% CI low` = round(ci_low, 2),
                `95% CI high` = round(ci_high, 2), `Paired t-test P` = signif(p_paired_t, 3))]

# ---- Table S8d: robustness checks ------------------------------------------------
s8d <- robu[, .(`GEO accession` = dataset, `Gene set` = set, `Genes detected` = n_detected,
                `Predicted up` = n_predicted_up, `Predicted down` = n_predicted_down,
                `Up in dataset among predicted up (%)` = round(pct_up_among_predicted_up, 1),
                `Up in dataset among predicted down (%)` = round(pct_up_among_predicted_down, 1),
                `fry P (two-sided)` = signif(fry_p, 3),
                `fry direction, centered weights` = centred_fry_direction, `fry P, centered weights` = signif(centred_fry_p, 3),
                Participants = n_participants, `Participants with positive signed score` = n_participants_positive_score,
                `Leave-one-out: concordance min (%)` = round(loo_pct_concordant_min, 1),
                `Leave-one-out: concordance max (%)` = round(loo_pct_concordant_max, 1),
                `Leave-one-out: fry P min` = signif(loo_fry_p_min, 3), `Leave-one-out: fry P max` = signif(loo_fry_p_max, 3),
                `Leave-one-out runs in predicted direction` = loo_n_predicted_direction,
                `Leave-one-out runs in predicted direction with P < 0.05` = loo_n_predicted_direction_p05)]

# ---- Table S9a: fasting-phase DEGs per subpopulation ------------------------------
s9a <- bycl[, .(`GEO accession` = dataset, Subpopulation = set, `Fasting DEGs in Bigu` = n_set,
                `Genes detected` = n_detected, `Genes in predicted direction` = n_concordant,
                `Concordance (%)` = round(pct_concordant, 1), `95% CI low` = round(ci_low, 1), `95% CI high` = round(ci_high, 1),
                `fry direction` = fry_direction, `fry P (two-sided)` = signif(fry_p, 3),
                `BH FDR across 20 subpopulations` = signif(fry_fdr, 3))]

# ---- Table S9b: consensus set by number of supporting subpopulations -------------
s9b <- strat[, .(`GEO accession` = dataset, `Subpopulations in which the gene is a fasting DEG` = stratum,
                 `Genes detected` = n_detected, `Genes in predicted direction` = n_concordant,
                 `Concordance (%)` = round(pct_concordant, 1), `95% CI low` = round(ci_low, 1), `95% CI high` = round(ci_high, 1))]

# ---- Table S10: tests of the pathway panels --------------------------------------
s10 <- ptst[, .(`GEO accession` = dataset, `Dataset and contrast` = dataset_label, Group = group, `Pathway panel` = set,
                `Genes in panel` = n_set, `Genes detected` = n_detected, `Genes in predicted direction` = n_concordant,
                `Concordance (%)` = round(pct_concordant, 1), `95% CI low` = round(ci_low, 1), `95% CI high` = round(ci_high, 1),
                `fry direction` = fry_direction, `fry P (two-sided)` = signif(fry_p, 3),
                `BH FDR across 15 panels` = signif(fry_fdr, 3))]

# ---- Table S11a / S11b: single-gene level ----------------------------------------
s11a <- gsum[, .(`GEO accession` = dataset, `Dataset and contrast` = dataset_label, `Consensus fasting DEGs detected` = n_detected,
                 `Same direction and P < 0.05` = n_replicated, `Same direction and P < 0.05 (%)` = round(pct_replicated, 1),
                 `Expected with no effect (2.5%)` = round(n_expected_by_chance, 1),
                 `Opposite direction and P < 0.05` = n_opposite_significant, `P < 0.05 in either direction` = n_significant,
                 `Same direction among P < 0.05 (%)` = round(pct_same_direction_among_significant, 1),
                 `Same direction, BH FDR < 0.05 within the set` = n_fdr_same_direction,
                 `Opposite direction, BH FDR < 0.05 within the set` = n_fdr_opposite)]
s11b <- copy(ggen)
num_cols <- grep("_logFC$|_P$|_FDR_within_set$", names(s11b), value = TRUE)
for (cn in num_cols) set(s11b, j = cn, value = signif(s11b[[cn]], 3))
setnames(s11b, c("gene", "bigu_direction", "n_subpopulations", "n_datasets_detected", "n_datasets_replicated", "replicated_in_both_human"),
         c("Gene", "Direction in Bigu (Day 7 vs Day 0)", "Subpopulations in which the gene is a fasting DEG",
           "Datasets in which detected (of 5)", "Datasets with same direction and P < 0.05 (of 5)",
           "Same direction and P < 0.05 in both human datasets"))
setnames(s11b, names(s11b), sub("_logFC$", ", log2 fold change", sub("_P$", ", P", sub("_FDR_within_set$", ", BH FDR within the set",
                                                                                 sub("_replicated$", ", same direction and P < 0.05", names(s11b))))))

# ---- Table S12: genes shown in Fig. 5e / 6e --------------------------------------
s12 <- gene[, .(Disease = disease, `GEO accession` = dataset, `Gene (as in Fig. 5e/6e)` = gene_in_figure,
                `HGNC symbol` = gene, `Layer-2 label` = label, `Direction in Bigu` = bigu_direction,
                `Layer-2 weighted score` = round(total_weighted, 2), Detected = detected,
                `Gene in dataset` = dataset_gene, `log2 fold change` = signif(logFC, 3), `Moderated t` = signif(t, 3),
                `P` = signif(P.Value, 3), `BH FDR within the 30 genes` = signif(fdr_within_panel, 3),
                `Direction in dataset` = public_direction, `Same direction as in Bigu` = concordant)]

SHEETS <- c("Table S6", "Table S7a", "Table S7b", "Table S8a", "Table S8b", "Table S8c", "Table S8d", "Table S9a", "Table S9b",
            "Table S10", "Table S11a", "Table S11b", "Table S12")
readme <- data.table(
  Table = SHEETS,
  Title = c(
    "Public datasets, contrasts and linear models used for external validation",
    "Gene sets and predicted directions derived from the Bigu data",
    "Definition of the 15 pathway panels of fasting-phase DEGs",
    "Gene-set tests in public datasets: consensus fasting-phase DEGs, layer-2 scored genes, layer-1 GWAS gene sets, and secondary tests in control animals",
    "Gene-set tests in human PBMC before and after adjustment for estimated monocyte and T cell fractions",
    "ABIS-estimated cell fractions in human PBMC before and after fasting",
    "Robustness of the gene-set tests: centered gene weights, participant-level scores and leave-one-participant-out",
    "Direction of the fasting-phase DEGs of each of the 20 subpopulations in two human PBMC fasting datasets",
    "Concordance of consensus fasting-phase DEGs by the number of subpopulations supporting the gene",
    "Direction of the fasting-phase DEGs within the 15 pathway panels in five public datasets",
    "Single-gene results for the consensus fasting-phase DEGs: summary by dataset",
    "Single-gene results for the consensus fasting-phase DEGs: every gene",
    "Gene-level results for the 60 genes displayed in Fig. 5e and Fig. 6e"),
  Notes = c(
    "Role: primary, contrast used for the primary tests; secondary, control animals; other contrasts were fitted but not used in gene-set tests.",
    "Fasting DEGs: Day 7 versus Day 0, nominal P < 0.05 in the Bigu differential expression tables. Consensus set: genes with the same direction in every subpopulation in which they are significant.",
    "Panels are the pathways named in Result 4 and Fig. 4b-c. Pooled hit genes: Metascape hit genes of the term(s) pooled across the eight trajectories and all subpopulations, as in Fig. 4b; the mitochondrial core is the union of three terms. Tested genes are the consensus fasting DEGs among the pooled hit genes, each with its Day 7 versus Day 0 direction.",
    "Concordance: genes whose log2 fold change in the public dataset has the predicted sign; 95% CI, exact binomial. fry: directional gene-set test with +1/-1 gene weights (limma). Supported: predicted direction with two-sided P < 0.05 in that dataset; replication was defined in advance as support in both human datasets. Primary P values are not adjusted across datasets or gene sets; the BH FDR across the 13 primary tests specified before the public data were analyzed is given for reference. Mouse brain tests of the fasting-phase DEGs compare across tissues. For the layer-1 GWAS gene sets the primary test is the paired t-test of per-participant AUCell scores in bulk PBMC, which cannot resolve subpopulations.",
    "Estimates: percent concordant for fry; paired difference in AUCell score for the GWAS gene sets.",
    "Percent of the ABIS signal; GSE173241 provides CPM rather than TPM, so absolute values are approximate.",
    "Centered weights: the +1/-1 gene weights minus their mean, so that a uniform shift of all genes does not contribute to the statistic. Signed score of a participant: mean over genes of the predicted sign multiplied by the within-participant log2 fold change. Leave-one-out: the test repeated after removing each participant in turn (human datasets only).",
    "BH FDR is computed across the 20 subpopulations within each dataset.",
    "Descriptive; no test.",
    "fry: directional gene-set test with +1/-1 gene weights (limma), two-sided P; BH FDR is computed across the 15 panels within each dataset.",
    "Genes are counted when they change in the same direction as in Bigu with two-sided P < 0.05 in the primary contrast of the dataset (limma moderated t-test), next to genes significant in the opposite direction. Counts are descriptive; genes are correlated and no test is applied to the counts.",
    "One row per consensus fasting-phase DEG. P values are limma moderated t-tests for the primary contrast of each dataset; FDR is computed within the consensus DEGs detected in that dataset; empty cells, gene not detected.",
    "P values are limma moderated t-tests for the primary contrast of each dataset; FDR is computed within the 30 displayed genes of each disease and dataset.")
)
stopifnot(nrow(readme) == length(SHEETS))

wb <- openxlsx::createWorkbook()
hs <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#D9D9D9", border = "Bottom", wrapText = TRUE, valign = "top")
add <- function(name, x) {
  openxlsx::addWorksheet(wb, name)
  openxlsx::writeData(wb, name, x, headerStyle = hs)
  openxlsx::freezePane(wb, name, firstRow = TRUE)
  openxlsx::setColWidths(wb, name, cols = seq_len(ncol(x)), widths = pmin(pmax(nchar(names(x)) * 0.9, 12), 45))
}
add("README", readme)
openxlsx::setColWidths(wb, "README", cols = 1:3, widths = c(12, 80, 110))
tabs <- list(s6, s7, s7b, s8, s8b, s8c, s8d, s9a, s9b, s10, s11a, s11b, s12)
for (i in seq_along(SHEETS)) add(SHEETS[i], tabs[[i]])
out <- file.path(DIR_TAB, "Supplementary_Tables_S6-S12_public_data_validation.xlsx")
openxlsx::saveWorkbook(wb, out, overwrite = TRUE)

# From openxlsx 4.2.8 on, empty drawing files are no longer written, but the .rels files of the sheets still point to them.
# Excel and LibreOffice open the file normally; Python openpyxl (the default pandas engine) raises an error.
# Entries whose target does not exist are removed and the file is re-zipped; the table contents are unchanged. zip is a dependency of openxlsx.
drop_dangling_rels <- function(xlsx) {
  tmp <- tempfile("xlsx_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE))
  zip::unzip(xlsx, exdir = tmp)
  rel_dir <- file.path(tmp, "xl", "worksheets", "_rels")
  n_removed <- 0L
  for (f in list.files(rel_dir, pattern = "\\.rels$", full.names = TRUE)) {
    x <- paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "")
    items <- regmatches(x, gregexpr("<Relationship [^>]*/>", x))[[1]]
    for (it in items) {
      target <- sub(".*Target=\"([^\"]*)\".*", "\\1", it)
      if (!file.exists(file.path(tmp, "xl", "worksheets", target))) {
        x <- sub(it, "", x, fixed = TRUE)
        n_removed <- n_removed + 1L
      }
    }
    con <- file(f, open = "wb")
    writeLines(enc2utf8(x), con, sep = "", useBytes = TRUE)
    close(con)
  }
  files <- list.files(tmp, recursive = TRUE, all.files = TRUE, no.. = TRUE)
  first <- "[Content_Types].xml"
  files <- c(first, setdiff(files, first))
  new_file <- paste0(xlsx, ".tmp")
  zip::zip(new_file, files = files, root = tmp, mode = "mirror")
  if (!file.copy(new_file, xlsx, overwrite = TRUE)) stop("Could not overwrite: ", xlsx)
  file.remove(new_file)
  n_removed
}
n_rel <- drop_dangling_rels(out)
log_msg("Written: ", basename(out), " (dangling references removed: ", n_rel, ")")
log_msg("17_07 done")
