# ==============================================================================
# 17_04_set_tests.R
# Test the Bigu transcriptomic results in the public data (gene sets and predicted directions fixed in 17_02):
#   (1) direction of the fasting-phase DEGs (Day 7 vs Day 0) at three levels:
#       overall      consensus DEG set; 2 human blood datasets (same tissue) and 3 mouse model brain datasets (other tissue)
#       pathway      the 15 pathway panels named in Result 4; 5 datasets
#       single gene  number of genes with the same direction and P < 0.05 in the dataset, reported together with the number significant in the opposite direction
#   (2) expression direction of the Layer 2 scored genes: 2 human blood datasets, 3 AD / PD mouse model brain datasets
#   (3) Layer 1 (AD / PD GWAS gene set activity higher at the end of fasting): only a rough test in bulk human blood,
#       without subpopulation resolution; reported in the supplement
#
# Statistics:
#   directional gene sets: directional gene set test fry (limma; +/-1 weights, two-sided P; analytical, no random numbers);
#     concordance = proportion of genes whose logFC sign in the public data matches the predicted direction, with exact binomial 95% interval (descriptive).
#   GWAS gene set activity: AUCell score of the whole expression profile of each sample (parameters as in Layer 1 of the manuscript,
#     aucMaxRank = 5% of the genes), paired t test with the participant as the unit; fry and camera reported for reference.
# Decision: same direction as predicted and two-sided P < 0.05 = "supported" in that dataset; "replicated" only if both human datasets support it.
#       The 15 pathway panels are BH-adjusted within each dataset.
# Secondary analysis (not part of the main conclusions): fasting effect on the same gene sets in control animals (wild type, sham).
#
# Outputs in tables/:
#   TableS_PV0_datasets.csv                 datasets, contrasts and models
#   TableS_PV2_primary_set_tests.csv        tests of the consensus DEG set, Layer 2 and Layer 1
#   TableS_PV3_DEG_by_subpopulation.csv     20 subpopulations x 2 human datasets (BH-adjusted)
#   TableS_PV4_DEG_consensus_by_support.csv concordance of the consensus DEG set by number of supporting subpopulations (5 datasets)
#   TableS_PV5_Fig5e_6e_genes.csv           per-gene results for the 60 genes shown in Fig. 5e / 6e
#   TableS_PV6_secondary_control_animals.csv secondary analysis
#   TableS_PV10_pathway_panel_tests.csv     15 pathway panels x 5 datasets
#   TableS_PV11_gene_replication_summary.csv gene-level replication summary
#   TableS_PV12_gene_replication_genes.csv  per-gene results of the consensus DEGs (5 datasets)
#   rds/set_scores.rds                      per-sample scores for the figures
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(AUCell)
  library(GSEABase)
})

SCRIPT_DIR <- Sys.getenv("BIGU_SCRIPT_DIR")   # folder containing the scripts, see README
if (!nzchar(SCRIPT_DIR) || !dir.exists(SCRIPT_DIR)) stop("Set the environment variable BIGU_SCRIPT_DIR to the folder containing the scripts (see README).")
source(file.path(SCRIPT_DIR, "17_00_config.R"), encoding = "UTF-8")
log_msg("17_04 start: gene set tests")

sets <- readRDS(file.path(DIR_RDS, "bigu_sets.rds"))
fits <- lapply(c(GSE165149 = "GSE165149", GSE173241 = "GSE173241", GSE164461 = "GSE164461",
                 GSE236731 = "GSE236731", GSE252872 = "GSE252872", GSE252873 = "GSE252873"),
               function(g) readRDS(file.path(DIR_RDS, paste0("fit_", g, ".rds"))))

PRIMARY <- c(GSE165149 = "fast_vs_baseline", GSE173241 = "fast36h_vs_12h",
             GSE164461 = "AD_IF_vs_AD_AL", GSE236731 = "TG_TRF_vs_TG_ALF", GSE252872 = "IF_vs_AL")
LABEL <- c(fast_vs_baseline = "Human PBMC, 24 h fast vs baseline (n = 21 pairs)",
           fast36h_vs_12h = "Human PBMC, 36 h vs 12 h fast (n = 11 pairs)",
           AD_IF_vs_AD_AL = "APP/PS1 hippocampus, IF vs AL (13 vs 14)",
           TG_TRF_vs_TG_ALF = "APP23 hippocampus, TRF vs ALF (18 vs 19)",
           IF_vs_AL = "A53T-aSyn substantia nigra, IF vs AL (3 vs 3)",
           WT_IF_vs_WT_AL = "Wild-type hippocampus (GSE164461), IF vs AL (13 vs 15)",
           WT_TRF_vs_WT_ALF = "Wild-type hippocampus (GSE236731), TRF vs ALF (16 vs 16)",
           IF1w_vs_AL = "Sham substantia nigra, IF 1 week vs AL (3 vs 3)",
           IF1d_vs_AL = "Sham substantia nigra, IF 1 day vs AL (3 vs 3)")

# Row keys: own symbols for human data; one-to-one orthologous human symbols for mouse data
row_key <- function(obj, contrast) {
  tt <- obj$tt[[contrast]]
  stopifnot(identical(tt$gene, rownames(obj$E)))
  tt$human_symbol
}

# Test of one gene set. signs: +1 / -1 named by human symbol (all +1 for sets without direction)
test_set <- function(gse, signs, set_name, question, directional = TRUE, contrast = PRIMARY[[gse]]) {
  obj <- fits[[gse]]
  tt <- obj$tt[[contrast]]
  key <- row_key(obj, contrast)
  idx <- which(!is.na(key) & key %in% names(signs))
  idx <- idx[!duplicated(key[idx])]
  n_det <- length(idx)
  base <- data.table(question = question, dataset = gse, dataset_label = LABEL[[contrast]], contrast = contrast,
                     set = set_name, directional = directional,
                     n_set = length(signs), n_detected = n_det)
  if (n_det < MIN_SET_SIZE) {
    return(cbind(base, data.table(n_concordant = NA_integer_, pct_concordant = NA_real_, ci_low = NA_real_,
                                  ci_high = NA_real_, bg_pct_up = NA_real_, mean_signed_t = NA_real_,
                                  fry_direction = NA_character_, fry_p = NA_real_, camera_p = NA_real_,
                                  camera_direction = NA_character_)))
  }
  w <- unname(signs[key[idx]])
  conc <- sum(sign(tt$logFC[idx]) == w)
  bt <- binom.test(conc, n_det, 0.5)
  args <- list(y = obj$E, index = list(s = data.frame(i = idx, w = w)), design = obj$design,
               contrast = obj$contrasts[, contrast], trend.var = obj$trend)
  if (!is.null(obj$weights)) args$weights <- obj$weights
  fr <- do.call(fry, args)
  cam_p <- NA_real_
  cam_dir <- NA_character_
  if (!directional) {
    cargs <- list(y = obj$E, index = list(s = idx), design = obj$design,
                  contrast = obj$contrasts[, contrast], trend.var = obj$trend)
    if (!is.null(obj$weights)) cargs$weights <- obj$weights
    cam <- do.call(camera, cargs)
    cam_p <- cam$PValue[1]
    cam_dir <- cam$Direction[1]
  }
  cbind(base, data.table(n_concordant = conc, pct_concordant = 100 * conc / n_det,
                         ci_low = 100 * bt$conf.int[1], ci_high = 100 * bt$conf.int[2],
                         bg_pct_up = 100 * mean(tt$logFC > 0),
                         mean_signed_t = mean(w * tt$t[idx]),
                         fry_direction = ifelse(fr$Direction[1] == "Up", "as predicted", "opposite"),
                         fry_p = fr$PValue[1], camera_p = cam_p, camera_direction = cam_dir))
}

# ---- Fasting-phase DEGs: per subpopulation (human blood) ----------------------
human <- c("GSE165149", "GSE173241")
q1 <- rbindlist(lapply(human, function(g) {
  r <- rbindlist(lapply(names(sets$deg_by_cluster), function(cl) {
    test_set(g, sets$deg_by_cluster[[cl]], cl, "Fasting DEGs by subpopulation, human PBMC")
  }))
  r[, fry_fdr := p.adjust(fry_p, method = "BH")]
  r
}))
fwrite(q1, file.path(DIR_TAB, "TableS_PV3_DEG_by_subpopulation.csv"))

# ---- Fasting-phase DEGs: overall (consensus set; human blood = same tissue, mouse brain = other tissue) --
mouse <- c("GSE164461", "GSE236731", "GSE252872")
q1c <- rbind(
  rbindlist(lapply(human, function(g) {
    test_set(g, sets$deg_consensus, "Fasting DEGs, consensus", "Fasting DEGs, human PBMC")
  })),
  rbindlist(lapply(mouse, function(g) {
    test_set(g, sets$deg_consensus, "Fasting DEGs, consensus", "Fasting DEGs, mouse brain (cross-tissue)")
  }))
)

# Per-gene results of the consensus DEGs in the main contrast of a dataset (rows chosen as in test_set: first row per human symbol)
consensus_rows <- function(g) {
  obj <- fits[[g]]
  tt <- as.data.table(obj$tt[[PRIMARY[[g]]]])
  tt <- tt[!is.na(human_symbol)]
  tt <- tt[!duplicated(human_symbol)]
  d <- tt[human_symbol %in% names(sets$deg_consensus),
          .(gene = human_symbol, dataset_gene = gene, logFC, t, P.Value)]
  d[, `:=`(dataset = g, pred = unname(sets$deg_consensus[gene]), k = unname(sets$deg_consensus_k[gene]))]
  d
}

# Concordance of the consensus set by number of supporting subpopulations (descriptive)
strata <- function(k) cut(k, breaks = c(0, 1, 2, 4, Inf), labels = c("1", "2", "3-4", ">=5"))
q1k <- rbindlist(lapply(c(human, mouse), function(g) {
  d <- consensus_rows(g)
  d[, stratum := strata(k)]
  d[, .(n_detected = .N, n_concordant = sum(sign(logFC) == pred)), by = stratum][
    , `:=`(dataset = g, pct_concordant = 100 * n_concordant / n_detected,
           ci_low = 100 * mapply(function(x, n) binom.test(x, n)$conf.int[1], n_concordant, n_detected),
           ci_high = 100 * mapply(function(x, n) binom.test(x, n)$conf.int[2], n_concordant, n_detected))][
             order(stratum)]
}))
setcolorder(q1k, c("dataset", "stratum"))
fwrite(q1k, file.path(DIR_TAB, "TableS_PV4_DEG_consensus_by_support.csv"))

# ---- Fasting-phase DEGs: pathway panels (15 x 5 datasets; BH within each dataset) --
qp <- rbindlist(lapply(c(human, mouse), function(g) {
  r <- rbindlist(lapply(names(sets$panel), function(pn) {
    test_set(g, sets$panel[[pn]], pn, "Pathway panels of fasting DEGs")
  }))
  r[, fry_fdr := p.adjust(fry_p, method = "BH")]
  r
}))
qp <- merge(qp, unique(sets$panel_def[, .(set = panel, group)]), by = "set", sort = FALSE)
qp[, supported := fry_direction == "as predicted" & fry_p < 0.05]
qp[, supported_fdr := fry_direction == "as predicted" & fry_fdr < 0.05]
setcolorder(qp, c("question", "dataset", "dataset_label", "contrast", "group", "set"))
qp <- qp[order(match(dataset, c(human, mouse)), match(set, names(sets$panel)))]
fwrite(qp, file.path(DIR_TAB, "TableS_PV10_pathway_panel_tests.csv"))

# ---- Fasting-phase DEGs: single genes -------------------------------------------
# Count: same direction as in Bigu and two-sided P < P_REPL in the dataset (column name "replicated"); expected by chance without an effect: P_REPL / 2.
# The public data have their own DEGs unrelated to Bigu, so the better reference is the number significant in the opposite direction; both are reported.
# Genes are correlated, so only counts are reported, without a further test; inference relies on fry above.
gl <- rbindlist(lapply(c(human, mouse), function(g) {
  d <- consensus_rows(g)
  d[, same_direction := sign(logFC) == pred]
  d[, replicated := same_direction & P.Value < P_REPL]
  d[, opposite_significant := !same_direction & P.Value < P_REPL]
  d[, fdr_within_set := p.adjust(P.Value, method = "BH")]
  d
}))
gl_sum <- gl[, .(n_detected = .N,
                 n_replicated = sum(replicated),
                 pct_replicated = 100 * mean(replicated),
                 n_expected_by_chance = P_REPL / 2 * .N,
                 n_opposite_significant = sum(opposite_significant),
                 n_significant = sum(P.Value < P_REPL),
                 pct_same_direction_among_significant = 100 * sum(replicated) / sum(P.Value < P_REPL),
                 n_fdr_same_direction = sum(same_direction & fdr_within_set < 0.05),
                 n_fdr_opposite = sum(!same_direction & fdr_within_set < 0.05)), by = dataset]
gl_sum[, dataset_label := LABEL[PRIMARY[dataset]]]
setcolorder(gl_sum, c("dataset", "dataset_label"))
fwrite(gl_sum, file.path(DIR_TAB, "TableS_PV11_gene_replication_summary.csv"))

# Per-gene wide table: one row per consensus DEG
gw <- data.table(gene = names(sets$deg_consensus), bigu_direction = ifelse(sets$deg_consensus > 0, "up", "down"),
                 n_subpopulations = unname(sets$deg_consensus_k))
for (g in c(human, mouse)) {
  x <- gl[dataset == g]
  i <- match(gw$gene, x$gene)
  gw[, (paste0(g, "_logFC")) := x$logFC[i]]
  gw[, (paste0(g, "_P")) := x$P.Value[i]]
  gw[, (paste0(g, "_FDR_within_set")) := x$fdr_within_set[i]]
  gw[, (paste0(g, "_replicated")) := x$replicated[i]]
}
rep_cols <- paste0(c(human, mouse), "_replicated")
gw[, n_datasets_detected := rowSums(!is.na(as.matrix(.SD))), .SDcols = rep_cols]
gw[, n_datasets_replicated := rowSums(as.matrix(.SD), na.rm = TRUE), .SDcols = rep_cols]
gw[, replicated_in_both_human := (GSE165149_replicated %in% TRUE) & (GSE173241_replicated %in% TRUE)]
gw <- gw[order(-n_datasets_replicated, -n_subpopulations, gene)]
fwrite(gw, file.path(DIR_TAB, "TableS_PV12_gene_replication_genes.csv"))

# ---- Layer 1: GWAS gene set activity (no direction; predicted increase; bulk data, supplement) --
q2 <- rbindlist(lapply(human, function(g) rbindlist(lapply(c("AD", "PD"), function(dz) {
  s <- setNames(rep(1, length(sets$gwas[[dz]])), sets$gwas[[dz]])
  test_set(g, s, paste(dz, "GWAS gene set"), "Layer 1, GWAS gene-set activity (bulk human PBMC)", directional = FALSE)
}))))

# AUCell: one score per sample, paired within participants (same statistic as Layer 1 of the manuscript, with the participant as the replicate)
auc_test <- function(g) {
  obj <- fits[[g]]
  tg <- obj$targets
  set.seed(SEED)
  rk <- AUCell_buildRankings(obj$E, plotStats = FALSE, verbose = FALSE)
  gs <- GeneSetCollection(list(GeneSet(intersect(sets$gwas$AD, rownames(obj$E)), setName = "AD GWAS gene set"),
                               GeneSet(intersect(sets$gwas$PD, rownames(obj$E)), setName = "PD GWAS gene set")))
  auc <- AUCell_calcAUC(gs, rk, aucMaxRank = ceiling(AUC_TOP_FRAC * nrow(rk)), verbose = FALSE)
  a <- getAUC(auc)
  if (g == "GSE165149") {
    unit <- as.character(tg$individual); cond <- as.character(tg$state); hi <- "fast"; lo <- "baseline"
  } else {
    unit <- as.character(tg$volunteer); cond <- as.character(tg$time); hi <- "h36"; lo <- "h12"
  }
  long <- rbindlist(lapply(rownames(a), function(sn) {
    data.table(dataset = g, set = sn, sample = colnames(a), unit = unit, condition = cond, auc = a[sn, ])
  }))
  res <- rbindlist(lapply(rownames(a), function(sn) {
    x <- long[set == sn]
    u <- sort(unique(x$unit))
    d <- x[condition == hi][match(u, unit), auc] - x[condition == lo][match(u, unit), auc]
    tt <- t.test(d)
    data.table(dataset = g, set = sn, n_pairs = length(d), auc_mean_low = mean(x[condition == lo, auc]),
               auc_mean_high = mean(x[condition == hi, auc]), auc_mean_diff = mean(d),
               auc_ci_low = tt$conf.int[1], auc_ci_high = tt$conf.int[2],
               n_increase = sum(d > 0), auc_t = unname(tt$statistic), auc_p = tt$p.value)
  }))
  list(long = long, res = res)
}
auc_out <- lapply(c(GSE165149 = "GSE165149", GSE173241 = "GSE173241"), auc_test)
auc_res <- rbindlist(lapply(auc_out, `[[`, "res"))
auc_long <- rbindlist(lapply(auc_out, `[[`, "long"))
saveRDS(auc_long, file.path(DIR_RDS, "aucell_bulk_scores.rds"))
q2 <- merge(q2, auc_res, by = c("dataset", "set"), sort = FALSE)

# ---- Layer 2 scored genes, human blood ------------------------------------------
q3 <- rbindlist(lapply(human, function(g) rbindlist(lapply(c("AD", "PD"), function(dz) {
  test_set(g, sets$layer2[[dz]], paste(dz, "Layer-2 scored genes"), "Layer-2 genes, human PBMC")
}))))

# ---- Layer 2 scored genes, mouse model brain -------------------------------------
q4 <- rbind(
  test_set("GSE164461", sets$layer2$AD, "AD Layer-2 scored genes", "Layer-2 genes, mouse brain"),
  test_set("GSE236731", sets$layer2$AD, "AD Layer-2 scored genes", "Layer-2 genes, mouse brain"),
  test_set("GSE252872", sets$layer2$PD, "PD Layer-2 scored genes", "Layer-2 genes, mouse brain")
)

primary <- rbind(q1c, q3, q4, q2, fill = TRUE)
# Main P value: AUCell paired t test for Layer 1, fry for all others
is_l1 <- primary$question == "Layer 1, GWAS gene-set activity (bulk human PBMC)"
primary[, primary_test := ifelse(is_l1, "AUCell, paired t-test", "fry, directional")]
primary[, primary_p := ifelse(is_l1, auc_p, fry_p)]
primary[, as_predicted := ifelse(is_l1, auc_mean_diff > 0, fry_direction == "as predicted")]
primary[, supported := as_predicted & primary_p < 0.05]
# Reference FDR across tests: BH within the 13 main tests fixed before the public data were analysed
# (consensus DEGs in human blood 2, Layer 2 in human blood 4 and mouse brain 3, Layer 1 4); the mouse brain DEG tests added later are not included.
# The decision rule is unchanged (nominal P < 0.05 per dataset = "supported"); this column is for reference only.
primary[, prespecified := question != "Fasting DEGs, mouse brain (cross-tissue)"]
if (sum(primary$prespecified) != 13) stop("Expected 13 pre-specified main tests, found ", sum(primary$prespecified))
primary[, fdr_prespecified := NA_real_]
primary[prespecified == TRUE, fdr_prespecified := p.adjust(primary_p, method = "BH")]
fwrite(primary, file.path(DIR_TAB, "TableS_PV2_primary_set_tests.csv"))

# ---- Secondary analysis: fasting effect in control animals ----------------------
sec_contrasts <- list(c("GSE164461", "WT_IF_vs_WT_AL"), c("GSE236731", "WT_TRF_vs_WT_ALF"),
                      c("GSE252873", "IF1w_vs_AL"), c("GSE252873", "IF1d_vs_AL"))
secondary <- rbind(
  rbindlist(lapply(sec_contrasts, function(x) {
    test_set(x[1], sets$deg_consensus, "Fasting DEGs, consensus", "Secondary: control animals", contrast = x[2])
  })),
  test_set("GSE164461", sets$layer2$AD, "AD Layer-2 scored genes", "Secondary: control animals", contrast = "WT_IF_vs_WT_AL"),
  test_set("GSE236731", sets$layer2$AD, "AD Layer-2 scored genes", "Secondary: control animals", contrast = "WT_TRF_vs_WT_ALF"),
  test_set("GSE252873", sets$layer2$PD, "PD Layer-2 scored genes", "Secondary: control animals", contrast = "IF1w_vs_AL"),
  test_set("GSE252873", sets$layer2$PD, "PD Layer-2 scored genes", "Secondary: control animals", contrast = "IF1d_vs_AL")
)
fwrite(secondary, file.path(DIR_TAB, "TableS_PV6_secondary_control_animals.csv"))

# ---- Per-gene results for the genes shown in Fig. 5e / 6e ------------------------
l2 <- sets$layer2_table[top30 == TRUE]
gene_rows <- function(gse, dz) {
  obj <- fits[[gse]]
  contrast <- PRIMARY[[gse]]
  tt <- as.data.table(obj$tt[[contrast]])
  x <- l2[disease == dz, .(disease, gene_in_figure = gene, gene = gene_hgnc, label, bigu_direction, total_weighted, sign)]
  m <- merge(x, tt[!is.na(human_symbol), .(gene = human_symbol, dataset_gene = gene, logFC, t, P.Value)],
             by = "gene", all.x = TRUE, sort = FALSE)
  m[, dataset := gse]
  m[, detected := !is.na(logFC)]
  m[, public_direction := ifelse(is.na(logFC), NA_character_, ifelse(logFC > 0, "up", "down"))]
  m[, concordant := ifelse(is.na(logFC), NA, sign(logFC) == sign)]
  m[, fdr_within_panel := p.adjust(P.Value, method = "BH")]
  m[order(-total_weighted)]
}
pv5 <- rbind(gene_rows("GSE165149", "AD"), gene_rows("GSE173241", "AD"),
             gene_rows("GSE164461", "AD"), gene_rows("GSE236731", "AD"),
             gene_rows("GSE165149", "PD"), gene_rows("GSE173241", "PD"),
             gene_rows("GSE252872", "PD"))
pv5[, sign := NULL]
setcolorder(pv5, c("disease", "dataset", "gene_in_figure", "gene", "label", "bigu_direction", "total_weighted", "detected",
                   "dataset_gene", "logFC", "t", "P.Value", "fdr_within_panel", "public_direction", "concordant"))
fwrite(pv5, file.path(DIR_TAB, "TableS_PV5_Fig5e_6e_genes.csv"))

# ---- Datasets and models --------------------------------------------------------
META <- data.table(
  dataset = c("GSE165149", "GSE173241", "GSE164461", "GSE236731", "GSE252872", "GSE252873"),
  species = c("human", "human", "mouse", "mouse", "mouse", "mouse"),
  tissue = c("PBMC", "PBMC", "hippocampus", "hippocampus", "substantia nigra", "substantia nigra"),
  study = c("Han et al., Nat Metab 2021", "Barradas et al., Nat Commun 2022", "Li et al., Sci Adv 2025",
            "Whittaker et al., Cell Metab 2023", "Szego et al., Nat Commun 2025", "Szego et al., Nat Commun 2025"),
  data_type = c("FPKM", "CPM (normalized library sizes)", "FPKM", "DESeq2-normalized counts", "raw counts", "raw counts")
)
ds_tab <- rbindlist(lapply(names(fits), function(g) {
  obj <- fits[[g]]
  rbindlist(lapply(names(obj$tt), function(cn) {
    tt <- obj$tt[[cn]]
    cv <- obj$contrasts[, cn]
    grp <- names(cv)[cv != 0]
    n_pos <- sum(obj$design[, grp[cv[grp] > 0]] == 1)
    n_neg <- sum(obj$design[, grp[cv[grp] < 0]] == 1)
    role <- "not used in set tests"
    if (g %in% names(PRIMARY) && cn == PRIMARY[[g]]) role <- "primary"
    if (cn %in% c("WT_IF_vs_WT_AL", "WT_TRF_vs_WT_ALF", "IF1w_vs_AL", "IF1d_vs_AL")) role <- "secondary"
    data.table(dataset = g, contrast = cn, role = role,
               n_samples_in_model = ncol(obj$E), n_numerator_group = n_pos, n_denominator_group = n_neg,
               model = obj$note, n_genes_tested = nrow(tt), n_fdr_0.05 = sum(tt$adj.P.Val < 0.05),
               n_nominal_p_0.05 = sum(tt$P.Value < 0.05), pct_genes_logFC_positive = 100 * mean(tt$logFC > 0))
  }))
}))
ds_tab <- merge(META, ds_tab, by = "dataset", sort = FALSE)
fwrite(ds_tab, file.path(DIR_TAB, "TableS_PV0_datasets.csv"))

# ---- Per-sample scores for the figures --------------------------------------------
# Score = mean of (predicted direction x log2 expression) over the genes of the set; for human data the per-participant difference fasting - baseline.
sample_score <- function(gse, signs) {
  obj <- fits[[gse]]
  key <- row_key(obj, names(obj$tt)[1])
  idx <- which(!is.na(key) & key %in% names(signs))
  idx <- idx[!duplicated(key[idx])]
  w <- unname(signs[key[idx]])
  colMeans(obj$E[idx, , drop = FALSE] * w)
}
score_sets <- list(
  "Fasting DEGs, consensus" = sets$deg_consensus,
  "AD GWAS gene set" = setNames(rep(1, length(sets$gwas$AD)), sets$gwas$AD),
  "PD GWAS gene set" = setNames(rep(1, length(sets$gwas$PD)), sets$gwas$PD),
  "AD Layer-2 scored genes" = sets$layer2$AD,
  "PD Layer-2 scored genes" = sets$layer2$PD
)
scores <- rbindlist(lapply(names(fits), function(g) {
  obj <- fits[[g]]
  rbindlist(lapply(names(score_sets), function(sn) {
    data.table(dataset = g, set = sn, sample = colnames(obj$E), score = sample_score(g, score_sets[[sn]]))
  }))
}))
targets <- rbindlist(lapply(names(fits), function(g) {
  tg <- as.data.table(fits[[g]]$targets)
  out <- data.table(dataset = g, sample = tg$sample)
  if (g == "GSE165149") out[, `:=`(unit = as.character(tg$individual), condition = as.character(tg$state))]
  if (g == "GSE173241") out[, `:=`(unit = as.character(tg$volunteer), condition = as.character(tg$time))]
  if (g %in% c("GSE164461", "GSE236731", "GSE252872", "GSE252873")) out[, `:=`(unit = tg$sample, condition = as.character(tg$group))]
  out
}))
scores <- merge(scores, targets, by = c("dataset", "sample"))
saveRDS(scores, file.path(DIR_RDS, "set_scores.rds"))

log_msg("Main tests: ", nrow(primary), "; same direction as predicted and P < 0.05: ", sum(primary$supported, na.rm = TRUE))
print(primary[, .(dataset, set, n_detected, pct = round(pct_concordant, 1), dir = fry_direction,
                  fry_p = signif(fry_p, 3), auc_diff = signif(auc_mean_diff, 3), auc_p = signif(auc_p, 3),
                  primary_p = signif(primary_p, 3), supported)])
print(secondary[, .(dataset, contrast, set, n_detected, pct = round(pct_concordant, 1), dir = fry_direction,
                    fry_p = signif(fry_p, 3))])
print(qp[, .(dataset, set, n_detected, pct = round(pct_concordant, 1), dir = fry_direction,
             fry_p = signif(fry_p, 3), fry_fdr = signif(fry_fdr, 3))])
print(gl_sum)
log_msg("17_04 done")
