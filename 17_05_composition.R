# ==============================================================================
# 17_05_composition.R
# Sensitivity analysis: the human blood data are whole PBMC, and fasting changes the cell composition, whereas the Bigu results are changes within subpopulations.
# Cell fractions of each sample are estimated with the ABIS PBMC signature matrix (Monaco et al., Cell Rep 2019),
# and the monocyte and T-cell fractions are added to the model as covariates; the main human tests are repeated to see whether the conclusions change.
#
# Notes: the ABIS signature matrix is in TPM. The FPKM of GSE165149 rescaled to 10^6 per sample equals TPM;
#       GSE173241 provides CPM only (no gene-length correction), so the absolute fractions are approximate and used only as covariates.
#       Robust regression (MASS::rlm) uses a maximum of 1000 iterations; the ABIS web tool uses 100, with which one sample of these data
#       did not converge; with the larger limit it converges, and the results differ from the 100-iteration results only beyond the 5th decimal.
#
# Robustness checks (section 3): could the main conclusions be artefacts, or carried by single participants?
#   (a) fry with centred weights: after subtracting the mean weight, a shift of all genes in the same direction does not contribute;
#       the test asks whether genes predicted to go up are shifted up more than genes predicted to go down, excluding false positives from a global shift.
#   (b) participant level: one directional score per participant (predicted direction x own log2 change, averaged over genes); count of positive scores.
#   (c) fry repeated with each participant left out in turn, to check the stability of direction and P value.
#
# Outputs in tables/:
#   TableS_PV7_cell_fractions.csv          estimated fractions per sample and paired change with fasting
#   TableS_PV8_composition_adjusted.csv    tests before and after adjustment for cell composition
#   TableS_PV13_robustness.csv             robustness checks
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(MASS)
})

SCRIPT_DIR <- Sys.getenv("BIGU_SCRIPT_DIR")   # folder containing the scripts, see README
if (!nzchar(SCRIPT_DIR) || !dir.exists(SCRIPT_DIR)) stop("Set the environment variable BIGU_SCRIPT_DIR to the folder containing the scripts (see README).")
source(file.path(SCRIPT_DIR, "17_00_config.R"), encoding = "UTF-8")
log_msg("17_05 start: cell composition sensitivity analysis and robustness checks")

maps <- readRDS(file.path(DIR_RDS, "gene_maps.rds"))
sets <- readRDS(file.path(DIR_RDS, "bigu_sets.rds"))
sig <- read.delim(raw_path("ABIS_SIG"), check.names = FALSE)

read_gz <- function(path, sep) {
  read.table(gzfile(path), sep = sep, header = TRUE, quote = "\"", check.names = FALSE,
             stringsAsFactors = FALSE, comment.char = "")
}
human_symbol <- function(x) {
  x <- trimws(as.character(x))
  out <- x
  is_ens <- grepl("^ENSG[0-9]+", x)
  out[is_ens] <- unname(maps$ens_map[sub("\\..*$", "", x[is_ens])])
  hit <- !is_ens & !(x %in% maps$hgnc_approved) & (x %in% names(maps$prev_map))
  out[hit] <- unname(maps$prev_map[x[hit]])
  out[!is.na(out) & !(out %in% maps$hgnc_approved)] <- NA
  out
}
collapse_by_symbol <- function(mat, sym) {
  keep <- !is.na(sym) & sym != ""
  mat <- mat[keep, , drop = FALSE]
  sym <- sym[keep]
  o <- order(-rowMeans(mat))
  mat <- mat[o, , drop = FALSE]
  sym <- sym[o]
  first <- !duplicated(sym)
  mat <- mat[first, , drop = FALSE]
  rownames(mat) <- sym[first]
  mat
}
sig_sym <- human_symbol(rownames(sig))
ok <- !is.na(sig_sym) & !(sig_sym %in% sig_sym[duplicated(sig_sym)])   # signature genes whose names collide after renaming are not used
sig <- sig[ok, ]
rownames(sig) <- sig_sym[ok]

LINEAGE <- list(
  Monocytes = c("Monocytes C", "Monocytes NC+I"),
  T_cells   = c("T CD4 Naive", "T CD4 Memory", "T CD8 Naive", "T CD8 Memory", "MAIT", "T gd Vd2", "T gd non-Vd2"),
  B_cells   = c("B Naive", "B Memory", "Plasmablasts"),
  NK_cells  = c("NK"),
  Dendritic = c("mDCs", "pDCs"),
  Granulocytes_LD = c("Neutrophils LD", "Basophils LD")
)
stopifnot(setequal(unlist(LINEAGE), colnames(sig)))

abis <- function(tpm) {
  genes <- intersect(rownames(sig), rownames(tpm))
  S <- as.matrix(sig[genes, ])
  dec <- apply(tpm[genes, , drop = FALSE], 2, function(x) coef(rlm(S, x, maxit = 1000))) * 100
  rownames(dec) <- colnames(sig)
  lin <- sapply(LINEAGE, function(ct) colSums(dec[ct, , drop = FALSE]))
  list(n_genes = length(genes), fine = t(dec), lineage = lin)
}

# Expression matrix (no expression filter)
x1 <- read_gz(raw_path("GSE165149_expr"), ",")
m1 <- collapse_by_symbol(as.matrix(x1[, -(1:6)]), human_symbol(x1$gene_name))
tpm1 <- sweep(m1, 2, colSums(as.matrix(x1[, -(1:6)])), "/") * 1e6
x2 <- read_gz(raw_path("GSE173241_expr"), "\t")
cpm2 <- collapse_by_symbol(as.matrix(x2[, -1]), human_symbol(x2[[1]]))

dec <- list(GSE165149 = abis(tpm1), GSE173241 = abis(cpm2))
log_msg("ABIS signature genes available: GSE165149 ", dec$GSE165149$n_genes, " / ", nrow(sig),
        "; GSE173241 ", dec$GSE173241$n_genes, " / ", nrow(sig))

fits <- lapply(c(GSE165149 = "GSE165149", GSE173241 = "GSE173241"),
               function(g) readRDS(file.path(DIR_RDS, paste0("fit_", g, ".rds"))))
info <- list(
  GSE165149 = list(unit = "individual", cond = "state", lo = "baseline", hi = "fast", contrast = "fast_vs_baseline"),
  GSE173241 = list(unit = "volunteer", cond = "time", lo = "h12", hi = "h36", contrast = "fast36h_vs_12h")
)

# ---- 1. Cell fractions and their paired change ----------------------------------
frac_long <- rbindlist(lapply(names(fits), function(g) {
  tg <- fits[[g]]$targets
  lin <- dec[[g]]$lineage[tg$sample, , drop = FALSE]
  d <- data.table(dataset = g, sample = tg$sample, unit = as.character(tg[[info[[g]]$unit]]),
                  condition = as.character(tg[[info[[g]]$cond]]))
  cbind(d, as.data.table(lin))
}))
frac_change <- rbindlist(lapply(names(fits), function(g) {
  d <- frac_long[dataset == g]
  u <- sort(unique(d$unit))
  rbindlist(lapply(names(LINEAGE), function(ln) {
    lo <- d[condition == info[[g]]$lo][match(u, unit)][[ln]]
    hi <- d[condition == info[[g]]$hi][match(u, unit)][[ln]]
    tt <- t.test(hi - lo)
    data.table(dataset = g, lineage = ln, n_pairs = length(u), mean_low = mean(lo), mean_high = mean(hi),
               mean_diff = mean(hi - lo), ci_low = tt$conf.int[1], ci_high = tt$conf.int[2], p_paired_t = tt$p.value)
  }))
}))
fwrite(frac_long, file.path(DIR_TAB, "TableS_PV7_cell_fractions_per_sample.csv"))
fwrite(frac_change, file.path(DIR_TAB, "TableS_PV7_cell_fractions.csv"))

# ---- 2. Main tests repeated with monocyte and T-cell fractions as covariates -----
run_fry <- function(obj, design, contrast_vec, signs) {
  key <- obj$tt[[1]]$human_symbol
  idx <- which(!is.na(key) & key %in% names(signs))
  idx <- idx[!duplicated(key[idx])]
  w <- unname(signs[key[idx]])
  fr <- fry(obj$E, index = list(s = data.frame(i = idx, w = w)), design = design,
            contrast = contrast_vec, trend.var = TRUE)
  fit <- eBayes(contrasts.fit(lmFit(obj$E, design), contrast_vec), trend = TRUE, robust = TRUE)
  lfc <- fit$coefficients[idx, 1]
  data.table(n_detected = length(idx), pct_concordant = 100 * mean(sign(lfc) == w),
             fry_direction = ifelse(fr$Direction[1] == "Up", "as predicted", "opposite"), fry_p = fr$PValue[1])
}
auc_long <- readRDS(file.path(DIR_RDS, "aucell_bulk_scores.rds"))
test_sets <- list("Fasting DEGs, consensus" = sets$deg_consensus,
                  "AD Layer-2 scored genes" = sets$layer2$AD,
                  "PD Layer-2 scored genes" = sets$layer2$PD)

adj <- rbindlist(lapply(names(fits), function(g) {
  obj <- fits[[g]]
  tg <- obj$targets
  lin <- dec[[g]]$lineage[tg$sample, , drop = FALSE]
  design0 <- obj$design
  cv0 <- obj$contrasts[, info[[g]]$contrast]
  design1 <- cbind(design0, Monocytes = lin[, "Monocytes"], T_cells = lin[, "T_cells"])
  if (qr(design1)$rank < ncol(design1)) stop("Design matrix not of full rank after adding covariates: ", g)
  cv1 <- c(cv0, Monocytes = 0, T_cells = 0)
  r_fry <- rbindlist(lapply(names(test_sets), function(sn) {
    a <- run_fry(obj, design0, cv0, test_sets[[sn]])
    b <- run_fry(obj, design1, cv1, test_sets[[sn]])
    data.table(dataset = g, set = sn, test = "fry, directional",
               unadjusted_estimate = a$pct_concordant, unadjusted_p = a$fry_p, unadjusted_direction = a$fry_direction,
               adjusted_estimate = b$pct_concordant, adjusted_p = b$fry_p, adjusted_direction = b$fry_direction,
               estimate_unit = "% concordant")
  }))
  r_auc <- rbindlist(lapply(c("AD GWAS gene set", "PD GWAS gene set"), function(sn) {
    d <- auc_long[dataset == g & set == sn]
    d <- d[match(tg$sample, sample)]
    d[, `:=`(hi = as.integer(condition == info[[g]]$hi), mono = lin[, "Monocytes"], tc = lin[, "T_cells"])]
    d <- d[condition %in% c(info[[g]]$lo, info[[g]]$hi)]      # only the two paired states
    f0 <- summary(lm(auc ~ hi + unit, data = d))$coefficients["hi", ]
    f1 <- summary(lm(auc ~ hi + unit + mono + tc, data = d))$coefficients["hi", ]
    data.table(dataset = g, set = sn, test = "AUCell, paired model",
               unadjusted_estimate = f0["Estimate"], unadjusted_p = f0["Pr(>|t|)"],
               unadjusted_direction = ifelse(f0["Estimate"] > 0, "as predicted", "opposite"),
               adjusted_estimate = f1["Estimate"], adjusted_p = f1["Pr(>|t|)"],
               adjusted_direction = ifelse(f1["Estimate"] > 0, "as predicted", "opposite"),
               estimate_unit = "AUC difference")
  }))
  rbind(r_fry, r_auc)
}))
fwrite(adj, file.path(DIR_TAB, "TableS_PV8_composition_adjusted.csv"))

# ---- 3. Robustness checks ----------------------------------------------------------
PRIMARY <- c(GSE165149 = "fast_vs_baseline", GSE173241 = "fast36h_vs_12h",
             GSE164461 = "AD_IF_vs_AD_AL", GSE236731 = "TG_TRF_vs_TG_ALF", GSE252872 = "IF_vs_AL")
all_fits <- lapply(setNames(names(PRIMARY), names(PRIMARY)), function(g) {
  if (g %in% names(fits)) fits[[g]] else readRDS(file.path(DIR_RDS, paste0("fit_", g, ".rds")))
})
set_index <- function(obj, contrast, signs) {
  key <- obj$tt[[contrast]]$human_symbol
  idx <- which(!is.na(key) & key %in% names(signs))
  idx <- idx[!duplicated(key[idx])]
  list(idx = idx, w = unname(signs[key[idx]]))
}
rob_tests <- rbind(
  data.table(dataset = names(PRIMARY), set = "Fasting DEGs, consensus"),
  data.table(dataset = c("GSE165149", "GSE173241", "GSE164461", "GSE236731"), set = "AD Layer-2 scored genes"),
  data.table(dataset = c("GSE165149", "GSE173241", "GSE252872"), set = "PD Layer-2 scored genes")
)
rob <- rbindlist(lapply(seq_len(nrow(rob_tests)), function(i) {
  g <- rob_tests$dataset[i]
  sn <- rob_tests$set[i]
  obj <- all_fits[[g]]
  cn <- PRIMARY[[g]]
  si <- set_index(obj, cn, test_sets[[sn]])
  idx <- si$idx
  w <- si$w
  lfc <- obj$tt[[cn]]$logFC[idx]
  fry_args <- function(weights_vec, E = obj$E, design = obj$design, cv = obj$contrasts[, cn]) {
    a <- list(y = E, index = list(s = data.frame(i = idx, w = weights_vec)), design = design, contrast = cv, trend.var = obj$trend)
    if (!is.null(obj$weights)) a$weights <- obj$weights
    a
  }
  f0 <- do.call(fry, fry_args(w))
  fc <- do.call(fry, fry_args(w - mean(w)))
  out <- data.table(dataset = g, set = sn, n_detected = length(idx), n_predicted_up = sum(w > 0), n_predicted_down = sum(w < 0),
                    pct_up_among_predicted_up = 100 * mean(lfc[w > 0] > 0),
                    pct_up_among_predicted_down = 100 * mean(lfc[w < 0] > 0),
                    fry_p = f0$PValue[1],
                    centred_fry_direction = ifelse(fc$Direction[1] == "Up", "as predicted", "opposite"),
                    centred_fry_p = fc$PValue[1])
  if (g %in% names(info)) {
    tg <- obj$targets
    unit <- as.character(tg[[info[[g]]$unit]])
    cond <- as.character(tg[[info[[g]]$cond]])
    u <- sort(unique(unit))
    score <- vapply(u, function(x) {
      mean(w * (obj$E[idx, unit == x & cond == info[[g]]$hi] - obj$E[idx, unit == x & cond == info[[g]]$lo]))
    }, numeric(1))
    loo <- t(vapply(u, function(x) {
      keep <- unit != x
      des <- obj$design[keep, , drop = FALSE]
      des <- des[, colSums(abs(des)) > 0, drop = FALSE]
      q <- qr(des)
      des <- des[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE]     # when the reference participant is left out, drop the redundant participant dummy column
      cv <- obj$contrasts[colnames(des), cn]
      if (!all(c(1, -1) %in% cv)) stop("Contrast vector incomplete after leaving out a participant: ", g)
      E <- obj$E[, keep, drop = FALSE]
      fr <- do.call(fry, fry_args(w, E = E, design = des, cv = cv))
      ft <- eBayes(contrasts.fit(lmFit(E, des), cv), trend = TRUE, robust = TRUE)
      c(pct = 100 * mean(sign(ft$coefficients[idx, 1]) == w), p = fr$PValue[1], pred = as.numeric(fr$Direction[1] == "Up"))
    }, numeric(3)))
    out <- cbind(out, data.table(n_participants = length(u), n_participants_positive_score = sum(score > 0),
                                 loo_pct_concordant_min = min(loo[, "pct"]), loo_pct_concordant_max = max(loo[, "pct"]),
                                 loo_fry_p_min = min(loo[, "p"]), loo_fry_p_max = max(loo[, "p"]),
                                 loo_n_predicted_direction = sum(loo[, "pred"]),
                                 loo_n_predicted_direction_p05 = sum(loo[, "pred"] == 1 & loo[, "p"] < 0.05)))
  }
  out
}), fill = TRUE)
# Check against the main test table: the uncentred fry P must equal the 17_04 result
prim <- fread(file.path(DIR_TAB, "TableS_PV2_primary_set_tests.csv"))
chk <- merge(rob, prim[, .(dataset, set, p_main = fry_p, n_main = n_detected)], by = c("dataset", "set"))
if (nrow(chk) != nrow(rob) || any(abs(chk$fry_p - chk$p_main) > 1e-12) || any(chk$n_detected != chk$n_main)) stop("Robustness checks do not match the main test table")
fwrite(rob, file.path(DIR_TAB, "TableS_PV13_robustness.csv"))

print(rob[, .(dataset, set, up_pred_up = round(pct_up_among_predicted_up, 1), up_pred_down = round(pct_up_among_predicted_down, 1),
              fry_p = signif(fry_p, 3), centred_p = signif(centred_fry_p, 3), n_pos = n_participants_positive_score, n = n_participants,
              loo_p_min = signif(loo_fry_p_min, 3), loo_p_max = signif(loo_fry_p_max, 3), loo_dir = loo_n_predicted_direction,
              loo_p05 = loo_n_predicted_direction_p05)])
print(frac_change[, .(dataset, lineage, mean_low = round(mean_low, 1), mean_high = round(mean_high, 1),
                      diff = round(mean_diff, 2), p = signif(p_paired_t, 3))])
print(adj[, .(dataset, set, unadj = signif(unadjusted_estimate, 3), p0 = signif(unadjusted_p, 3),
              adj = signif(adjusted_estimate, 3), p1 = signif(adjusted_p, 3), dir1 = adjusted_direction)])
log_msg("17_05 done")
