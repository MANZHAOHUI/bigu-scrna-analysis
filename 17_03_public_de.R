# ==============================================================================
# 17_03_public_de.R
# Read the public datasets, harmonise gene names, fit linear models and obtain the fasting contrast of each dataset.
#
# Datasets and contrasts (pre-specified):
# Normalisation: the two FPKM tables (GSE165149, GSE164461) are first scaled between samples by the median-of-ratios method;
#   the other datasets are provided as between-sample normalised values (TMM-CPM, DESeq2-normalised counts) or raw counts (TMM + voom here).
#
#   GSE165149  human PBMC, 21 paired participants: fasting 24 h vs baseline          ~ state + participant
#   GSE173241  human PBMC, 11 paired participants: fasting 36 h vs fasting 12 h      ~ time + participant
#   GSE164461  APP/PS1 mouse hippocampus: AD alternate-day fasting vs AD ad libitum   ~ group + sex
#   GSE236731  APP23 mouse hippocampus: TG time-restricted feeding vs TG ad libitum  ~ group + sampling time
#   GSE252872  A53T-aSyn mouse substantia nigra: alternate-day fasting vs ad libitum (3 vs 3)  ~ group (voom)
#   GSE252873  sham mouse substantia nigra: alternate-day fasting 1 week / 1 day vs ad libitum  ~ group (voom; secondary analysis)
#
# Outputs: rds/fit_<GSE>.rds (expression matrix, design matrix, contrasts, sample table, per-gene results)
#          tables/DE_<GSE>_<contrast>.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(limma)
  library(edgeR)
})

SCRIPT_DIR <- Sys.getenv("BIGU_SCRIPT_DIR")   # folder containing the scripts, see README
if (!nzchar(SCRIPT_DIR) || !dir.exists(SCRIPT_DIR)) stop("Set the environment variable BIGU_SCRIPT_DIR to the folder containing the scripts (see README).")
source(file.path(SCRIPT_DIR, "17_00_config.R"), encoding = "UTF-8")
log_msg("17_03 start: differential expression in the public datasets")

maps <- readRDS(file.path(DIR_RDS, "gene_maps.rds"))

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
  out[!is.na(out) & !(out %in% maps$hgnc_approved)] <- NA      # keep current HGNC symbols only
  out
}
mouse_symbol <- function(x) {
  x <- trimws(as.character(x))
  out <- x
  hit <- !(x %in% maps$mouse_current) & (x %in% names(maps$mouse_syn_map))
  out[hit] <- unname(maps$mouse_syn_map[x[hit]])
  out[!(out %in% maps$mouse_current)] <- NA                    # keep current MGI symbols only
  out
}
# Duplicated symbols: keep the row with the highest mean expression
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
# FPKM tables are not normalised between samples: size factors by the median-of-ratios method (genes positive in all samples only),
# so that all five datasets are compared on a between-sample normalised scale. CPM (TMM) and DESeq2-normalised counts already include this step.
median_ratio_factors <- function(mat) {
  lg <- log(mat)
  ok <- apply(is.finite(lg), 1, all)
  sf <- exp(apply(lg[ok, , drop = FALSE] - rowMeans(lg[ok, , drop = FALSE]), 2, median))
  sf / exp(mean(log(sf)))
}
add_human <- function(tt, organism) {
  if (organism == "human") {
    tt$human_symbol <- tt$gene
  } else {
    tt$human_symbol <- maps$orth$human[match(tt$gene, maps$orth$mouse)]
  }
  tt
}
finish <- function(gse, organism, E, design, contrasts, targets, weights = NULL, trend = TRUE, note = "") {
  if (is.null(weights)) {
    fit <- lmFit(E, design)
  } else {
    fit <- lmFit(E, design, weights = weights)
  }
  fit2 <- eBayes(contrasts.fit(fit, contrasts), trend = trend, robust = TRUE)
  tts <- lapply(colnames(contrasts), function(cn) {
    tt <- topTable(fit2, coef = cn, number = Inf, sort.by = "none")
    tt <- data.frame(gene = rownames(tt), logFC = tt$logFC, AveExpr = tt$AveExpr, t = tt$t,
                     P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val, stringsAsFactors = FALSE)
    tt <- add_human(tt, organism)
    fwrite(tt, file.path(DIR_TAB, sprintf("DE_%s_%s.csv", gse, cn)))
    tt
  })
  names(tts) <- colnames(contrasts)
  obj <- list(gse = gse, organism = organism, E = E, design = design, contrasts = contrasts,
              targets = targets, weights = weights, trend = trend, tt = tts, note = note)
  saveRDS(obj, file.path(DIR_RDS, paste0("fit_", gse, ".rds")))
  for (cn in names(tts)) {
    log_msg(gse, " ", cn, ": ", nrow(tts[[cn]]), " genes; FDR < 0.05: ", sum(tts[[cn]]$adj.P.Val < 0.05),
            "; nominal P < 0.05: ", sum(tts[[cn]]$P.Value < 0.05))
  }
  invisible(obj)
}

# ---- GSE165149: human PBMC, baseline / fasting 24 h / refeeding 3 h ------------
x <- read_gz(raw_path("GSE165149_expr"), ",")
mat <- as.matrix(x[, -(1:6)])
mat <- collapse_by_symbol(mat, human_symbol(x$gene_name))
tg <- data.frame(sample = colnames(mat), stringsAsFactors = FALSE)
tg$individual <- sub("_.*$", "", tg$sample)
tg$state <- sub("^.*_", "", tg$sample)
stopifnot(all(tg$state %in% c("baseline", "fast", "refed")), all(table(tg$individual) == 3),
          length(unique(tg$individual)) == 21)
keep <- rowMeans(mat > FPKM_MIN) >= EXPR_MIN_PROP
mat <- mat[keep, ]
tg$size_factor <- median_ratio_factors(mat)
E <- log2(sweep(mat, 2, tg$size_factor, "/") + 1)
tg$state <- factor(tg$state, levels = c("baseline", "fast", "refed"))
tg$individual <- factor(tg$individual)
design <- model.matrix(~ 0 + state + individual, data = tg)
colnames(design) <- sub("^state", "", colnames(design))
cm <- makeContrasts(fast_vs_baseline = fast - baseline, levels = design)
finish("GSE165149", "human", E, design, cm, tg, trend = TRUE,
       note = "FPKM rescaled by median-of-ratios size factors; log2(x+1); limma-trend; paired by individual")

# ---- GSE173241: human PBMC, fasting 12 h vs 36 h ---------------------------------
x <- read_gz(raw_path("GSE173241_expr"), "\t")
mat <- as.matrix(x[, -1])
mat <- collapse_by_symbol(mat, human_symbol(x[[1]]))
tg <- data.frame(sample = colnames(mat), stringsAsFactors = FALSE)
tg$time <- ifelse(grepl("^Basal_", tg$sample), "h12", "h36")
tg$volunteer <- sub("^.*_", "", tg$sample)
stopifnot(all(table(tg$volunteer) == 2), length(unique(tg$volunteer)) == 11, sum(tg$time == "h36") == 11)
keep <- rowMeans(mat > FPKM_MIN) >= EXPR_MIN_PROP        # this file contains CPM; the same cutoff of 1 is used
E <- log2(mat[keep, ] + 1)
tg$time <- factor(tg$time, levels = c("h12", "h36"))
tg$volunteer <- factor(tg$volunteer)
design <- model.matrix(~ 0 + time + volunteer, data = tg)
colnames(design) <- sub("^time", "", colnames(design))
cm <- makeContrasts(fast36h_vs_12h = h36 - h12, levels = design)
finish("GSE173241", "human", E, design, cm, tg, trend = TRUE,
       note = "log2(CPM+1); limma-trend; paired by volunteer")

# ---- GSE164461: APP/PS1 x alternate-day fasting, hippocampus --------------------
x <- as.data.frame(read_excel(raw_path("GSE164461_expr")))
mat <- as.matrix(x[, -(1:2)])
mode(mat) <- "numeric"
stopifnot(!anyNA(mat))
# The table comes from StringTie merged transcripts: symbols like "A|A" are one gene (A is used); symbols like "A|B" are
# neighbouring genes merged into one locus whose expression cannot be split (not used); "-" are unannotated loci (not used).
sym <- vapply(strsplit(x$genesymbol, "|", fixed = TRUE), function(p) {
  p <- unique(p)
  if (length(p) == 1) p else NA_character_
}, character(1))
sym[!is.na(sym) & sym == "-"] <- NA
log_msg("GSE164461: merged loci (A|B) not used: ", sum(is.na(sym) & grepl("|", x$genesymbol, fixed = TRUE)), " rows")
mat <- collapse_by_symbol(mat, mouse_symbol(sym))
tg <- data.frame(sample = colnames(mat), stringsAsFactors = FALSE)
code <- sub("[0-9]+$", "", tg$sample)
stopifnot(all(code %in% c("FAD", "MAD", "FAF", "MAF", "FWT", "MWT", "FWF", "MWF")))
tg$sex <- ifelse(substr(code, 1, 1) == "F", "female", "male")
tg$group <- c(AD = "AD_AL", AF = "AD_IF", WT = "WT_AL", WF = "WT_IF")[substr(code, 2, 3)]
stopifnot(identical(as.integer(table(tg$group)[c("AD_AL", "AD_IF", "WT_AL", "WT_IF")]), c(14L, 13L, 15L, 13L)))
keep <- rowMeans(mat > FPKM_MIN) >= EXPR_MIN_PROP
mat <- mat[keep, ]
tg$size_factor <- median_ratio_factors(mat)
E <- log2(sweep(mat, 2, tg$size_factor, "/") + 1)
tg$group <- factor(tg$group, levels = c("WT_AL", "WT_IF", "AD_AL", "AD_IF"))
tg$sex <- factor(tg$sex)
design <- model.matrix(~ 0 + group + sex, data = tg)
colnames(design) <- sub("^group", "", colnames(design))
cm <- makeContrasts(AD_IF_vs_AD_AL = AD_IF - AD_AL, WT_IF_vs_WT_AL = WT_IF - WT_AL,
                    AD_AL_vs_WT_AL = AD_AL - WT_AL, levels = design)
finish("GSE164461", "mouse", E, design, cm, tg, trend = TRUE,
       note = "FPKM rescaled by median-of-ratios size factors; log2(x+1); limma-trend; adjusted for sex")

# ---- GSE236731: APP23 x time-restricted feeding, hippocampus -------------------
x <- read_gz(raw_path("GSE236731_expr"), "\t")
mat <- as.matrix(x[, -1])
rownames(mat) <- x[[1]]
# 232 and 232R are repeated sequencing of the same animal: averaged and used as one animal
stopifnot(all(c("WT_TRF_12_232", "WT_TRF_12_232R") %in% colnames(mat)))
mat[, "WT_TRF_12_232"] <- rowMeans(mat[, c("WT_TRF_12_232", "WT_TRF_12_232R")])
mat <- mat[, colnames(mat) != "WT_TRF_12_232R"]
sym <- rownames(mat)
mt <- c(COX1 = "mt-Co1", CYTB = "mt-Cytb", ND1 = "mt-Nd1", ND2 = "mt-Nd2", ND4 = "mt-Nd4", ND5 = "mt-Nd5")
sym[sym %in% names(mt)] <- mt[sym[sym %in% names(mt)]]
mat <- collapse_by_symbol(mat, mouse_symbol(sym))
tg <- data.frame(sample = colnames(mat), stringsAsFactors = FALSE)
parts <- strsplit(tg$sample, "_")
tg$genotype <- sapply(parts, `[`, 1)
tg$feeding <- sapply(parts, `[`, 2)
tg$zt <- paste0("ZT", sapply(parts, `[`, 3))
tg$group <- paste(tg$genotype, tg$feeding, sep = "_")
stopifnot(all(tg$genotype %in% c("TG", "WT")), all(tg$feeding %in% c("ALF", "TRF")),
          all(tg$zt %in% c("ZT0", "ZT6", "ZT12", "ZT18")))
stopifnot(identical(as.integer(table(tg$group)[c("TG_ALF", "TG_TRF", "WT_ALF", "WT_TRF")]), c(19L, 18L, 16L, 16L)))
keep <- rowMeans(mat >= COUNT_MIN) >= EXPR_MIN_PROP
E <- log2(mat[keep, ] + 1)
tg$group <- factor(tg$group, levels = c("WT_ALF", "WT_TRF", "TG_ALF", "TG_TRF"))
tg$zt <- factor(tg$zt, levels = c("ZT0", "ZT6", "ZT12", "ZT18"))
design <- model.matrix(~ 0 + group + zt, data = tg)
colnames(design) <- sub("^group", "", colnames(design))
cm <- makeContrasts(TG_TRF_vs_TG_ALF = TG_TRF - TG_ALF, WT_TRF_vs_WT_ALF = WT_TRF - WT_ALF,
                    TG_ALF_vs_WT_ALF = TG_ALF - WT_ALF, levels = design)
finish("GSE236731", "mouse", E, design, cm, tg, trend = TRUE,
       note = "log2(DESeq2 normalized count+1); limma-trend; adjusted for sampling time (ZT); 232 and 232R averaged")

# ---- GSE252872: A53T-aSyn x alternate-day fasting, substantia nigra (raw counts) --
x <- read_gz(raw_path("GSE252872_expr"), ",")
mat <- as.matrix(x[, -(1:2)])
mode(mat) <- "numeric"
mat <- collapse_by_symbol(mat, mouse_symbol(x[[1]]))
# GEO sample table: Track-167158/59/60 = asyn_al_s1..3; Track-167162/63/64 = asyn_if_s1..3
tg <- data.frame(sample = colnames(mat), stringsAsFactors = FALSE)
al <- c("Track-167158", "Track-167159", "Track-167160")
iff <- c("Track-167162", "Track-167163", "Track-167164")
stopifnot(setequal(tg$sample, c(al, iff)))
tg$group <- factor(ifelse(tg$sample %in% al, "AL", "IF"), levels = c("AL", "IF"))
design <- model.matrix(~ 0 + group, data = tg)
colnames(design) <- sub("^group", "", colnames(design))
dge <- DGEList(counts = mat)
keep <- filterByExpr(dge, design = design, min.count = COUNT_MIN)
dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE], method = "TMM")
v <- voom(dge, design, plot = FALSE)
cm <- makeContrasts(IF_vs_AL = IF - AL, levels = design)
finish("GSE252872", "mouse", v$E, design, cm, tg, weights = v$weights, trend = FALSE,
       note = "raw counts; TMM + voom; 3 vs 3")

# ---- GSE252873: sham mice x alternate-day fasting 1 day / 1 week, substantia nigra (secondary analysis: control animals) --
x <- read_gz(raw_path("GSE252873_expr"), ",")
mat <- as.matrix(x[, -(1:2)])
mode(mat) <- "numeric"
mat <- collapse_by_symbol(mat, mouse_symbol(x[[1]]))
# GEO sample table: Track-146172/71/70 = sham_al_s1..3; 146169/68/67 = fasting 1 day; 146164/65/66 = fasting 1 week
tg <- data.frame(sample = colnames(mat), stringsAsFactors = FALSE)
grp <- c("Track-146172" = "AL", "Track-146171" = "AL", "Track-146170" = "AL",
         "Track-146169" = "IF1d", "Track-146168" = "IF1d", "Track-146167" = "IF1d",
         "Track-146164" = "IF1w", "Track-146165" = "IF1w", "Track-146166" = "IF1w")
stopifnot(setequal(tg$sample, names(grp)))
tg$group <- factor(grp[tg$sample], levels = c("AL", "IF1d", "IF1w"))
design <- model.matrix(~ 0 + group, data = tg)
colnames(design) <- sub("^group", "", colnames(design))
dge <- DGEList(counts = mat)
keep <- filterByExpr(dge, design = design, min.count = COUNT_MIN)
dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE], method = "TMM")
v <- voom(dge, design, plot = FALSE)
cm <- makeContrasts(IF1w_vs_AL = IF1w - AL, IF1d_vs_AL = IF1d - AL, levels = design)
finish("GSE252873", "mouse", v$E, design, cm, tg, weights = v$weights, trend = FALSE,
       note = "raw counts; TMM + voom; 3 per group")

log_msg("17_03 done")
