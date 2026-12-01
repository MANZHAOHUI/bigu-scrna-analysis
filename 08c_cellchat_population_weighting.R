# ================================================================
# 08c_cellchat_population_weighting.R
#
# Interaction strength of the CellChat networks with and without the population-size weighting.
# Run after 08_cellchat_longitudinal.R; only its CSV output is read (CellChat itself is not needed).
#
# 08 calls computeCommunProb(..., population.size = TRUE): the communication probability of a
# ligand-receptor pair between a sender and a receiver group is multiplied by the product of the
# fractions of all cells that the two groups make up at that time point. The same factor enters the
# permuted probabilities, so the P values do not depend on it, and dividing each probability by
# this product gives the result of population.size = FALSE. This script does that for the
# pathway-level probabilities of each time point and summarises, with and without the weighting:
#   - the total interaction strength,
#   - the strength within the T and NK cell subpopulations and within the myeloid subpopulations,
#   - the strength of every sender-receiver pair, and the change from Day 7 to Day 21.
#
# Input : <BIGU_BASE>/07_CellChat_Analysis/csv_for_metascape/pathway_prob_{D0,D7,D14,D21}_minor.csv
#         <BIGU_BASE>/07_CellChat_Analysis/csv_for_metascape/cell_counts_per_cluster_per_timepoint.csv
# Output: <BIGU_BASE>/07_CellChat_Analysis/csv_for_metascape/population_weighting_summary.csv
#         <BIGU_BASE>/07_CellChat_Analysis/csv_for_metascape/population_weighting_pairs.csv
# ================================================================

base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
csv.dir <- file.path(base.dir, "07_CellChat_Analysis", "csv_for_metascape")

DAYS <- c(D0 = "Day0", D7 = "Day7", D14 = "Day14", D21 = "Day21")
TNK <- c("CD4_C01_CCR7", "CD4_C03_GPR183", "CD4_C06_CTLA4", "CD8_C01_ITGB1", "CD8_C02_GZMK",
         "CD8_C03_LEF1", "gdT_KLRC1", "NK_C01_KLRC2", "NK_C02_SH2D1B")
MYELOID <- c("Mono_C01_S100A8", "Mono_C02_FCGR3A", "DC_C01_FCER1A", "DC_C02_ITM2C")

f.cnt <- file.path(csv.dir, "cell_counts_per_cluster_per_timepoint.csv")
if (!file.exists(f.cnt)) stop("Cell count table not found; run 08_cellchat_longitudinal.R first: ", f.cnt)
cnt <- read.csv(f.cnt, stringsAsFactors = FALSE, check.names = FALSE)
rownames(cnt) <- cnt$minor_fixed
frac <- sweep(as.matrix(cnt[, DAYS]), 2, colSums(cnt[, DAYS]), "/")   # fraction of all cells of the time point

pairs <- NULL
for (d in names(DAYS)) {
  f <- file.path(csv.dir, paste0("pathway_prob_", d, "_minor.csv"))
  if (!file.exists(f)) stop("Pathway table not found; run 08_cellchat_longitudinal.R first: ", f)
  x <- read.csv(f, stringsAsFactors = FALSE)
  miss <- setdiff(unique(c(x$source, x$target)), rownames(frac))
  if (length(miss) > 0) stop("Clusters without a cell count: ", paste(miss, collapse = ", "))
  x$unweighted <- x$prob / (frac[x$source, DAYS[[d]]] * frac[x$target, DAYS[[d]]])
  a <- aggregate(cbind(weighted = prob, unweighted = unweighted) ~ source + target, data = x, FUN = sum)
  a$day <- d
  a$n_interactions <- as.vector(table(paste(x$source, x$target))[paste(a$source, a$target)])
  pairs <- rbind(pairs, a)
}

wide <- function(v) {
  w <- reshape(pairs[, c("source", "target", "day", v)], idvar = c("source", "target"), timevar = "day", direction = "wide")
  names(w) <- sub(paste0("^", v, "\\."), paste0(v, "_"), names(w))
  w[is.na(w)] <- 0
  w
}
pw <- merge(wide("weighted"), wide("unweighted"), by = c("source", "target"))
for (v in c("weighted", "unweighted")) {
  pw[[paste0(v, "_D21_minus_D7")]] <- pw[[paste0(v, "_D21")]] - pw[[paste0(v, "_D7")]]
  pw[[paste0(v, "_rank_D21_minus_D7")]] <- rank(-pw[[paste0(v, "_D21_minus_D7")]], ties.method = "min")
}
pw <- pw[order(pw$weighted_rank_D21_minus_D7), ]
write.csv(pw, file.path(csv.dir, "population_weighting_pairs.csv"), row.names = FALSE)

block <- function(label, keep) {
  do.call(rbind, lapply(names(DAYS), function(d) {
    p <- pairs[pairs$day == d & keep(pairs$source, pairs$target), ]
    data.frame(quantity = label, day = d, weighted = sum(p$weighted), unweighted = sum(p$unweighted), stringsAsFactors = FALSE)
  }))
}
summ <- rbind(
  block("All subpopulations", function(s, t) rep(TRUE, length(s))),
  block("Within T and NK cell subpopulations", function(s, t) s %in% TNK & t %in% TNK),
  block("Within myeloid subpopulations", function(s, t) s %in% MYELOID & t %in% MYELOID),
  block("Involving NK_C01_KLRC2", function(s, t) s == "NK_C01_KLRC2" | t == "NK_C01_KLRC2"),
  block("Mono_C01_S100A8 to Mono_C01_S100A8", function(s, t) s == "Mono_C01_S100A8" & t == "Mono_C01_S100A8")
)
summ <- reshape(summ, idvar = "quantity", timevar = "day", direction = "wide")
names(summ) <- sub("\\.", "_", names(summ))
top <- function(v) sum(pw$source[pw[[paste0(v, "_rank_D21_minus_D7")]] <= 10] == "NK_C01_KLRC2" |
                       pw$target[pw[[paste0(v, "_rank_D21_minus_D7")]] <= 10] == "NK_C01_KLRC2")
attr(summ, "reshapeWide") <- NULL
write.csv(summ, file.path(csv.dir, "population_weighting_summary.csv"), row.names = FALSE)

print(summ, digits = 4, row.names = FALSE)
cat("Cells per time point:", paste(names(DAYS), colSums(cnt[, DAYS]), collapse = "; "), "\n")
cat("Pairs involving NK_C01_KLRC2 among the 10 largest increases from Day 7 to Day 21: weighted", top("weighted"),
    "; unweighted", top("unweighted"), "\n")
cat("Written:", file.path(csv.dir, "population_weighting_summary.csv"), "and population_weighting_pairs.csv\n")
