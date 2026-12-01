# ================================================================
# 06i_layer1_sensitivity.R
#
# Sensitivity of the layer-1 NET weighted evidence score (06f_NDD_weighted_evidence.R)
# to single groups of clusters. Run after 06f; only its CSV output is read.
#
# For AD and PD, the NET score (sum of the weighted evidence scores of the significant
# comparisons in reliable clusters) and its sign-flipping permutation P value are recomputed
#   (a) for all reliable clusters (as in 06f),
#   (b) without the clusters that could not be assigned to a cell type (Unassigned_*),
#   (c) without NK_C01_KLRC2, most cells of which come from one participant,
#   (d) without both groups.
# The permutation follows 06f: the magnitude of every score is kept, its sign is drawn at
# random with equal probability, 10,000 times; P = (number of |null NET| >= |observed NET| + 1) / 10,001.
# For (a) the P value written by 06f is copied. The exact P value from the full enumeration of all
# sign assignments is written alongside (the Monte Carlo standard error of P near 0.05 is about 0.002).
#
# Input : <BIGU_BASE>/06_NDD_DEG_GWAS/06f_weighted/{AD,PD}/01_Layer1_cluster_weighted_AUCell.csv
# Output: <BIGU_BASE>/06_NDD_DEG_GWAS/06f_weighted/15_Layer1_sensitivity.csv
# ================================================================

base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
we.dir <- file.path(base.dir, "06_NDD_DEG_GWAS", "06f_weighted")

N_PERM <- 10000
UNASSIGNED <- c("Unassigned_C01", "Unassigned_C02_KLF12", "Unassigned_C03")
ONE_DONOR  <- "NK_C01_KLRC2"

# exact two-sided P value of the sign-flipping test (meet in the middle over the two halves of the scores)
exact_sign_flip_p <- function(w) {
  a <- abs(w)
  obs <- abs(sum(w))
  half_sums <- function(x) {
    s <- 0
    for (v in x) s <- c(s + v, s - v)
    s
  }
  k <- floor(length(a) / 2)
  s1 <- half_sums(a[seq_len(k)])
  s2 <- sort(half_sums(a[-seq_len(k)]))
  tol <- 1e-12 * max(1, obs)
  # for each partial sum x in s1, count y in s2 with |x + y| >= obs
  n_ge <- sum(as.numeric(length(s2) - findInterval(obs - s1 - tol, s2, left.open = TRUE))) +
          sum(as.numeric(findInterval(-obs - s1 + tol, s2)))
  n_ge / (as.numeric(length(s1)) * as.numeric(length(s2)))
}

rows <- list()
for (dis in c("AD", "PD")) {
  f <- file.path(we.dir, dis, "01_Layer1_cluster_weighted_AUCell.csv")
  if (!file.exists(f)) stop("Layer-1 table not found; run 06f_NDD_weighted_evidence.R first: ", f)
  l1 <- read.csv(f, stringsAsFactors = FALSE)
  l1 <- l1[as.logical(l1$is_sig) & as.logical(l1$is_reliable), ]
  sets <- list(
    "all reliable clusters"                      = character(0),
    "without unassigned clusters"                = UNASSIGNED,
    "without NK_C01_KLRC2"                       = ONE_DONOR,
    "without unassigned clusters and NK_C01_KLRC2" = c(UNASSIGNED, ONE_DONOR)
  )
  for (nm in names(sets)) {
    w <- l1$weighted_beta[!l1$cluster %in% sets[[nm]]]
    net <- sum(w)
    if (nm == "all reliable clusters") {
      # primary analysis: the P value written by 06f is reported, so that it is not redrawn with another random stream
      pf <- read.csv(file.path(we.dir, dis, "05b_permutation_null_summary.csv"), stringsAsFactors = FALSE)
      pf <- pf[grepl("^Layer 1", pf$layer), ]
      if (nrow(pf) != 1 || abs(pf$observed_net - net) > 1e-9) stop("05b_permutation_null_summary.csv does not match the layer-1 table: ", dis)
      perm.p <- pf$empirical_p
    } else {
      set.seed(42)
      null <- replicate(N_PERM, sum(sample(c(-1, 1), length(w), replace = TRUE) * abs(w)))
      perm.p <- (sum(abs(null) >= abs(net)) + 1) / (N_PERM + 1)
    }
    rows[[length(rows) + 1]] <- data.frame(
      disease = dis, clusters = nm,
      n_clusters = length(unique(l1$cluster[!l1$cluster %in% sets[[nm]]])),
      n_scores = length(w), n_positive = sum(w > 0), n_negative = sum(w < 0),
      net_score = net,
      permutation_p = perm.p,
      exact_p = exact_sign_flip_p(w),
      stringsAsFactors = FALSE)
  }
}
res <- do.call(rbind, rows)
out <- file.path(we.dir, "15_Layer1_sensitivity.csv")
write.csv(res, out, row.names = FALSE)
print(res, digits = 4)
cat("Written:", out, "\n")
