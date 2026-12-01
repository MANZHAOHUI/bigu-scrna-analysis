# ================================================================
# U08_mixed_model_genus.R
#
# Linear mixed-effects models of the microbial genera (scaled relative abundances; time point as
# fixed factor, participant as random intercept; lmerTest). The 12 stool samples are combined into
# ten participant-by-phase profiles (mean of the samples of the same participant and phase).
# Used for: Fig. 1b (microbial genera).
#
# Input : <BIGU_BASE>/upstream_input/metagenome/Unigenes.relative.g.xls (genus relative abundances)
# Output: <BIGU_BASE>/upstream/U08_mixed_model_genus/scale_mixed_anova_output.xlsx
#
# Working script of the study team, as run for the article. For this repository the file paths were
# replaced by paths relative to BIGU_BASE, the participant codes were changed to CC, LL and ZZ and
# the comments and messages were translated into English; the code is otherwise unchanged
# (see README, Upstream analyses).
# ================================================================

# ==============================================================================
# Mixed-effects model analysis of the microbiome across time points
# The genus relative abundance table is processed from the original file; the RDS of MOFA2 is not read.
# No variance filter is applied; the function mixed.anova() is unchanged.
# ==============================================================================

suppressPackageStartupMessages({
  library(lmerTest)
  library(dplyr)
  library(tibble)
  library(writexl)
})

# ------------------------------ Parameters -------------------------------------

base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")

microbiome_file <- file.path(base.dir, "upstream_input", "metagenome", "Unigenes.relative.g.xls")

outdir <- file.path(base.dir, "upstream", "U08_mixed_model_genus")

MIN_OBSERVED_MICROBIOME <- 2
MIN_NONZERO_MICROBIOME <- 3
MIN_MEAN_ABUND_MICROBIOME <- 0

if (!file.exists(microbiome_file)) {
  stop("Input file not found: ", microbiome_file)
}
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

microbiome_map <- tribble(
  ~sample_original, ~sample,
  "CC0322", "CC_Day0",
  "LL0322", "LL_Day0",
  "ZZ0322", "ZZ_Day0",
  "LL0325", "LL_Day7",
  "CC0326", "CC_Day7",
  "CC0329", "CC_Day7",
  "CC0401", "CC_Day14",
  "CC0404", "CC_Day14",
  "ZZ0407", "ZZ_Day14",
  "CC0411", "CC_Day21",
  "LL0411", "LL_Day21",
  "ZZ0411", "ZZ_Day21"
)

# ------------------------------ Helper functions -------------------------------

safe_numeric <- function(x) {
  x <- trimws(as.character(x))
  missing_value <- c(
    "", "NA", "NaN", "nan", "-", "Inf", "inf", "NULL", "null"
  )
  x[x %in% missing_value] <- NA
  suppressWarnings(as.numeric(x))
}

read_microbiome_table <- function(file) {
  lines <- readLines(file, warn = FALSE)
  if (length(lines) < 2) stop("The input file has fewer than two lines: ", file)

  header <- trimws(strsplit(lines[1], "\t", fixed = TRUE)[[1]])
  max_fields <- max(lengths(strsplit(lines, "\t", fixed = TRUE)))

  if (max_fields > length(header)) {
    extra_n <- max_fields - length(header)
    header <- c(
      header,
      if (extra_n == 1) "taxonomy" else paste0("extra_col_", seq_len(extra_n))
    )
  }

  dat <- read.delim(
    file,
    header = FALSE,
    skip = 1,
    sep = "\t",
    quote = "",
    fill = TRUE,
    row.names = NULL,
    col.names = header,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    comment.char = ""
  )

  colnames(dat) <- make.unique(trimws(colnames(dat)), sep = "_dup")
  dat
}

merge_replicates <- function(mat, sample_map) {
  targets <- unique(sample_map$sample)

  out <- vapply(targets, function(target) {
    x <- mat[, sample_map$sample == target, drop = FALSE]

    if (ncol(x) == 1) {
      as.numeric(x[, 1])
    } else {
      apply(
        x,
        1,
        function(v) if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE)
      )
    }
  }, numeric(nrow(mat)))

  out <- as.matrix(out)
  rownames(out) <- rownames(mat)
  colnames(out) <- targets
  out
}

# ------------------------------ Read the data ----------------------------------

microbiome_raw <- read_microbiome_table(microbiome_file)

required_cols <- c("genus", microbiome_map$sample_original)
missing_cols <- setdiff(required_cols, colnames(microbiome_raw))
if (length(missing_cols) > 0) {
  stop("Columns missing in the input file: ", paste(missing_cols, collapse = ", "))
}

feature_id <- trimws(as.character(microbiome_raw$genus))
feature_id[feature_id %in% c(
  "", "-", "NA", "N/A", "NaN", "nan", "NULL", "null"
)] <- NA

if (anyNA(feature_id)) stop("The genus column has missing values.")
feature_id <- make.unique(feature_id, sep = "_dup")

abundance_raw <- microbiome_raw[
  , microbiome_map$sample_original,
  drop = FALSE
]
abundance_num <- lapply(abundance_raw, safe_numeric)

conversion_failures <- vapply(seq_along(abundance_raw), function(i) {
  original <- trimws(as.character(abundance_raw[[i]]))
  valid <- !is.na(original) & !original %in% c(
    "", "NA", "NaN", "nan", "-", "Inf", "inf", "NULL", "null"
  )
  sum(valid & is.na(abundance_num[[i]]))
}, integer(1))

if (any(conversion_failures > 0)) {
  stop(
    "Sample columns with values that could not be converted to numbers: ",
    paste(
      names(conversion_failures)[conversion_failures > 0],
      collapse = ", "
    )
  )
}

microbiome_mat <- as.matrix(
  as.data.frame(abundance_num, check.names = FALSE)
)
storage.mode(microbiome_mat) <- "numeric"
rownames(microbiome_mat) <- feature_id
colnames(microbiome_mat) <- microbiome_map$sample_original

if (any(microbiome_mat < 0, na.rm = TRUE)) {
  stop("The relative abundance matrix has negative values.")
}

microbiome_mat <- merge_replicates(
  microbiome_mat,
  microbiome_map
)

# ------------------------------ Filtering and scaling --------------------------

keep_feature <- (
  rowSums(!is.na(microbiome_mat)) >= MIN_OBSERVED_MICROBIOME &
    rowSums(microbiome_mat > 0, na.rm = TRUE) >= MIN_NONZERO_MICROBIOME &
    rowMeans(microbiome_mat, na.rm = TRUE) >= MIN_MEAN_ABUND_MICROBIOME
)

cat("Number of genera in the input: ", nrow(microbiome_mat), "\n")
cat("Number of genera after filtering: ", sum(keep_feature), "\n")

microbiome_mat <- microbiome_mat[keep_feature, , drop = FALSE]
if (nrow(microbiome_mat) == 0) {
  stop("No genus left for the analysis after filtering.")
}

# Z-score of each genus across samples; no further variance filter.
microbiome_mat <- t(scale(t(microbiome_mat)))

# A constant genus becomes NaN after scaling and cannot be modelled, so it is removed.
keep_feature <- rowSums(is.finite(microbiome_mat)) >= 2
if (any(!keep_feature)) {
  cat("Genera removed because the Z-score could not be computed: ", sum(!keep_feature), "\n")
}
microbiome_mat <- microbiome_mat[keep_feature, , drop = FALSE]

# Remove samples without any valid value.
keep_sample <- colSums(is.finite(microbiome_mat)) > 0
if (any(!keep_sample)) {
  cat(
    "Samples removed because they have no valid value: ",
    paste(colnames(microbiome_mat)[!keep_sample], collapse = ", "),
    "\n"
  )
}
microbiome_mat <- microbiome_mat[, keep_sample, drop = FALSE]

if (any(!is.finite(microbiome_mat))) {
  problem_samples <- colnames(microbiome_mat)[
    colSums(!is.finite(microbiome_mat)) > 0
  ]
  stop(
    "The matrix still has NA/NaN/Inf values, in samples: ",
    paste(problem_samples, collapse = ", ")
  )
}

cat(
  "Final matrix: ",
  nrow(microbiome_mat), "genus ×",
  ncol(microbiome_mat), "samples\n"
)

# ------------------------------ Model input ------------------------------------

feature_map <- tibble(
  feature_original = rownames(microbiome_mat),
  outcome = make.names(rownames(microbiome_mat), unique = TRUE)
)
rownames(microbiome_mat) <- feature_map$outcome

sample_meta <- tibble(sample = colnames(microbiome_mat)) %>%
  mutate(
    sample_id = sub("_.*$", "", sample),
    day_label = sub("^.*_", "", sample),
    t.point = case_when(
      day_label == "Day0" ~ 0,
      day_label == "Day7" ~ 7,
      day_label == "Day14" ~ 14,
      day_label == "Day21" ~ 21,
      TRUE ~ NA_real_
    ),
t.factor = factor(
  t.point,
  levels = c(0, 7, 14, 21),
  labels = c("0", "7", "14", "21")
)
  )

if (anyNA(sample_meta$t.point)) {
  stop(
    "Samples whose time point could not be parsed: ",
    paste(sample_meta$sample[is.na(sample_meta$t.point)], collapse = ", ")
  )
}

expression_df <- as.data.frame(
  t(microbiome_mat),
  check.names = FALSE
) %>%
  rownames_to_column("sample")

fast.dat <- sample_meta %>%
  left_join(expression_df, by = "sample") %>%
  select(
    sample_id,
    t.point,
    t.factor,
    all_of(feature_map$outcome)
  ) %>%
  as.data.frame()

cat(
  "Dimensions of fast.dat: ",
  nrow(fast.dat), "samples ×",
  ncol(fast.dat), "columns\n"
)

# ------------------------------ mixed.anova ------------------------------------

###########################################
###########################################
#### function to compute linear regression
#### with categories and additional inter-
#### action and adjustment for age and sex

mixed.anova <- function(dat, expo, outc, formel){

  ## 'dat'  -- data frame containing all needed values
  ## 'expo' -- vector of exposure of interest
  ## 'outc' -- vector of outcomes of interest
  ## 'form' -- string of the right hand side of the formula (confounder and random effects)

  ## load packages for mixed models
  require("lmerTest")

  ## run across all exposures and all outcomes of interest
  res <- lapply(outc, function(i){

    ## loop over all exposures of interest
    tmp <- lapply(expo, function(j){
      ## create formula
      ff <- paste0(i, "~", j, formel)
      print(ff)
      ## run the model
      ml <- lmer(as.formula(ff), data=dat)
      ff <- summary(ml)$coefficients
      ## return needed information
      ff <- data.frame(outcome=i, exposure=j, ind=row.names(ff), beta=ff[,1], se=ff[,2], pval=ff[,5])
      ## reshape the data
      ff <- reshape(ff, idvar = c("outcome", "exposure"), timevar = "ind", direction = "wide")
      ## exchange names to allow combination afterwards
      names(ff) <- gsub(j, "exposure", names(ff))
      ## add number of observations
      #ff$n <- nrow(na.omit(dat[, c(expo, outc)]))
      ## add ANOVA p-values
      ml                                      <- anova(ml)
      ff[, paste0("pval.aov.", rownames(ml))] <- ml$`Pr(>F)`
      return(ff)
    })
    ## combine into one data frame
    tmp <- do.call(rbind, tmp)
    return(tmp)
  })
  ## combine into one data frame
  res <- do.call(rbind, res)
  print(head(res))
  ## get only information needed
  return(res)
}

# ------------------------------ Model analysis ---------------------------------

res.fast.linear <- mixed.anova(
  fast.dat,
  "t.factor",
  rownames(microbiome_mat),
  "+ (1|sample_id)"
)

res.fast.linear <- res.fast.linear %>%
  mutate(
    fdr.aov = p.adjust(
      pval.aov.t.factor,
      method = "BH"
    )
  )

sig_result_p <- res.fast.linear %>%
  filter(!is.na(pval.aov.t.factor), pval.aov.t.factor < 0.05)

sig_result_fdr <- res.fast.linear %>%
  filter(!is.na(fdr.aov), fdr.aov < 0.05)

output_file <- file.path(
  outdir,
  "scale_mixed_anova_output.xlsx"
)

write_xlsx(
  list(
    "Feature_Map" = as.data.frame(feature_map),
    "Sample_Metadata" = as.data.frame(sample_meta),
    "Fast_Data" = as.data.frame(fast.dat),
    "Mixed_ANOVA_Results" = as.data.frame(res.fast.linear),
    "P_lt_0.05" = as.data.frame(sig_result_p),
    "FDR_lt_0.05" = as.data.frame(sig_result_fdr)
  ),
  path = output_file
)
cat("\nAnalysis finished.\n")
cat("Result file: ", output_file, "\n")
cat("Number of genera with P < 0.05: ", nrow(sig_result_p), "\n")
cat("Number of genera with FDR < 0.05: ", nrow(sig_result_fdr), "\n")
