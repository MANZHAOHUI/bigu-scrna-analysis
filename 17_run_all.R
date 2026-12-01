# ==============================================================================
# 17_run_all.R
# Bigu scRNA-seq: validation in public fasting datasets - master script
#
# Usage (Windows RStudio): source this file, or run Rscript 17_run_all.R from the command line.
#   Set the environment variables BIGU_BASE (project data directory) and BIGU_SCRIPT_DIR (folder
#   containing the scripts) before running (see README).
#
# Analysis plan
#   First set (fixed before any test result in the public data was seen)
#     direction of the fasting-phase DEGs (Day 7 vs Day 0): consensus DEG set and DEGs of each of the 20 subpopulations, 2 human blood datasets
#     expression direction of the Layer 2 scored genes: 2 human blood datasets, 3 AD / PD mouse model brain datasets
#     Layer 1 (AD / PD GWAS gene set activity higher at the end of fasting): human blood, one AUCell score per sample
#   Second set (added after the first results; each rule written before running, all results reported)
#     consensus DEG set extended to the 3 mouse model brain datasets (blood vs brain, a cross-tissue test)
#     pathway level: the 15 pathway panels named in Result 4 and Fig. 4b, 4c (defined in 17_00_config.R), 5 datasets
#     single-gene level: number of genes with the same direction and P < 0.05 in the dataset, together with the number significant in the opposite direction
#   Data   GSE165149 (human PBMC, fasting 24 h, 21 participants), GSE173241 (human PBMC, fasting 36 h, 11 participants),
#          GSE164461 (APP/PS1 hippocampus, alternate-day fasting), GSE236731 (APP23 hippocampus, time-restricted feeding),
#          GSE252872 (A53T-aSyn substantia nigra, intermittent fasting)
#   Tests  directional gene sets: fry (+/-1 weights, two-sided P), with concordance and exact binomial 95% interval;
#          the 15 pathway panels are BH-adjusted within each dataset;
#          GWAS gene sets: within-participant paired t test of the per-sample AUCell scores
#   Decision  same direction as predicted and P < 0.05 = "supported" in a dataset; "replicated" only if both human datasets support it (fixed with the first set)
#   Robustness  fry with centred weights (excludes a global shift), participant-level scores, leave-one-participant-out (see 17_05)
#   Scope  Layer 1 is a subpopulation-level quantity that bulk data cannot resolve; only a rough test, reported in the supplement
#   Secondary  fasting effect in control animals (wild type, sham GSE252873); cell composition adjustment (ABIS)
#   Not done  refeeding and recovery phases (no comparable design in public data); the concerning / protective labels themselves (expression direction cannot test a label)
#
# Interruptions and reruns
#   Only step 1 (download) needs a network connection and it resumes after interruption; steps 2-7 run offline.
#   Each step writes its own log (17_public_validation/logs/); the run stops at a failing step.
#   After fixing, rerun this script: the download step skips verified files, all other steps are recomputed (2-3 minutes).
# ==============================================================================

SCRIPT_DIR <- Sys.getenv("BIGU_SCRIPT_DIR")   # folder containing the scripts, see README
if (!nzchar(SCRIPT_DIR) || !dir.exists(SCRIPT_DIR)) stop("Set the environment variable BIGU_SCRIPT_DIR to the folder containing the scripts (see README).")
Sys.setenv(BIGU_SCRIPT_DIR = SCRIPT_DIR)
source(file.path(SCRIPT_DIR, "17_00_config.R"), encoding = "UTF-8")

need <- c("data.table", "readxl", "openxlsx", "limma", "edgeR", "AUCell", "GSEABase", "MASS", "ggplot2", "patchwork")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss) > 0) {
  stop("Missing R packages: ", paste(miss, collapse = ", "),
       "\nInstall CRAN packages with install.packages(); limma, edgeR, AUCell, GSEABase with BiocManager::install()")
}

steps <- c("17_01_download.R", "17_02_prepare_inputs.R", "17_03_public_de.R", "17_04_set_tests.R",
           "17_05_composition.R", "17_06_figures.R", "17_07_supp_tables.R")
status_file <- file.path(DIR_LOG, "run_status.csv")
status <- data.frame(step = steps, status = "pending", started = "", finished = "", stringsAsFactors = FALSE)

for (i in seq_along(steps)) {
  st <- steps[i]
  log_file <- file.path(DIR_LOG, sub("\\.R$", ".log", st))
  status$started[i] <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  log_msg("Start ", st)
  con <- file(log_file, open = "wt", encoding = "UTF-8")
  sink(con, split = TRUE)
  sink(con, type = "message")
  res <- tryCatch({
    source(file.path(SCRIPT_DIR, st), local = new.env(), encoding = "UTF-8")
    "done"
  }, error = function(e) {
    message("Error: ", conditionMessage(e))
    "failed"
  })
  sink(type = "message")
  sink()
  close(con)
  status$status[i] <- res
  status$finished[i] <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  utils::write.csv(status, status_file, row.names = FALSE)
  if (res != "done") stop(st, " failed; see log: ", log_file)
}

writeLines(capture.output(sessionInfo()), file.path(DIR_LOG, "sessionInfo.txt"))
log_msg("All done. Tables: ", DIR_TAB, "; figures: ", DIR_FIG)
