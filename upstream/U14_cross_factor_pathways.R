#!/usr/bin/env Rscript
# ================================================================
# U14_cross_factor_pathways.R
#
# KEGG pathways with nominal P < 0.05 in the top features of at least two factors (30 features with
# the highest and 30 with the lowest weights), and the same count for FDR < 0.05.
# Used for: the 17 cross-factor pathways of Fig. 7b and the statement that none of them has
# FDR < 0.05 in two factors.
#
# This file contains the parts of the working script that select and count the pathways; the parts
# that drew a summary figure with Chinese labels were not used for the article and are left out.
# The names of the nine descriptive pathway groups were translated into English.
#
# Input : <BIGU_BASE>/upstream_input/MOFA2_KEGG_summary_with_microbiome.xlsx (the summary workbook of
#         U12, sheet all_enrichment, to which the pathway tables of U13 for factor 5 were added)
# Output: <BIGU_BASE>/upstream/U14_cross_factor_pathways/
#
# Working script of the study team, as run for the article. For this repository the file paths were
# replaced by paths relative to BIGU_BASE, the participant codes were changed to CC, LL and ZZ and
# the comments and messages were translated into English; the code is otherwise unchanged
# (see README, Upstream analyses).
# ================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(scales)
  library(patchwork)
})

P_CUTOFF <- 0.05
FDR_CUTOFF <- 0.05
REQUESTED_N <- 30L
DISPLAY_CAP <- 10

base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
INPUT_XLSX <- file.path(base.dir, "upstream_input", "MOFA2_KEGG_summary_with_microbiome.xlsx")
OUT_DIR <- file.path(base.dir, "upstream", "U14_cross_factor_pathways")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

canonical_id <- function(x) {
  digits <- str_extract(as.character(x), "[0-9]{1,5}$")
  ifelse(is.na(digits), NA_character_, str_pad(digits, 5, pad = "0"))
}

clean_description <- function(x) {
  x <- as.character(x)
  vapply(strsplit(x, ";", fixed = TRUE), function(part) trimws(tail(part, 1)), character(1))
}

classify_pathway <- function(description) {
  x <- tolower(description)
  case_when(
    str_detect(x, paste(
      c("oxidative phosphorylation", "citrate cycle", "tca cycle", "glycolysis",
        "gluconeogenesis", "pyruvate", "carbon metabolism", "carbon fixation",
        "butanoate", "propanoate", "methane metabolism", "thermogenesis",
        "2-oxocarboxylic", "central carbon"), collapse = "|"
    )) ~ "Energy and central carbon metabolism",
    str_detect(x, paste(
      c("fatty acid", "glycerophospholipid", "glycerolipid", "linolenic",
        "linoleic", "arachidonic", "cholesterol", "steroid", "sphingolipid",
        "ether lipid", "endocannabinoid", "lipid", "ppar", "choline metabolism"),
      collapse = "|"
    )) ~ "Lipid metabolism and lipid signaling",
    str_detect(x, paste(
      c("amino acid", "alanine", "arginine", "aspartate", "cysteine", "glutamate",
        "glutamine", "glycine", "histidine", "isoleucine", "leucine", "lysine",
        "methionine", "phenylalanine", "proline", "serine", "threonine",
        "tryptophan", "tyrosine", "valine", "taurine", "beta-alanine"),
      collapse = "|"
    )) ~ "Amino acid metabolism",
    str_detect(x, paste(
      c("pentose", "fructose", "mannose", "galactose", "starch", "sucrose",
        "amino sugar", "nucleotide sugar", "glyoxylate", "glucuronate",
        "ascorbate", "aldarate", "carbohydrate", "glycan", "glycoprotein"),
      collapse = "|"
    )) ~ "Carbohydrate and glycan metabolism",
    str_detect(x, paste(
      c("purine", "pyrimidine", "nucleotide metabolism", "dna replication",
        "rna degradation", "mismatch repair", "base excision", "nucleotide excision"),
      collapse = "|"
    )) ~ "Nucleotide metabolism and genetic information processing",
    str_detect(x, "thiamine|vitamin b1|nicotinate|nicotinamide") ~ "Other metabolism and signaling pathways",
    str_detect(x, paste(
      c("folate", "cobalamin",
        "riboflavin", "biotin", "pantothenate", "porphyrin", "cofactor",
        "vitamin", "glutathione", "peroxisome", "ferroptosis", "reactive oxygen",
        "sulfur", "selenocompound"), collapse = "|"
    )) ~ "Cofactors, vitamins and redox",
    str_detect(x, paste(
      c("infection", "disease", "cancer", "cardiomyopathy", "antigen", "immune",
        "complement", "coagulation", "cytotoxicity", "hormone", "insulin",
        "secretion", "synapse", "neurodegeneration", "cytoskeleton in muscle",
        "thyroid", "apoptosis"), collapse = "|"
    )) ~ "Immunity, infection and host disease",
    str_detect(x, paste(
      c("chemotaxis", "flagellar", "quorum", "two-component", "abc transporter",
        "phosphotransferase", "biofilm", "autophagy", "ribosome", "proteasome",
        "bacterial secretion", "peptidoglycan", "teichoic acid"), collapse = "|"
    )) ~ "Microbial motility and cellular processes",
    TRUE ~ "Other metabolism and signaling pathways"
  )
}

CATEGORY_LEVELS <- c(
  "Energy and central carbon metabolism",
  "Lipid metabolism and lipid signaling",
  "Amino acid metabolism",
  "Carbohydrate and glycan metabolism",
  "Nucleotide metabolism and genetic information processing",
  "Cofactors, vitamins and redox",
  "Immunity, infection and host disease",
  "Microbial motility and cellular processes",
  "Other metabolism and signaling pathways"
)

if (!file.exists(INPUT_XLSX)) stop("Workbook not found: ", INPUT_XLSX)

all_data <- read_excel(INPUT_XLSX, sheet = "all_enrichment", .name_repair = "minimal")
required <- c(
  "factor", "view", "selection", "requested_n", "analysis_id",
  "canonical_pathway_id", "Description", "pvalue", "p.adjust"
)
if (!all(required %in% names(all_data))) {
  stop("Missing columns in all_enrichment: ", paste(setdiff(required, names(all_data)), collapse = ", "))
}

n30 <- all_data |>
  filter(as.integer(requested_n) == REQUESTED_N) |>
  mutate(
    canonical_pathway_id = canonical_id(canonical_pathway_id),
    Description = clean_description(Description),
    pvalue = suppressWarnings(as.numeric(pvalue)),
    p.adjust = suppressWarnings(as.numeric(p.adjust)),
    p_significant = is.finite(pvalue) & pvalue < P_CUTOFF,
    fdr_significant = is.finite(p.adjust) & p.adjust < FDR_CUTOFF,
    direction = if_else(toupper(selection) == "TOP", "Positive", "Negative"),
    pathway_key = paste(canonical_pathway_id, Description, sep = "||")
  )

occurrence_n30 <- n30 |>
  group_by(pathway_key, canonical_pathway_id, Description) |>
  summarise(
    occurrence_all = n(),
    occurrence_significant = sum(fdr_significant),
    factor_count = n_distinct(factor),
    factors = paste(sort(unique(factor)), collapse = ";"),
    directions = paste(sort(unique(direction)), collapse = ";"),
    min_p_adjust = ifelse(all(!is.finite(p.adjust)), NA_real_, min(p.adjust, na.rm = TRUE)),
    p_significant_record_count = sum(p_significant),
    p_significant_factor_count = n_distinct(factor[p_significant]),
    p_significant_factors = paste(sort(unique(factor[p_significant])), collapse = ";"),
    min_pvalue = ifelse(all(!is.finite(pvalue)), NA_real_, min(pvalue, na.rm = TRUE)),
    fdr_significant_factor_count = n_distinct(factor[fdr_significant]),
    fdr_significant_factors = paste(sort(unique(factor[fdr_significant])), collapse = ";"),
    .groups = "drop"
  ) |>
  mutate(
    functional_category = factor(classify_pathway(Description), levels = CATEGORY_LEVELS),
    crossfactor_p05 = p_significant_factor_count >= 2,
    crossfactor_fdr05 = fdr_significant_factor_count >= 2
  ) |>
  arrange(desc(crossfactor_p05), functional_category, desc(p_significant_factor_count), min_pvalue, Description)

selected <- occurrence_n30 |>
  filter(crossfactor_p05) |>
  arrange(functional_category, desc(p_significant_factor_count), min_pvalue, Description)

write.csv(
  occurrence_n30 |> select(-pathway_key),
  file.path(OUT_DIR, "occurrence_n30.csv"), row.names = FALSE, fileEncoding = "UTF-8", na = ""
)
write.csv(
  selected |> select(-pathway_key),
  file.path(OUT_DIR, "crossfactor_p05_n30.csv"), row.names = FALSE, fileEncoding = "UTF-8", na = ""
)
write.csv(
  data.frame(
    requested_n = REQUESTED_N,
    n_records = nrow(n30),
    n_pathways = nrow(occurrence_n30),
    raw_p_crossfactor_count = nrow(selected),
    fdr_crossfactor_count = sum(occurrence_n30$crossfactor_fdr05),
    occurrence_style_count = sum(
      occurrence_n30$occurrence_significant >= 2 & occurrence_n30$factor_count >= 2
    ),
    stringsAsFactors = FALSE
  ),
  file.path(OUT_DIR, "audit_n30.csv"), row.names = FALSE, fileEncoding = "UTF-8", na = ""
)

message("Finished. Results written to: ", OUT_DIR)
message("requested_n=30 records: ", nrow(n30), "; pathways: ", nrow(occurrence_n30))
message("raw p<0.05 in >=2 distinct factors: ", nrow(selected))
message("FDR<0.05 in >=2 distinct factors: ", sum(occurrence_n30$crossfactor_fdr05))
