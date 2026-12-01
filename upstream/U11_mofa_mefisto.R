#!/usr/bin/env Rscript
# ================================================================
# U11_mofa_mefisto.R
#
# Multi-omics factor analysis with MEFISTO (MOFA2): preparation of the proteome, metabolome and
# microbiome layers, the model with sampling day as covariate, and the output tables and plots.
# Used for: Fig. 7a, Fig. S6 and the input of the factor annotation (U12, U13).
# Run: Rscript U11_mofa_mefisto.R <output folder> <number of factors>; the article uses five factors
# and the output folder <BIGU_BASE>/MOFA2. The Python installation with mofapy2 is taken from the
# environment variable RETICULATE_PYTHON.
#
# Input : <BIGU_BASE>/upstream_input/proteome/Expressed_annotation.xlsx,
#         <BIGU_BASE>/upstream_input/metabolome/all_sample_data.xlsx,
#         <BIGU_BASE>/upstream_input/metagenome/Unigenes.relative.g.xls,
#         output of U10
# Output: <output folder>/01_input ... 05_qc
#
# Working script of the study team, as run for the article. For this repository the file paths were
# replaced by paths relative to BIGU_BASE, the participant codes were changed to CC, LL and ZZ and
# the comments and messages were translated into English; the code is otherwise unchanged
# (see README, Upstream analyses).
# ================================================================

base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
# set RETICULATE_PYTHON to the Python installation with mofapy2 before running this script
Sys.setenv(
  RETICULATE_USE_MANAGED_VENV="no",
  PYTHONUTF8="1",
  PYTHONIOENCODING="UTF-8"
)

suppressPackageStartupMessages({
  library(reticulate)
  reticulate::use_python(Sys.getenv("RETICULATE_PYTHON"))
  print(reticulate::py_config())
  library(MOFA2)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(stringr)
  library(ggplot2)
})

## -------------------- 1. paths and parameters --------------------
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop(
    "Not enough arguments.\n",
    "Usage: Rscript U11_mofa_mefisto.R <outdir> <N_FACTORS>\n",
    "Example: Rscript U11_mofa_mefisto.R /path/to/output 5"
  )
}

outdir <- sub("/+$", "", args[1])
N_FACTORS <- suppressWarnings(as.integer(args[2]))

if (is.na(N_FACTORS) || N_FACTORS < 1) {
  stop("N_FACTORS must be an integer of at least 1; given: ", args[2])
}

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cat("Output directory: ", outdir, "\n")
cat("Number of factors: ", N_FACTORS, "\n")

protein_file <- file.path(base.dir, "upstream_input", "proteome", "Expressed_annotation.xlsx")
metabolite_file <- file.path(base.dir, "upstream_input", "metabolome", "all_sample_data.xlsx")
microbiome_file <- file.path(base.dir, "upstream_input", "metagenome", "Unigenes.relative.g.xls")

# Prepared by U10_mofa_prepare_scRNA_pseudobulk.R:
# list(scRNA_bulk = gene x 12 samples matrix, TMM-logCPM / row z-score)
scRNA_bulk_file <- file.path(base.dir, "upstream", "U10_mofa_prepare_scRNA_pseudobulk", "02_mofa_input", "scRNA_bulk_mofa_input_matrices.rds")
scRNA_bulk_feature_meta_file <- file.path(base.dir, "upstream", "U10_mofa_prepare_scRNA_pseudobulk", "02_mofa_input", "feature_metadata.tsv")

MICROBIOME_FEATURE_COL <- "genus"

MAXITER <- 1000
MODEL_SEED <- 123
USE_BASILISK <- FALSE

MAX_FEATURES_PROTEIN <- 1000
MAX_FEATURES_METABOLOME <- 1000
MAX_FEATURES_MICROBIOME <- 1000

MIN_NONZERO_PROTEIN <- 3
MIN_NONZERO_METABOLOME <- 3
MIN_NONZERO_MICROBIOME <- 3
MIN_MEAN_ABUND_MICROBIOME <- 1e-5

PROTEIN_ZERO_AS_NA <- FALSE
METABOLOME_ZERO_AS_NA <- FALSE
DO_FEATURE_ZSCORE <- TRUE

for (d in c("01_input","02_model","03_tables","04_plots","05_qc")) {
  dir.create(file.path(outdir,d), recursive=TRUE, showWarnings=FALSE)
}
set.seed(MODEL_SEED)

## -------------------- 2. canonical samples --------------------
sample_meta <- tribble(
  ~sample,~group,~donor,~day_label,~time,
  "CC_Day0","CC","CC","Day0",0,
  "CC_Day7","CC","CC","Day7",7,
  "CC_Day14","CC","CC","Day14",14,
  "CC_Day21","CC","CC","Day21",21,
  "ZZ_Day0","ZZ","ZZ","Day0",0,
  "ZZ_Day7","ZZ","ZZ","Day7",7,
  "ZZ_Day14","ZZ","ZZ","Day14",14,
  "ZZ_Day21","ZZ","ZZ","Day21",21,
  "LL_Day0","LL","LL","Day0",0,
  "LL_Day7","LL","LL","Day7",7,
  "LL_Day14","LL","LL","Day14",14,
  "LL_Day21","LL","LL","Day21",21
) %>%
  mutate(
    group=factor("group1", levels = "group1"),
    donor=factor(donor,levels=c("CC","ZZ","LL")),
    day_label=factor(day_label,levels=c("Day0","Day7","Day14","Day21"))
  )
all_samples <- sample_meta$sample

protein_metabolome_map <- tribble(
  ~sample_original,~sample,
  "P_CC0322","CC_Day0","P_CC0329","CC_Day7",
  "P_CC0405","CC_Day14","P_CC0411","CC_Day21",
  "P_ZZ0322","ZZ_Day0","P_ZZ0329","ZZ_Day7",
  "P_ZZ0405","ZZ_Day14","P_ZZ0411","ZZ_Day21",
  "P_LL0322","LL_Day0","P_LL0329","LL_Day7",
  "P_LL0405","LL_Day14","P_LL0411","LL_Day21"
)

microbiome_map <- tribble(
  ~sample_original,~sample,
  "CC0322","CC_Day0",
  "LL0322","LL_Day0",
  "ZZ0322","ZZ_Day0",
  "LL0325","LL_Day7",
  "CC0326","CC_Day7",
  "CC0329","CC_Day7",
  "CC0401","CC_Day14",
  "CC0404","CC_Day14",
  "ZZ0407","ZZ_Day14",
  "CC0411","CC_Day21",
  "LL0411","LL_Day21",
  "ZZ0411","ZZ_Day21"
)

write_tsv(sample_meta,file.path(outdir,"01_input","sample_metadata.tsv"))
write_tsv(protein_metabolome_map,file.path(outdir,"01_input","protein_metabolome_sample_map.tsv"))
write_tsv(microbiome_map,file.path(outdir,"01_input","microbiome_sample_map.tsv"))

merge_log <- microbiome_map %>%
  group_by(sample) %>%
  summarise(
    n_original_samples=n(),
    original_samples=paste(sample_original,collapse=","),
    merge_rule=ifelse(n()>1,"arithmetic_mean","single_sample"),
    .groups="drop"
  )
write_tsv(merge_log,file.path(outdir,"01_input","microbiome_replicate_merge_log.tsv"))


## -------------------- 3. utilities --------------------
check_file <- function(path) {
  if (!file.exists(path)) stop("File not found: ",path)
}

safe_numeric <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("","NA","NaN","nan","-","Inf","inf","NULL","null")] <- NA
  suppressWarnings(as.numeric(x))
}

clean_id_value <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("","-","NA","N/A","nan","NaN","NULL","null")] <- NA
  x
}

sanitize_feature_id <- function(x) {
  x <- str_replace_all(x,"[[:space:]/|;:,]+","_")
  x <- str_replace_all(x,"[^A-Za-z0-9_.()\\-]","_")
  make.unique(x,sep="_dup")
}

assert_ascii <- function(x,label) {
  x <- as.character(x)
  converted <- iconv(x,from="UTF-8",to="ASCII",sub=NA)
  bad <- is.na(converted) & !is.na(x)

  if (any(bad)) {
    stop(
      label,
      " still has non-ASCII characters: ",
      paste(head(unique(x[bad]),20),collapse=", ")
    )
  }

  invisible(TRUE)
}

find_required_col <- function(df,colname,view) {
  hit <- which(colnames(df)==colname)
  if (length(hit)==0) {
    stop(view," lacks the required column: ",colname,"\nColumn names: ",paste(colnames(df),collapse=", "))
  }
  if (length(hit)>1) stop(view," has several columns with the same name: ",colname)
  colnames(df)[hit]
}

read_input_table <- function(file,force_tsv=FALSE) {
  check_file(file)
  ext <- tolower(tools::file_ext(file))
  if (force_tsv || ext %in% c("xls","txt","tsv")) {
    lines <- readLines(file,warn=FALSE)
    if (length(lines)<2) stop("The file has fewer than two lines: ",file)
    header <- trimws(strsplit(lines[1],"\t",fixed=TRUE)[[1]])
    field_n <- lengths(strsplit(lines,"\t",fixed=TRUE))
    max_n <- max(field_n)
    if (max_n>length(header)) {
      extra_n <- max_n-length(header)
      header <- c(header, if (extra_n==1) "taxonomy" else paste0("extra_col_",seq_len(extra_n)))
    }
    x <- read.delim(
      file,header=FALSE,skip=1,sep="\t",quote="",fill=TRUE,row.names=NULL,
      col.names=header,check.names=FALSE,stringsAsFactors=FALSE,comment.char=""
    )
  } else {
    x <- readxl::read_excel(file,sheet=1,.name_repair="unique") %>% as.data.frame()
  }
  cn <- trimws(colnames(x))
  bad <- is.na(cn) | cn==""
  if (any(bad)) cn[bad] <- paste0("extra_col_",seq_len(sum(bad)))
  colnames(x) <- make.unique(cn,sep="_dup")
  x
}

make_feature_id <- function(df,view,feature_id_col=NULL) {
  if (view=="Protein") {
    acc <- clean_id_value(df[[find_required_col(df,"Accession",view)]])
    gene <- clean_id_value(df[[find_required_col(df,"Gene",view)]])
    if (anyNA(acc)) stop("Accession has missing values in Protein.")
    id <- ifelse(is.na(gene),acc,paste0(acc,"(",gene,")"))
  } else if (view=="Metabolome") {
    idx <- clean_id_value(df[[find_required_col(df,"Index",view)]])
    if (anyNA(idx)) stop("Index has missing values in Metabolome.")
    id <- idx
  } else if (view=="Microbiome") {
    if (is.null(feature_id_col)) feature_id_col <- "genus"
    id <- clean_id_value(df[[find_required_col(df,feature_id_col,view)]])
    if (anyNA(id)) stop("Microbiome: column ",feature_id_col," has missing values.")
    numeric_only <- grepl("^[+-]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][+-]?[0-9]+)?$",id)
    if (mean(numeric_only,na.rm=TRUE)>0.8) stop("The Microbiome ID column was read as a numeric column.")
  } else stop("Unknown view: ",view)
  sanitize_feature_id(id)
}

extract_numeric_matrix <- function(raw,sample_cols,feature_ids,view) {
  missing_cols <- setdiff(sample_cols,colnames(raw))
  if (length(missing_cols)>0) stop(view," lacks sample columns: ",paste(missing_cols,collapse=", "))
  dat <- raw[,sample_cols,drop=FALSE]
  failures <- vapply(dat,function(x){
    org <- trimws(as.character(x))
    num <- safe_numeric(x)
    valid <- !is.na(org) & !(org %in% c("","NA","NaN","nan","-","Inf","inf","NULL","null"))
    sum(valid & is.na(num))
  },integer(1))
  if (any(failures>0)) stop(view," values that could not be converted to numbers: ",paste(names(failures)[failures>0],failures[failures>0],sep="=",collapse=", "))
  mat <- as.matrix(as.data.frame(lapply(dat,safe_numeric),check.names=FALSE))
  storage.mode(mat) <- "double"
  rownames(mat) <- feature_ids
  colnames(mat) <- sample_cols
  mat
}

rename_columns_by_map <- function(mat,map) {
  stopifnot(all(colnames(mat)==map$sample_original))
  colnames(mat) <- map$sample
  mat
}

aggregate_columns_by_mean <- function(mat,map) {
  stopifnot(all(colnames(mat)==map$sample_original))
  targets <- unique(map$sample)
  out <- vapply(targets,function(target){
    cols <- which(map$sample==target)
    sub <- mat[,cols,drop=FALSE]
    if (length(cols)==1) return(as.numeric(sub[,1]))
    apply(sub,1,function(x) if (all(is.na(x))) NA_real_ else mean(x,na.rm=TRUE))
  },numeric(nrow(mat)))
  out <- as.matrix(out)
  rownames(out) <- rownames(mat)
  colnames(out) <- targets
  out
}

add_missing_sample_columns <- function(mat,all_samples) {
  miss <- setdiff(all_samples,colnames(mat))
  if (length(miss)>0) {
    mat <- cbind(mat,matrix(NA_real_,nrow=nrow(mat),ncol=length(miss),
                            dimnames=list(rownames(mat),miss)))
  }
  mat[,all_samples,drop=FALSE]
}

scale_rows_preserve_na <- function(mat) {
  mu <- rowMeans(mat,na.rm=TRUE)
  s <- apply(mat,1,sd,na.rm=TRUE)
  keep <- is.finite(mu) & is.finite(s) & s>0
  mat <- mat[keep,,drop=FALSE]
  sweep(sweep(mat,1,mu[keep],"-"),1,s[keep],"/")
}

make_distribution_qc <- function(mat,view,stage) {
  vals <- as.numeric(mat)
  ok <- vals[is.finite(vals)]
  tibble(
    view=view,stage=stage,n_features=nrow(mat),n_samples=ncol(mat),
    n_values=length(vals),n_missing=sum(is.na(vals)),missing_fraction=mean(is.na(vals)),
    min=if(length(ok)) min(ok) else NA_real_,
    q01=if(length(ok)) unname(quantile(ok,.01)) else NA_real_,
    median=if(length(ok)) median(ok) else NA_real_,
    mean=if(length(ok)) mean(ok) else NA_real_,
    q99=if(length(ok)) unname(quantile(ok,.99)) else NA_real_,
    max=if(length(ok)) max(ok) else NA_real_
  )
}

make_sample_qc <- function(mat,view,stage) {
  tibble(
    view=view,stage=stage,sample=colnames(mat),n_features=nrow(mat),
    n_observed=colSums(!is.na(mat)),n_nonzero=colSums(mat>0,na.rm=TRUE),
    missing_fraction=colMeans(is.na(mat)),sample_sum=colSums(mat,na.rm=TRUE)
  )
}

preprocess_matrix <- function(
  mat,view,transform_method=c("log2","microbiome_raw"),
  min_nonzero_samples=3,max_features=1000,min_mean_abundance=0,
  zero_as_na=FALSE,do_feature_zscore=TRUE
) {
  transform_method <- match.arg(transform_method)
  raw_n <- nrow(mat)
  if (zero_as_na) mat[mat==0] <- NA_real_

  observed_n <- rowSums(!is.na(mat))
  nonzero_n <- rowSums(mat>0,na.rm=TRUE)
  row_mean <- rowMeans(mat,na.rm=TRUE)
  keep <- observed_n>=2 & nonzero_n>=min_nonzero_samples &
    is.finite(row_mean) & row_mean>=min_mean_abundance
  mat <- mat[keep,,drop=FALSE]
  if (!nrow(mat)) stop(view,": no feature left after filtering.")

  if (transform_method=="log2") {
    if (min(mat,na.rm=TRUE)<0) stop(view," has negative values; log2(x+1) cannot be applied.")
    mat_t <- log2(mat+1)
  } else {
    if (min(mat,na.rm=TRUE)<0) stop(view,": relative abundances must not be negative.")
    mat_t <- mat
  }

  rv <- apply(mat_t,1,var,na.rm=TRUE)
  keep_var <- is.finite(rv) & rv>0
  mat_t <- mat_t[keep_var,,drop=FALSE]
  rv <- rv[keep_var]
  if (!nrow(mat_t)) stop(view,": no feature left after removing the features with zero variance.")

  if (nrow(mat_t)>max_features) {
    top <- names(sort(rv,decreasing=TRUE))[seq_len(max_features)]
    mat_t <- mat_t[top,,drop=FALSE]
  }

  mat_final <- if (do_feature_zscore) scale_rows_preserve_na(mat_t) else mat_t

  list(
    mat=mat_final,
    qc=tibble(
      view=view,raw_features=raw_n,kept_features=nrow(mat_final),
      min_nonzero_samples=min_nonzero_samples,min_mean_abundance=min_mean_abundance,
      max_features=max_features,transform_method=transform_method,
      zero_as_na=zero_as_na,do_feature_zscore=do_feature_zscore
    )
  )
}

safe_save_plot <- function(filename,expr,width=8,height=6) {
  pdf(file.path(outdir,"04_plots",filename),width=width,height=height)
  on.exit(dev.off(),add=TRUE)
  z <- try(eval(expr),silent=TRUE)
  if (inherits(z,"try-error")) {
    message("Plot failed: ",filename)
    message(z)
    return(invisible(FALSE))
  }
  if (!is.null(z)) print(z)
  invisible(TRUE)
}


## -------------------- 4. Protein --------------------
message("Reading Protein: ",protein_file)
protein_raw <- read_input_table(protein_file,FALSE)
protein_id <- make_feature_id(protein_raw,"Protein")
protein_meta <- protein_raw %>%
  select(-all_of(protein_metabolome_map$sample_original)) %>%
  mutate(view="Protein",feature=protein_id,.before=1)
protein_mat0 <- extract_numeric_matrix(
  protein_raw,protein_metabolome_map$sample_original,protein_id,"Protein"
)
protein_mat1 <- rename_columns_by_map(protein_mat0,protein_metabolome_map)
protein_dist0 <- make_distribution_qc(protein_mat1,"Protein","raw_canonical")
protein_sqc0 <- make_sample_qc(protein_mat1,"Protein","raw_canonical")
protein_p <- preprocess_matrix(
  protein_mat1,"Protein","log2",MIN_NONZERO_PROTEIN,
  MAX_FEATURES_PROTEIN,0,PROTEIN_ZERO_AS_NA,DO_FEATURE_ZSCORE
)
protein_mat <- add_missing_sample_columns(protein_p$mat,all_samples)
protein_meta <- protein_meta %>% filter(feature %in% rownames(protein_mat))

## -------------------- 5. Metabolome --------------------
message("Reading Metabolome: ",metabolite_file)
metabolome_raw <- read_input_table(metabolite_file,FALSE)
metabolome_id <- make_feature_id(metabolome_raw,"Metabolome")
metabolome_meta <- metabolome_raw %>%
  select(-all_of(protein_metabolome_map$sample_original)) %>%
  mutate(view="Metabolome",feature=metabolome_id,.before=1)
metabolome_mat0 <- extract_numeric_matrix(
  metabolome_raw,protein_metabolome_map$sample_original,metabolome_id,"Metabolome"
)
metabolome_mat1 <- rename_columns_by_map(metabolome_mat0,protein_metabolome_map)
metabolome_dist0 <- make_distribution_qc(metabolome_mat1,"Metabolome","raw_canonical")
metabolome_sqc0 <- make_sample_qc(metabolome_mat1,"Metabolome","raw_canonical")
metabolome_p <- preprocess_matrix(
  metabolome_mat1,"Metabolome","log2",MIN_NONZERO_METABOLOME,
  MAX_FEATURES_METABOLOME,0,METABOLOME_ZERO_AS_NA,DO_FEATURE_ZSCORE
)
metabolome_mat <- add_missing_sample_columns(metabolome_p$mat,all_samples)
metabolome_meta <- metabolome_meta %>% filter(feature %in% rownames(metabolome_mat))

## -------------------- 6. Microbiome --------------------
message("Reading Microbiome: ",microbiome_file)
microbiome_raw <- read_input_table(microbiome_file,TRUE)
microbiome_id <- make_feature_id(microbiome_raw,"Microbiome",MICROBIOME_FEATURE_COL)
microbiome_meta <- microbiome_raw %>%
  select(-all_of(microbiome_map$sample_original)) %>%
  mutate(view="Microbiome",feature=microbiome_id,.before=1)
microbiome_mat0 <- extract_numeric_matrix(
  microbiome_raw,microbiome_map$sample_original,microbiome_id,"Microbiome"
)
microbiome_sqc_original <- make_sample_qc(microbiome_mat0,"Microbiome","original_before_merge")
microbiome_mat1 <- aggregate_columns_by_mean(microbiome_mat0,microbiome_map)
microbiome_dist0 <- make_distribution_qc(microbiome_mat1,"Microbiome","after_replicate_mean")
microbiome_sqc_merge <- make_sample_qc(microbiome_mat1,"Microbiome","after_replicate_mean")
microbiome_p <- preprocess_matrix(
  microbiome_mat1,"Microbiome","microbiome_raw",MIN_NONZERO_MICROBIOME,
  MAX_FEATURES_MICROBIOME,MIN_MEAN_ABUND_MICROBIOME,FALSE,DO_FEATURE_ZSCORE
)
microbiome_mat <- add_missing_sample_columns(microbiome_p$mat,all_samples)
microbiome_meta <- microbiome_meta %>% filter(feature %in% rownames(microbiome_mat))

## -------------------- 7. scRNA whole-sample pseudobulk --------------------
## Note: in the separate preparation script this matrix has already gone through the summing of raw counts, TMM, logCPM,
## selection of highly variable genes and the optional row z-score. Here it is only loaded, checked and added to data_list;
## preprocess_matrix is not called again, to avoid a second log transformation or z-score.
message("Reading scRNA bulk: ",scRNA_bulk_file)
check_file(scRNA_bulk_file)
check_file(scRNA_bulk_feature_meta_file)

scRNA_bulk_obj <- readRDS(scRNA_bulk_file)
if (!is.list(scRNA_bulk_obj) || !"scRNA_bulk" %in% names(scRNA_bulk_obj)) {
  stop("The scRNA bulk RDS must be a named list that contains scRNA_bulk.")
}

scRNA_bulk_mat <- as.matrix(scRNA_bulk_obj[["scRNA_bulk"]])
storage.mode(scRNA_bulk_mat) <- "double"

if (is.null(rownames(scRNA_bulk_mat)) || anyNA(rownames(scRNA_bulk_mat)) ||
    any(rownames(scRNA_bulk_mat)=="") || anyDuplicated(rownames(scRNA_bulk_mat))) {
  stop("The feature names of scRNA_bulk are missing, empty or duplicated.")
}
if (is.null(colnames(scRNA_bulk_mat)) || anyDuplicated(colnames(scRNA_bulk_mat))) {
  stop("The sample names of scRNA_bulk are missing or duplicated.")
}

missing_sc_samples <- setdiff(all_samples,colnames(scRNA_bulk_mat))
extra_sc_samples <- setdiff(colnames(scRNA_bulk_mat),all_samples)
if (length(missing_sc_samples)>0 || length(extra_sc_samples)>0) {
  stop(
    "The samples of scRNA_bulk differ from the 12 samples. Missing: ",
    paste(missing_sc_samples,collapse=","),
    "; additional: ",paste(extra_sc_samples,collapse=",")
  )
}
scRNA_bulk_mat <- scRNA_bulk_mat[,all_samples,drop=FALSE]

bad_nonfinite <- !is.na(scRNA_bulk_mat) & !is.finite(scRNA_bulk_mat)
if (any(bad_nonfinite)) stop("scRNA_bulk has Inf/-Inf values.")
if (any(rowSums(!is.na(scRNA_bulk_mat))<2)) {
  stop("scRNA_bulk has features observed in fewer than 2 samples.")
}

scRNA_bulk_meta <- read_tsv(
  scRNA_bulk_feature_meta_file,
  show_col_types=FALSE,
  progress=FALSE
)
if (!all(c("view","feature") %in% colnames(scRNA_bulk_meta))) {
  stop("feature_metadata.tsv of scRNA_bulk lacks the view or feature column.")
}

scRNA_bulk_meta <- scRNA_bulk_meta %>%
  mutate(
    view = as.character(view),
    feature = as.character(feature)
  ) %>%
  filter(
    view == "scRNA_bulk",
    feature %in% rownames(scRNA_bulk_mat)
  ) %>%
  distinct(view, feature, .keep_all = TRUE)

missing_sc_meta <- setdiff(rownames(scRNA_bulk_mat),scRNA_bulk_meta$feature)
if (length(missing_sc_meta)>0) {
  stop("Features of scRNA_bulk not recorded in the metadata, for example: ",
       paste(head(missing_sc_meta,20),collapse=", "))
}
rm(scRNA_bulk_obj)

## -------------------- 8. QC and input --------------------
data_list <- list(
  Protein=protein_mat,
  Metabolome=metabolome_mat,
  Microbiome=microbiome_mat,
  scRNA_bulk=scRNA_bulk_mat
)
stopifnot(all(vapply(data_list,function(x) identical(colnames(x),all_samples),logical(1))))

availability <- bind_rows(lapply(names(data_list),function(v){
  m <- data_list[[v]]
  tibble(sample=colnames(m),view=v,n_observed_features=colSums(!is.na(m)),
         available=colSums(!is.na(m))>0)
})) %>% left_join(sample_meta,by="sample")
write_tsv(availability,file.path(outdir,"05_qc","sample_view_availability.tsv"))

actual_missing <- availability %>%
  filter(view=="Microbiome",!available) %>% pull(sample)
expected_missing <- c("ZZ_Day7","LL_Day14")
if (!setequal(actual_missing,expected_missing)) {
  stop("The structural missingness of the metagenome differs from the expected one. Observed: ",paste(actual_missing,collapse=", "))
}

filter_qc <- bind_rows(protein_p$qc,metabolome_p$qc,microbiome_p$qc)
#write_tsv(filter_qc,file.path(outdir,"05_qc","feature_filter_qc.tsv"))

distribution_qc <- bind_rows(
  protein_dist0,metabolome_dist0,microbiome_dist0,
  make_distribution_qc(protein_mat,"Protein","final_model_input"),
  make_distribution_qc(metabolome_mat,"Metabolome","final_model_input"),
  make_distribution_qc(microbiome_mat,"Microbiome","final_model_input"),
  make_distribution_qc(scRNA_bulk_mat,"scRNA_bulk","final_model_input")
)
write_tsv(distribution_qc,file.path(outdir,"05_qc","input_distribution_qc.tsv"))

sample_qc <- bind_rows(
  protein_sqc0,metabolome_sqc0,microbiome_sqc_original,microbiome_sqc_merge,
  make_sample_qc(protein_mat,"Protein","final_model_input"),
  make_sample_qc(metabolome_mat,"Metabolome","final_model_input"),
  make_sample_qc(microbiome_mat,"Microbiome","final_model_input"),
  make_sample_qc(scRNA_bulk_mat,"scRNA_bulk","final_model_input")
)
#write_tsv(sample_qc,file.path(outdir,"05_qc","sample_level_qc.tsv"))

feature_meta <- bind_rows(protein_meta,metabolome_meta,microbiome_meta,scRNA_bulk_meta)
write_tsv(feature_meta,file.path(outdir,"01_input","feature_metadata.tsv"))
saveRDS(data_list,file.path(outdir,"01_input","mofa_input_matrices.rds"))


## -------------------- 9. create single-group MEFISTO --------------------
## There are only 12 samples; the 3 donors are not split into 3 MOFA groups.
## donor is kept as sample metadata only, for plotting and interpretation.
## This avoids groups of 4 samples, with which the model could support only about 1 factor.

for (view_name in names(data_list)) {
  assert_ascii(rownames(data_list[[view_name]]),paste0(view_name," feature names"))
  assert_ascii(colnames(data_list[[view_name]]),paste0(view_name," sample names"))
}
assert_ascii(names(data_list),"view names")
# create the MOFA object from the four omics matrices
# no groups are given, so MOFA2 puts all 12 samples into group1

MOFAobject <- create_mofa(data=data_list)

# sample information, such as donor and time
base_sm <- samples_metadata(MOFAobject) %>%
  transmute(
    sample=as.character(sample),
    mofa_group=as.character(group)
  )

sm_meta <- base_sm %>%
  left_join(
    sample_meta %>%
      transmute(
        sample=as.character(sample),
        donor=as.character(donor),
        day_label=as.character(day_label),
        time=as.numeric(time)
      ),
    by="sample"
  )

if (anyNA(sm_meta$time)) stop("Merging the sample metadata failed.")
if (anyNA(sm_meta$donor)) stop("Merging the donor metadata failed.")

## Only the ASCII sample metadata are written to the MOFA object.
## The full feature metadata are kept in an external TSV and are not passed to Python before training,
## so that Greek letters in metabolite names (for example δ) do not cause ASCII encoding errors.
samples_metadata(MOFAobject) <- as.data.frame(sm_meta)
# register time as the continuous covariate of the model
MOFAobject <- set_covariates(MOFAobject,covariates="time")


## -------------------- 10. model options --------------------
# default data options
# get_default_data_options returns the default data options; they can be modified and are passed to the MOFA object in prepare_mofa.
data_opts <- get_default_data_options(MOFAobject)
data_opts$scale_views <- FALSE # the default; logical, whether to scale the views (data modalities) to unit variance. Usually not needed unless the scales of the views differ strongly.
data_opts$scale_groups <- FALSE # the default; logical, whether to scale the sample groups to unit variance. Usually not needed unless the scales of the groups differ strongly.

# # (the function returns a set of default options)
# model options: number of factors, likelihoods, etc.
model_opts <- get_default_model_options(MOFAobject)

# num_factors: number, the initial number of latent factors of the model.
## 12 samples allow an exploratory analysis only; a small number of factors is learned.
model_opts$num_factors <- N_FACTORS

# likelihoods: character vector with the likelihood of each view (data modality):
# "gaussian": continuous data, the default for all views;
# "bernoulli": binary data;
# "poisson": count data.
model_opts$likelihoods <- setNames(rep("gaussian",length(data_list)),names(data_list))

# spikeslab_factors: logical, spike-and-slab sparsity prior on the factor matrix. Default FALSE.
# spikeslab_weights: logical, spike-and-slab sparsity prior on the feature weight matrix. Default TRUE.
# ard_factors: logical, ARD (automatic relevance determination) sparsity prior on the factors. By default TRUE only with several groups.
# ard_weights: logical, ARD sparsity prior on the feature weights. Default TRUE.

# training options: number of iterations, seed, convergence mode, etc.
train_opts <- get_default_training_options(MOFAobject)
# maxiter: number, the maximum number of training iterations. Default 1000.
# Convergence is assessed with the ELBO (evidence lower bound).
train_opts$maxiter <- MAXITER
# drop_factor_threshold: number, threshold of the fraction of variance explained below which a factor is considered inactive and dropped from the model.
# A value of 0.01 drops a factor that explains less than 1% of the variance in every view. Default -1: no factor is dropped.

train_opts$seed <- MODEL_SEED
train_opts$convergence_mode <- "medium"
# convergence_mode: character, the convergence criterion:
# "fast": threshold of the change between consecutive ELBO values 0.0005%;
# "medium": threshold 0.00005%;
# "slow": threshold 0.000005%.
# The smaller the threshold, the stricter the criterion and usually the longer the training.

# startELBO: integer, the iteration at which the computation of the ELBO starts. Default 1.
# freqELBO: integer, the ELBO is computed every freqELBO iterations.
# stochastic: logical, whether to use stochastic variational inference (SVI); usually needed only for very large data sets. Default FALSE.
# gpu_mode: logical, whether to use GPU acceleration (TRUE or FALSE); this also depends on the environment and the Python dependencies.
# seed: number, the random seed, for reproducible results. Default 42.

# options of the time or space covariate, the Gaussian process and the interpolation
# specific to MEFISTO
# get_default_mefisto_options returns the default options of the covariate functionality of MEFISTO.
mefisto_opts <- get_default_mefisto_options(MOFAobject)
# scale_cov: logical, whether to scale the covariate, for example to bring time values of different ranges to a similar scale.
# start_opt: integer, the iteration at which the optimization of the hyperparameters of the Gaussian process (GP) starts.
# n_grid: integer, the number of grid points used in the optimization of the GP hyperparameters; a larger number gives a finer search at a higher cost.
# opt_freq: integer, the frequency of the optimization of the GP hyperparameters; opt_freq = 10 optimizes every 10 iterations.
# sparseGP: logical, whether to use sparse Gaussian processes to speed up the optimization (TRUE or FALSE); useful for large numbers of samples.
# frac_inducing: number between 0 and 1, the fraction of samples used as inducing points; only used with sparseGP = TRUE (0.5 uses 50% of the samples).


mefisto_opts$warping <- FALSE
# warping: logical, whether to align the covariate between groups (requires several groups). For example, biological processes may run at different speeds in different individuals, so that samples recorded as Day7 are not in the same state; warping tries to learn the correspondence of time between groups.
# warping_freq: number, the frequency of the warping alignment.
# warping_ref: character, the reference group of the warping alignment.
# warping_open_begin: logical, whether an open beginning is allowed in the warping.
# warping_open_end: logical, whether an open end is allowed in the warping.


mefisto_opts$model_groups <- FALSE
# model_groups: logical, whether to model the covariance structure between groups. Only meaningful with several groups; FALSE with one group.
# TRUE: the temporal or spatial patterns may differ between groups, and the relation between groups is learned;
# FALSE: all groups are assumed to share the same pattern.

mefisto_opts$new_values <- matrix(seq(0,21,by=1),nrow=1)
# new_values: new covariate values at which the factor values are predicted (interpolation or extrapolation).
# A numeric matrix in the same format as the covariate matrix:
# rows, covariates; columns, the new values.
# Default NULL: no interpolation or extrapolation.

# ..........


## export all default options and the values finally used
if (!requireNamespace("openxlsx", quietly=TRUE)) {
  stop("Please install openxlsx first: install.packages('openxlsx')")
}

option_to_df <- function(x) {
  tibble(
    parameter = names(x),
    value = vapply(
      x,
      function(z) paste(capture.output(dput(z)), collapse=" "),
      character(1)
    )
  )
}

#openxlsx::write.xlsx( list(  data_options     = option_to_df(data_opts), model_options    = option_to_df(model_opts), training_options = option_to_df(train_opts), mefisto_options  = option_to_df(mefisto_opts)  ),  file = file.path(  outdir, "02_model",  "MOFA2_MEFISTO_model_options.xlsx" ), overwrite = TRUE )


# check the data and the options, and prepare the object for training
MOFAobject <- prepare_mofa(
  MOFAobject,
  data_options=data_opts,
  model_options=model_opts,
  training_options=train_opts,
  mefisto_options=mefisto_opts
)

## -------------------- 11. train --------------------
model_file <- file.path(outdir,"02_model","bigu_4omics_scRNA_bulk_mefisto_single_group_model.hdf5")


# run_mofa trains an untrained MOFA object by calling the Python package mofapy2.
# It is called after the MOFA object has been prepared with prepare_mofa.
# During training the R package MOFA2 calls the Python package mofapy2; the model is trained in the Python environment.
# R and Python communicate through the reticulate package.

# outfile: path of the model output file (.hdf5).
# save_data: logical, whether to save the input data in the HDF5 model file. TRUE: the data are saved and more downstream plots are available; FALSE: smaller file, but functions that need the data cannot be used.
# use_basilisk: whether to let basilisk install and manage the environment with mofapy2 and its dependencies. Default FALSE.
# From the omics matrices, the latent factors, the feature weights, the noise and the temporal smoothness parameters of MEFISTO are estimated iteratively, until a set of parameters is found that reconstructs the data well without being overly complex.
MOFAmodel <- run_mofa(MOFAobject,outfile=model_file,save_data=TRUE,use_basilisk=USE_BASILISK)

## load explicitly the interpolated means and variances generated during training
# reload the trained model from the .hdf5 file
# load_interpol_Z (MEFISTO models only): logical, whether to load the factor values predicted from the latent process at new values of the covariate. Default FALSE.
MOFAmodel <- load_model( model_file, load_interpol_Z=TRUE )

## in some versions the sample metadata are incomplete after loading the hdf5 file; write them back
samples_metadata(MOFAmodel) <- samples_metadata(MOFAobject)

saveRDS(
  MOFAmodel,
  file.path(outdir,"02_model","bigu_4omics_scRNA_bulk_mefisto_single_group_model.rds")
)

## -------------------- 12. outputs --------------------
model_summary <- tibble(
  num_factors_requested=N_FACTORS,
  num_factors_retained=get_dimensions(MOFAmodel)$K,
  num_views=get_dimensions(MOFAmodel)$M,
  num_groups=get_dimensions(MOFAmodel)$G,
  seed=MODEL_SEED,maxiter=MAXITER,elbo=get_elbo(MOFAmodel)
)
write_tsv(model_summary,file.path(outdir,"03_tables","model_summary.tsv"))


# Z: factor values of the samples
Z <- get_factors(MOFAmodel, as.data.frame = TRUE)
write_tsv( Z,  file.path(outdir, "03_tables", "factor_scores_Z.tsv"))
# W: factor weights of the features of each omics layer
W <- get_weights(MOFAmodel, as.data.frame = TRUE)
write_tsv(W, file.path(outdir, "03_tables", "feature_weights_W.tsv"))

# Extract the fraction of variance explained by each latent factor from the model.
ve <- get_variance_explained(MOFAmodel,as.data.frame=TRUE)
# object: a trained MOFA object.
# groups: character vector with the names of one or more sample groups, or a numeric vector with their indices. Default "all".
# views: character vector with the names of one or more views, or a numeric vector with their indices. Default "all".
# factors: character vector with the names of one or more factors, or a numeric vector with their indices. Default "all".
# as.data.frame: logical, whether to return a long data frame instead of matrices. Default FALSE.
# Value: a list of matrices with the variance explained in each sample group.

# percentage of variance explained by each factor alone, in each group and view
write_tsv(ve$r2_per_factor,file.path(outdir,"03_tables","variance_explained_per_factor.tsv"))
# total percentage of variance explained by all factors together, in each group and view
write_tsv(ve$r2_total,file.path(outdir,"03_tables","variance_explained_total.tsv"))


factors_df <- get_factors(MOFAmodel,as.data.frame=TRUE) %>%
  mutate(mofa_group=as.character(group)) %>%
  left_join(
    sample_meta %>%
      transmute(
        sample=as.character(sample),
        donor=as.character(donor),
        day_label=as.character(day_label),
        time=as.numeric(time)
      ),
    by="sample"
  )
#write_tsv(factors_df,file.path(outdir,"03_tables","factor_scores_long_with_metadata.tsv"))


weights_df <- get_weights(MOFAmodel,as.data.frame=TRUE) %>%
  left_join(feature_meta,by=c("view","feature"))
# write_tsv(weights_df,file.path(outdir,"03_tables","feature_weights_long.tsv"))

top_pos <- weights_df %>% group_by(view,factor) %>%
  arrange(desc(value),.by_group=TRUE) %>% slice_head(n=50) %>%
  ungroup() %>% mutate(direction="positive")
top_neg <- weights_df %>% group_by(view,factor) %>%
  arrange(value,.by_group=TRUE) %>% slice_head(n=50) %>%
  ungroup() %>% mutate(direction="negative")
write_tsv(bind_rows(top_pos,top_neg),
          file.path(outdir,"03_tables","top50_positive_negative_weights.tsv"))

factor_names <- factors_names(MOFAmodel)
temporal_stats <- tibble(
  factor=factor_names,
  scale=as.numeric(get_scales(MOFAmodel)),
  lengthscale=as.numeric(get_lengthscales(MOFAmodel))
)
write_tsv(temporal_stats,file.path(outdir,"03_tables","mefisto_factor_temporal_stats.tsv"))

## a model with one group has no group kernel

interp <- tryCatch(
  get_interpolated_factors(MOFAmodel,as.data.frame=TRUE,only_mean=FALSE),
  error=function(e) {
    warning("get_interpolated_factors failed: ",conditionMessage(e))
    NULL
  }
)
if (!is.null(interp)) {
  write_tsv(
    interp,
    file.path(outdir,"03_tables","interpolated_factor_mean_variance.tsv")
  )
}


## -------------------- 13. plots --------------------
safe_save_plot(
  "01_variance_explained.pdf",
  quote(plot_variance_explained(MOFAmodel,plot_total=TRUE)),
  width=10,height=7
)


safe_save_plot(
  "02_factor_correlation.pdf",
  # Pearson correlation coefficient
  quote(plot_factor_cor(MOFAmodel)),
  width=7,height=6
)


safe_save_plot(
  "03_factors_vs_time_colored_by_time.pdf",
  quote(plot_factors_vs_cov(MOFAmodel,color_by="time")),
  width=11,height=10
)


# bar plot of the smoothness of each factor
# plot_smoothness draws a bar plot of the smoothness score of each factor, from 0 (not smooth) to 1 (smooth).

# object: a MOFA object trained with MEFISTO.
# factors: character or numeric vector with the factors to show.
  # character vector: factor names;
  # numeric vector: factor indices;
  # default "all": all factors.
# color: color of the smooth part of the bars. Default "cadetblue".
# The smoothness score is given by the scale parameter of the Gaussian process of each factor.
safe_save_plot(
  "04_factor_smoothness.pdf",
  quote(plot_smoothness(MOFAmodel)),
  width=8,height=3
)


for (ff in factor_names) {
  for (vv in names(data_list)) {
    safe_save_plot(
      paste0("05_top_weights_",ff,"_",vv,".pdf"),
      quote(plot_top_weights(MOFAmodel,factors=ff,view=vv,nfeatures=20)), width=8,height=6) } }
# plot the features with the largest weights
# object: a trained MOFA object.
# view: the view to plot.
# factors: the factors to plot.
# nfeatures: number of top features to show. Default nfeatures = 10.
# abs: logical, whether to use the absolute value of the weights. TRUE: features are selected and shown by absolute weight; FALSE: the sign is kept. The default is that of the function definition (TRUE).
# scale: logical, whether to scale the weights: to -1 to 1 with abs = FALSE, to 0 to 1 with abs = TRUE. Default scale = TRUE.
# sign: which weights to show: "positive", "negative" or "all". Default sign = "all".
# The feature weights within a view are relative values and are not interpreted on an absolute physical scale.

for (ff in factor_names) {
  for (vv in names(data_list)) {
    safe_save_plot(
      paste0("05b_weights_", ff, "_", vv, ".pdf"),
      quote( plot_weights(  MOFAmodel,  factors = ff,  view = vv,abs = FALSE ) ), width = 14, height = 6) } }
# plot the distribution of the feature weights
# object: a MOFA object.
# factors: the factors to plot.
# nfeatures: number of top features to label. Default nfeatures = 10.
# color_by: grouping or values used to color the points (features).
# shape_by: grouping or values used for the shape of the points.
# abs: logical, whether to take the absolute value of the weights. FALSE: the sign is kept; TRUE: absolute values.
# Default abs = FALSE.
# manual: a nested list of character vectors with the names of features to label manually; see the examples of the function.
# For example, selected proteins or metabolites can be labelled in the plot instead of relying on nfeatures only.
# color_manual: character vector of colors.
# scale: logical, whether to scale the weights.
# To -1 to 1 with abs = FALSE; to 0 to 1 with abs = TRUE. Default scale = TRUE.


for (ff in factor_names) {
  safe_save_plot(
    paste0("06_interpolation_",ff,".pdf"),
    quote(
      # plot the interpolated factor values against the covariate
      # object: a MOFA object trained with MEFISTO.
      # covariate: the covariate to plot, by name or index.
      # factors: character or numeric, the factors to plot. Default "all".
      # only_mean: whether to show only the interpolated mean. TRUE: the estimated mean trajectory of the factor; FALSE: also the estimated uncertainty. Default TRUE.
      # show_observed: whether to show the factor values of the observed samples as points. TRUE: observed values are shown; FALSE: only the interpolated curve. Default TRUE.
      plot_interpolation_vs_covariate(
        MOFAmodel,covariate="time",factors=ff,only_mean=TRUE
      )
    ),
    width=8,height=4
  )
}

## -------------------- 14. versions --------------------
mofapy2_version <- tryCatch(
  reticulate::py_eval("__import__('mofapy2').__version__"),
  error=function(e) NA_character_
)
writeLines(
  c(
    paste0("R: ",R.version.string),
    paste0("MOFA2: ",as.character(packageVersion("MOFA2"))),
    paste0("reticulate_python: ",reticulate::py_config()$python),
    paste0("mofapy2: ",mofapy2_version)
  ),
  file.path(outdir,"software_versions.txt")
)
writeLines(capture.output(sessionInfo()),file.path(outdir,"sessionInfo.txt"))

message("MEFISTO analysis finished.")
message("Output directory: ",outdir)
