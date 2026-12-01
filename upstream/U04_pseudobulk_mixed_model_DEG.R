# ================================================================
# U04_pseudobulk_mixed_model_DEG.R
#
# Differential expression per cluster: the normalised expression of each gene is averaged over the
# cells of each sample (AverageExpression), scaled across the 12 samples, and analysed with a linear
# mixed-effects model (time point as fixed factor, participant as random intercept; lmerTest).
# The function mixed.anova was adapted from the code of Pietzner et al., Nat Metab 2024;6:764-777.
# Used for: the DEG tables of the 20 subpopulations (Fig. 2b and all analyses based on the DEGs).
# Run once per cluster: Rscript U04_pseudobulk_mixed_model_DEG.R <cluster number 0-19>
#
# This file contains the parts of the working script that produce the DEG tables; its other parts
# (per-participant fold changes and exploratory plots) were not used for the article and are left out.
# The run for the article read the clustered object before the cluster labels were added; rename.rds
# holds the same cells and the same seurat_clusters.
#
# Input : <BIGU_BASE>/rename.rds
# Output: <BIGU_BASE>/upstream/U04_pseudobulk_mixed_model_DEG/<cluster>/
#         <cluster>_scale_mixed_anova_output_genes.xlsx: all genes (used for the counts of Fig. 2b)
#         <cluster>_scale_mixed_anova_output_sig_result_genes.xlsx: genes with nominal P < 0.05 for the
#         effect of time (the tables read by the main scripts as <BIGU_BASE>/DEGs/cluster_<cluster>.xlsx)
#
# Working script of the study team, as run for the article. For this repository the file paths were
# replaced by paths relative to BIGU_BASE, the participant codes were changed to CC, LL and ZZ and
# the comments and messages were translated into English; the code is otherwise unchanged
# (see README, Upstream analyses).
# ================================================================

rm(list=ls())
library(dplyr)
library(tibble)
library(openxlsx)

library(future)
library(Seurat)
library(lmerTest)
library(readxl)      # read Excel files
library(openxlsx)    # write Excel files
library(ggplot2)     # plotting
library(reshape2)    # reshaping (melt)
library(dplyr)       # data handling (left_join, filter)
library(ComplexHeatmap)  # heatmaps
library(circlize)    # color mapping
library(cowplot)     # combining plots
library(grid)        # grabbing ComplexHeatmap objects
library(factoextra)
library(data.table)
library(tidyr)  # tidyr only
library(writexl)
library(tidyverse)  # tidyverse, which includes tidyr and related packages
library(Seurat)


args <- commandArgs(trailingOnly = TRUE)

# command-line argument
celltype<- args[1]
cat(celltype)

base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
base_dir <- file.path(base.dir, "upstream", "U04_pseudobulk_mixed_model_DEG")
analysis_path <- file.path(base_dir, celltype)
dir.create(analysis_path, recursive = TRUE)
setwd(analysis_path)
#########################################################################################################################

##################################################################################################################################3
sample_groups <- data.frame(
  Sample = c("CC0322", "ZZ0322", "LL0322",
             "CC0329", "ZZ0329", "LL0329",
             "CC0405", "ZZ0405", "LL0405",
             "CC0411", "ZZ0411", "LL0411"),
  Group = factor(rep(c("Day0", "Day7", "Day14", "Day21"), each = 3),
                 levels = c("Day0", "Day7", "Day14", "Day21"))
)
sample_to_group <- setNames(sample_groups$Group, sample_groups$Sample)


sampleinf_groups <- c("CC0322", "ZZ0322", "LL0322",
             "CC0329", "ZZ0329", "LL0329",
             "CC0405", "ZZ0405", "LL0405",
             "CC0411", "ZZ0411", "LL0411")


sample_colors<-c('#FE6C36', '#A5A3A3', '#CF62C6')
names(sample_colors)<-c('CC', 'ZZ', 'LL')


file_path <- file.path(base.dir, "rename.rds")

seurat_obj <- readRDS( file_path)

seurat_subset <- subset(seurat_obj, subset = seurat_clusters == celltype)

norm.data<-GetAssayData(seurat_subset, assay = "RNA", slot = "data")  ##log normalized data
meta.data<-seurat_subset@meta.data                     ##metadata


  ################################################################################################################################################
# mixed-effects model analysis (lmerTest)


avg_expression <- AverageExpression(seurat_subset,
                                    assays = "RNA",
                                    features = rownames(norm.data),
                                    group.by = "sampleinf",  # group by this metadata column
                                    slot = "data")           # use the data slot

avg_expression <- avg_expression$RNA
avg_expression<-as.data.frame(avg_expression)

avg_expression[is.na(avg_expression)] <- 0

deexp<- t(scale(t(avg_expression)))  # Z-score per row


na_rows <- apply(deexp, 1, function(x) all(is.na(x)))
filtered_rownames <- rownames(deexp)[!na_rows]
print(filtered_rownames)


fast.dat <- deexp %>%
  as.data.frame() %>%
  rownames_to_column("ID") %>%
  pivot_longer(cols = -ID, names_to = "Sample", values_to = "value") %>%
  left_join(sample_groups, by = "Sample") %>%
  # convert Group to t.point
  mutate(t.point = case_when(
    Group == "Day0" ~ 0,
    Group == "Day7" ~ 7,
    Group == "Day14" ~ 14,
    Group == "Day21" ~ 21
  )) %>%
  # wide format, one column per feature
  pivot_wider(names_from = ID, values_from = value) %>%
  # select and rename the columns
  select(sample_id = Sample, t.point, everything(), -Group) %>%
  as.data.table()


fast.dat[, sample_id := case_when( grepl("CC", sample_id) ~ "CC", grepl("ZZ", sample_id) ~ "ZZ", grepl("LL", sample_id) ~ "LL", TRUE ~ sample_id  )]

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
## quote the variable names so that special characters do not break the formula
      i_escaped <- paste0("`", i, "`")
      j_escaped <- paste0("`", j, "`")
      ## build the formula with the quoted names
      ff <- paste0(i_escaped, " ~ ", j_escaped, formel)
      print(ff)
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
      ff$n <- nrow(na.omit(dat[, c(expo, outc)]))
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

## convert t.point to factor
fast.dat$t.factor       <- as.factor(fast.dat$t.point)

## time point analysis
# mixed.anova analyses the expression values of each feature separately and tests the effect of the time point (t.factor).
    # The linear mixed-effects model is fitted with lmerTest::lmer.
# Fixed effect: j (the explanatory variable, here t.factor).
    # Random effect: given by formel (for example, (1|participant) is a random intercept per participant).
    # Dependent variable: i (the expression value of the feature).

# genes whose value is NA in all samples are not analysed
res.fast.linear         <- mixed.anova(fast.dat, "t.factor", filtered_rownames, "+ (1|sample_id)")


res.fast.linear$fdr.aov <- p.adjust(res.fast.linear$pval.aov.t.factor, method = "BH")

write_xlsx(  res.fast.linear,  path = paste0(celltype, "_scale_mixed_anova_output_genes.xlsx"), col_names = TRUE)

sig_result<-subset(res.fast.linear, pval.aov.t.factor < .05)

 write_xlsx(   sig_result,  path =  paste0(celltype, "_scale_mixed_anova_output_sig_result_genes.xlsx"), col_names = TRUE)
