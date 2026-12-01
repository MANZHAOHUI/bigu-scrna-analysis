# ================================================================
# U07_mixed_model_metabolome.R
#
# Linear mixed-effects models of the plasma metabolites (scaled intensities; time point as fixed
# factor, participant as random intercept; lmerTest). The function mixed.anova was adapted from the
# code of Pietzner et al., Nat Metab 2024;6:764-777.
# Used for: Fig. 1b (metabolites) and the numbers of changed metabolites in the text.
#
# Input : <BIGU_BASE>/upstream_input/metabolome/all_sample_data.xlsx (metabolite table; column Index
#         and one column per sample, P_CC0322 ... P_ZZ0411)
# Output: <BIGU_BASE>/upstream/U07_mixed_model_metabolome/scale_mixed_anova_output_metabolite.xlsx
#
# Working script of the study team, as run for the article. For this repository the file paths were
# replaced by paths relative to BIGU_BASE, the participant codes were changed to CC, LL and ZZ and
# the comments and messages were translated into English; the code is otherwise unchanged
# (see README, Upstream analyses).
# ================================================================

require(navmix)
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
# or
library(tidyverse)  # tidyverse, which includes tidyr and related packages
set.seed(1234)       # random seed (needed by Kmeans())
base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
out.dir <- file.path(base.dir, "upstream", "U07_mixed_model_metabolome")
if (!dir.exists(out.dir)) dir.create(out.dir, recursive = TRUE)
setwd(out.dir)

input_file <- file.path(base.dir, "upstream_input", "metabolome", "all_sample_data.xlsx")

data <- read_excel(input_file)
data$ID <- data$Index
data<-data.frame(data)
rownames(data)<-data$ID

dep_exp<-data[, grep("^P_", names(data), value = TRUE)]


dep_exp[is.na(dep_exp)] <- 0
dep_exp<- t(scale(t(dep_exp)))  # Z-score per row


sample_groups <- data.frame(
  Sample = c("P_CC0322", "P_ZZ0322", "P_LL0322",
             "P_CC0329", "P_ZZ0329", "P_LL0329",
             "P_CC0405", "P_ZZ0405", "P_LL0405",
             "P_CC0411", "P_ZZ0411", "P_LL0411"),
  Group = factor(rep(c("Day0", "Day7", "Day14", "Day21"), each = 3),
                 levels = c("Day0", "Day7", "Day14", "Day21"))
)

fast.dat <- dep_exp %>%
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


res.fast.linear         <- mixed.anova(fast.dat, "t.factor", rownames(dep_exp), "+ (1|sample_id)")
library(writexl)


## add protein label
#res.fast.linear         <- merge(rownames(dep_exp), res.fast.linear, by.x="ID", by.y="outcome")
## how many FDR significant overall
res.fast.linear$fdr.aov <- p.adjust(res.fast.linear$pval.aov.t.factor, method = "BH")

write_xlsx(list("Fast_Data" = fast.dat, "Mixed_ANOVA_Results" = res.fast.linear),
           path = "scale_mixed_anova_output_metabolite.xlsx", col_names = TRUE)

sig_result<-subset(res.fast.linear, pval.aov.t.factor < .05)

input_file <- file.path(base.dir, "upstream_input", "metabolome", "all_sample_data.xlsx")
data <- read_excel(input_file, sheet = 1)
lmertest_result<-sig_result
colnames(lmertest_result)[1]<-'Index'

data<-data[,1:9]
lmertest_result<-left_join(lmertest_result, data,by='Index')

 write_xlsx(list("Fast_Data" = fast.dat, "Mixed_ANOVA_Results" =lmertest_result),
           path = "scale_mixed_anova_output_sig_result_metabolite.xlsx", col_names = TRUE)
