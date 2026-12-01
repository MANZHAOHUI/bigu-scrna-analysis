# ================================================================
# U09_figure_1b_feature_counts.R
#
# Numbers of proteins, metabolites and microbial genera with nominal P < 0.05 at Day 7, Day 14 or
# Day 21 relative to Day 0 in the mixed-effects models of U06 to U08, by direction.
# Used for: Fig. 1b.
#
# Input : result tables of U06, U07 and U08 (sheet Mixed_ANOVA_Results)
# Output: <BIGU_BASE>/upstream/U09_figure_1b_feature_counts/
#
# Working script of the study team, as run for the article. For this repository the file paths were
# replaced by paths relative to BIGU_BASE, the participant codes were changed to CC, LL and ZZ and
# the comments and messages were translated into English; the code is otherwise unchanged
# (see README, Upstream analyses).
# ================================================================

# 1. Packages
library(readxl)
library(dplyr)
library(ggplot2)
library(patchwork)

# working directory
base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
out.dir <- file.path(base.dir, "upstream", "U09_figure_1b_feature_counts")
if (!dir.exists(out.dir)) dir.create(out.dir, recursive = TRUE)
setwd(out.dir)

get_counts_df <- function(df, beta_col, pval_col, time_label) {
  sig_df <- df %>% filter(.data[[pval_col]] < 0.05)
  up_count <- sum(sig_df[[beta_col]] > 0, na.rm = TRUE)
  down_count <- sum(sig_df[[beta_col]] < 0, na.rm = TRUE)
  return(data.frame(Time = time_label, Up = up_count, Down = down_count))
}

# ==============================================================================
# Part 1: Proteome (Proteins)
# ==============================================================================

file_path_prot <- file.path(base.dir, "upstream", "U06_mixed_model_proteome", "scale_mixed_anova_output.xlsx")
data_prot <- read_excel(file_path_prot, sheet='Mixed_ANOVA_Results')

# counts per time point (features with nominal P < 0.05 at that time point, see get_counts_df)
day7_prot <- get_counts_df(data_prot, "beta.exposure7", "pval.exposure7", "Day7")
day14_prot <- get_counts_df(data_prot, "beta.exposure14", "pval.exposure14", "Day14")
day21_prot <- get_counts_df(data_prot, "beta.exposure21", "pval.exposure21", "Day21")

plot_data_prot <- bind_rows(day7_prot, day14_prot, day21_prot)
plot_data_prot$Time <- factor(plot_data_prot$Time, levels = c("Day7", "Day14", "Day21"))

# percentage
total_proteins <- nrow(data_prot)
sig_any_time_prot <- data_prot %>%
  filter(pval.exposure7 < 0.05 | pval.exposure14 < 0.05 | pval.exposure21 < 0.05) %>%
  nrow()

percent_val_prot <- round(sig_any_time_prot / total_proteins * 100, 1)
subtitle_text_prot <- paste0("(", percent_val_prot, "%)")

# --- Plots (Proteins) ---

# upper plot: Increased
p_top_prot <- ggplot(plot_data_prot, aes(x = Time, y = Up)) +
  geom_col(width = 0.4, fill = "#D73027", color = "black", size = 0.3) +
  geom_text(aes(label = Up), vjust = -0.5, size = 3.5) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(
    y = "Increased", x = NULL,
    title = "Proteins", subtitle = subtitle_text_prot
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, face = "plain", size = 10, color = "black"),
    axis.line.x = element_line(color = "white"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.y = element_text(face="bold", color="#D73027", size=10),
    plot.margin = margin(b = 2)
  )

# middle row (labels)
p_mid_prot <- ggplot(data = plot_data_prot, aes(x = Time, y = 1, label = Time)) +
  geom_text(size = 4, fontface = "bold", color = "black") +
  theme_void() +
  theme(plot.margin = margin(t = 0, b = 0))

# lower plot: Decreased
p_bottom_prot <- ggplot(plot_data_prot, aes(x = Time, y = Down)) +
  geom_col(width = 0.4, fill = "#67A1CA", color = "black", size = 0.3) +
  geom_text(aes(label = Down), vjust = 1.2, size = 3.5) +
  scale_y_reverse(expand = expansion(mult = c(0.2, 0))) +
  scale_x_discrete(position = "top") +
  labs(y = "Decreased", x = NULL) +
  theme_classic() +
  theme(
    axis.line.x = element_line(color = "white"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.y = element_text(face="bold", color="#4575B4", size=10),
    plot.margin = margin(t = 2)
  )

# combine the proteome plots
plot_combined_prot <- p_top_prot / p_mid_prot / p_bottom_prot + plot_layout(heights = c(10, 1, 10))


# ==============================================================================
# Part 2: Metabolome (Metabolites)
# ==============================================================================

file_path_met <- file.path(base.dir, "upstream", "U07_mixed_model_metabolome", "scale_mixed_anova_output_metabolite.xlsx")
data_met <- read_excel(file_path_met, sheet='Mixed_ANOVA_Results')


day7_met <- get_counts_df(data_met, "beta.exposure7", "pval.exposure7", "Day7")
day14_met <- get_counts_df(data_met, "beta.exposure14", "pval.exposure14", "Day14")
day21_met <- get_counts_df(data_met, "beta.exposure21", "pval.exposure21", "Day21")

plot_data_met <- bind_rows(day7_met, day14_met, day21_met)
plot_data_met$Time <- factor(plot_data_met$Time, levels = c("Day7", "Day14", "Day21"))

# percentage
total_metabolites <- nrow(data_met)

sig_any_time_met <- data_met %>%
  filter(pval.exposure7 < 0.05 | pval.exposure14 < 0.05 | pval.exposure21 < 0.05) %>%
  nrow()

percent_val_met <- round(sig_any_time_met / total_metabolites * 100, 1)
subtitle_text_met <- paste0("(", percent_val_met, "%)")

# --- Plots (Metabolites) ---

# upper plot: Increased
p_top_met <- ggplot(plot_data_met, aes(x = Time, y = Up)) +
  geom_col(width = 0.4, fill = "#D73027", color = "black", size = 0.3) +
  geom_text(aes(label = Up), vjust = -0.5, size = 3.5) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(
    y = "Increased", x = NULL,
    title = "Metabolites", subtitle = subtitle_text_met
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, face = "plain", size = 10, color = "black"),
    axis.line.x = element_line(color = "white"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.y = element_text(face="bold", color="#D73027", size=10),
    plot.margin = margin(b = 2)
  )

# middle row (labels)
p_mid_met <- ggplot(data = plot_data_met, aes(x = Time, y = 1, label = Time)) +
  geom_text(size = 4, fontface = "bold", color = "black") +
  theme_void() +
  theme(plot.margin = margin(t = 0, b = 0))

# lower plot: Decreased
p_bottom_met <- ggplot(plot_data_met, aes(x = Time, y = Down)) +
  geom_col(width = 0.4, fill = "#67A1CA", color = "black", size = 0.3) +
  geom_text(aes(label = Down), vjust = 1.2, size = 3.5) +
  scale_y_reverse(expand = expansion(mult = c(0.2, 0))) +
  scale_x_discrete(position = "top") +
  labs(y = "Decreased", x = NULL) +
  theme_classic() +
  theme(
    axis.line.x = element_line(color = "white"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.y = element_text(face="bold", color="#4575B4", size=10),
    plot.margin = margin(t = 2)
  )

# combine the metabolome plots
plot_combined_met <- p_top_met / p_mid_met / p_bottom_met + plot_layout(heights = c(10, 1, 10))


# ==============================================================================
# Part 3: Metagenome (microbial genera)
# ==============================================================================

file_path_microbiome <- file.path(base.dir, "upstream", "U08_mixed_model_genus", "scale_mixed_anova_output.xlsx")
data_microbiome <- read_excel(file_path_microbiome,  sheet = "Mixed_ANOVA_Results")

# counts per time point
day7_microbiome <- get_counts_df(data_microbiome, "beta.exposure7", "pval.exposure7", "Day7")
day14_microbiome <- get_counts_df(data_microbiome, "beta.exposure14", "pval.exposure14", "Day14")
day21_microbiome <- get_counts_df(data_microbiome, "beta.exposure21", "pval.exposure21", "Day21")

plot_data_microbiome <- bind_rows(day7_microbiome, day14_microbiome, day21_microbiome)
plot_data_microbiome$Time <- factor(plot_data_microbiome$Time, levels = c("Day7", "Day14", "Day21"))

# percentage
total_transcripts <- nrow(data_microbiome)

sig_any_time_microbiome <- data_microbiome %>%
  filter(pval.exposure7 < 0.05 | pval.exposure14 < 0.05 | pval.exposure21 < 0.05) %>%
  nrow()

percent_val_microbiome <- round(sig_any_time_microbiome / total_transcripts * 100, 1)
subtitle_text_microbiome <- paste0("(", percent_val_microbiome, "%)")

# --- Plots (Microbial genera) ---

# upper plot: Increased
p_top_microbiome <- ggplot(plot_data_microbiome, aes(x = Time, y = Up)) +
  geom_col(width = 0.4, fill = "#D73027", color = "black", size = 0.3) +
  geom_text(aes(label = Up), vjust = -0.5, size = 3.5) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(
    y = "Increased", x = NULL,
    title = "Microbial genera", subtitle = subtitle_text_microbiome
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, face = "plain", size = 10, color = "black"),
    axis.line.x = element_line(color = "white"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.y = element_text(face="bold", color="#D73027", size=10),
    plot.margin = margin(b = 2)
  )

# middle row (labels)
p_mid_microbiome <- ggplot(data = plot_data_microbiome, aes(x = Time, y = 1, label = Time)) +
  geom_text(size = 4, fontface = "bold", color = "black") +
  theme_void() +
  theme(plot.margin = margin(t = 0, b = 0))

# lower plot: Decreased
p_bottom_microbiome <- ggplot(plot_data_microbiome, aes(x = Time, y = Down)) +
  geom_col(width = 0.4, fill = "#67A1CA", color = "black", size = 0.3) +
  geom_text(aes(label = Down), vjust = 1.2, size = 3.5) +
  scale_y_reverse(expand = expansion(mult = c(0.2, 0))) +
  scale_x_discrete(position = "top") +
  labs(y = "Decreased", x = NULL) +
  theme_classic() +
  theme(
    axis.line.x = element_line(color = "white"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.y = element_text(face="bold", color="#4575B4", size=10),
    plot.margin = margin(t = 2)
  )

# combine the microbiome plots
plot_combined_microbiome <- p_top_microbiome / p_mid_microbiome / p_bottom_microbiome + plot_layout(heights = c(10, 1, 10))


# ==============================================================================
# Part 4: Combine and save
# ==============================================================================

# place the three vertically combined plots side by side with |
final_plot_all <- plot_combined_prot | plot_combined_met | plot_combined_microbiome


ggsave("Omics_mirror_barplot_3combined_FDRforbulk_addgunesdelbulk.pdf", final_plot_all, width = 9, height = 6)
ggsave("Omics_mirror_barplot_3combined_FDRforbulk_addgunesdelbulk.png", final_plot_all, width = 9, height = 6, dpi=300)
