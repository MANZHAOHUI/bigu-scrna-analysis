# ================================================================
# U05_figure_2b_DEG_counts.R
#
# Numbers of genes with nominal P < 0.05 at Day 7, Day 14 or Day 21 relative to Day 0 in the
# mixed-effects models of U04, per subpopulation, in total and by direction.
# Used for: Fig. 2b (the published panel was redrawn from the same counts).
# The cluster labels listed in the script were updated to the annotation of 2026-11-30 (see README).
#
# Input : <BIGU_BASE>/upstream/U04_pseudobulk_mixed_model_DEG/<cluster>/<cluster>_scale_mixed_anova_output_genes.xlsx
# Output: <BIGU_BASE>/upstream/U05_figure_2b_DEG_counts/
#
# Working script of the study team, as run for the article. For this repository the file paths were
# replaced by paths relative to BIGU_BASE, the participant codes were changed to CC, LL and ZZ and
# the comments and messages were translated into English; the code is otherwise unchanged
# (see README, Upstream analyses).
# ================================================================

base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
out.dir <- file.path(base.dir, "upstream", "U05_figure_2b_DEG_counts")
if (!dir.exists(out.dir)) dir.create(out.dir, recursive = TRUE)
setwd(out.dir)
# 1. Packages
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(stringr)

# ==============================================================================
# 2. Metadata and order of the clusters
# ==============================================================================

minor_clusters_vec <- c(
  "0.CD4_C01_CCR7|Tn4", "1.CD8_C01_ITGB1|Tem8", "2.Mono_C01_S100A8|Mono/macro",
  "3.NK_C01_KLRC2|NK", "4.CD4_C03_GPR183|Tcm4", "5.CD8_C02_GZMK|Tem8",
  "6.NK_C02_SH2D1B|NK", "7.Unassigned_C01", "8.gdT_KLRC1|gdT",
  "9.CD8_C03_LEF1|Tn8", "10.B_C01_TCL1A|GCB", "11.B_C02_OSBPL10|IB",
  "12.Megakaryocytes|Mk", "13.Mono_C02_FCGR3A|Mono/macro", "14.CD4_C06_CTLA4|Treg4",
  "15.Unassigned_C02_KLF12", "16.DC_C01_FCER1A|cDC", "17.Plasma cells|PC",
  "18.DC_C02_ITM2C|pDC", "19.Basophils|Baso"
)

major_clusters_vec <- c(
  "CD4 + T cells", "CD8 + T cells", "Monocytes",
  "NK cells", "CD4 + T cells", "CD8 + T cells",
  "NK cells", "Unassigned", "CD4 + T cells",
  "CD8 + T cells", "B lymphocytes", "B lymphocytes",
  "Platelets", "Monocytes", "CD4 + T cells",
  "Unassigned", "Monocytes", "B lymphocytes",
  "Monocytes", "Basophils"
)

# build and sort
meta_df <- data.frame(
  Cluster_ID = 0:19,
  Minor_Name_Raw = minor_clusters_vec,
  Major_Name = major_clusters_vec
) %>%
  arrange(Major_Name, Cluster_ID)

# factor levels
ordered_levels <- meta_df$Minor_Name_Raw
meta_df$Minor_Name <- factor(meta_df$Minor_Name_Raw, levels = ordered_levels)

# position of the center of each major cluster label
major_labels_pos <- meta_df %>%
  mutate(x_pos = as.numeric(Minor_Name)) %>%
  group_by(Major_Name) %>%
  summarise(center_x = mean(x_pos))

# ==============================================================================
# 3. Read the data
# ==============================================================================

base_dir <- file.path(base.dir, "upstream", "U04_pseudobulk_mixed_model_DEG")

total_stats_list <- list()
detail_stats_list <- list()

for (i in 0:19) {
  file_path <- file.path(base_dir, as.character(i), paste0(i, "_scale_mixed_anova_output_genes.xlsx"))

  if (file.exists(file_path)) {
    df <- read_excel(file_path)

    # data of the upper panel
    n_total_sig <- df %>%
      filter(pval.exposure7 < 0.05 | pval.exposure14 < 0.05 | pval.exposure21 < 0.05) %>%
      nrow()
    total_stats_list[[i + 1]] <- data.frame(Cluster_ID = i, Total_Count = n_total_sig)

    # data of the lower panel
    calc_dir <- function(data, p_col, b_col, day_label) {
      sig_genes <- data %>% filter(.data[[p_col]] < 0.05)
      up <- sum(sig_genes[[b_col]] > 0, na.rm = TRUE)
      down <- sum(sig_genes[[b_col]] < 0, na.rm = TRUE)
      return(data.frame(Day = day_label, Direction = c("Up", "Down"), Count = c(up, down)))
    }

    d7 <- calc_dir(df, "pval.exposure7", "beta.exposure7", "Day7")
    d14 <- calc_dir(df, "pval.exposure14", "beta.exposure14", "Day14")
    d21 <- calc_dir(df, "pval.exposure21", "beta.exposure21", "Day21")

    cluster_detail <- bind_rows(d7, d14, d21)
    cluster_detail$Cluster_ID <- i
    detail_stats_list[[i + 1]] <- cluster_detail
  }
}

total_df <- bind_rows(total_stats_list) %>% left_join(meta_df, by = "Cluster_ID")
detail_df <- bind_rows(detail_stats_list) %>% left_join(meta_df, by = "Cluster_ID")

# ==============================================================================
# 4. Data preparation
# ==============================================================================

# data of the stacked bars of the lower panel
detail_df <- detail_df %>%
  mutate(
    Plot_Count = ifelse(Direction == "Down", -Count, Count),
    Label_Count = ifelse(Count > 0, as.character(Count), ""),
    Color_Group = factor(paste(Day, Direction, sep = "_"),
                         levels = c("Day21_Up", "Day14_Up", "Day7_Up",
                                    "Day7_Down", "Day14_Down", "Day21_Down"))
  )
detail_df$Day <- factor(detail_df$Day, levels = c("Day21", "Day14", "Day7"))

# colors
color_map <- c(
  "Day7_Up" = "#FCAE91",   "Day14_Up" = "#FB6A4A",   "Day21_Up" = "#CB181D",
  "Day7_Down" = "#BDD7E7", "Day14_Down" = "#6BAED6", "Day21_Down" = "#2171B5"
)

# colors of the major clusters
major_levels <- unique(meta_df$Major_Name)

# RColorBrewer Set2 palette
set2_colors <- c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3",
                 "#A6D854", "#FFD92F", "#E5C494", "#B3B3B3")

if(length(major_levels) > length(set2_colors)) {
  major_colors <- colorRampPalette(set2_colors)(length(major_levels))
} else {
  major_colors <- set2_colors[1:length(major_levels)]
}
names(major_colors) <- major_levels

# ==============================================================================
# 5. Plots
# ==============================================================================

# --- Plot 1: annotation bar (labels on the bar) ---
p_anno <- ggplot(meta_df, aes(x = Minor_Name, y = 1, fill = Major_Name)) +
  geom_tile() +
  geom_text(data = major_labels_pos,
            aes(x = center_x, y = 1, label = Major_Name),
            inherit.aes = FALSE,
            size =4, fontface = "bold", color = "black") +
  scale_fill_manual(values = major_colors) +
  theme_void() +
  theme(
    legend.position = "none",
    plot.margin = margin(b = 0, t = 5)
  )

# --- Plot 2: bar plot of the totals (top) ---
# x axis line at y = 0
p_top <- ggplot(total_df, aes(x = Minor_Name, y = Total_Count)) +
  geom_col(fill = "lightgrey", color = "black", size = 0.05, width = 0.4) +
  geom_text(aes(label = Total_Count), vjust = -0.5, size =4) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(y = "Total DEGs", x = NULL) +
  theme_classic() +
  theme(
    # keep the x axis line, in black
    axis.line.x = element_line(color = "black"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.y = element_text(size = 13, face = "bold"),
    plot.margin = margin(b = 0, t = 0)
  )

# --- Plot 3: stacked bar plot (bottom) ---
# no x axis line
p_bottom <- ggplot(detail_df, aes(x = Minor_Name, y = Plot_Count, fill = Color_Group)) +
  geom_col(position = "stack", width = 0.4, color = "black", size = 0.05) +
  geom_text(aes(label = Label_Count),
            position = position_stack(vjust = 0.5),
            size =3, color = "white") +
  scale_fill_manual(
    values = color_map,
    name = "Time & Direction",
    labels = c(
      "Day7_Up" = "Day 7 (Up)", "Day14_Up" = "Day 14 (Up)", "Day21_Up" = "Day 21 (Up)",
      "Day7_Down" = "Day 7 (Down)", "Day14_Down" = "Day 14 (Down)", "Day21_Down" = "Day 21 (Down)"
    )
  ) +

  scale_y_continuous(labels = abs) +
  geom_hline(yintercept = 0, color = "black", size = 0.3) +
  labs(y = "DEGs (Up / Down)", x = NULL) +
  theme_classic() +
  theme(
    # remove the x axis line
    axis.line.x = element_blank(),

    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 16, color = "black"),
    axis.title.y = element_text(size = 13, face = "bold"),
    legend.position = "bottom",
    legend.key.size = unit(0.4, "cm"),
    plot.margin = margin(t = 0)
  )

# ==============================================================================
# 6. Combine and save
# ==============================================================================

final_plot <-   p_top / p_bottom +
  plot_layout(heights = c(  4, 8), guides = "collect") &
  theme(legend.position = "bottom")

ggsave("SingleCell_DEGs_Final_fixsize.pdf", final_plot, width = 15, height = 9)
ggsave("SingleCell_DEGs_Final_fixsize.png", final_plot, width = 15, height = 9, dpi = 300)

# 1. Package for the export (install.packages("writexl") if it is not installed)
library(writexl)

# 2. A wide table that is easy to read in Excel
# Day and Direction are combined into the column names (for example Day7_Up, Day7_Down)
detail_wide <- detail_df %>%
  select(Minor_Name, Major_Name, Day, Direction, Count) %>%
  pivot_wider(
    names_from = c(Day, Direction),
    values_from = Count,
    names_sep = "_"
  )

# 3. One list element per Excel sheet
export_list <- list(
  "Total_Counts" = total_df,      # data of the upper panel (genes changed at any time point)
  "Detail_Long"  = detail_df,     # long table of the lower panel (used for plotting)
  "Detail_Wide"  = detail_wide    # wide table (for reading the numbers)
)

# 4. Write the Excel file
write_xlsx(export_list, "SingleCell_DEGs_Plot_Data.xlsx")
