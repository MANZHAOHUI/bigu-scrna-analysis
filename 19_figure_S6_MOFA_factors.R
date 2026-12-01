# ==============================================================================
# 19_figure_S6_MOFA_factors.R
# Figure S6: MOFA factors, vector PDF + 600 dpi PNG.
#   a  factor values of the 12 blood samples by participant and time point (factors 1 to 5)
#   b  metabolites with the largest positive and negative weights on factor 4
#      (only metabolites with identification level 1 or 2, named as annotated by the metabolomics platform;
#      the 12 largest in each direction; names longer than 45 characters are shortened)
#
# Only the output tables of the MOFA2 / MEFISTO model are read; nothing is refitted.
# Input  (written by the multi-omics integration script):
#   <BIGU_BASE>/MOFA2/03_tables/factor_scores_Z.tsv                    columns sample, factor, value
#   <BIGU_BASE>/MOFA2/03_tables/top50_positive_negative_weights.tsv    columns feature, factor, value, view, Compounds, Level, ...
# Output: <BIGU_BASE>/paper/Figure_S6_MOFA_factors.pdf and .png
#
# Usage (Windows RStudio): source this file, or Rscript 19_figure_S6_MOFA_factors.R
#   Set the environment variable BIGU_BASE before running (see README).
# Packages: ggplot2, patchwork
# ==============================================================================

library(ggplot2)
library(patchwork)

BASE_DIR <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(BASE_DIR) || !dir.exists(BASE_DIR)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
IN_DIR  <- file.path(BASE_DIR, "MOFA2", "03_tables")
OUT_DIR <- file.path(BASE_DIR, "paper")
if (!dir.exists(OUT_DIR)) {
  ok <- dir.create(OUT_DIR, recursive = TRUE)
  if (!ok) stop("Could not create directory: ", OUT_DIR)
}
if (!capabilities("cairo")) stop("This R installation does not support cairo; the vector PDF cannot be written")
FONT <- if (.Platform$OS.type == "windows") "Arial" else "Liberation Sans"

f.z <- file.path(IN_DIR, "factor_scores_Z.tsv")
f.w <- file.path(IN_DIR, "top50_positive_negative_weights.tsv")
for (f in c(f.z, f.w)) if (!file.exists(f)) stop("MOFA table not found: ", f)

N_SHOW <- 12                       # metabolites shown in each direction
MAX_NAME <- 45                     # longer compound names are shortened
LEVELS_OK <- c("1", "1a", "1b", "2")   # identification levels shown
COL_CASE <- c("Case 1" = "#0072B2", "Case 2" = "#D55E00", "Case 3" = "#009E73")

# ---- a. factor values ---------------------------------------------------------
z <- read.delim(f.z, stringsAsFactors = FALSE)
z$participant <- sub("_.*$", "", z$sample)
z$day <- as.integer(sub("^.*_Day", "", z$sample))
ids <- sort(unique(z$participant))
if (length(ids) != 3 || nrow(z) != 60) stop("Expected 12 samples of 3 participants and 5 factors in ", f.z)
z$case <- factor(paste("Case", match(z$participant, ids)), levels = names(COL_CASE))   # participant codes are not shown
z$factor <- factor(sub("Factor", "Factor ", z$factor), levels = paste("Factor", 1:5))

pa <- ggplot(z, aes(day, value, colour = case, group = case)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 1.4) +
  facet_wrap(~factor, nrow = 1) +
  scale_x_continuous(breaks = c(0, 7, 14, 21)) +
  scale_colour_manual(values = COL_CASE, name = NULL) +
  labs(x = "Day", y = "Factor value", tag = "a") +
  theme_bw(base_size = 8, base_family = FONT) +
  theme(panel.grid = element_blank(), strip.background = element_rect(fill = "grey95", colour = NA),
        legend.position = "top", legend.key.height = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0),
        plot.tag = element_text(face = "bold", size = 10))

# ---- b. metabolite weights on factor 4 ----------------------------------------
w <- read.delim(f.w, stringsAsFactors = FALSE, check.names = FALSE, quote = "", comment.char = "")
w <- w[w$factor == "Factor4" & w$view == "Metabolome", c("feature", "value", "Compounds", "Level")]
w <- w[!duplicated(w$feature) & as.character(w$Level) %in% LEVELS_OK, ]
pos <- head(w[order(-w$value), ][w$value[order(-w$value)] > 0, ], N_SHOW)
neg <- head(w[order(w$value), ][w$value[order(w$value)] < 0, ], N_SHOW)
if (nrow(pos) < N_SHOW || nrow(neg) < N_SHOW) stop("Fewer than ", N_SHOW, " metabolites of identification level 1 or 2 among the listed weights")
m <- rbind(pos, neg)
m$direction <- ifelse(m$value > 0, "Higher at Day 7 (positive weight)", "Lower at Day 7 (negative weight)")
m$Compounds <- ifelse(nchar(m$Compounds) > MAX_NAME, paste0(substr(m$Compounds, 1, MAX_NAME - 3), "..."), m$Compounds)
if (anyDuplicated(m$Compounds) > 0) stop("Shortened compound names are not unique")
m$Compounds <- factor(m$Compounds, levels = m$Compounds[order(m$value)])

pb <- ggplot(m, aes(value, Compounds, fill = direction)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.3) +
  scale_fill_manual(values = c("Higher at Day 7 (positive weight)" = "#B2182B", "Lower at Day 7 (negative weight)" = "#2166AC"), name = NULL) +
  labs(x = "Weight on factor 4 (metabolome)", y = NULL, tag = "b") +
  theme_bw(base_size = 8, base_family = FONT) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        legend.position = "top", legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0),
        plot.tag = element_text(face = "bold", size = 10))

fig <- wrap_elements(full = pa) / wrap_elements(full = pb) + plot_layout(heights = c(1, 2))
W_MM <- 180; H_MM <- 165
pdf_file <- file.path(OUT_DIR, "Figure_S6_MOFA_factors.pdf")
png_file <- file.path(OUT_DIR, "Figure_S6_MOFA_factors.png")
ggsave(pdf_file, fig, width = W_MM, height = H_MM, units = "mm", device = grDevices::cairo_pdf)
ggsave(png_file, fig, width = W_MM, height = H_MM, units = "mm", dpi = 600, type = "cairo")
cat("Written:", pdf_file, "and", png_file, "\n")
