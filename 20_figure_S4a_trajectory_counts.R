# ==============================================================================
# 20_figure_S4a_trajectory_counts.R
# Figure S4a: number of genes in each of the eight direction-consistent trajectories for each of the
# 20 refined subpopulations (the numbers of Table 1), vector PDF + 600 dpi PNG.
# The trajectory with the most genes in each subpopulation is outlined.
#
# Run after 06e_DEG_to_Metascape_8patterns.R; only its count matrix is read.
# Input : <BIGU_BASE>/06_DEG_GWAS_minor_new/metascape_8pattern/metascape_8pattern_count_matrix.csv
# Output: <BIGU_BASE>/paper/Figure_S4a_DEG_trajectory_counts.pdf and .png
#
# Usage (Windows RStudio): source this file, or Rscript 20_figure_S4a_trajectory_counts.R
#   Set the environment variable BIGU_BASE before running (see README).
# Packages: ggplot2
# ==============================================================================

library(ggplot2)

BASE_DIR <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(BASE_DIR) || !dir.exists(BASE_DIR)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
f.in <- file.path(BASE_DIR, "06_DEG_GWAS_minor_new", "metascape_8pattern", "metascape_8pattern_count_matrix.csv")
if (!file.exists(f.in)) stop("Count matrix not found; run 06e_DEG_to_Metascape_8patterns.R first: ", f.in)
OUT_DIR <- file.path(BASE_DIR, "paper")
if (!dir.exists(OUT_DIR)) {
  ok <- dir.create(OUT_DIR, recursive = TRUE)
  if (!ok) stop("Could not create directory: ", OUT_DIR)
}
if (!capabilities("cairo")) stop("This R installation does not support cairo; the vector PDF cannot be written")
FONT <- if (.Platform$OS.type == "windows") "Arial" else "Liberation Sans"

PATTERNS <- c("UUU", "UUD", "UDU", "UDD", "DUU", "DUD", "DDU", "DDD")
NAME_MAP <- c("Megakaryocytes" = "Platelets")     # object label -> manuscript name

x <- read.csv(f.in, stringsAsFactors = FALSE, check.names = FALSE)
if (nrow(x) != 20 || !all(PATTERNS %in% names(x))) stop("Unexpected layout of ", f.in)
x <- x[order(x$cluster_num), ]
x$name <- ifelse(x$minor_fixed %in% names(NAME_MAP), NAME_MAP[x$minor_fixed], x$minor_fixed)
long <- do.call(rbind, lapply(PATTERNS, function(p) data.frame(name = x$name, pattern = p, n = x[[p]], stringsAsFactors = FALSE)))
long$name <- factor(long$name, levels = rev(x$name))
long$pattern <- factor(long$pattern, levels = PATTERNS)
long$is_max <- ave(long$n, long$name, FUN = function(v) v == max(v)) == 1
long$text_col <- ifelse(long$n > 0.55 * max(long$n), "white", "black")

p <- ggplot(long, aes(pattern, name)) +
  geom_tile(aes(fill = n), colour = "white", linewidth = 0.4) +
  geom_tile(data = long[long$is_max, ], fill = NA, colour = "#B2182B", linewidth = 0.7) +
  geom_text(aes(label = n, colour = text_col), size = 2.4, family = FONT) +
  scale_colour_identity() +
  scale_fill_gradient(low = "#F2F2F7", high = "#1D2A5E", name = "Genes (n)") +
  scale_x_discrete(position = "top", expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = "Trajectory (Day 0 to 7, Day 7 to 14, Day 14 to 21; U, increase; D, decrease)", y = NULL) +
  theme_minimal(base_size = 8, base_family = FONT) +
  theme(panel.grid = element_blank(), axis.text = element_text(colour = "black"),
        axis.title.x = element_text(size = 8), legend.key.width = unit(3, "mm"))

W_MM <- 170; H_MM <- 120
pdf_file <- file.path(OUT_DIR, "Figure_S4a_DEG_trajectory_counts.pdf")
png_file <- file.path(OUT_DIR, "Figure_S4a_DEG_trajectory_counts.png")
ggsave(pdf_file, p, width = W_MM, height = H_MM, units = "mm", device = grDevices::cairo_pdf)
ggsave(png_file, p, width = W_MM, height = H_MM, units = "mm", dpi = 600, type = "cairo")
cat("Written:", pdf_file, "and", png_file, "\n")
