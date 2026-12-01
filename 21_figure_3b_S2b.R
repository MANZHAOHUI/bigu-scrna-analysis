# ================================================================
# 21_figure_3b_S2b.R
#
# Fig. 3b : interaction strength of the ten sender-receiver pairs with the largest increase from
#           Day 7 to Day 21, with the Mono_C01_S100A8 self-interaction and the CD8_C02_GZMK to
#           CD8_C03_LEF1 interaction for comparison. Values are drawn as measured at the four time
#           points and joined by straight lines (no smoothing between time points).
# Fig. S2b: share of each of the 21 clusters among all cells of each time point (cells of the
#           three participants pooled).
#
# Run after 08c_cellchat_population_weighting.R; only CSV files are read.
# Input : <BIGU_BASE>/07_CellChat_Analysis/csv_for_metascape/population_weighting_pairs.csv
#         <BIGU_BASE>/07_CellChat_Analysis/csv_for_metascape/cell_counts_per_cluster_per_timepoint.csv
# Output: <BIGU_BASE>/07_CellChat_Analysis/figures/Figure_3b_top_pairs.pdf / .png
#         <BIGU_BASE>/07_CellChat_Analysis/figures/Figure_S2b_cluster_proportions.pdf / .png
# ================================================================

suppressPackageStartupMessages(library(ggplot2))

base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
csv.dir <- file.path(base.dir, "07_CellChat_Analysis", "csv_for_metascape")
out.dir <- file.path(base.dir, "07_CellChat_Analysis", "figures")
if (!dir.exists(out.dir)) dir.create(out.dir, recursive = TRUE)
if (!dir.exists(out.dir)) stop("Could not create the output directory: ", out.dir)

FONT <- if (.Platform$OS.type == "windows") "Arial" else "Liberation Sans"
N_TOP <- 10
DAY_X <- c(D0 = 0, D7 = 7, D14 = 14, D21 = 21)
DAY_LAB <- c("Day 0\n(Baseline)", "Day 7\n(Fasting peak)", "Day 14\n(Refeeding)", "Day 21\n(Recovery)")

short_name <- function(x) {
  x <- sub("^Mono_C0[12]_", "Mono ", x)
  x <- sub("^(CD4|CD8|NK)_C0[0-9]_", "\\1 ", x)
  x
}

# ---- Fig. 3b -------------------------------------------------------------------
f.pairs <- file.path(csv.dir, "population_weighting_pairs.csv")
if (!file.exists(f.pairs)) stop("Pair table not found; run 08c_cellchat_population_weighting.R first: ", f.pairs)
pw <- read.csv(f.pairs, stringsAsFactors = FALSE)

top <- pw[order(pw$weighted_rank_D21_minus_D7), ][seq_len(N_TOP), ]
ref <- rbind(pw[pw$source == "Mono_C01_S100A8" & pw$target == "Mono_C01_S100A8", ],
             pw[pw$source == "CD8_C02_GZMK" & pw$target == "CD8_C03_LEF1", ])
if (nrow(ref) != 2) stop("Comparison pairs not found in ", f.pairs)
sel <- rbind(top, ref)
sel$pair <- paste(short_name(sel$source), "→", short_name(sel$target))
sel$kind <- c(rep("top", N_TOP), "mono", "ref")

long <- do.call(rbind, lapply(names(DAY_X), function(d)
  data.frame(pair = sel$pair, kind = sel$kind, x = DAY_X[[d]], y = sel[[paste0("weighted_", d)]])))
long$pair <- factor(long$pair, levels = sel$pair)

COLS <- c("#B2182B", "#E08214", "#1F78B4", "#33A02C", "#6A3D9A",
          "#E7298A", "#8C510A", "#01665E", "#A6761D", "#4D4D4D")
cols <- setNames(c(COLS[seq_len(N_TOP)], "#7F8288", "#4393C3"), sel$pair)
ltys <- setNames(c(rep("solid", N_TOP), "dashed", "dotted"), sel$pair)

phase <- data.frame(xmin = c(0, 7, 14), xmax = c(7, 14, 21), fill = c("#FCEDDA", "#EBF7EC", "#EFEAF4"))
y.max <- max(long$y) * 1.06

p3b <- ggplot(long, aes(x, y, colour = pair, linetype = pair, group = pair)) +
  geom_rect(data = phase, aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = y.max), fill = phase$fill,
            inherit.aes = FALSE) +
  geom_line(linewidth = 0.55) +
  geom_point(size = 0.9, shape = 16) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_linetype_manual(values = ltys, name = NULL) +
  scale_x_continuous(breaks = DAY_X, labels = DAY_LAB, expand = expansion(add = 0.6)) +
  scale_y_continuous(limits = c(0, y.max), expand = c(0, 0)) +
  labs(x = NULL, y = "Interaction strength (sum of prob)") +
  theme_classic(base_size = 7, base_family = FONT) +
  theme(legend.key.width = unit(5, "mm"), legend.key.height = unit(2.9, "mm"),
        legend.text = element_text(size = 6), axis.text = element_text(colour = "black", size = 6.5), axis.text.x = element_text(size = 5.8),
        legend.margin = margin(0, 0, 0, 0))

ggsave(file.path(out.dir, "Figure_3b_top_pairs.pdf"), p3b, width = 100, height = 55, units = "mm", device = cairo_pdf)
ggsave(file.path(out.dir, "Figure_3b_top_pairs.png"), p3b, width = 100, height = 55, units = "mm", dpi = 600)

# ---- Fig. S2b ------------------------------------------------------------------
f.cnt <- file.path(csv.dir, "cell_counts_per_cluster_per_timepoint.csv")
if (!file.exists(f.cnt)) stop("Cell count table not found; run 08_cellchat_longitudinal.R first: ", f.cnt)
cnt <- read.csv(f.cnt, stringsAsFactors = FALSE, check.names = FALSE)

CLUSTERS <- c("CD4_C01_CCR7", "CD8_C01_ITGB1", "Mono_C01_S100A8", "NK_C01_KLRC2", "CD4_C03_GPR183",
              "CD8_C02_GZMK", "NK_C02_SH2D1B", "Unassigned_C01", "gdT_KLRC1", "CD8_C03_LEF1",
              "B_C01_TCL1A", "B_C02_OSBPL10", "Megakaryocytes", "Mono_C02_FCGR3A", "CD4_C06_CTLA4",
              "Unassigned_C02_KLF12", "DC_C01_FCER1A", "Plasma cells", "DC_C02_ITM2C", "Basophils",
              "Unassigned_C03")                       # cluster 0 to 20
if (!setequal(cnt$minor_fixed, CLUSTERS)) stop("Unexpected cluster names in ", f.cnt)
cnt <- cnt[match(CLUSTERS, cnt$minor_fixed), ]
legend.lab <- paste(0:20, sub("^Megakaryocytes$", "Platelets", CLUSTERS))
CL.COLS <- c("#9BC8D9", "#5E96BF", "#447EAA", "#74B88F", "#86D26E", "#53AF45", "#659B4C", "#D2837E",
             "#E84C65", "#D8282F", "#E65646", "#F4A55B", "#F58132", "#F0702C", "#CD8C8A", "#A482C5",
             "#704CA7", "#907296", "#E2E283", "#CDA45B", "#A24F2E")

DAYS <- c("Day0", "Day7", "Day14", "Day21")
prop <- do.call(rbind, lapply(DAYS, function(d)
  data.frame(day = d, cluster = legend.lab, pct = 100 * cnt[[d]] / sum(cnt[[d]]))))
prop$day <- factor(prop$day, levels = DAYS, labels = c("Day 0", "Day 7", "Day 14", "Day 21"))
prop$cluster <- factor(prop$cluster, levels = legend.lab)

pS2b <- ggplot(prop, aes(day, pct, fill = cluster)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = setNames(CL.COLS, legend.lab), name = "Cluster") +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 100, 25)) +
  labs(x = NULL, y = "Percent of cells (%)") +
  theme_classic(base_size = 7, base_family = FONT) +
  guides(fill = guide_legend(ncol = 1)) +
  theme(axis.text = element_text(colour = "black"), legend.key.size = unit(2.6, "mm"),
        legend.text = element_text(size = 6))

ggsave(file.path(out.dir, "Figure_S2b_cluster_proportions.pdf"), pS2b, width = 85, height = 80, units = "mm", device = cairo_pdf)
ggsave(file.path(out.dir, "Figure_S2b_cluster_proportions.png"), pS2b, width = 85, height = 80, units = "mm", dpi = 600)

message("Fig. 3b pairs (rank by Day 21 minus Day 7): ", paste(sel$pair[seq_len(N_TOP)], collapse = "; "))
message("Figures written to ", out.dir)
