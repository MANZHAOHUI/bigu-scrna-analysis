# ==============================================================================
# 17_06_figures.R
# Figures: Figure 8 (main text) and Figure S7 (supplement), vector PDF + 600 dpi PNG.
#   Figure 8   a design; b concordance of the consensus DEGs (by number of supporting subpopulations, 5 datasets); c 15 pathway panels x 5 datasets; d Layer 2
#   Figure S7  a DEGs per subpopulation; b, c genes shown in Fig. 5e / 6e; d single-gene level; e Layer 1 (bulk AUCell)
#   figures/panels/  each panel as a separate PNG (for reports and slides) and the participant-level score plot
# All numbers in the figures are taken from the result tables in tables/; no test is computed in this script.
#
# Layout: double column, 180 mm wide; font Arial (Liberation Sans, with identical metrics, outside Windows);
#       6-8 pt; Okabe-Ito colour-blind-safe palette.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

SCRIPT_DIR <- Sys.getenv("BIGU_SCRIPT_DIR")   # folder containing the scripts, see README
if (!nzchar(SCRIPT_DIR) || !dir.exists(SCRIPT_DIR)) stop("Set the environment variable BIGU_SCRIPT_DIR to the folder containing the scripts (see README).")
source(file.path(SCRIPT_DIR, "17_00_config.R"), encoding = "UTF-8")
if (!capabilities("cairo")) stop("This R installation does not support cairo; vector PDFs with Greek letters cannot be written")
log_msg("17_06 start: figures")

FONT <- if (.Platform$OS.type == "windows") "Arial" else "Liberation Sans"
COL <- c(h24 = "#999999", h36 = "#0072B2", AD = "#D55E00", PD = "#009E73",
         conc = "#0072B2", disc = "#D55E00", nd = "#E6E6E6")
# Common order, short names and colours of the five datasets (human blood: dots, solid lines; mouse brain: triangles, dashed lines)
DS_ORDER <- c("GSE165149", "GSE173241", "GSE164461", "GSE236731", "GSE252872")
DS_LONG <- c(GSE165149 = "Human PBMC, 24 h fast", GSE173241 = "Human PBMC, 36 h fast",
             GSE164461 = "APP/PS1 hippocampus, IF", GSE236731 = "APP23 hippocampus, TRF",
             GSE252872 = "A53T-\u03b1Syn substantia nigra, IF")
DS_SHORT <- c(GSE165149 = "PBMC\n24 h", GSE173241 = "PBMC\n36 h", GSE164461 = "APP/PS1\nIF",
              GSE236731 = "APP23\nTRF", GSE252872 = "A53T\nIF")
DS_COL <- c(GSE165149 = "#999999", GSE173241 = "#0072B2", GSE164461 = "#E69F00", GSE236731 = "#CC79A7", GSE252872 = "#56B4E9")
DS_SHAPE <- c(GSE165149 = 16, GSE173241 = 16, GSE164461 = 17, GSE236731 = 17, GSE252872 = 17)
DS_LTY <- c(GSE165149 = "solid", GSE173241 = "solid", GSE164461 = "22", GSE236731 = "22", GSE252872 = "22")
MM <- 1 / 25.4
PT <- 1 / ggplot2::.pt

# Vector colour bar: the display argument from ggplot2 3.5.0 on, the raster argument in earlier versions
vector_colourbar <- function() {
  if (utils::packageVersion("ggplot2") >= "3.5.0") {
    guide_colourbar(display = "rectangles", nbin = 60)
  } else {
    guide_colourbar(raster = FALSE, nbin = 60)
  }
}
theme_pv <- function() {
  theme_classic(base_size = 7, base_family = FONT) +
    theme(axis.text = element_text(size = 6.5, colour = "black"),
          axis.title = element_text(size = 7),
          axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
          legend.text = element_text(size = 6.5), legend.title = element_text(size = 6.5),
          legend.key.size = unit(3, "mm"), legend.background = element_blank(),
          strip.background = element_blank(), strip.text = element_text(size = 7, face = "bold"),
          plot.title = element_text(size = 7.5, face = "bold", hjust = 0),
          plot.tag = element_text(size = 9, face = "bold"),
          plot.margin = margin(2, 3, 2, 2, "mm"))
}
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1),
                            ifelse(p < 0.01, formatC(p, format = "f", digits = 4),
                                   formatC(p, format = "f", digits = 3)))
save_fig <- function(p, name, w_mm, h_mm) {
  pdf_file <- file.path(DIR_FIG, paste0(name, ".pdf"))
  png_file <- file.path(DIR_FIG, paste0(name, ".png"))
  grDevices::cairo_pdf(pdf_file, width = w_mm * MM, height = h_mm * MM, family = FONT)
  print(p)
  grDevices::dev.off()
  ggsave(png_file, p, width = w_mm * MM, height = h_mm * MM, dpi = 600, type = "cairo")
  log_msg("Written: ", basename(pdf_file), " and ", basename(png_file))
}

prim  <- fread(file.path(DIR_TAB, "TableS_PV2_primary_set_tests.csv"))
strat <- fread(file.path(DIR_TAB, "TableS_PV4_DEG_consensus_by_support.csv"))
bycl  <- fread(file.path(DIR_TAB, "TableS_PV3_DEG_by_subpopulation.csv"))
genes <- fread(file.path(DIR_TAB, "TableS_PV5_Fig5e_6e_genes.csv"))
panel <- fread(file.path(DIR_TAB, "TableS_PV10_pathway_panel_tests.csv"))
glsum <- fread(file.path(DIR_TAB, "TableS_PV11_gene_replication_summary.csv"))
auc   <- readRDS(file.path(DIR_RDS, "aucell_bulk_scores.rds"))
sets  <- readRDS(file.path(DIR_RDS, "bigu_sets.rds"))

# ------------------------------------------------------------------------------
# Figure 8a: design
# ------------------------------------------------------------------------------
n_cons <- length(sets$deg_consensus)
box <- function(xmin, xmax, ymin, ymax, fill) {
  annotate("rect", xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill, colour = "black", linewidth = 0.3)
}
txt <- function(x, y, label, size = 6.5, face = "plain", hjust = 0.5, colour = "black") {
  annotate("text", x = x, y = y, label = label, size = size * PT, fontface = face, hjust = hjust,
           family = FONT, lineheight = 0.95, colour = colour)
}
arrow_seg <- function(x, y, xend, yend) {
  annotate("segment", x = x, y = y, xend = xend, yend = yend, linewidth = 0.3,
           arrow = arrow(length = unit(1.3, "mm"), type = "closed"))
}
pa <- ggplot() + coord_cartesian(xlim = c(0, 180), ylim = c(0, 47), expand = FALSE) + theme_void(base_family = FONT) +
  theme(plot.tag = element_text(size = 9, face = "bold"), plot.margin = margin(2, 2, 2, 2, "mm")) +
  txt(33, 45, "Predictions from the Bigu data", 7, "bold") +
  txt(86, 45, "Test", 7, "bold") +
  txt(142, 45, "Independent public data", 7, "bold") +
  box(4, 62, 30, 42, "#F2F2F2") +
  txt(33, 36, sprintf("Fasting-phase DEGs (Day 7 vs Day 0)\nin 20 subpopulations; %s consensus\ngenes, each with a direction", format(n_cons, big.mark = ","))) +
  box(4, 62, 16, 28, "#F2F2F2") +
  txt(33, 22, sprintf("%d pathway panels of fasting DEGs\n(KEGG neurodegeneration pathways,\nmitochondrial core, gene programs)", length(sets$panel))) +
  box(4, 62, 2, 14, "#F2F2F2") +
  txt(33, 8, sprintf("Layer 2: scored genes, each with a\ndirection of expression change\n(%d AD and %d PD genes)", length(sets$layer2$AD), length(sets$layer2$PD))) +
  txt(86, 36, "directional gene-set test (fry);\n% concordant; single genes", 6) +
  txt(86, 22, "directional gene-set test\n(fry); % concordant", 6) +
  txt(86, 8, "directional gene-set test\n(fry); % concordant", 6) +
  arrow_seg(63, 36, 69, 36) + arrow_seg(101, 36, 107, 36) +
  arrow_seg(63, 22, 69, 22) + arrow_seg(101, 22, 107, 22) +
  arrow_seg(63, 8, 69, 8) + arrow_seg(101, 8, 107, 8) +
  box(108, 178, 24, 42, "#DCEAF5") +
  txt(143, 39, "Human PBMC, healthy volunteers", 6.5, "bold") +
  txt(143, 34, "GSE165149: 24 h fast vs baseline (n = 21, paired)") +
  txt(143, 29.5, "GSE173241: 36 h vs 12 h fast (n = 11, paired)") +
  txt(143, 26, "same tissue as Bigu", 6, colour = "grey30") +
  box(108, 178, 2, 21, "#FBE5D6") +
  txt(143, 18.2, "Mouse brain, disease models under fasting regimens", 6.5, "bold") +
  txt(143, 11.3, "GSE164461: APP/PS1 hippocampus, IF (13 vs 14)\nGSE236731: APP23 hippocampus, TRF (18 vs 19)\nGSE252872: A53T-αSyn substantia nigra, IF (3 vs 3)", 6) +
  txt(143, 4.3, "across tissues", 6, colour = "grey30") +
  labs(tag = "a")

# ------------------------------------------------------------------------------
# Figure 8b: concordance of the consensus DEGs by number of supporting subpopulations (5 datasets)
# ------------------------------------------------------------------------------
strat[, stratum := factor(stratum, levels = c("1", "2", "3-4", ">=5"))]
strat[, ds := factor(dataset, levels = DS_ORDER)]
p_cons <- prim[set == "Fasting DEGs, consensus"]
p_cons <- p_cons[match(DS_ORDER, dataset)]
stopifnot(!anyNA(p_cons$fry_p))
lab_b <- setNames(sprintf("%s: %.1f%% of %s genes, P = %s", sub(" substantia nigra", " nigra", sub(" hippocampus", "", DS_LONG[DS_ORDER])),
                          p_cons$pct_concordant, format(p_cons$n_detected, big.mark = ","), fmt_p(p_cons$fry_p)), DS_ORDER)
pb <- ggplot(strat, aes(stratum, pct_concordant, colour = ds, group = ds, shape = ds, linetype = ds)) +
  geom_hline(yintercept = 50, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_line(position = position_dodge(width = 0.45), linewidth = 0.4) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0, linewidth = 0.35, linetype = "solid", position = position_dodge(width = 0.45)) +
  geom_point(size = 1.4, position = position_dodge(width = 0.45)) +
  scale_colour_manual(values = DS_COL, labels = lab_b, name = NULL) +
  scale_shape_manual(values = DS_SHAPE, labels = lab_b, name = NULL) +
  scale_linetype_manual(values = DS_LTY, labels = lab_b, name = NULL) +
  scale_x_discrete(labels = c("1", "2", "3–4", "≥ 5")) +
  scale_y_continuous(limits = c(28, 78), breaks = seq(30, 70, 10)) +
  labs(x = "Subpopulations in which the gene is a fasting DEG", y = "Genes changing in the\npredicted direction (%)", tag = "b",
       title = "All consensus fasting-phase DEGs") +
  guides(colour = guide_legend(ncol = 1)) +
  theme_pv() + theme(legend.position = "bottom", legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
                     legend.box.margin = margin(-2, 0, 0, -8, "mm"), legend.key.width = unit(7, "mm"),
                     plot.title.position = "plot")

# ------------------------------------------------------------------------------
# Figure 8c: 15 pathway panels x 5 datasets (numbers = concordance; stars = two-sided fry P with BH adjustment)
# ------------------------------------------------------------------------------
panel[, col := factor(DS_SHORT[dataset], levels = DS_SHORT[DS_ORDER])]
panel[, set_f := factor(set, levels = rev(PANELS$panel))]
grp_lab <- c("KEGG neurodegeneration pathway" = "KEGG", "Shared mitochondrial core" = "Mito", "Neurodegeneration-related program" = "Program", "Reference" = "Ref.")
panel[, grp := factor(grp_lab[group], levels = grp_lab)]
panel[, mark := ifelse(is.na(fry_p), "", ifelse(fry_fdr < 0.05, "**", ifelse(fry_p < 0.05, "*", "")))]
panel[, cell := ifelse(is.na(pct_concordant), "", paste0(sprintf("%.0f", pct_concordant), mark))]
pc <- ggplot(panel, aes(col, set_f, fill = pct_concordant)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = cell, colour = abs(pct_concordant - 50) > 17), size = 5.5 * PT, family = FONT, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
  scale_fill_gradient2(low = "#D55E00", mid = "#F7F7F7", high = "#0072B2", midpoint = 50, limits = c(22, 78), oob = scales::squish,
                       name = "Genes changing in the\npredicted direction (%)", breaks = c(30, 50, 70),
                       guide = vector_colourbar()) +   # colour bar drawn as vectors too; the figure contains no bitmap
  scale_x_discrete(position = "top") +
  facet_grid(grp ~ ., scales = "free_y", space = "free_y") +
  labs(x = NULL, y = NULL, tag = "c", title = "Fasting-phase DEGs within the pathways named in Fig. 4") +
  theme_pv() + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(size = 6),
                     axis.text.y = element_text(size = 6), strip.text.y = element_text(size = 6, face = "plain", angle = 0, hjust = 0),
                     panel.spacing.y = unit(0.8, "mm"), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
                     legend.box.margin = margin(-2, 0, 0, 0, "mm"), legend.key.height = unit(2, "mm"), legend.key.width = unit(6, "mm"),
                     legend.title = element_text(size = 6, vjust = 1), plot.title.position = "plot")

# ------------------------------------------------------------------------------
# Figure 8d: concordance of the Layer 2 scored genes (human blood and mouse model brain)
# ------------------------------------------------------------------------------
f <- prim[question %in% c("Layer-2 genes, human PBMC", "Layer-2 genes, mouse brain")]
f[, disease := substr(set, 1, 2)]
row_lab <- DS_LONG
f[, row := paste0(row_lab[dataset], "  (", n_concordant, "/", n_detected, ")")]
ord <- DS_ORDER
f[, o := match(dataset, ord)]
setorder(f, disease, o)
f[, row := factor(row, levels = rev(unique(row)))]
f[, ptxt := paste0("P = ", fmt_p(fry_p))]
f[, facet := factor(ifelse(disease == "AD", sprintf("AD Layer-2 genes (n = %d)", n_set), sprintf("PD Layer-2 genes (n = %d)", n_set)))]
pd <- ggplot(f, aes(pct_concordant, row, colour = disease)) +
  geom_vline(xintercept = 50, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_linerange(aes(xmin = ci_low, xmax = ci_high), linewidth = 0.4) +
  geom_point(aes(shape = supported), size = 1.8, fill = "white", stroke = 0.6) +
  geom_text(aes(x = 99, label = ptxt), size = 5.5 * PT, family = FONT, colour = "black", hjust = 1) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), labels = c(`TRUE` = "predicted direction, P < 0.05", `FALSE` = "not significant"), name = NULL) +
  scale_colour_manual(values = c(AD = unname(COL["AD"]), PD = unname(COL["PD"])), guide = "none") +
  scale_x_continuous(limits = c(25, 100), breaks = seq(30, 80, 10)) +
  facet_grid(facet ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Genes changing in the direction observed in Bigu (%)", y = NULL, tag = "d",
       title = "Layer 2: direction of scored genes under fasting regimens") +
  theme_pv() + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-2, 0, 0, 0, "mm"),
                     strip.text.y = element_text(angle = 0, hjust = 0), strip.placement = "outside")

# The three rows are laid out independently (wrap_elements), so that the design panel is not squeezed by the axis widths below
fig8 <- wrap_elements(full = pa) / wrap_elements(full = (pb | pc) + plot_layout(widths = c(0.82, 1))) /
  wrap_elements(full = pd) + plot_layout(heights = c(47, 86, 52))
save_fig(fig8, "Figure_8_public_data_validation", 180, 205)

# ------------------------------------------------------------------------------
# Figure S7a: concordance of the fasting-phase DEGs of each of the 20 subpopulations in the two human datasets
# ------------------------------------------------------------------------------
bycl[, set := factor(set, levels = rev(unname(CLUSTER_NAMES)))]
bycl[, ds := ifelse(dataset == "GSE165149", "24 h fast (GSE165149)", "36 h fast (GSE173241)")]
bycl[, sig := ifelse(fry_fdr < 0.1, "FDR < 0.10", "FDR \u2265 0.10")]
sa <- ggplot(bycl, aes(pct_concordant, set, colour = dataset)) +
  geom_vline(xintercept = 50, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_linerange(aes(xmin = ci_low, xmax = ci_high), linewidth = 0.35) +
  geom_point(aes(shape = sig), size = 1.5, fill = "white", stroke = 0.5) +
  geom_text(aes(x = 72, label = n_detected), size = 5 * PT, family = FONT, colour = "black", hjust = 1) +
  scale_shape_manual(values = c("FDR < 0.10" = 16, "FDR \u2265 0.10" = 21), name = NULL) +
  scale_colour_manual(values = c(GSE165149 = unname(COL["h24"]), GSE173241 = unname(COL["h36"])), guide = "none") +
  scale_x_continuous(limits = c(35, 72.5), breaks = seq(40, 70, 10)) +
  facet_grid(. ~ ds) +
  labs(x = "Fasting DEGs changing in the predicted direction (%)", y = NULL, tag = "a") +
  theme_pv() + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

# ------------------------------------------------------------------------------
# Figure S7b: direction of the genes shown in Fig. 5e / 6e in each dataset
# ------------------------------------------------------------------------------
col_lab <- c(GSE165149 = "PBMC\n24 h", GSE173241 = "PBMC\n36 h", GSE164461 = "APP/PS1\nIF",
             GSE236731 = "APP23\nTRF", GSE252872 = "A53T\nIF")
genes[, status := ifelse(!detected, "not detected", ifelse(concordant, "same direction as in Bigu", "opposite direction"))]
genes[, status := factor(status, levels = c("same direction as in Bigu", "opposite direction", "not detected"))]
genes[, col := factor(col_lab[dataset], levels = col_lab)]
genes[, star := ifelse(detected & P.Value < 0.05, "\u2022", "")]
gene_panel <- function(dz, tag) {
  x <- genes[disease == dz]
  o <- unique(x[order(-total_weighted), .(gene_in_figure, label, bigu_direction, total_weighted)])
  x[, gene_f := factor(gene_in_figure, levels = rev(o$gene_in_figure))]
  o[, gene_f := factor(gene_in_figure, levels = rev(o$gene_in_figure))]
  o[, arrow := ifelse(bigu_direction == "up", "\u25b2", "\u25bd")]
  n_conc <- sum(o$total_weighted > 0)
  ggplot(x, aes(col, gene_f)) +
    geom_tile(aes(fill = status), colour = "white", linewidth = 0.4) +
    geom_text(aes(label = star), size = 8 * PT, family = FONT, colour = "white") +
    geom_text(data = o, aes(x = 0.25, y = gene_f, label = arrow), inherit.aes = FALSE, size = 5 * PT, family = "DejaVu Sans") +
    geom_hline(yintercept = nrow(o) - n_conc + 0.5, linewidth = 0.3) +
    scale_fill_manual(values = c("same direction as in Bigu" = unname(COL["conc"]), "opposite direction" = unname(COL["disc"]),
                                 "not detected" = unname(COL["nd"])), name = NULL, drop = FALSE) +
    scale_x_discrete(position = "top", expand = expansion(add = c(0.9, 0.1))) +
    labs(x = NULL, y = NULL, tag = tag,
         title = sprintf("%s: %d %s-concerning (top) and %d %s-protective genes", ifelse(dz == "AD", "Fig. 5e", "Fig. 6e"),
                         n_conc, dz, nrow(o) - n_conc, dz)) +
    theme_pv() + theme(axis.line = element_blank(), axis.ticks = element_blank(),
                       axis.text.y = element_text(face = "italic", size = 6), axis.text.x = element_text(size = 6),
                       legend.position = "bottom", plot.title = element_text(size = 7, face = "bold"))
}
sb <- gene_panel("AD", "b")
sc <- gene_panel("PD", "c")

# ------------------------------------------------------------------------------
# Figure S7d: single-gene level - consensus DEGs with P < 0.05 in the public data, same vs opposite direction
# ------------------------------------------------------------------------------
gl <- melt(glsum[, .(dataset, `same direction as in Bigu` = n_replicated, `opposite direction` = n_opposite_significant)],
           id.vars = "dataset", variable.name = "status", value.name = "n")
gl[, ds := factor(gsub("\n", " ", DS_SHORT[dataset]), levels = rev(gsub("\n", " ", DS_SHORT[DS_ORDER])))]
gl[, status := factor(status, levels = c("opposite direction", "same direction as in Bigu"))]
gl_lab <- glsum[, .(ds = factor(gsub("\n", " ", DS_SHORT[dataset]), levels = levels(gl$ds)), tot = n_significant,
                    lab = sprintf("%.1f%% same", pct_same_direction_among_significant))]
sd_ <- ggplot(gl, aes(n, ds, fill = status)) +
  geom_col(width = 0.65, colour = NA) +
  geom_text(data = gl_lab, aes(x = tot + 25, y = ds, label = lab), inherit.aes = FALSE, hjust = 0, size = 5.5 * PT, family = FONT) +
  scale_fill_manual(values = c("same direction as in Bigu" = unname(COL["conc"]), "opposite direction" = unname(COL["disc"])),
                    name = NULL, breaks = c("same direction as in Bigu", "opposite direction")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.28))) +
  labs(x = "Consensus fasting DEGs with P < 0.05 in the public dataset", y = NULL, tag = "d", title = "Single genes") +
  theme_pv() + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

# ------------------------------------------------------------------------------
# Figure S7e: Layer 1 - within-participant change of the GWAS gene set AUCell score (bulk human blood)
# ------------------------------------------------------------------------------
hi <- c(GSE165149 = "fast", GSE173241 = "h36")
lo <- c(GSE165149 = "baseline", GSE173241 = "h12")
dauc <- rbindlist(lapply(c("GSE165149", "GSE173241"), function(g) {
  x <- auc[dataset == g]
  w <- dcast(x[condition %in% c(hi[[g]], lo[[g]])], set + unit ~ condition, value.var = "auc")
  w[, diff := get(hi[[g]]) - get(lo[[g]])]
  w[, .(dataset = g, set, unit, diff)]
}))
dauc[, grp := factor(paste0(sub(" GWAS gene set", "", set), "\n", ifelse(dataset == "GSE165149", "24 h fast", "36 h fast")),
                     levels = c("AD\n24 h fast", "AD\n36 h fast", "PD\n24 h fast", "PD\n36 h fast"))]
q2 <- prim[question == "Layer 1, GWAS gene-set activity (bulk human PBMC)"]
stopifnot(nrow(q2) == 4)
q2[, grp := factor(paste0(sub(" GWAS gene set", "", set), "\n", ifelse(dataset == "GSE165149", "24 h fast", "36 h fast")),
                   levels = levels(dauc$grp))]
stopifnot(all(abs(dauc[, .(m = mean(diff)), by = grp][order(grp), m] - q2[order(grp), auc_mean_diff]) < 1e-12))
ymax <- max(abs(dauc$diff)) * 1000
se <- ggplot(dauc, aes(grp, diff * 1000)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_point(aes(colour = dataset), position = position_jitter(width = 0.12, height = 0, seed = 1), size = 0.9, alpha = 0.75) +
  geom_errorbar(data = q2, aes(x = grp, ymin = auc_ci_low * 1000, ymax = auc_ci_high * 1000), inherit.aes = FALSE, width = 0.18, linewidth = 0.4) +
  geom_point(data = q2, aes(x = grp, y = auc_mean_diff * 1000), inherit.aes = FALSE, shape = 23, fill = "white", size = 1.8, stroke = 0.5) +
  geom_text(data = q2, aes(x = grp, y = ymax * 1.22, label = paste0("P = ", fmt_p(auc_p))), inherit.aes = FALSE, size = 5.5 * PT, family = FONT) +
  scale_colour_manual(values = c(GSE165149 = unname(COL["h24"]), GSE173241 = unname(COL["h36"])), guide = "none") +
  scale_y_continuous(limits = c(-ymax * 1.1, ymax * 1.3)) +
  labs(x = "GWAS gene set and dataset", y = expression("Change in AUCell score (" %*% 10^-3 * ")"), tag = "e",
       title = "Layer 1: GWAS gene-set activity, fasted minus baseline") +
  theme_pv()

figS7 <- wrap_elements(full = sa) / wrap_elements(full = (sb | sc)) / wrap_elements(full = (sd_ | se)) +
  plot_layout(heights = c(1, 1.25, 0.62))
save_fig(figS7, "Figure_S7_public_data_validation_detail", 180, 245)

# ------------------------------------------------------------------------------
# For reports and slides: each panel saved separately (PNG, 300 dpi), plus a participant-level score plot
# ------------------------------------------------------------------------------
DIR_PANEL <- file.path(DIR_FIG, "panels")
if (!dir.exists(DIR_PANEL)) {
  if (!dir.create(DIR_PANEL, recursive = TRUE)) stop("Could not create directory: ", DIR_PANEL)
}
save_panel <- function(p, name, w_mm, h_mm) {
  ggsave(file.path(DIR_PANEL, paste0(name, ".png")), p, width = w_mm * MM, height = h_mm * MM, dpi = 300, type = "cairo", bg = "white")
}
save_panel(pa, "Figure_8a", 180, 47)
save_panel(pb, "Figure_8b", 95, 90)
save_panel(pc, "Figure_8c", 110, 90)
save_panel(pd, "Figure_8d", 180, 55)
save_panel(sa, "Figure_S7a", 180, 88)
save_panel(sb | sc, "Figure_S7bc", 180, 110)
save_panel(sd_, "Figure_S7d", 100, 58)
save_panel(se, "Figure_S7e", 100, 58)

# Participant level: one directional score per participant = predicted direction x own log2 change with fasting, averaged over the consensus DEGs
robu <- fread(file.path(DIR_TAB, "TableS_PV13_robustness.csv"))
sc <- readRDS(file.path(DIR_RDS, "set_scores.rds"))[set == "Fasting DEGs, consensus" & dataset %in% c("GSE165149", "GSE173241")]
ps <- rbindlist(lapply(c("GSE165149", "GSE173241"), function(g) {
  x <- sc[dataset == g & condition %in% c(hi[[g]], lo[[g]])]
  w <- dcast(x, unit ~ condition, value.var = "score")
  data.table(dataset = g, unit = w$unit, score = w[[hi[[g]]]] - w[[lo[[g]]]])
}))
ps_sum <- ps[, .(n = .N, n_pos = sum(score > 0), m = mean(score), lo95 = t.test(score)$conf.int[1], hi95 = t.test(score)$conf.int[2]), by = dataset]
chk <- merge(ps_sum, robu[set == "Fasting DEGs, consensus", .(dataset, n_participants, n_participants_positive_score)], by = "dataset")
stopifnot(nrow(chk) == 2, all(chk$n == chk$n_participants), all(chk$n_pos == chk$n_participants_positive_score))
ps[, ds := factor(ifelse(dataset == "GSE165149", "24 h fast", "36 h fast"), levels = c("24 h fast", "36 h fast"))]
ps_sum[, ds := factor(ifelse(dataset == "GSE165149", "24 h fast", "36 h fast"), levels = c("24 h fast", "36 h fast"))]
ps_sum[, lab := sprintf("%d of %d\nparticipants > 0", n_pos, n)]
ymx <- max(abs(ps$score))
pp <- ggplot(ps, aes(ds, score)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_point(aes(colour = dataset), position = position_jitter(width = 0.1, height = 0, seed = 1), size = 1.3, alpha = 0.8) +
  geom_errorbar(data = ps_sum, aes(x = ds, ymin = lo95, ymax = hi95), inherit.aes = FALSE, width = 0.12, linewidth = 0.4) +
  geom_point(data = ps_sum, aes(x = ds, y = m), inherit.aes = FALSE, shape = 23, fill = "white", size = 2, stroke = 0.5) +
  geom_text(data = ps_sum, aes(x = ds, y = ymx * 1.3, label = lab), inherit.aes = FALSE, size = 6 * PT, family = FONT, lineheight = 0.95) +
  scale_colour_manual(values = c(GSE165149 = unname(COL["h24"]), GSE173241 = unname(COL["h36"])), guide = "none") +
  scale_y_continuous(limits = c(-ymx * 1.1, ymx * 1.5)) +
  labs(x = NULL, y = "Signed score of each participant\n(predicted direction × log2 fold change)",
       title = "Consensus fasting-phase DEGs, participant level") +
  theme_pv()
save_panel(pp, "Extra_participant_scores", 95, 70)
log_msg("9 panel files written: ", DIR_PANEL)

log_msg("17_06 done")
