# ==============================================================================
# 18_figure_S5_WE_framework.R
# Figure S5: flow chart of the dual-layer weighted evidence (WE) framework, vector PDF + 600 dpi PNG.
#
# Each step follows the Methods section "A dual-layer weighted evidence framework ..." of the manuscript:
#   Layer 1  single-cell AUCell scores; per cluster AUCell score ~ time point + participant (primary model,
#            cells as observations; mixed model as secondary analysis); weighted beta = estimate x min(-log10 FDR, 10),
#            only comparisons with FDR < 0.05 scored; reliable cluster = at least 10 cells in every participant x time point sample;
#            NET = sum over reliable clusters; two-sided sign-flip permutation test, 10,000 permutations
#   Layer 2  persistent genes (same direction at Day 7 and Day 21 vs Day 0, nominal P < 0.05); direction sign assigned by rules;
#            weighted score = sign x mean|beta| x log2(n_reliable_clusters + 1);
#            NET = sum over all scored genes (AD 83, PD 74); permutation test and leave-one-gene-out
# No data are read and nothing is computed; the numbers in the figure (453, 359, 83, 74, 10,000) are those of the manuscript.
#
# Usage (Windows RStudio): source this file, or Rscript 18_figure_S5_WE_framework.R
#   Output directory: <BIGU_BASE>/paper; set the environment variable BIGU_BASE before running (see README).
# Packages: grid (base R)
# ==============================================================================

library(grid)

BASE_DIR <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(BASE_DIR) || !dir.exists(BASE_DIR)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
OUT_DIR <- file.path(BASE_DIR, "paper")
if (!dir.exists(OUT_DIR)) {
  ok <- dir.create(OUT_DIR, recursive = TRUE)
  if (!ok) stop("Could not create directory: ", OUT_DIR)
}
if (!capabilities("cairo")) stop("This R installation does not support cairo; vector PDFs with Greek letters cannot be written")

FONT <- if (.Platform$OS.type == "windows") "Arial" else "Liberation Sans"
W_MM <- 180
H_MM <- 145

COL_L1 <- "#0072B2"      # Layer 1
COL_L2 <- "#D55E00"      # Layer 2
COL_IN <- "#4D4D4D"      # input
FILL_L1 <- "#E8F1F8"
FILL_L2 <- "#FBEDE3"
FILL_IN <- "#F2F2F2"

# All coordinates in millimetres, origin at the bottom left
box <- function(x, y, w, h, fill, border, lwd = 0.6) {
  grid.roundrect(x = unit(x, "mm"), y = unit(y, "mm"), width = unit(w, "mm"), height = unit(h, "mm"),
                 just = c("left", "bottom"), r = unit(1.2, "mm"),
                 gp = gpar(fill = fill, col = border, lwd = lwd))
}
txt <- function(label, x, y, size = 6.5, face = "plain", col = "black", just = c("left", "top"), lineheight = 1.05) {
  grid.text(label, x = unit(x, "mm"), y = unit(y, "mm"), just = just,
            gp = gpar(fontsize = size, fontface = face, col = col, fontfamily = FONT, lineheight = lineheight))
}
arrow_down <- function(x, y_from, y_to, col) {
  grid.segments(x0 = unit(x, "mm"), y0 = unit(y_from, "mm"), x1 = unit(x, "mm"), y1 = unit(y_to, "mm"),
                gp = gpar(col = col, lwd = 0.8, fill = col),
                arrow = arrow(length = unit(1.3, "mm"), type = "closed", angle = 25))
}
# One step box: numbered circle on the left, two to three lines of text on the right
step_box <- function(x, y_top, w, h, n, title, body, col, fill) {
  box(x, y_top - h, w, h, fill = "white", border = col, lwd = 0.5)
  grid.circle(x = unit(x + 4.2, "mm"), y = unit(y_top - h / 2, "mm"), r = unit(2.3, "mm"),
              gp = gpar(fill = col, col = NA))
  txt(as.character(n), x + 4.2, y_top - h / 2, size = 6.5, face = "bold", col = "white", just = c("centre", "centre"))
  txt(title, x + 8.6, y_top - 1.6, size = 6.5, face = "bold")
  txt(body, x + 8.6, y_top - 4.9, size = 6)
}

draw_figure <- function() {
  grid.newpage()
  pushViewport(viewport(width = unit(W_MM, "mm"), height = unit(H_MM, "mm")))

  # ---- Input ----------------------------------------------------------------
  in_h <- 17; in_top <- H_MM - 2; col_w <- 86; x1 <- 2; x2 <- 92
  box(x1, in_top - in_h, col_w, in_h, FILL_IN, COL_IN)
  txt("GWAS-linked gene sets", x1 + 3, in_top - 2, size = 7.5, face = "bold")
  txt(paste0("AD: Bellenguez et al., 2022; PD: Nalls et al., 2019\n",
             "Mapped to genes and filtered for detectable expression in PBMCs\n",
             "453 AD genes and 359 PD genes"), x1 + 3, in_top - 6, size = 6)
  box(x2, in_top - in_h, col_w, in_h, FILL_IN, COL_IN)
  txt("Single-cell transcriptomes of PBMCs", x2 + 3, in_top - 2, size = 7.5, face = "bold")
  txt(paste0("3 participants \u00d7 4 time points (Day 0, 7, 14 and 21)\n",
             "20 refined immune cell subpopulations\n",
             "Bigu: 7 days of fasting, 7 days of refeeding, 7 days of recovery"), x2 + 3, in_top - 6, size = 6)

  # ---- The two layers --------------------------------------------------------
  lay_top <- in_top - in_h - 5
  head_h <- 11; step_h <- c(9.5, 14, 14, 11.5, 11.5); gap <- 3.2; out_h <- 12.5
  lay_h <- head_h + sum(step_h) + gap * length(step_h) + out_h + 3
  arrow_down(x1 + col_w / 2, in_top - in_h, lay_top + 0.3, COL_IN)
  arrow_down(x2 + col_w / 2, in_top - in_h, lay_top + 0.3, COL_IN)

  layer <- function(x, col, fill, head, sub, steps, out_title, out_body) {
    box(x, lay_top - lay_h, col_w, lay_h, fill, col)
    txt(head, x + 3, lay_top - 2, size = 8, face = "bold", col = col)
    txt(sub, x + 3, lay_top - 6.3, size = 6.2, face = "italic")
    y <- lay_top - head_h
    for (i in seq_along(steps)) {
      step_box(x + 3, y, col_w - 6, step_h[i], i, steps[[i]][1], steps[[i]][2], col, fill)
      y_next <- y - step_h[i] - gap
      arrow_down(x + col_w / 2, y - step_h[i], y_next + 0.2, col)
      y <- y_next
    }
    box(x + 3, y - out_h, col_w - 6, out_h, col, col)
    txt(out_title, x + 6, y - 2, size = 6.8, face = "bold", col = "white")
    txt(out_body, x + 6, y - 5.6, size = 6, col = "white")
  }

  layer(x1, COL_L1, FILL_L1,
        "Layer 1  |  Subpopulation level",
        "Gene-set activity; neutral with respect to disease direction",
        list(c("Gene-set activity in single cells",
               "AUCell score of each gene set in every cell"),
             c("Linear model for each subpopulation",
               paste0("AUCell score ~ time point + participant, fitted to single cells\n",
                      "(participant as a fixed blocking factor)\n",
                      "Secondary analysis: mixed model, participant as random effect")),
             c("Weighted evidence score",
               paste0("estimate \u00d7 min(\u2212log10 FDR, 10)\n",
                      "for Day 7, Day 14 and Day 21 versus Day 0\n",
                      "Only comparisons with FDR < 0.05 are scored")),
             c("Reliability filter",
               paste0("Reliable subpopulation: at least 10 cells in every\n",
                      "participant-by-time-point sample")),
             c("NET score and permutation test",
               paste0("Sum over reliable subpopulations\n",
                      "Two-sided sign-flipping permutation test (10,000 times)"))),
        "Was gene-set activity modulated by the intervention?",
        "No disease direction is assigned at this layer\nP values reflect cell-level, not participant-level, replication")

  layer(x2, COL_L2, FILL_L2,
        "Layer 2  |  Gene level",
        "Rule-based direction of single genes; exploratory",
        list(c("Differential expression of gene-set members",
               "Each gene tested in each subpopulation, versus Day 0"),
             c("Persistent genes",
               paste0("Change in the same direction with nominal P < 0.05\n",
                      "at both Day 7 and Day 21 versus Day 0\n",
                      "Only persistent genes are scored")),
             c("Direction sign assigned by rule",
               paste0("From the direction of change and the curated role or\n",
                      "functional category of the gene: +1 concerning, \u22121 protective\n",
                      "Genes without an assigned direction are not scored")),
             c("Weighted directional score",
               paste0("sign \u00d7 mean|\u03b2| \u00d7 log2(n reliable subpopulations + 1)\n",
                      "summed over subpopulations for each gene")),
             c("NET score and robustness",
               paste0("Sum over scored genes (83 for AD, 74 for PD)\n",
                      "Sign-flipping permutation test; leave-one-gene-out"))),
        "Do the scored genes lean protective or concerning?",
        "Labels follow the rules and are not evidence of causal effects\nReported as directional, exploratory evidence")

  # ---- Footnote ---------------------------------------------------------------
  foot_top <- lay_top - lay_h - 3
  box(x1, foot_top - 11.5, W_MM - 4, 11.5, "white", COL_IN, lwd = 0.5)
  txt(paste0("Participant-level (pseudobulk) mean AUCell scores are used to display trajectories and to examine consistency across participants, ",
             "not for testing.\n",
             "The direction of the fasting-phase expression changes, including that of the layer-2 scored genes, was examined in public fasting ",
             "datasets (Fig. 8)."),
      x1 + 3, foot_top - 2, size = 6)
  popViewport()
}

pdf_file <- file.path(OUT_DIR, "Figure_S5_WE_framework.pdf")
png_file <- file.path(OUT_DIR, "Figure_S5_WE_framework.png")
grDevices::cairo_pdf(pdf_file, width = W_MM / 25.4, height = H_MM / 25.4, family = FONT)
draw_figure()
invisible(dev.off())
grDevices::png(png_file, width = W_MM, height = H_MM, units = "mm", res = 600, type = "cairo", family = FONT)
draw_figure()
invisible(dev.off())
message("Written: ", pdf_file, " and ", png_file)
