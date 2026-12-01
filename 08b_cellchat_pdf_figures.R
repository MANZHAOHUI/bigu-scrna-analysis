# ==============================================================================
# Bigu scRNA-seq - 08b_cellchat_pdf_figures.R
# Redraws the CellChat figures as PDF from the saved RDS objects of 08_cellchat_longitudinal.R
# (no inference is repeated); png() and ggsave() are redirected to cairo_pdf.
#
# Part A: global comparisons (minor and major clusters), platelet (Megakaryocytes) and Treg plots
# Part B: major-cluster differential networks and information flow
# Part C: signaling-role scatter plots and pathway-specific differential networks
#
# Input: 07_CellChat_Analysis/rds/ (relative to BIGU_BASE)
#   cc_D0/D7/D14/D21_minor_fixed.rds, merged_comparisons_major_cluster.rds
# ==============================================================================

library(CellChat)
library(ggplot2)
library(patchwork)
library(ComplexHeatmap)
library(igraph)
library(dplyr)

# ------------------------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------------------------
base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
rds.dir  <- file.path(base.dir, "07_CellChat_Analysis", "rds")
plot.dir <- file.path(base.dir, "07_CellChat_Analysis", "plots")
plot.target.dir <- file.path(plot.dir, "targeted")
dir.create(plot.target.dir, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# Redirect PNG output to PDF
# ==============================================================================
# 1. ggsave
original_ggsave <- ggplot2::ggsave
ggsave <- function(filename, plot = ggplot2::last_plot(), device = NULL, ...) {
  if (grepl("\\.png$", filename, ignore.case = TRUE)) {
    pdf_file <- sub("\\.png$", ".pdf", filename, ignore.case = TRUE)
    original_ggsave(filename = pdf_file, plot = plot, device = grDevices::cairo_pdf, ...)
  } else {
    original_ggsave(filename = filename, plot = plot, device = device, ...)
  }
}

# 2. base png()
original_png <- grDevices::png
png <- function(filename, width = 480, height = 480, units = "px", pointsize = 12, bg = "white", res = NA, ...) {
  if (grepl("\\.png$", filename, ignore.case = TRUE)) {
    pdf_file <- sub("\\.png$", ".pdf", filename, ignore.case = TRUE)
    
    # cairo_pdf needs inches
    res_val <- ifelse(is.na(res), 300, res)
    in_w <- width; in_h <- height
    if (units == "px") { in_w <- width / res_val; in_h <- height / res_val } 
    else if (units == "cm") { in_w <- width / 2.54; in_h <- height / 2.54 } 
    else if (units == "mm") { in_w <- width / 25.4; in_h <- height / 25.4 }
    
    grDevices::cairo_pdf(filename = pdf_file, width = in_w, height = in_h, bg = bg, onefile = FALSE, ...)
  } else {
    original_png(filename, width, height, units, pointsize, bg, res, ...)
  }
}
# ==============================================================================

cat("\n[1] Loading the saved RDS objects (inference is not repeated)...\n")
cc.D0  <- readRDS(file.path(rds.dir, "cc_D0_minor_fixed.rds"))
cc.D7  <- readRDS(file.path(rds.dir, "cc_D7_minor_fixed.rds"))
cc.D14 <- readRDS(file.path(rds.dir, "cc_D14_minor_fixed.rds"))
cc.D21 <- readRDS(file.path(rds.dir, "cc_D21_minor_fixed.rds"))

make_merged <- function(cc1, cc2, name1, name2) {
  group.union <- union(levels(cc1@idents), levels(cc2@idents))
  c1 <- liftCellChat(cc1, group.union)
  c2 <- liftCellChat(cc2, group.union)
  mergeCellChat(list(c1, c2), add.names = c(name1, name2))
}

merged.D7vD0  <- make_merged(cc.D0, cc.D7,  "Day0", "Day7")
merged.D14vD0 <- make_merged(cc.D0, cc.D14, "Day0", "Day14")
merged.D21vD0 <- make_merged(cc.D0, cc.D21, "Day0", "Day21")
merged.D21vD7 <- make_merged(cc.D7, cc.D21, "Day7", "Day21")

cat("\n[2] Loading plotting functions...\n")
# plotting functions as in 08_cellchat_longitudinal.R
netVisual_diffInteraction_fixed <- function(object, comparison = c(1, 2), measure = "count", color.use = NULL, 
                                            color.edge = c("#b2182b", "#2166ac"), title.name = NULL, 
                                            sources.use = NULL, targets.use = NULL, remove.isolate = FALSE, 
                                            top = 1, weight.scale = FALSE, vertex.weight = 20, vertex.weight.max = NULL, 
                                            vertex.size.max = 15, vertex.label.cex = 0.85, vertex.label.color.black = TRUE,
                                            edge.weight.max = NULL, edge.width.max = 8, alpha.edge = 0.6, 
                                            label.edge = FALSE, edge.label.color = "black", edge.label.cex = 0.8, 
                                            edge.curved = 0.2, shape = "circle", margin = 0.3, vertex.label.dist = 1.8, arrow.width = 1, arrow.size = 0.2) 
{
  options(warn = -1)
  obj1 <- object@net[[comparison[1]]][[measure]]
  obj2 <- object@net[[comparison[2]]][[measure]]
  net.diff <- obj2 - obj1
  if (is.null(title.name)) title.name = ifelse(measure %in% c("count", "count.merged"), "Differential number of interactions", "Differential interaction strength")
  net <- net.diff
  if (remove.isolate) {
    idx <- which(Matrix::rowSums(net) == 0 & Matrix::colSums(net) == 0)
    if(length(idx)>0){ net <- net[-idx, -idx] }
  }
  net[abs(net) < stats::quantile(abs(net), probs = 1 - top, na.rm = TRUE)] <- 0
  g <- igraph::graph_from_adjacency_matrix(net, mode = "directed", weighted = T)
  edge.start <- igraph::ends(g, es = igraph::E(g), names = FALSE)
  coords_scale <- scale(igraph::layout_in_circle(g))
  if (is.null(color.use)) color.use = scPalette(length(igraph::V(g)))
  
  formatted_labels <- gsub("[ _]", "\n", igraph::V(g)$name)
  igraph::V(g)$label <- formatted_labels
  igraph::V(g)$size <- vertex.weight/max(vertex.weight) * vertex.size.max + 5
  igraph::V(g)$color <- color.use[igraph::V(g)]
  igraph::V(g)$label.cex <- vertex.label.cex
  igraph::V(g)$label.color <- if(vertex.label.color.black) "black" else color.use[igraph::V(g)]
  
  radiant_angle <- -atan2(coords_scale[,2], coords_scale[,1])
  edge_angles <- rep(0, length(igraph::E(g)))
  self_loops <- which(edge.start[,1] == edge.start[,2])
  if (length(self_loops) > 0) edge_angles[self_loops] <- radiant_angle[edge.start[self_loops, 1]]
  igraph::E(g)$loop.angle <- edge_angles
  
  weight_val <- igraph::E(g)$weight
  igraph::E(g)$width <- 0.3 + (abs(weight_val)/max(abs(weight_val), na.rm=T)) * edge.width.max
  igraph::E(g)$color <- ifelse(weight_val > 0, color.edge[1], color.edge[2])
  igraph::E(g)$color <- grDevices::adjustcolor(igraph::E(g)$color, alpha.edge)
  
  plot(g, edge.curved = edge.curved, vertex.shape = shape, layout = coords_scale, margin = margin, vertex.label.dist = vertex.label.dist, vertex.label.degree = radiant_angle)
  title(title.name, cex.main = 1.2)
  return(invisible(g))
}

netVisual_diffInteraction_major <- function (object, measure = "count", color.edge = c("#b2182b", "#2166ac"), title.name = "Differential number of interactions", top = 1, vertex.size.max = 15, vertex.label.cex = 1, edge.width.max = 8, alpha.edge = 0.6) 
{
  options(warn = -1)
  obj1 <- object@net[[1]][[measure]]; obj2 <- object@net[[2]][[measure]]
  net <- obj2 - obj1
  net[abs(net) < stats::quantile(abs(net), probs = 1 - top, na.rm = TRUE)] <- 0
  g <- igraph::graph_from_adjacency_matrix(net, mode = "directed", weighted = T)
  edge.start <- igraph::ends(g, es = igraph::E(g), names = FALSE)
  coords <- igraph::layout_in_circle(g)
  coords_scale <- if (nrow(coords) != 1) scale(coords) else coords
  color.use = scPalette(length(igraph::V(g)))
  
  vertex.weight <- 20 
  igraph::V(g)$size <- vertex.weight/max(vertex.weight) * vertex.size.max + 5
  igraph::V(g)$color <- color.use[igraph::V(g)]; igraph::V(g)$frame.color <- color.use[igraph::V(g)]
  igraph::V(g)$label.color <- "black"; igraph::V(g)$label.cex <- vertex.label.cex
  
  loop.angle <- ifelse(coords_scale[igraph::V(g), 1] > 0, -atan(coords_scale[igraph::V(g), 2]/coords_scale[igraph::V(g), 1]) + pi, -atan(coords_scale[igraph::V(g), 2]/coords_scale[igraph::V(g), 1]))
  edge_angles <- rep(0, length(igraph::E(g)))
  self_loops <- which(edge.start[,1] == edge.start[,2])
  if (length(self_loops) > 0) edge_angles[self_loops] <- loop.angle[edge.start[self_loops, 1]]
  igraph::E(g)$loop.angle <- edge_angles
  
  weight_scale <- igraph::E(g)$weight
  edge.weight.max <- max(abs(weight_scale))
  igraph::E(g)$width <- 0.3 + abs(weight_scale)/edge.weight.max * edge.width.max
  igraph::E(g)$color <- ifelse(weight_scale > 0, color.edge[1], color.edge[2])
  igraph::E(g)$color <- grDevices::adjustcolor(igraph::E(g)$color, alpha.edge)
  igraph::E(g)$arrow.width <- 1; igraph::E(g)$arrow.size <- 0.2; igraph::E(g)$loop.shift <- -0.1
  
  plot(g, edge.curved = 0.2, vertex.shape = "circle", layout = coords_scale, margin = 0.2, vertex.label.dist = 0.5, vertex.label.degree = -pi/4)
  title(title.name, cex.main = 1)
  return(invisible(g))
}

cat("\n[3] Global comparison figures, minor_fixed (PDF)...\n")
# plotting only; the comparisons are taken from the merged objects
plot_comparisons <- function(cellchat, prefix) {
  gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "count")
  gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")
  ggsave(file.path(plot.dir, paste0(prefix, "_global_number_weight_COMBINED.png")), gg1 + gg2, width = 8, height = 4, dpi = 300)
  
  for (m in c("count", "weight")) {
    png(file.path(plot.dir, paste0(prefix, "_diff_network_", m, ".png")), width = 3000, height = 3000, res = 300)
    try({ netVisual_diffInteraction_fixed(cellchat, weight.scale = T, measure = m, top = 0.05) })
    dev.off()
    
    ht <- netVisual_heatmap(cellchat, measure = m, comparison = c(1, 2))
    png(file.path(plot.dir, paste0(prefix, "_diff_heatmap_", m, ".png")), width = 2400, height = 1800, res = 300)
    print(ht); dev.off()
  }
  
  gg_flow <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE)
  ggsave(file.path(plot.dir, paste0(prefix, "_Information_Flow.png")), gg_flow, width = 8, height = 10)
}

plot_comparisons(merged.D7vD0, "minor_fixed_D7_vs_D0")
plot_comparisons(merged.D14vD0, "minor_fixed_D14_vs_D0")
plot_comparisons(merged.D21vD0, "minor_fixed_D21_vs_D0")
plot_comparisons(merged.D21vD7, "minor_fixed_D21_vs_D7")

cat("\n[4] Global comparison figures, major_cluster (PDF)...\n")
merged_rds_path <- file.path(rds.dir, "merged_comparisons_major_cluster.rds")
if (file.exists(merged_rds_path)) {
  merged_list <- readRDS(merged_rds_path)
  for (comp_name in names(merged_list)) {
    cellchat_obj <- merged_list[[comp_name]]
    prefix <- paste0("major_cluster_", comp_name)
    
    png(file.path(plot.dir, paste0(prefix, "_diff_network_count.png")), width = 2000, height = 2000, res = 300)
    try({ netVisual_diffInteraction_major(cellchat_obj, measure = "count") })
    dev.off()
    
    ht_count <- netVisual_heatmap(cellchat_obj, measure = "count", comparison = c(1, 2))
    png(file.path(plot.dir, paste0(prefix, "_diff_heatmap_count.png")), width = 2400, height = 1800, res = 300)
    print(ht_count); dev.off()
  }
}

cat("\n[5] Platelet (Megakaryocytes) and Treg figures (PDF)...\n")
safe_chord <- function(cc, source.use, title.str, filepath) {
  png(filepath, width = 3000, height = 3000, res = 300)
  try({ netVisual_chord_gene(cc, sources.use = source.use, targets.use = NULL, lab.cex = 0.8, legend.pos.x = 20, title.name = title.str) })
  dev.off()
}

TARGET_MEG <- "Megakaryocytes"
safe_chord(cc.D0, TARGET_MEG, paste0(TARGET_MEG, " outgoing: Day0 (Baseline)"), file.path(plot.target.dir, "Megakaryocytes_chord_D0_baseline.png"))
safe_chord(cc.D7, TARGET_MEG, paste0(TARGET_MEG, " outgoing: Day7"), file.path(plot.target.dir, "Megakaryocytes_chord_D7.png"))
safe_chord(cc.D14, TARGET_MEG, paste0(TARGET_MEG, " outgoing: Day14"), file.path(plot.target.dir, "Megakaryocytes_chord_D14.png"))
safe_chord(cc.D21, TARGET_MEG, paste0(TARGET_MEG, " outgoing: Day21"), file.path(plot.target.dir, "Megakaryocytes_chord_D21.png"))

# Megakaryocytes (platelets): pathway time series
extract_meg <- function(cc, tp) {
  df <- subsetCommunication(cc, slot.name = "netP") %>% filter(source == TARGET_MEG)
  if(nrow(df)==0) return(NULL)
  df %>% group_by(pathway_name) %>% summarise(prob=sum(prob), .groups="drop") %>% mutate(timepoint=tp)
}
meg_time <- bind_rows(extract_meg(cc.D0, "Day0"), extract_meg(cc.D7, "Day7"), extract_meg(cc.D14, "Day14"), extract_meg(cc.D21, "Day21"))
if(nrow(meg_time)>0) {
  p_max <- meg_time %>% group_by(pathway_name) %>% summarise(mp=max(prob)) %>% filter(mp>=0.0005)
  meg_plot <- meg_time %>% filter(pathway_name %in% p_max$pathway_name) %>% mutate(timepoint=factor(timepoint, levels=c("Day0","Day7","Day14","Day21")))
  p_meg <- ggplot(meg_plot, aes(x=timepoint, y=prob, color=pathway_name, group=pathway_name)) + geom_line(linewidth=1) + geom_point(size=2.5) + theme_classic()
  ggsave(file.path(plot.target.dir, "Megakaryocytes_pathway_timeseries.png"), p_meg, width=9, height=5, dpi=300)
}

# Treg heatmaps
TARGET_TREG <- "CD4_C06_CTLA4"
safe_hm <- function(obj, tgt, title, filepath, is_sender=TRUE) {
  png(filepath, width = 2400, height = 1800, res = 300)
  try({
    ht <- if(is_sender) netVisual_heatmap(obj, measure="weight", comparison=c(1,2), sources.use=tgt, targets.use=NULL, title.name=title)
          else netVisual_heatmap(obj, measure="weight", comparison=c(1,2), sources.use=NULL, targets.use=tgt, title.name=title)
    print(ht)
  })
  dev.off()
}

safe_hm(merged.D7vD0, TARGET_TREG, "Treg as Source: D7 vs D0", file.path(plot.target.dir, "Treg_heatmap_sender_D7vD0.png"), TRUE)
safe_hm(merged.D21vD0, TARGET_TREG, "Treg as Source: D21 vs D0", file.path(plot.target.dir, "Treg_heatmap_sender_D21vD0.png"), TRUE)
safe_hm(merged.D7vD0, TARGET_TREG, "Treg as Target: D7 vs D0", file.path(plot.target.dir, "Treg_heatmap_receiver_D7vD0.png"), FALSE)
safe_hm(merged.D21vD0, TARGET_TREG, "Treg as Target: D21 vs D0", file.path(plot.target.dir, "Treg_heatmap_receiver_D21vD0.png"), FALSE)

# Treg pathway time series
extract_treg <- function(cc, tp, type="incoming") {
  df <- subsetCommunication(cc, slot.name = "netP")
  df <- if(type=="incoming") filter(df, target==TARGET_TREG) else filter(df, source==TARGET_TREG)
  if(nrow(df)==0) return(NULL)
  df %>% group_by(pathway_name) %>% summarise(prob=sum(prob), .groups="drop") %>% mutate(timepoint=tp, direction=type)
}
treg_all <- bind_rows(
  extract_treg(cc.D0,"Day0","incoming"), extract_treg(cc.D7,"Day7","incoming"), extract_treg(cc.D14,"Day14","incoming"), extract_treg(cc.D21,"Day21","incoming"),
  extract_treg(cc.D0,"Day0","outgoing"), extract_treg(cc.D7,"Day7","outgoing"), extract_treg(cc.D14,"Day14","outgoing"), extract_treg(cc.D21,"Day21","outgoing")
)
if(nrow(treg_all)>0) {
  kp <- treg_all %>% group_by(pathway_name, direction) %>% summarise(mp=max(prob), .groups="drop") %>% filter(mp>=0.0002)
  tplot <- treg_all %>% filter(paste(pathway_name,direction) %in% paste(kp$pathway_name,kp$direction)) %>% mutate(timepoint=factor(timepoint, levels=c("Day0","Day7","Day14","Day21")))
  p_trg <- ggplot(tplot, aes(x=timepoint, y=prob, color=pathway_name, group=pathway_name)) + geom_line(linewidth=0.9) + geom_point(size=2.2) + facet_wrap(~direction, scales="free_y") + theme_classic()
  ggsave(file.path(plot.target.dir, "Treg_pathway_timeseries.png"), p_trg, width=12, height=5, dpi=300)
}

cat("\n====================================================================\n")
cat("SUCCESS! All PDF figures written from the saved objects.\n")
cat("====================================================================\n")

# ==============================================================================
# Part B - major-cluster differential networks
# Replaces the CellChat network function, which fails with an igraph edge-attribute length error
# Output: PDF of all major-cluster comparisons (count, weight, information flow)
# ==============================================================================

library(CellChat)
library(ggplot2)
library(igraph)

base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
rds.dir  <- file.path(base.dir, "07_CellChat_Analysis", "rds")
plot.dir <- file.path(base.dir, "07_CellChat_Analysis", "plots")

# ------------------------------------------------------------------------------
# 1. Redirect PNG output to PDF
# ------------------------------------------------------------------------------
original_ggsave <- ggplot2::ggsave
ggsave <- function(filename, plot = ggplot2::last_plot(), device = NULL, ...) {
  pdf_file <- sub("\\.png$", ".pdf", filename, ignore.case = TRUE)
  original_ggsave(filename = pdf_file, plot = plot, device = grDevices::cairo_pdf, ...)
}

original_png <- grDevices::png
png <- function(filename, width = 2100, height = 2100, res = 300, ...) {
  pdf_file <- sub("\\.png$", ".pdf", filename, ignore.case = TRUE)
  grDevices::cairo_pdf(filename = pdf_file, width = 7, height = 7, ...)
}

# ------------------------------------------------------------------------------
# 2. Differential network drawn directly from the matrices
# ------------------------------------------------------------------------------
netVisual_diff_BUG_FREE <- function(object, measure = "count", title.name = "") {
  # difference of the two matrices
  m1 <- object@net[[1]][[measure]]
  m2 <- object@net[[2]][[measure]]
  net_diff <- m2 - m1
  
  # remove tiny floating-point differences so that igraph draws no spurious edges
  net_diff[abs(net_diff) < 1e-6] <- 0
  
  # network from the cleaned matrix
  g <- igraph::graph_from_adjacency_matrix(net_diff, mode = "directed", weighted = TRUE)
  
  if (length(igraph::E(g)) == 0) {
    plot.new()
    text(0.5, 0.5, paste("No significant differential", measure, "edges"), cex = 1.2)
    title(title.name)
    return(invisible(g))
  }
  
  # vertex coordinates and colors
  coords <- igraph::layout_in_circle(g)
  coords_scale <- if (nrow(coords) != 1) scale(coords) else coords
  color.use <- scPalette(length(igraph::V(g)))
  
  igraph::V(g)$size <- 18
  igraph::V(g)$color <- color.use
  igraph::V(g)$frame.color <- color.use
  igraph::V(g)$label.color <- "black"
  igraph::V(g)$label.cex <- 1.1
  
  # edge attributes bound to the edges of the graph (avoids the attribute length error)
  edge.start <- igraph::ends(g, es = igraph::E(g), names = FALSE)
  weight_scale <- igraph::E(g)$weight
  edge.weight.max <- max(abs(weight_scale))
  if (edge.weight.max == 0) edge.weight.max <- 1
  
  igraph::E(g)$width <- 0.5 + (abs(weight_scale) / edge.weight.max) * 6
  igraph::E(g)$color <- ifelse(weight_scale > 0, "#b2182b", "#2166ac") # increase red, decrease blue
  igraph::E(g)$color <- grDevices::adjustcolor(igraph::E(g)$color, 0.7)
  igraph::E(g)$arrow.width <- 1.2
  igraph::E(g)$arrow.size <- 0.3
  
  # self-loop angles
  loop.angle <- ifelse(coords_scale[igraph::V(g), 1] > 0, 
                       -atan(coords_scale[igraph::V(g), 2] / coords_scale[igraph::V(g), 1]) + pi, 
                       -atan(coords_scale[igraph::V(g), 2] / coords_scale[igraph::V(g), 1]))
  edge_angles <- rep(0, length(igraph::E(g)))
  self_loops <- which(edge.start[,1] == edge.start[,2])
  if (length(self_loops) > 0) edge_angles[self_loops] <- loop.angle[edge.start[self_loops, 1]]
  igraph::E(g)$loop.angle <- edge_angles
  
  # plot
  plot(g, edge.curved = 0.15, vertex.shape = "circle", layout = coords_scale, 
       margin = 0.2, vertex.label.dist = 1.8, vertex.label.degree = -pi/4)
  title(title.name, cex.main = 1.2)
  return(invisible(g))
}

# ------------------------------------------------------------------------------
# 3. Figures
# ------------------------------------------------------------------------------
cat("\n[Start] Drawing major-cluster PDFs...\n")

merged_rds_path <- file.path(rds.dir, "merged_comparisons_major_cluster.rds")
merged_list <- readRDS(merged_rds_path)

for (comp_name in names(merged_list)) {
  cat(">>> Drawing:", comp_name, "\n")
  cellchat_obj <- merged_list[[comp_name]]
  prefix <- paste0("major_cluster_", comp_name)
  
  # 1. weight network
  png(file.path(plot.dir, paste0(prefix, "_diff_network_weight.png")))
  netVisual_diff_BUG_FREE(cellchat_obj, measure = "weight", title.name = paste("Differential Weight -", comp_name))
  dev.off()
  
  # 2. count network
  png(file.path(plot.dir, paste0(prefix, "_diff_network_count.png")))
  netVisual_diff_BUG_FREE(cellchat_obj, measure = "count", title.name = paste("Differential Count -", comp_name))
  dev.off()
  
  # 3. information flow
  gg_flow <- rankNet(cellchat_obj, mode = "comparison", stacked = T, do.stat = TRUE)
  pdf_flow <- file.path(plot.dir, paste0(prefix, "_Information_Flow.pdf"))
  ggplot2::ggsave(pdf_flow, gg_flow, width = 8, height = 7, device = grDevices::cairo_pdf)
}

cat("\n[Done] Major-cluster differential networks written as PDF.\n")

# ==============================================================================
# Part C - signaling-role scatter plots and pathway-specific differential networks
# Computed directly from the communication matrices of the CellChat objects
# Output: 2D scatter plots and pathway networks (PDF)
# ==============================================================================

library(CellChat)
library(ggplot2)
library(igraph)
library(ggrepel)

base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
rds.dir  <- file.path(base.dir, "07_CellChat_Analysis", "rds")
plot.dir <- file.path(base.dir, "07_CellChat_Analysis", "plots")

# Redirect PNG output to PDF
original_ggsave <- ggplot2::ggsave
ggsave <- function(filename, plot = ggplot2::last_plot(), device = NULL, ...) {
  pdf_file <- sub("\\.png$", ".pdf", filename, ignore.case = TRUE)
  original_ggsave(filename = pdf_file, plot = plot, device = grDevices::cairo_pdf, ...)
}
original_png <- grDevices::png
png <- function(filename, width = 2100, height = 2100, res = 300, ...) {
  pdf_file <- sub("\\.png$", ".pdf", filename, ignore.case = TRUE)
  grDevices::cairo_pdf(filename = pdf_file, width = 7, height = 7, ...)
}

cat("\n[1] Loading the merged objects...\n")
cc.D0  <- readRDS(file.path(rds.dir, "cc_D0_minor_fixed.rds"))
cc.D7  <- readRDS(file.path(rds.dir, "cc_D7_minor_fixed.rds"))
cc.D14 <- readRDS(file.path(rds.dir, "cc_D14_minor_fixed.rds"))
cc.D21 <- readRDS(file.path(rds.dir, "cc_D21_minor_fixed.rds"))

make_merged <- function(cc1, cc2, name1, name2) {
  group.union <- union(levels(cc1@idents), levels(cc2@idents))
  c1 <- liftCellChat(cc1, group.union)
  c2 <- liftCellChat(cc2, group.union)
  mergeCellChat(list(c1, c2), add.names = c(name1, name2))
}
merged.D7vD0  <- make_merged(cc.D0, cc.D7,  "Day0", "Day7")
merged.D14vD0 <- make_merged(cc.D0, cc.D14, "Day0", "Day14")
merged.D21vD0 <- make_merged(cc.D0, cc.D21, "Day0", "Day21")


# ------------------------------------------------------------------------------
# [2] 2D signaling-role scatter plots (outgoing vs incoming strength)
# ------------------------------------------------------------------------------
cat("\n[2] Signaling-role scatter plots from the weight matrices...\n")

plot_custom_scatter <- function(cc1, cc2, name1, name2) {
  # row and column sums of the weight matrix
  get_roles <- function(cc, ds_name) {
    mat <- cc@net$weight
    if(is.null(mat)) mat <- cc@net$prob
    data.frame(
      Cluster = rownames(mat),
      Outgoing = rowSums(mat),
      Incoming = colSums(mat),
      Dataset = ds_name,
      stringsAsFactors = FALSE
    )
  }
  
  df1 <- get_roles(cc1, name1)
  df2 <- get_roles(cc2, name2)
  df_all <- rbind(df1, df2)
  
  # clusters present at both time points, for the arrows
  df_wide <- merge(df1, df2, by = "Cluster", suffixes = c(".1", ".2"))
  
  p <- ggplot() +
    # arrows
    geom_segment(data = df_wide, 
                 aes(x = Outgoing.1, y = Incoming.1, xend = Outgoing.2, yend = Incoming.2),
                 arrow = arrow(length = unit(0.1, "inches")), color = "gray60", size = 0.5) +
    # cluster points
    geom_point(data = df_all, 
               aes(x = Outgoing, y = Incoming, color = Dataset, shape = Dataset), size = 4) +
    # labels at the end point
    geom_text_repel(data = df2, aes(x = Outgoing, y = Incoming, label = Cluster), 
                    size = 3.5, fontface = "bold", max.overlaps = 20) +
    theme_classic(base_size = 14) +
    labs(title = paste(name1, "vs", name2, "- Signaling Role Shift"),
         x = "Outgoing Interaction Strength", y = "Incoming Interaction Strength") +
    scale_color_manual(values = c("#1f78b4", "#e31a1c"))
  
  save_name <- paste0("Minor_fixed_2D_Signaling_Role_Scatter_", name2, "v", name1, ".png")
  ggsave(file.path(plot.dir, save_name), p, width = 10, height = 7, dpi = 300)
}

# Role shift for the three phases
plot_custom_scatter(cc.D0, cc.D7,  "Day0", "Day7")
plot_custom_scatter(cc.D0, cc.D14, "Day0", "Day14")
plot_custom_scatter(cc.D0, cc.D21, "Day0", "Day21")


# ------------------------------------------------------------------------------
# [3] Pathway-specific differential networks
# ------------------------------------------------------------------------------
cat("\n[3] Pathway-specific differential networks...\n")

plot_custom_pathway_diff <- function(merged_obj, pw_name, comp_str) {
  # index of the pathway in each dataset of the merged object
  idx1 <- which(merged_obj@netP[[1]]$pathways == pw_name)
  idx2 <- which(merged_obj@netP[[2]]$pathways == pw_name)
  
  # empty matrix for time points at which the pathway is absent
  base_dim <- nrow(merged_obj@netP[[1]]$prob)
  mat_base <- matrix(0, nrow = base_dim, ncol = base_dim)
  
  # use only the first two dimension names of the 3D array (sender and receiver)
  dn <- dimnames(merged_obj@netP[[1]]$prob)
  dimnames(mat_base) <- list(dn[[1]], dn[[2]])
  
  m1 <- mat_base; m2 <- mat_base
  if(length(idx1) > 0) m1 <- merged_obj@netP[[1]]$prob[, , idx1]
  if(length(idx2) > 0) m2 <- merged_obj@netP[[2]]$prob[, , idx2]
  
  # difference of the two time points
  net_diff <- m2 - m1
  net_diff[abs(net_diff) < 1e-5] <- 0 # remove tiny floating-point differences
  
  file_path <- file.path(plot.dir, paste0("Pathway_Specific_", pw_name, "_diff_network_", comp_str, ".png"))
  png(file_path)
  
  # all zero: the pathway does not change or is absent
  if (sum(abs(net_diff)) == 0) {
    plot.new()
    text(0.5, 0.5, paste("No differential edges for", pw_name, "\nin", comp_str), cex = 1.2)
    title(paste(pw_name, "Signaling:", comp_str))
    dev.off()
    cat("  >> Note: pathway", pw_name, "unchanged in", comp_str, "- placeholder written.\n")
    return(invisible())
  }
  
  # network from the difference matrix
  g <- graph_from_adjacency_matrix(net_diff, mode = "directed", weighted = TRUE)
  
  # vertex coordinates and colors
  coords <- layout_in_circle(g)
  coords_scale <- if (nrow(coords) != 1) scale(coords) else coords
  color.use <- scPalette(length(V(g)))
  
  V(g)$size <- 15
  V(g)$color <- color.use; V(g)$frame.color <- color.use
  V(g)$label.color <- "black"; V(g)$label.cex <- 0.9
  
  # edge attributes
  edge.start <- ends(g, es = E(g), names = FALSE)
  max_weight <- max(abs(E(g)$weight))
  if (max_weight == 0) max_weight <- 1
  
  E(g)$width <- 0.5 + (abs(E(g)$weight) / max_weight) * 6
  E(g)$color <- ifelse(E(g)$weight > 0, adjustcolor("#b2182b", 0.7), adjustcolor("#2166ac", 0.7))
  E(g)$arrow.width <- 1; E(g)$arrow.size <- 0.3
  
  # self-loop angles
  loop.angle <- ifelse(coords_scale[V(g), 1] > 0, 
                       -atan(coords_scale[V(g), 2] / coords_scale[V(g), 1]) + pi, 
                       -atan(coords_scale[V(g), 2] / coords_scale[V(g), 1]))
  edge_angles <- rep(0, length(E(g)))
  self_loops <- which(edge.start[,1] == edge.start[,2])
  if (length(self_loops) > 0) edge_angles[self_loops] <- loop.angle[edge.start[self_loops, 1]]
  E(g)$loop.angle <- edge_angles
  
  # plot
  plot(g, edge.curved = 0.15, vertex.shape = "circle", layout = coords_scale, 
       margin = 0.2, vertex.label.dist = 1.5, vertex.label.degree = -pi/4)
  title(paste(pw_name, "Signaling:", comp_str), cex.main = 1.5)
  dev.off()
  
  cat("  >> Pathway written:", pw_name, "in", comp_str, "\n")
}

# Selected pathways
plot_custom_pathway_diff(merged.D21vD0, "MHC-I", "D21_vs_D0")
plot_custom_pathway_diff(merged.D7vD0,  "MHC-II", "D7_vs_D0")
plot_custom_pathway_diff(merged.D7vD0,  "BTLA", "D7_vs_D0")
plot_custom_pathway_diff(merged.D7vD0,  "GALECTIN", "D7_vs_D0")

cat("\n====================================================================\n")
cat("All CellChat PDF figures written to the plots folder.\n")
cat("====================================================================\n")

# Remove the ggsave()/png() redirections defined above, so that scripts run later in the
# same R session use ggplot2::ggsave and grDevices::png again
rm(list = intersect(c("ggsave", "png", "original_ggsave", "original_png"), ls()))
