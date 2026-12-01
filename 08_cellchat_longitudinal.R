# ==============================================================================
# Bigu scRNA-seq - 08_cellchat_longitudinal.R
# 
# Aim: cell-cell communication (CCC) analysis for the four time points (Day 0, 7, 14, 21)
# Strategy:
#   1. Pooling: cells of the same time point are pooled across participants (n = 3).
#   2. Database: CellChatDB.human restricted to Secreted Signaling + Cell-Cell Contact
#      (ECM-Receptor excluded for PBMC). Communications with fewer than 10 cells per group are removed
#      (filterCommunication(min.cells = 10)).
#   3. Outputs: differential networks, information flow, CSV tables.
#
# Run sections 3-4 twice, once with group.use <- "major_cluster" and once with
# group.use <- "minor_fixed" (see section 3).
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. Environment and memory settings
# ------------------------------------------------------------------------------
# Allow global objects of up to 50 GB (adjust to the available memory)
options(future.globals.maxSize = 50 * 1024^3)
options(stringsAsFactors = FALSE)
# CellChat 1.6.1 (GitHub repository sqjin/CellChat; CellChat 2 at jinworks/CellChat was not used) is required, together with
# BiocNeighbors and ComplexHeatmap. Example installation:
#   BiocManager::install(c("BiocNeighbors", "ComplexHeatmap"))
#   remotes::install_github("sqjin/CellChat")

library(Seurat)
library(CellChat)
library(patchwork)
library(ggplot2)
library(dplyr)
library(future)

# Number of parallel workers (2-4 on a PC, more on a server)
plan("multisession", workers = 4) 

base.dir <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
in.rds   <- file.path(base.dir, "rename.rds")
out.dir  <- file.path(base.dir, "07_CellChat_Analysis")
dir.create(file.path(out.dir, "rds"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out.dir, "plots"), showWarnings = FALSE)
dir.create(file.path(out.dir, "csv_for_metascape"), showWarnings = FALSE)

# ==============================================================================
# 1. Load data and set up CellChatDB (minor cluster names cleaned as in the AUCell scripts)
# ==============================================================================
cat("\n[1] Loading Data & Setting up Database...\n")
obj <- readRDS(in.rds)

# CellChatDB used here: Secreted Signaling + Cell-Cell Contact (ECM-Receptor excluded)
CellChatDB <- CellChatDB.human
CellChatDB.use <- subsetDB(CellChatDB, search = c("Secreted Signaling", "Cell-Cell Contact"))

meta <- obj@meta.data
counts <- obj[["RNA"]]$data

# ------------------------------------------------------------------------------
# Find the time point column by scanning the metadata for "Day0"
# ------------------------------------------------------------------------------
tp_col_found <- NULL
for (col in colnames(meta)) {
  if (is.character(meta[[col]]) || is.factor(meta[[col]])) {
    if (any(grepl("day0", as.character(meta[[col]]), ignore.case = TRUE))) {
      tp_col_found <- col
      break
    }
  }
}
if (!is.null(tp_col_found)) {
  meta$timepoint <- gsub("_.*", "", as.character(meta[[tp_col_found]]))
  meta$timepoint <- sub("(?i)day", "Day", meta$timepoint)
}

# ------------------------------------------------------------------------------
# Clean the minor cluster names so that they match the AUCell results
# ------------------------------------------------------------------------------
cat("\n=> Cleaning minor cluster names...\n")

# Remove the numeric prefix and the suffix after "|" (e.g. '3.NK_C01_KLRC2|NK' -> 'NK_C01_KLRC2').
# In the deposited object (annotation of 2026-11-30) every label is unique.
meta$minor_fixed <- meta$minor_cluster %>%
  as.character() %>%
  gsub("^[0-9]+\\.", "", .) %>%  # remove prefix
  gsub("\\|.*", "", .)           # remove suffix

chk <- unique(data.frame(num  = as.integer(gsub("^([0-9]+)\\..*", "\\1", as.character(meta$minor_cluster))),
                         name = meta$minor_fixed))
if (anyDuplicated(chk$name) > 0) {
  stop("Duplicated cluster names after stripping the prefixes - this object is not the 2026-11-30 annotation (see README).")
}
cat("\nCluster name mapping:\n")
print(chk[order(chk$num), ], row.names = FALSE)

meta$minor_fixed <- as.factor(meta$minor_fixed)
# ------------------------------------------------------------------------------
# Cell barcodes per time point; free memory
# ------------------------------------------------------------------------------
cells.D0  <- rownames(meta[meta$timepoint == "Day0", ])
cells.D7  <- rownames(meta[meta$timepoint == "Day7", ])
cells.D14 <- rownames(meta[meta$timepoint == "Day14", ])
cells.D21 <- rownames(meta[meta$timepoint == "Day21", ])

cat(sprintf("\n=> Cells: Day0 (%d) | Day7 (%d) | Day14 (%d) | Day21 (%d)\n",
            length(cells.D0), length(cells.D7), length(cells.D14), length(cells.D21)))

rm(obj); gc()

# ------------------------------------------------------------------------------
# 2. Build and run a CellChat object for one time point
# ------------------------------------------------------------------------------
run_cellchat_single_timepoint <- function(cell_barcodes, data.matrix, metadata, group_col, timepoint_name) {
  cat(sprintf("\n--- Processing %s for %s ---\n", timepoint_name, group_col))
  
  # subset
  sub.counts <- data.matrix[, cell_barcodes]
  sub.meta   <- metadata[cell_barcodes, ]
  
  # create object
  cc <- createCellChat(object = sub.counts, meta = sub.meta, group.by = group_col)
  cc@DB <- CellChatDB.use
  
  # preprocessing
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  
  # infer the communication network
  # QC: remove communications of groups with fewer than 10 cells at this time point
  cc <- computeCommunProb(cc, type = "triMean", population.size = TRUE)
  cc <- filterCommunication(cc, min.cells = 10) 
  
  # pathway-level communication
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  
  return(cc)
}

# ------------------------------------------------------------------------------
# 3. Inference per time point
#    Run once with group.use <- "major_cluster" and once with group.use <- "minor_fixed".
# ------------------------------------------------------------------------------
cat("\n[2] Running Inference for Individual Timepoints (Major Clusters)...\n")
# group used for the inference
#group.use <- "major_cluster" 
group.use <- "minor_fixed"
# Day 0:
options(future.globals.maxSize = 50 * 1024^3)
cc.D0  <- run_cellchat_single_timepoint(cells.D0, counts, meta, group.use, "Day0")
saveRDS(cc.D0, file.path(out.dir, "rds", paste0("cc_D0_", group.use, ".rds"))); gc()

# Day 7, Day 14, Day 21:
cc.D7  <- run_cellchat_single_timepoint(cells.D7, counts, meta, group.use, "Day7")
saveRDS(cc.D7, file.path(out.dir, "rds", paste0("cc_D7_", group.use, ".rds"))); gc()

cc.D14 <- run_cellchat_single_timepoint(cells.D14, counts, meta, group.use, "Day14")
saveRDS(cc.D14, file.path(out.dir, "rds", paste0("cc_D14_", group.use, ".rds"))); gc()

cc.D21 <- run_cellchat_single_timepoint(cells.D21, counts, meta, group.use, "Day21")
saveRDS(cc.D21, file.path(out.dir, "rds", paste0("cc_D21_", group.use, ".rds"))); gc()

# remove the large counts matrix to free memory
rm(counts); gc()

# ==============================================================================
# 4. Comparative analysis of the time points
# ==============================================================================
cat("\n[3] Merging Objects and Performing Comparative Analysis...\n")

# ------------------------------------------------------------------------------
# Differential network plot (multi-line node labels, labels oriented radially)
# ------------------------------------------------------------------------------
netVisual_diffInteraction_fixed <- function (object, comparison = c(1, 2), measure = c("count", 
                                                                                       "weight", "count.merged", "weight.merged"), color.use = NULL, 
                                             color.edge = c("#b2182b", "#2166ac"), title.name = NULL, 
                                             sources.use = NULL, targets.use = NULL, remove.isolate = FALSE, 
                                             top = 1, weight.scale = FALSE, vertex.weight = 20, vertex.weight.max = NULL, 
                                             vertex.size.max = 15, vertex.label.cex = 0.85, vertex.label.color.black = TRUE,
                                             edge.weight.max = NULL, edge.width.max = 8, alpha.edge = 0.6, 
                                             label.edge = FALSE, edge.label.color = "black", edge.label.cex = 0.8, 
                                             edge.curved = 0.2, shape = "circle", margin = 0.3, vertex.label.dist = 1.8, arrow.width = 1, arrow.size = 0.2) 
{
  options(warn = -1)
  measure <- match.arg(measure)
  obj1 <- object@net[[comparison[1]]][[measure]]
  obj2 <- object@net[[comparison[2]]][[measure]]
  net.diff <- obj2 - obj1
  
  if (is.null(title.name)) {
    title.name = ifelse(measure %in% c("count", "count.merged"), 
                        "Differential number of interactions", 
                        "Differential interaction strength")
  }
  
  net <- net.diff
  if ((!is.null(sources.use)) | (!is.null(targets.use))) {
    df.net <- reshape2::melt(net, value.name = "value")
    colnames(df.net)[1:2] <- c("source", "target")
    cells.level <- rownames(net.diff)
    df.net$source <- factor(df.net$source, levels = cells.level)
    df.net$target <- factor(df.net$target, levels = cells.level)
    net <- tapply(df.net[["value"]], list(df.net[["source"]], df.net[["target"]]), sum)
    net[is.na(net)] <- 0
  }
  
  if (remove.isolate) {
    idx <- which(Matrix::rowSums(net) == 0 & Matrix::colSums(net) == 0)
    if(length(idx)>0){ net <- net[-idx, -idx] }
  }
  
  net[abs(net) < stats::quantile(abs(net), probs = 1 - top, na.rm = TRUE)] <- 0
  g <- igraph::graph_from_adjacency_matrix(net, mode = "directed", weighted = T)
  edge.start <- igraph::ends(g, es = igraph::E(g), names = FALSE)
  coords_scale <- scale(igraph::layout_in_circle(g))
  
  if (is.null(color.use)) {
    color.use = if(exists("scPalette")) scPalette(length(igraph::V(g))) else grDevices::rainbow(length(igraph::V(g)))
  }
  
  # ----------------------------------------------------------------------
  # Fix A: replace underscores and spaces in labels by line breaks, so that long names
  # become narrow blocks and neighbouring labels do not overlap
  # ----------------------------------------------------------------------
  formatted_labels <- gsub("[ _]", "\n", igraph::V(g)$name)
  igraph::V(g)$label <- formatted_labels
  
  igraph::V(g)$size <- vertex.weight/max(vertex.weight) * vertex.size.max + 5
  igraph::V(g)$color <- color.use[igraph::V(g)]
  igraph::V(g)$label.cex <- vertex.label.cex
  igraph::V(g)$label.color <- if(vertex.label.color.black) "black" else color.use[igraph::V(g)]
  
  # ----------------------------------------------------------------------
  # Fix B: correct the inverted y axis of igraph (minus sign), so that the wrapped
  # labels point radially outwards
  # ----------------------------------------------------------------------
  radiant_angle <- -atan2(coords_scale[,2], coords_scale[,1])
  
  edge_angles <- rep(0, length(igraph::E(g)))
  self_loops <- which(edge.start[,1] == edge.start[,2])
  if (length(self_loops) > 0) edge_angles[self_loops] <- radiant_angle[edge.start[self_loops, 1]]
  igraph::E(g)$loop.angle <- edge_angles
  
  weight_val <- igraph::E(g)$weight
  igraph::E(g)$width <- 0.3 + (abs(weight_val)/max(abs(weight_val), na.rm=T)) * edge.width.max
  igraph::E(g)$color <- ifelse(weight_val > 0, color.edge[1], color.edge[2])
  igraph::E(g)$color <- grDevices::adjustcolor(igraph::E(g)$color, alpha.edge)
  
  # plot
  plot(g, edge.curved = edge.curved, vertex.shape = shape, 
       layout = coords_scale, margin = margin, 
       vertex.label.dist = vertex.label.dist,
       vertex.label.degree = radiant_angle)
  
  title(title.name, cex.main = 1.2)
  return(invisible(g))
}

# ------------------------------------------------------------------------------
# Comparison of two time points (count and weight plots)
# ------------------------------------------------------------------------------
compare_two_timepoints <- function(cc1, cc2, name1, name2, prefix) {
  cat(sprintf("\nComparing %s vs %s...\n", name2, name1))
  
  group.union <- union(levels(cc1@idents), levels(cc2@idents))
  cc1 <- liftCellChat(cc1, group.union)
  cc2 <- liftCellChat(cc2, group.union)
  
  object.list <- list(Base = cc1, Target = cc2)
  names(object.list) <- c(name1, name2)
  cellchat <- mergeCellChat(object.list, add.names = names(object.list))
  
  # 1. Global bar plot (count and weight)
  library(patchwork)
  gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "count")
  gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")
  ggsave(file.path(out.dir, "plots", paste0(prefix, "_global_number_weight_COMBINED.png")), gg1 + gg2, width = 8, height = 4, dpi = 300)
  
  # 2. Differential network plots (count and weight)
  # 3000 x 3000 px canvas
  for (m in c("count", "weight")) {
    png(file.path(out.dir, "plots", paste0(prefix, "_diff_network_", m, ".png")), width = 3000, height = 3000, res = 300)
    tryCatch({
      # top 5% of edges, label size 0.85
      netVisual_diffInteraction_fixed(cellchat, weight.scale = T, measure = m, top = 0.05)
    }, error = function(e) {
      cat(sprintf("\n[Warning] %s network plot failed and was skipped.\n", m))
      plot.new(); text(0.5, 0.5, paste("Network plot skipped:", m))
    })
    dev.off()
  }
  
  # 3. Heatmaps (count and weight)
  for (m in c("count", "weight")) {
    ht <- netVisual_heatmap(cellchat, measure = m, comparison = c(1, 2))
    png(file.path(out.dir, "plots", paste0(prefix, "_diff_heatmap_", m, ".png")), width = 2400, height = 1800, res = 300)
    print(ht); dev.off()
  }
  
  # 4. Information flow and CSV export
  gg_flow <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE)
  ggsave(file.path(out.dir, "plots", paste0(prefix, "_Information_Flow.png")), gg_flow, width = 8, height = 10)
  
  df.base <- subsetCommunication(cc1); df.target <- subsetCommunication(cc2)
  if(nrow(df.base) > 0 && nrow(df.target) > 0) {
    df.up <- merge(df.target, df.base[, c("source", "target", "interaction_name", "prob")], by = c("source", "target", "interaction_name"), all.x = TRUE, suffixes = c("_target", "_base"))
    df.up$prob_base[is.na(df.up$prob_base)] <- 0; df.up <- df.up[df.up$prob_target > df.up$prob_base, ]
    write.csv(df.up, file.path(out.dir, "csv_for_metascape", paste0(prefix, "_UP_interactions.csv")), row.names = FALSE)
  }
  
  return(cellchat)
}

# ------------------------------------------------------------------------------
# Run
# ------------------------------------------------------------------------------
cc.D7vD0  <- compare_two_timepoints(cc.D0, cc.D7, "Day0", "Day7", paste0(group.use, "_D7_vs_D0"))
cc.D21vD0 <- compare_two_timepoints(cc.D0, cc.D21, "Day0", "Day21", paste0(group.use, "_D21_vs_D0"))
cc.D14vD0 <- compare_two_timepoints(cc.D0, cc.D14, "Day0", "Day14", paste0(group.use, "_D14_vs_D0"))
cc.D21vD7 <- compare_two_timepoints(cc.D7, cc.D21, "Day7", "Day21", paste0(group.use, "_D21_vs_D7"))
# Save the merged comparison objects (read in section 5 and by 08b_cellchat_pdf_figures.R)
saveRDS(list(D7vD0 = cc.D7vD0, D21vD0 = cc.D21vD0, D14vD0 = cc.D14vD0, D21vD7 = cc.D21vD7),
        file.path(out.dir, "rds", paste0("merged_comparisons_", group.use, ".rds")))

cat("\n====================================================================\n")
cat("CELLCHAT PIPELINE COMPLETE! 6 PNGs generated for each comparison.\n")
cat("====================================================================\n")

# ==============================================================================
# 5. Count plots (network and heatmap) for the major-cluster comparisons
# ==============================================================================
library(CellChat)
library(patchwork)
library(ComplexHeatmap)
library(igraph)

# 1. Output directory
out.dir <- file.path(base.dir, "07_CellChat_Analysis")

cat("\n[1] Loading previously saved Major Cluster merged objects...\n")
# Merged major-cluster comparison objects (saved in section 4 with group.use <- "major_cluster")
merged_rds_path <- file.path(out.dir, "rds", "merged_comparisons_major_cluster.rds")
if (!file.exists(merged_rds_path)) {
  cat("\n[NOTE] merged_comparisons_major_cluster.rds not found - expected on the first (minor_fixed) run.\n",
      "The major-cluster plots of section 5 are skipped now. After this run finishes, set\n",
      "group.use to \"major_cluster\" in section 3 and source this script again to generate them.\n", sep = "")
  merged_list <- NULL
} else {
  merged_list <- readRDS(merged_rds_path)
}

# ------------------------------------------------------------------------------
# 2. Differential network function for the major clusters (default layout, igraph NA fix)
# ------------------------------------------------------------------------------
netVisual_diffInteraction_major <- function (object, measure = "count", color.edge = c("#b2182b", "#2166ac"), 
                                             title.name = "Differential number of interactions", 
                                             top = 1, vertex.size.max = 15, vertex.label.cex = 1, 
                                             edge.width.max = 8, alpha.edge = 0.6) 
{
  options(warn = -1)
  # difference of the count matrices
  obj1 <- object@net[[1]][[measure]]
  obj2 <- object@net[[2]][[measure]]
  net <- obj2 - obj1
  
  # filter and build the network
  net[abs(net) < stats::quantile(abs(net), probs = 1 - top, na.rm = TRUE)] <- 0
  g <- igraph::graph_from_adjacency_matrix(net, mode = "directed", weighted = T)
  edge.start <- igraph::ends(g, es = igraph::E(g), names = FALSE)
  
  # circular layout
  coords <- igraph::layout_in_circle(g)
  coords_scale <- if (nrow(coords) != 1) scale(coords) else coords
  
  color.use = scPalette(length(igraph::V(g)))
  
  # vertex attributes
  vertex.weight <- 20 # default weight
  igraph::V(g)$size <- vertex.weight/max(vertex.weight) * vertex.size.max + 5
  igraph::V(g)$color <- color.use[igraph::V(g)]
  igraph::V(g)$frame.color <- color.use[igraph::V(g)]
  igraph::V(g)$label.color <- "black"
  igraph::V(g)$label.cex <- vertex.label.cex
  
  # avoid igraph NA errors (initialise with 0)
  loop.angle <- ifelse(coords_scale[igraph::V(g), 1] > 0, 
                       -atan(coords_scale[igraph::V(g), 2]/coords_scale[igraph::V(g), 1]) + pi, 
                       -atan(coords_scale[igraph::V(g), 2]/coords_scale[igraph::V(g), 1]))
  
  edge_angles <- rep(0, length(igraph::E(g)))
  self_loops <- which(edge.start[,1] == edge.start[,2])
  if (length(self_loops) > 0) {
    edge_angles[self_loops] <- loop.angle[edge.start[self_loops, 1]]
  }
  igraph::E(g)$loop.angle <- edge_angles
  
  # edge attributes
  weight_scale <- igraph::E(g)$weight
  edge.weight.max <- max(abs(weight_scale))
  igraph::E(g)$width <- 0.3 + abs(weight_scale)/edge.weight.max * edge.width.max
  igraph::E(g)$color <- ifelse(weight_scale > 0, color.edge[1], color.edge[2])
  igraph::E(g)$color <- grDevices::adjustcolor(igraph::E(g)$color, alpha.edge)
  igraph::E(g)$arrow.width <- 1
  igraph::E(g)$arrow.size <- 0.2
  igraph::E(g)$loop.shift <- -0.1
  
  # plot
  plot(g, edge.curved = 0.2, vertex.shape = "circle", 
       layout = coords_scale, margin = 0.2, vertex.label.dist = 0.5, 
       vertex.label.degree = -pi/4)
  
  title(title.name, cex.main = 1)
  return(invisible(g))
}

# ------------------------------------------------------------------------------
# 3. Count plots for the four comparisons
# ------------------------------------------------------------------------------
cat("\n[2] Generating Missing Count Plots for Major Clusters...\n")

comparisons <- names(merged_list) # c("D7vD0", "D21vD0", "D14vD0", "D21vD7")

for (comp_name in comparisons) {
  cat(sprintf("Processing: %s\n", comp_name))
  
  cellchat_obj <- merged_list[[comp_name]]
  prefix <- paste0("major_cluster_", comp_name)
  
  # 1. network count plot
  # 2000 x 2000 px (few major clusters)
  png(file.path(out.dir, "plots", paste0(prefix, "_diff_network_count.png")), width = 2000, height = 2000, res = 300)
  tryCatch({
    netVisual_diffInteraction_major(cellchat_obj, measure = "count")
  }, error = function(e) {
    cat(sprintf("  [Warning] %s Network Count plot failed.\n", comp_name))
  })
  dev.off()
  
  # 2. heatmap count plot
  ht_count <- netVisual_heatmap(cellchat_obj, measure = "count", comparison = c(1, 2))
  png(file.path(out.dir, "plots", paste0(prefix, "_diff_heatmap_count.png")), width = 2400, height = 1800, res = 300)
  print(ht_count)
  dev.off()
}

cat("\n====================================================================\n")
cat("SUCCESS! All missing 'Count' networks and heatmaps have been generated.\n")
cat("====================================================================\n")

# 6. CSV tables for the report: pathway-level communication probabilities and cell counts
library(CellChat)
library(dplyr); library(tidyr)

obj <- readRDS(file.path(base.dir, "rename.rds"))
meta <- obj@meta.data

# minor_fixed names as above
meta$minor_fixed <- gsub("^[0-9]+\\.", "", meta$minor_cluster)
meta$minor_fixed <- gsub("\\|.*$", "", meta$minor_fixed)
meta$minor_fixed <- trimws(meta$minor_fixed)

# cell counts per cluster and time point
counts_table <- meta %>%
  dplyr::count(minor_fixed, stim) %>%
  tidyr::pivot_wider(names_from = stim, values_from = n, values_fill = 0) %>%
  dplyr::select(minor_fixed, Day0, Day7, Day14, Day21)  # columns in time order

out_path <- paste0(file.path(base.dir, "07_CellChat_Analysis", "csv_for_metascape"), "/")
write.csv(counts_table, paste0(out_path, "cell_counts_per_cluster_per_timepoint.csv"), row.names=FALSE)

cat("Done:", nrow(counts_table), "clusters\n")
print(counts_table)

library(CellChat)

rds_path <- paste0(file.path(base.dir, "07_CellChat_Analysis", "rds"), "/")
out_path  <- paste0(file.path(base.dir, "07_CellChat_Analysis", "csv_for_metascape"), "/")

# Minor level (skipped if this is a major_cluster-only run)
if (file.exists(paste0(rds_path, "cc_D0_minor_fixed.rds"))) {
for (tp in c("D0","D7","D14","D21")) {
  cat("Processing minor_fixed:", tp, "\n")
  cc <- readRDS(paste0(rds_path, "cc_", tp, "_minor_fixed.rds"))
  df <- subsetCommunication(cc, slot.name = "netP")
  write.csv(df, paste0(out_path, "pathway_prob_", tp, "_minor.csv"), row.names=FALSE)
  cat("  -> written", nrow(df), "rows\n")
}
} else {
  cat("[NOTE] minor-level pathway CSVs skipped (no cc_D0_minor_fixed.rds).\n")
}

# Major level (skipped until the major_cluster run has produced its rds files)
if (file.exists(paste0(rds_path, "cc_D0_major_cluster.rds"))) {
  for (tp in c("D0","D7","D14","D21")) {
    cat("Processing major_cluster:", tp, "\n")
    cc <- readRDS(paste0(rds_path, "cc_", tp, "_major_cluster.rds"))
    df <- subsetCommunication(cc, slot.name = "netP")
    write.csv(df, paste0(out_path, "pathway_prob_", tp, "_major.csv"), row.names=FALSE)
    cat("  -> written", nrow(df), "rows\n")
  }
} else {
  cat("[NOTE] major-level pathway CSVs skipped (no cc_D0_major_cluster.rds yet; run the major_cluster pass).\n")
}

cat("All done.\n")