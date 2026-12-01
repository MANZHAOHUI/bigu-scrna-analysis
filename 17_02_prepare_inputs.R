# ==============================================================================
# 17_02_prepare_inputs.R
# Extract the gene sets to be validated and their predicted directions from the Bigu results, and build the gene-name maps.
# All gene sets are fixed before any test result in the public data is read.
#
# Outputs (17_public_validation/rds and tables):
#   bigu_sets.rds                      all gene sets (human HGNC symbols + predicted direction)
#   gene_maps.rds                      HGNC alias table, one-to-one human-mouse orthologs, mouse synonyms
#   TableS_PV1_gene_sets.csv           size and source of each gene set
#   bigu_fasting_DEG_long.csv          Day 7 vs Day 0 DEGs of the 20 subpopulations (long format)
#   bigu_layer2_scored_genes.csv       Layer 2 scored genes, direction, and whether shown in Fig. 5e/6e
#   TableS_PV9_pathway_panel_definitions.csv  definition and size of the 15 pathway panels
#   bigu_pathway_panel_genes.csv       genes and predicted directions of each panel
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})

SCRIPT_DIR <- Sys.getenv("BIGU_SCRIPT_DIR")   # folder containing the scripts, see README
if (!nzchar(SCRIPT_DIR) || !dir.exists(SCRIPT_DIR)) stop("Set the environment variable BIGU_SCRIPT_DIR to the folder containing the scripts (see README).")
source(file.path(SCRIPT_DIR, "17_00_config.R"), encoding = "UTF-8")
check_inputs()
log_msg("17_02 start: Bigu gene sets")

# ---- 1. HGNC: map previous symbols to current approved symbols ----------------
hgnc <- fread(raw_path("HGNC"), sep = "\t", quote = "", na.strings = "",
              select = c("hgnc_id", "symbol", "status", "prev_symbol", "ensembl_gene_id", "locus_group"))
hgnc <- hgnc[status == "Approved"]
hgnc[, prev_symbol := gsub("\"", "", prev_symbol)]     # fields with several previous symbols are quoted in the file
approved <- hgnc$symbol
prev <- hgnc[!is.na(prev_symbol), .(prev = unlist(strsplit(prev_symbol, "|", fixed = TRUE))), by = symbol]
prev <- prev[!prev %in% approved]                 # previous symbols that are the current symbol of another gene are not mapped
prev <- prev[, if (.N == 1) .SD, by = prev]       # previous symbols shared by several genes are not mapped
prev_map <- setNames(prev$symbol, prev$prev)
ens_map <- hgnc[!is.na(ensembl_gene_id), setNames(symbol, ensembl_gene_id)]

to_hgnc <- function(x) {
  x <- trimws(as.character(x))
  out <- x
  is_ens <- grepl("^ENSG[0-9]+", x)
  out[is_ens] <- unname(ens_map[sub("\\..*$", "", x[is_ens])])   # Ensembl IDs without a symbol: NA if not found
  hit <- !is_ens & !(x %in% approved) & (x %in% names(prev_map))
  out[hit] <- unname(prev_map[x[hit]])
  out
}

# ---- 2. Human-mouse orthologs (MGI, one-to-one) and mouse synonyms -----------
hom <- fread(raw_path("MGI_HOM"), sep = "\t", quote = "", check.names = TRUE)
setnames(hom, c("DB.Class.Key", "Common.Organism.Name", "Symbol"), c("key", "organism", "symbol"))
hom <- hom[, .(key, organism, symbol)]
n_h <- hom[organism == "human", .N, by = key]
n_m <- hom[organism == "mouse, laboratory", .N, by = key]
one2one <- intersect(n_h[N == 1, key], n_m[N == 1, key])
orth <- merge(hom[organism == "human" & key %in% one2one, .(key, human = symbol)],
              hom[organism == "mouse, laboratory" & key %in% one2one, .(key, mouse = symbol)], by = "key")
# For homology classes that are not one-to-one, keep only the pair with the same name (e.g. CSNK2A1 and Csnk2a1)
multi <- merge(hom[organism == "human" & !(key %in% one2one), .(key, human = symbol)],
               hom[organism == "mouse, laboratory" & !(key %in% one2one), .(key, mouse = symbol)],
               by = "key", allow.cartesian = TRUE)
multi <- unique(multi[toupper(mouse) == toupper(human), .(key, human, mouse)])
orth <- rbind(orth, multi[!(human %in% orth$human) & !(mouse %in% orth$mouse)])
orth[, human := to_hgnc(human)]
orth <- orth[!is.na(human)]
orth <- orth[!duplicated(human) & !duplicated(mouse)]
log_msg("Human-mouse ortholog pairs: ", nrow(orth))

mrk <- fread(raw_path("MGI_MRK"), sep = "\t", quote = "", check.names = TRUE)
setnames(mrk, c("Marker.Symbol", "Status", "Marker.Synonyms..pipe.separated."), c("symbol", "status", "syn"))
mrk <- mrk[status == "O"]                              # official markers
mouse_current <- unique(mrk$symbol)
msyn <- mrk[!is.na(syn) & syn != "", .(old = unlist(strsplit(syn, "|", fixed = TRUE))), by = symbol]
msyn <- msyn[!old %in% mouse_current]
msyn <- msyn[, if (.N == 1) .SD, by = old]
mouse_syn_map <- setNames(msyn$symbol, msyn$old)

saveRDS(list(hgnc_approved = approved, prev_map = prev_map, ens_map = ens_map,
             orth = orth, mouse_current = mouse_current, mouse_syn_map = mouse_syn_map),
        file.path(DIR_RDS, "gene_maps.rds"))

# ---- 3. Bigu fasting-phase DEGs (Day 7 vs Day 0) -------------------------------
deg_list <- lapply(0:19, function(i) {
  d <- as.data.table(read_excel(file.path(DEG_DIR, paste0("cluster_", i, ".xlsx"))))
  need <- c("outcome", "beta.exposure7", "pval.exposure7", "beta.exposure14", "pval.exposure14",
            "beta.exposure21", "pval.exposure21", "pval.aov.t.factor", "fdr.aov")
  if (!all(need %in% names(d))) stop("DEG table is missing columns: cluster_", i)
  d <- d[, ..need]
  d[, `:=`(cluster_num = i, cluster_name = CLUSTER_NAMES[as.character(i)])]
  d
})
deg <- rbindlist(deg_list)
deg[, gene := to_hgnc(outcome)]
log_msg("DEG tables: ", nrow(deg), " gene-subpopulation records, ", uniqueN(deg$outcome), " genes; ",
        "removed without an HGNC symbol (mostly Ensembl IDs without a symbol): ", sum(is.na(deg$gene)))
deg <- deg[!is.na(gene)]
# If a previous and a current symbol occur in the same subpopulation, keep the record with the smallest ANOVA P value
setorder(deg, cluster_num, gene, pval.aov.t.factor)
deg <- deg[!duplicated(deg[, .(cluster_num, gene)])]

d7 <- deg[pval.exposure7 < P_DEG_BIGU]
d7[, sign := sign(beta.exposure7)]
stopifnot(all(d7$sign != 0))
fwrite(d7[, .(cluster_num, cluster_name, gene, beta_day7 = beta.exposure7, pval_day7 = pval.exposure7, sign)],
       file.path(DIR_TAB, "bigu_fasting_DEG_long.csv"))

deg_sets <- lapply(split(d7, d7$cluster_num), function(x) setNames(x$sign, x$gene))
names(deg_sets) <- CLUSTER_NAMES[names(deg_sets)]

# Consensus set across subpopulations: a gene is included only if its direction is the same in every subpopulation in which it is significant; k = number of such subpopulations
cons <- d7[, .(k = .N, n_up = sum(sign > 0), n_down = sum(sign < 0)), by = gene]
cons[, consensus := n_up == 0 | n_down == 0]
cons[, sign := ifelse(n_up > 0, 1, -1)]
log_msg("Fasting DEGs: ", nrow(cons), " genes significant in at least one subpopulation; consistent direction ", sum(cons$consensus),
        ", conflicting direction ", sum(!cons$consensus), " (not in the consensus set)")
cons_set <- cons[consensus == TRUE]
fwrite(cons[order(-k, gene)], file.path(DIR_TAB, "bigu_fasting_DEG_consensus.csv"))

# ---- 3b. Pathway panels: the 15 named in Result 4 (defined in 17_00_config.R) ---
# Genes of a panel = hit genes of the Metascape term(s) pooled over the 8 trajectories;
# tested are those that are fasting consensus DEGs, with the Day 7 vs Day 0 direction as the predicted direction.
ms <- rbindlist(lapply(PATTERNS, function(p) {
  x <- fread(file.path(DIR_BIGU, paste0("metascape_", p, "_FINAL_GO.csv")), select = c("GO", "Description", "Hits"))
  x[, pattern := p]
  x
}))
term_genes <- function(id) {
  h <- ms[GO == id, Hits]
  if (length(h) == 0) stop("Term not found in the Metascape results: ", id)
  unique(unlist(strsplit(h, "|", fixed = TRUE)))
}
panel_genes <- rbindlist(lapply(seq_len(nrow(PANELS)), function(i) {
  ids <- strsplit(PANELS$terms[i], "|", fixed = TRUE)[[1]]
  raw <- unique(unlist(lapply(ids, term_genes)))
  g <- unique(to_hgnc(raw))
  g <- g[!is.na(g)]
  data.table(panel = PANELS$panel[i], group = PANELS$group[i], terms = PANELS$terms[i],
             term_names = paste(vapply(ids, function(id) ms[GO == id, Description][1], character(1)), collapse = "; "),
             n_patterns = uniqueN(ms[GO %in% ids, pattern]), n_pooled = length(raw), gene = g)
}))
panel_genes[, fasting_consensus_DEG := gene %in% cons_set$gene]
panel_genes[, sign := cons_set$sign[match(gene, cons_set$gene)]]
panel_genes[, k := cons_set$k[match(gene, cons_set$gene)]]
fwrite(panel_genes[, .(panel, group, gene, fasting_consensus_DEG, sign, n_subpopulations = k)],
       file.path(DIR_TAB, "bigu_pathway_panel_genes.csv"))
panel_sets <- lapply(setNames(PANELS$panel, PANELS$panel), function(pn) {
  x <- panel_genes[panel == pn & fasting_consensus_DEG == TRUE]
  setNames(x$sign, x$gene)
})
panel_def <- panel_genes[, .(n_pooled_hit_genes = n_pooled[1], n_fasting_consensus_DEGs = sum(fasting_consensus_DEG),
                             n_up = sum(sign > 0, na.rm = TRUE), n_down = sum(sign < 0, na.rm = TRUE)),
                         by = .(panel, group, terms, term_names, n_patterns)]
fwrite(panel_def, file.path(DIR_TAB, "TableS_PV9_pathway_panel_definitions.csv"))
log_msg("Pathway panels: ", nrow(panel_def), "; genes tested per panel ", paste(panel_def$n_fasting_consensus_DEGs, collapse = ", "))

# ---- 4. GWAS gene sets (AUCell gene sets of Layer 1) ----------------------------
gwas <- lapply(c(AD = "AD", PD = "PD"), function(dz) {
  g <- fread(file.path(GS_DIR, paste0("geneset_", dz, "_PBMC_refined.csv")))$gene
  g2 <- unique(to_hgnc(g))
  g2[!is.na(g2)]
})
log_msg("GWAS gene sets: AD ", length(gwas$AD), ", PD ", length(gwas$PD))

# Layer 1 direction at Day 7 (basis of the prediction): number of reliable clusters with a positive estimate_block
l1_day7 <- rbindlist(lapply(c("AD", "PD"), function(dz) {
  x <- fread(file.path(WE_DIR, dz, "01_Layer1_cluster_weighted_AUCell.csv"))
  x <- x[comparison == "Day7_vs_Day0" & is_reliable == TRUE]
  data.table(disease = dz, n_reliable = nrow(x), n_positive = sum(x$estimate_block > 0),
             n_sig = sum(x$is_sig), n_sig_positive = sum(x$is_sig & x$estimate_block > 0),
             sum_weighted_beta_day7 = sum(x$weighted_beta[x$is_sig]))
}))
fwrite(l1_day7, file.path(DIR_TAB, "bigu_layer1_day7_direction.csv"))

# ---- 5. Layer 2 scored genes and directions ------------------------------------
l2 <- rbindlist(lapply(c("AD", "PD"), function(dz) {
  x <- fread(file.path(WE_DIR, dz, "03_Layer2_gene_weighted_scores.csv"))
  x <- x[ndd_direction_sign != 0]
  x[, cluster_name := ifelse(cluster_name %in% names(WE_NAME_MAP), WE_NAME_MAP[cluster_name], cluster_name)]
  if (!all(x$cluster_name %in% CLUSTER_NAMES)) stop("Layer 2 table contains cluster names outside Table 1: ", dz)
  g <- x[, .(n_clusters = .N,
             n_dir = uniqueN(overall_direction),
             bigu_direction = overall_direction[1],
             total_weighted = sum(weighted_score),
             clusters = paste(cluster_name, collapse = "; ")), by = gene]
  if (any(g$n_dir != 1)) stop("Layer 2 gene with different directions in different clusters: ", dz)
  s <- fread(file.path(WE_DIR, dz, "04_Layer2_gene_summary.csv"))
  g <- merge(g, s[, .(gene, label = direction, total_weighted_summary = total_weighted)], by = "gene", all.x = TRUE)
  if (any(is.na(g$label))) stop("Genes missing from the Layer 2 summary table: ", dz)
  if (max(abs(g$total_weighted - g$total_weighted_summary)) > 1e-8) stop("Layer 2 scores do not match the summary table: ", dz)
  g[, disease := dz]
  setorder(g, -total_weighted)
  g[, rank_abs := frank(-abs(total_weighted), ties.method = "first")]
  g[, top30 := rank_abs <= 30]                      # the 30 genes shown in Fig. 5e / 6e
  g[, sign := ifelse(bigu_direction == "up", 1, -1)]
  g[, gene_hgnc := to_hgnc(gene)]
  g
}))
if (any(is.na(l2$gene_hgnc))) stop("Layer 2 genes without an HGNC symbol")
l2 <- merge(l2, orth[, .(gene_hgnc = human, mouse_symbol = mouse)], by = "gene_hgnc", all.x = TRUE)
setorder(l2, disease, -total_weighted)
fwrite(l2[, .(disease, gene, gene_hgnc, mouse_symbol, label, bigu_direction, n_clusters, clusters,
              total_weighted, top30)],
       file.path(DIR_TAB, "bigu_layer2_scored_genes.csv"))
log_msg("Layer 2 scored genes: AD ", l2[disease == "AD", .N], " (down ", l2[disease == "AD" & sign < 0, .N],
        ", up ", l2[disease == "AD" & sign > 0, .N], "), PD ", l2[disease == "PD", .N],
        " (down ", l2[disease == "PD" & sign < 0, .N], ", up ", l2[disease == "PD" & sign > 0, .N], ")")
log_msg("Genes shown in Fig. 5e: concerning ", l2[disease == "AD" & top30 & total_weighted > 0, .N],
        ", protective ", l2[disease == "AD" & top30 & total_weighted < 0, .N],
        "; Fig. 6e: concerning ", l2[disease == "PD" & top30 & total_weighted > 0, .N],
        ", protective ", l2[disease == "PD" & top30 & total_weighted < 0, .N])

l2_sets <- lapply(c(AD = "AD", PD = "PD"), function(dz) l2[disease == dz, setNames(sign, gene_hgnc)])

# ---- 6. Collect and save ----------------------------------------------------------
sets <- list(
  deg_by_cluster = deg_sets,                                   # 20 subpopulations; with direction
  deg_consensus  = setNames(cons_set$sign, cons_set$gene),     # with direction
  deg_consensus_k = setNames(cons_set$k, cons_set$gene),       # number of supporting subpopulations
  gwas = gwas,                                                 # no direction (prediction: higher at the end of fasting)
  layer2 = l2_sets,                                            # with direction
  layer2_table = l2,
  panel = panel_sets,                                          # 15 pathway panels; with direction
  panel_def = panel_def
)
saveRDS(sets, file.path(DIR_RDS, "bigu_sets.rds"))

summ <- rbind(
  data.table(set = paste0("Fasting DEGs, ", names(deg_sets)), source = "Bigu DEG tables, Day 7 vs Day 0, P < 0.05",
             n_genes = lengths(deg_sets), n_up = sapply(deg_sets, function(x) sum(x > 0)),
             n_down = sapply(deg_sets, function(x) sum(x < 0))),
  data.table(set = "Fasting DEGs, consensus across subpopulations", source = "genes with one direction in every subpopulation in which they are significant",
             n_genes = nrow(cons_set), n_up = sum(cons_set$sign > 0), n_down = sum(cons_set$sign < 0)),
  data.table(set = c("AD GWAS gene set", "PD GWAS gene set"), source = "AUCell gene sets of Layer 1",
             n_genes = lengths(gwas), n_up = NA_integer_, n_down = NA_integer_),
  data.table(set = c("AD Layer-2 scored genes", "PD Layer-2 scored genes"), source = "persistent genes with a direction sign",
             n_genes = lengths(l2_sets), n_up = sapply(l2_sets, function(x) sum(x > 0)),
             n_down = sapply(l2_sets, function(x) sum(x < 0))),
  data.table(set = paste0("Pathway panel, ", names(panel_sets)),
             source = "fasting consensus DEGs among the pooled Metascape hit genes of the terms named in Result 4 / Fig. 4b",
             n_genes = lengths(panel_sets), n_up = sapply(panel_sets, function(x) sum(x > 0)),
             n_down = sapply(panel_sets, function(x) sum(x < 0)))
)
fwrite(summ, file.path(DIR_TAB, "TableS_PV1_gene_sets.csv"))
log_msg("17_02 done")
