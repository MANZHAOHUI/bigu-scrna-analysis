# =============================================================================
# 07b_pathway_figures.R
# Bigu scRNA-seq - figures and gene-overlap statistics of the trajectory enrichment
#
#   Fig. 4a   recurrence spectrum of the enriched terms by meta-category
#   Fig. 4b   Jaccard overlap of the pooled hit-gene sets of 13 representative terms
#   Fig. 4c   enrichment of the 30 representative terms in the 8 trajectory patterns
#   Fig. S4b  term-similarity network of the 30 representative terms (Cohen's kappa >= 0.30)
#
# Inputs (working directory, both written by 07_build_master_table.R):
#   Bigu_MASTER_pathway_term_table.csv
#   Bigu_classification_dictionary_v2.csv
#
# Outputs (subfolder fig_pathway/ of the working directory):
#   Fig4a_recurrence_spectrum, Fig4b_jaccard, Fig4c_representative_terms, FigS4b_kappa_network
#     (each as PDF and 600 dpi PNG)
#   Fig4a_recurrence_counts.csv      terms per meta-category and recurrence
#   Fig4b_jaccard_matrix.csv         the 13 x 13 Jaccard matrix (%)
#   FigS4b_kappa_pairs.csv           kappa of all 435 pairs of the 30 representative terms
#   kappa_modules_vs_disease.csv     largest kappa of each module with the six KEGG disease pathways
#
# Gene sets: for each term, the genes that hit the term in any pattern and any subpopulation
# (column pooled_gene_hits of the master table).
# Cohen's kappa is computed on gene membership (member / not member) within a universe of genes.
# The universe is the union of the pooled hit genes of the 30 representative terms. Kappa depends
# on the universe; the universe is therefore fixed here and written to the output tables.
#
# The 30 representative terms: the six KEGG neurodegeneration disease pathways, three
# mitochondrial terms that share genes with them (shown, not counted as independent evidence),
# and three terms for each of the seven modules.
#
# Requires: dplyr, tidyr, readr, ggplot2, scales, forcats, tibble
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
  library(scales); library(forcats); library(tibble)
})

IN  <- "."   # directory with the two tables written by 07_build_master_table.R
OUT <- file.path(IN, "fig_pathway")
if (!dir.exists(OUT)) dir.create(OUT)
DPI <- 600
KAPPA_MIN <- 0.30   # edge threshold of the network
VMAX <- 30          # colour scale of Fig. 4c is capped at -log10(P) = 30

NAVY <- "#1D2A5E"; RED <- "#C00000"; GREY <- "#7f8fa6"
oranges <- c("#f7f7f7", "#fee8c8", "#fdbb84", "#e34a33", "#7f0000")
pat_lv  <- c("UUU", "UUD", "UDU", "UDD", "DUU", "DUD", "DDU", "DDD")

theme_bigu <- theme_minimal(base_size = 14) + theme(
  axis.text = element_text(size = 11, colour = "#222222"),
  axis.title = element_text(size = 13, face = "bold"),
  plot.title = element_text(size = 14, face = "bold", colour = NAVY),
  plot.caption = element_text(size = 9, face = "italic", colour = "#555555", hjust = 0.5),
  legend.title = element_text(size = 11, face = "bold"), legend.text = element_text(size = 10),
  panel.grid.minor = element_blank())

save_both <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = DPI, bg = "white", limitsize = FALSE)
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf, bg = "white", limitsize = FALSE)
}

master <- read_csv(file.path(IN, "Bigu_MASTER_pathway_term_table.csv"), show_col_types = FALSE)
dict   <- read_csv(file.path(IN, "Bigu_classification_dictionary_v2.csv"), show_col_types = FALSE)
term   <- master %>% distinct(GO, .keep_all = TRUE)
cat(sprintf("Master table: %d rows, %d unique terms\n", nrow(master), nrow(term)))

# -----------------------------------------------------------------------------
# 1. Representative terms
# -----------------------------------------------------------------------------
DISEASE <- "KEGG neurodegeneration disease pathways"
SHARED  <- "Shared mitochondrial core"

rows <- tibble::tribble(
  ~GO,             ~label,                                        ~group,
  "hsa05012",      "Parkinson disease",                           DISEASE,
  "hsa05010",      "Alzheimer disease",                           DISEASE,
  "hsa05016",      "Huntington disease",                          DISEASE,
  "hsa05014",      "Amyotrophic lateral sclerosis",               DISEASE,
  "hsa05020",      "Prion disease",                               DISEASE,
  "hsa05022",      "Pathways of neurodegeneration",               DISEASE,
  "WP111",         "Electron transport chain (OXPHOS)",           SHARED,
  "R-HSA-1428517", "Aerobic respiration & e- transport",          SHARED,
  "GO:0009060",    "Aerobic respiration",                         SHARED,
  "GO:0006511",    "Ubiquitin-dependent protein catabolism",      "1. Ubiquitin-proteasome",
  "GO:0070647",    "Protein modification by small protein conj.", "1. Ubiquitin-proteasome",
  "GO:0010498",    "Proteasomal protein catabolic process",       "1. Ubiquitin-proteasome",
  "GO:0006914",    "Autophagy",                                   "2. Autophagy-lysosome",
  "R-HSA-9612973", "Autophagy (Reactome)",                        "2. Autophagy-lysosome",
  "hsa04142",      "Lysosome biogenesis",                         "2. Autophagy-lysosome",
  "R-HSA-73894",   "DNA Repair",                                  "3. DNA damage repair",
  "GO:0051052",    "Regulation of DNA metabolic process",         "3. DNA damage repair",
  "GO:0006281",    "DNA repair (GO)",                             "3. DNA damage repair",
  "R-HSA-199991",  "Membrane Trafficking",                        "4. Vesicle & endo-lysosomal",
  "R-HSA-5653656", "Vesicle-mediated transport",                  "4. Vesicle & endo-lysosomal",
  "GO:0006897",    "Endocytosis",                                 "4. Vesicle & endo-lysosomal",
  "R-HSA-9675108", "Nervous system development",                  "5. Neurodev / axon guidance",
  "R-HSA-422475",  "Axon guidance",                               "5. Neurodev / axon guidance",
  "GO:0010975",    "Reg. of neuron projection development",       "5. Neurodev / axon guidance",
  "GO:0043122",    "Reg. of canonical NF-kB signaling",           "6. Neuroinflammation",
  "R-HSA-168898",  "Toll-like Receptor Cascades",                 "6. Neuroinflammation",
  "GO:0045088",    "Regulation of innate immune response",        "6. Neuroinflammation",
  "GO:0006979",    "Response to oxidative stress",                "7. Oxidative stress",
  "R-HSA-9711123", "Cellular response to chemical stress",        "7. Oxidative stress",
  "R-HSA-2559580", "Oxidative Stress Induced Senescence",         "7. Oxidative stress"
)
missing_terms <- setdiff(rows$GO, term$GO)
if (length(missing_terms) > 0) stop("Representative terms not in the master table: ", paste(missing_terms, collapse = ", "))
rows   <- rows %>% mutate(ord = row_number())
grp_lv <- unique(rows$group)

# module bucket of the master table for each group of representative terms
bucket_of_group <- c("1. Ubiquitin-proteasome" = "Proteostasis_UPS", "2. Autophagy-lysosome" = "Autophagy_Lysosome",
                     "3. DNA damage repair" = "DNA_Damage_Repair", "4. Vesicle & endo-lysosomal" = "Vesicle_Endolyso",
                     "5. Neurodev / axon guidance" = "Neurodev_Axon", "6. Neuroinflammation" = "Neuroinflammation",
                     "7. Oxidative stress" = "Oxidative_Stress")
bucket_of_group[SHARED] <- "Mito_Bioenergetics"

genes_of <- function(go) {
  s <- term$pooled_gene_hits[term$GO == go]
  if (length(s) == 0 || is.na(s) || s == "") character(0) else strsplit(s, "\\|")[[1]]
}

# -----------------------------------------------------------------------------
# 2. Fig. 4a - recurrence spectrum
# -----------------------------------------------------------------------------
spec <- term %>% filter(meta_category %in% c("NDD-relevant", "Bigu-generic", "Control-disease")) %>%
  count(meta_category, recurrence_nPatterns) %>%
  mutate(meta_category = recode(meta_category, `Bigu-generic` = "Generic starvation", `Control-disease` = "Control disease"),
         meta_category = factor(meta_category, levels = c("NDD-relevant", "Generic starvation", "Control disease")))
write_csv(spec, file.path(OUT, "Fig4a_recurrence_counts.csv"))

n_ge6 <- spec %>% filter(recurrence_nPatterns >= 6) %>% group_by(meta_category) %>% summarise(n = sum(n), .groups = "drop")
n_all <- spec %>% filter(recurrence_nPatterns == 8) %>% group_by(meta_category) %>% summarise(n = sum(n), .groups = "drop")
get_n <- function(d, cat) { v <- d$n[d$meta_category == cat]; if (length(v) == 0) 0L else v }
cat(sprintf("Terms in >= 6 of 8 patterns: NDD-relevant %d, control disease %d; in all 8: NDD-relevant %d, control disease %d\n",
            get_n(n_ge6, "NDD-relevant"), get_n(n_ge6, "Control disease"),
            get_n(n_all, "NDD-relevant"), get_n(n_all, "Control disease")))

f4a <- ggplot(spec, aes(factor(recurrence_nPatterns), n, fill = meta_category)) +
  geom_col(position = position_dodge(0.8), width = 0.75, colour = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("NDD-relevant" = NAVY, "Generic starvation" = GREY, "Control disease" = RED), name = NULL) +
  annotate("segment", x = 5.6, xend = 8.4, y = max(spec$n) * 0.55, yend = max(spec$n) * 0.55, colour = "#333333", linewidth = 0.5) +
  annotate("text", x = 7, y = max(spec$n) * 0.63, label = "broadly reproducible\n(\u2265 6 of 8 patterns)", size = 3.6, colour = "#333333") +
  labs(title = "Recurrence spectrum of the enriched pathway terms",
       x = "number of trajectory patterns in which a term is enriched (of 8)", y = "# unique pathway terms",
       caption = sprintf("%d NDD-relevant terms recur in \u2265 6 of 8 patterns vs %d control-disease terms; in all 8 patterns: %d vs %d.",
                         get_n(n_ge6, "NDD-relevant"), get_n(n_ge6, "Control disease"),
                         get_n(n_all, "NDD-relevant"), get_n(n_all, "Control disease"))) +
  theme_bigu
save_both(f4a, "Fig4a_recurrence_spectrum", 10.4, 6.0)

# -----------------------------------------------------------------------------
# 3. Fig. 4b - Jaccard overlap of the pooled hit-gene sets
# -----------------------------------------------------------------------------
jacc <- function(a, b) {
  A <- genes_of(a); B <- genes_of(b)
  if (!length(A) || !length(B)) return(0)
  100 * length(intersect(A, B)) / length(union(A, B))
}
reps4 <- tibble::tribble(~lab, ~go,
  "PD (KEGG)", "hsa05012", "AD (KEGG)", "hsa05010", "HD (KEGG)", "hsa05016",
  "OXPHOS", "WP111", "Aerobic resp.", "R-HSA-1428517",
  "1 Ubiquitin-proteasome", "GO:0006511", "2 Autophagy", "GO:0006914", "3 DNA repair", "R-HSA-73894",
  "4 Vesicle transport", "R-HSA-5653656", "5 Axon / Neurodev", "R-HSA-422475",
  "6 Neuroinflammation", "GO:0043122", "7 Oxidative stress", "GO:0006979", "Starvation (generic)", "R-HSA-9711097")
missing_terms <- setdiff(reps4$go, term$GO)
if (length(missing_terms) > 0) stop("Terms of Fig. 4b not in the master table: ", paste(missing_terms, collapse = ", "))

Jmat <- outer(reps4$go, reps4$go, Vectorize(jacc))
dimnames(Jmat) <- list(reps4$lab, reps4$lab)
write.csv(round(Jmat, 2), file.path(OUT, "Fig4b_jaccard_matrix.csv"))

core_i <- 1:5; mod_i <- 6:12; bg_i <- 13
off <- function(m) m[upper.tri(m)]
cat(sprintf("Jaccard (%%): PD/AD/HD among each other %.0f-%.0f; disease vs mitochondrial terms %.0f-%.0f; the two mitochondrial terms %.0f\n",
            min(off(Jmat[1:3, 1:3])), max(off(Jmat[1:3, 1:3])), min(Jmat[1:3, 4:5]), max(Jmat[1:3, 4:5]), Jmat[4, 5]))
cat(sprintf("Jaccard (%%): modules among each other max %.0f; modules vs disease pathways max %.0f; modules vs mitochondrial terms max %.0f; modules vs generic starvation max %.0f\n",
            max(off(Jmat[mod_i, mod_i])), max(Jmat[mod_i, 1:3]), max(Jmat[mod_i, 4:5]), max(Jmat[mod_i, bg_i])))

J <- as.data.frame(as.table(Jmat), stringsAsFactors = FALSE)
names(J) <- c("i", "j", "val")
J <- J %>% mutate(i = factor(i, levels = reps4$lab), j = factor(j, levels = rev(reps4$lab)))
n4 <- nrow(reps4)
f4b <- ggplot(J, aes(i, j, fill = val)) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.0f", val), colour = val > 55), size = 3, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "#333333")) +
  scale_fill_gradient(low = "#f7fbff", high = "#08306b", limits = c(0, 100), name = "Jaccard overlap (%)") +
  # red outline: disease pathways and mitochondrial terms; navy outline: seven modules and generic starvation
  annotate("rect", xmin = 0.5, xmax = 5.5, ymin = n4 - 4.5, ymax = n4 + 0.5, fill = NA, colour = RED, linewidth = 0.9) +
  annotate("rect", xmin = 5.5, xmax = n4 + 0.5, ymin = 0.5, ymax = n4 - 4.5, fill = NA, colour = NAVY, linewidth = 0.9) +
  labs(title = "Gene-set overlap of representative terms (Jaccard, %)", x = NULL, y = NULL) +
  theme_bigu + theme(axis.text.x = element_text(angle = 40, hjust = 1))
save_both(f4b, "Fig4b_jaccard", 11, 10.2)

# -----------------------------------------------------------------------------
# 4. Fig. 4c - the 30 representative terms in the 8 trajectory patterns
#    colour: strongest -log10(P) of the term within the pattern (capped at VMAX, true value printed)
#    size:   largest number of subpopulations contributing to the term within the pattern
#    right column: number of patterns in which the term is enriched
# -----------------------------------------------------------------------------
x_lv <- c(pat_lv, "recurrence\n(of 8)")
dat <- master %>%
  filter(GO %in% rows$GO, !is.na(pattern_LogP)) %>%
  group_by(GO, pattern) %>%
  summarise(nlp = -min(pattern_LogP), nc = max(pattern_nClusters, na.rm = TRUE), .groups = "drop") %>%
  left_join(rows, by = "GO") %>%
  mutate(x = factor(pattern, levels = x_lv),
         group = factor(group, levels = grp_lv),
         label = fct_reorder(label, ord, .desc = TRUE),
         fill_v = pmin(nlp, VMAX),
         cap_lab = ifelse(nlp > VMAX, sprintf("%.0f", nlp), ""))
annot <- rows %>%
  mutate(rec = vapply(GO, function(g) n_distinct(master$pattern[master$GO == g]), integer(1)),
         x = factor("recurrence\n(of 8)", levels = x_lv),
         group = factor(group, levels = grp_lv),
         label = factor(label, levels = levels(dat$label)))
top <- dat[which.max(dat$nlp), ]
cat(sprintf("Fig. 4c: strongest value %.1f (%s, %s)\n", top$nlp, as.character(top$label), as.character(top$pattern)))

f4c <- ggplot(dat, aes(x, label)) +
  geom_point(aes(size = nc, fill = fill_v), shape = 21, colour = "black", stroke = 0.45) +
  geom_text(aes(label = cap_lab), size = 2.2, colour = "white", fontface = "bold") +
  geom_text(data = annot, aes(x = x, y = label, label = paste0(rec, "/8")),
            inherit.aes = FALSE, size = 2.9, fontface = "bold", colour = NAVY) +
  scale_size_continuous(range = c(1.6, 11), name = "subpopulations", breaks = c(1, 8, 16)) +
  scale_fill_gradientn(colours = oranges, limits = c(0, VMAX), oob = squish, name = "-log10(P)\n(capped at 30)") +
  scale_x_discrete(drop = FALSE) +
  facet_grid(rows = vars(group), scales = "free_y", space = "free_y", switch = "y") +
  labs(title = "Enrichment of the 30 representative terms across the trajectory patterns",
       x = "DEG trajectory pattern (U = up, D = down; Day 0 to 7, Day 7 to 14, Day 14 to 21)", y = NULL) +
  theme_minimal(base_size = 14) +
  theme(axis.text.y = element_text(size = 9.5, colour = "#222222"),
        axis.text.x = element_text(size = 10, face = "bold", colour = "#222222"),
        axis.title = element_text(size = 12, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", colour = NAVY),
        legend.title = element_text(size = 10, face = "bold"),
        strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, size = 8.3, face = "bold", colour = NAVY, hjust = 1),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.spacing.y = unit(0.12, "lines"),
        legend.box = "vertical", legend.position = "right")
save_both(f4c, "Fig4c_representative_terms", 13.6, 15.5)

# -----------------------------------------------------------------------------
# 5. Cohen's kappa of gene membership among the 30 representative terms
# -----------------------------------------------------------------------------
gene_sets <- lapply(rows$GO, genes_of)
names(gene_sets) <- rows$GO
universe <- unique(unlist(gene_sets))
N <- length(universe)
cat(sprintf("Kappa universe: %d genes (union of the pooled hit genes of the 30 representative terms)\n", N))

kappa2 <- function(A, B) {
  n11 <- length(intersect(A, B)); n10 <- length(setdiff(A, B)); n01 <- length(setdiff(B, A)); n00 <- N - length(union(A, B))
  po <- (n11 + n00) / N
  pe <- ((n11 + n10) * (n11 + n01) + (n01 + n00) * (n10 + n00)) / N^2
  if (pe >= 1) 0 else (po - pe) / (1 - pe)
}
pr <- t(combn(seq_len(nrow(rows)), 2))
kp <- tibble(GO_a = rows$GO[pr[, 1]], GO_b = rows$GO[pr[, 2]],
             label_a = rows$label[pr[, 1]], label_b = rows$label[pr[, 2]],
             group_a = rows$group[pr[, 1]], group_b = rows$group[pr[, 2]],
             kappa = mapply(function(a, b) kappa2(gene_sets[[a]], gene_sets[[b]]), pr[, 1], pr[, 2]),
             universe_n_genes = N)
# the disease pathways and the mitochondrial terms are treated as one block
block <- function(g) ifelse(g %in% c(DISEASE, SHARED), "Disease pathways + mitochondrial core", g)
kp <- kp %>% mutate(block_a = block(group_a), block_b = block(group_b),
                    edge = kappa >= KAPPA_MIN, between_blocks = block_a != block_b)
write_csv(kp %>% mutate(kappa = round(kappa, 4)), file.path(OUT, "FigS4b_kappa_pairs.csv"))

edges <- kp %>% filter(edge)
cat(sprintf("Kappa >= %.2f: %d edges; %d between blocks\n", KAPPA_MIN, nrow(edges), sum(edges$between_blocks)))
print(as.data.frame(edges %>% filter(!between_blocks) %>% count(block_a, name = "edges_within_block")))
if (any(edges$between_blocks)) {
  cat("Edges between blocks:\n")
  print(as.data.frame(edges %>% filter(between_blocks) %>% select(label_a, label_b, kappa)))
}

# Largest kappa of each module (any of its three terms) with any of the six KEGG disease pathways.
# These are the values in column kappa_max_vs_disease_names of the classification dictionary.
dz_go <- rows$GO[rows$group == DISEASE]
kmod <- bind_rows(lapply(names(bucket_of_group), function(g) {
  tg <- rows$GO[rows$group == g]
  k <- max(vapply(tg, function(a) max(vapply(dz_go, function(b) kappa2(gene_sets[[a]], gene_sets[[b]]), numeric(1))), numeric(1)))
  tibble(group = g, module_bucket = unname(bucket_of_group[g]), kappa_max_vs_disease = k, universe_n_genes = N)
}))
kmod <- kmod %>% mutate(kappa_3dp = sprintf("%.3f", kappa_max_vs_disease)) %>%
  left_join(dict %>% select(module_bucket, kappa_in_dictionary = kappa_max_vs_disease_names), by = "module_bucket")
write_csv(kmod, file.path(OUT, "kappa_modules_vs_disease.csv"))
print(as.data.frame(kmod %>% select(module_bucket, kappa_3dp, kappa_in_dictionary)))
if (any(is.na(kmod$kappa_in_dictionary)) || any(kmod$kappa_3dp != kmod$kappa_in_dictionary))
  stop("Kappa values differ from the classification dictionary written by 07_build_master_table.R")

# -----------------------------------------------------------------------------
# 6. Fig. S4b - network of the 30 representative terms (edges: kappa >= KAPPA_MIN)
#    Nodes are placed by block on a 2 x 4 grid; all edges are drawn, within and between blocks.
# -----------------------------------------------------------------------------
blocks <- c("Disease pathways + mitochondrial core", grp_lv[!grp_lv %in% c(DISEASE, SHARED)])
centre <- tibble(block = blocks, cx = rep(1:4, 2), cy = rep(c(2, 1), each = 4))
nodes <- rows %>% mutate(block = block(group)) %>% left_join(centre, by = "block") %>%
  group_by(block) %>%
  mutate(k = row_number(), n = n(), r = ifelse(n > 3, 0.30, 0.22),
         x = cx + r * cos(2 * pi * (k - 1) / n + pi / 2),
         y = cy + r * sin(2 * pi * (k - 1) / n + pi / 2)) %>%
  ungroup() %>%
  mutate(kind = case_when(group == DISEASE ~ "KEGG disease pathway",
                          group == SHARED ~ "Mitochondrial core",
                          TRUE ~ group))
seg <- edges %>%
  left_join(nodes %>% select(GO_a = GO, x, y), by = "GO_a") %>%
  left_join(nodes %>% select(GO_b = GO, xend = x, yend = y), by = "GO_b")
kind_lv  <- c("KEGG disease pathway", "Mitochondrial core", grp_lv[!grp_lv %in% c(DISEASE, SHARED)])
kind_col <- setNames(c("#333333", "#333333", "#8c1d40", "#e07b39", "#3a5a40", "#2a6f97", "#b8860b", "#457b9d", "#bc4749"), kind_lv)
kind_shp <- setNames(c(23, rep(21, length(kind_lv) - 1)), kind_lv)
nodes$kind <- factor(nodes$kind, levels = kind_lv)

fs4b <- ggplot() +
  geom_segment(data = seg, aes(x = x, y = y, xend = xend, yend = yend, linewidth = kappa), colour = "#c4c8d2", lineend = "round") +
  scale_linewidth(range = c(0.6, 3), name = "kappa") +
  geom_point(data = nodes, aes(x, y, fill = kind, shape = kind), size = 6, colour = "white", stroke = 0.8) +
  geom_point(data = nodes %>% filter(kind == "KEGG disease pathway"), aes(x, y), shape = 23, size = 6, fill = NA, colour = RED, stroke = 1.2) +
  scale_fill_manual(values = kind_col, name = NULL) + scale_shape_manual(values = kind_shp, name = NULL) +
  geom_text(data = centre, aes(cx, cy - 0.42, label = block), size = 3.2, colour = "#222222") +
  coord_equal(xlim = c(0.5, 4.5), ylim = c(0.45, 2.45)) +
  labs(title = sprintf("Term-similarity network of the 30 representative terms (Cohen's kappa \u2265 %.2f)", KAPPA_MIN),
       subtitle = sprintf("%d edges; %d between a module and another module or the disease / mitochondrial block (universe: %d genes)",
                          nrow(edges), sum(edges$between_blocks), N)) +
  theme_void(base_size = 14) +
  theme(plot.title = element_text(size = 13, face = "bold", colour = NAVY, hjust = 0.5),
        plot.subtitle = element_text(size = 10, colour = NAVY, hjust = 0.5),
        legend.position = "right", legend.text = element_text(size = 9))
save_both(fs4b, "FigS4b_kappa_network", 13.5, 7.2)

cat("Figures and tables written to: ", normalizePath(OUT), "\n")
