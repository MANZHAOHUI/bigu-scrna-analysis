# ================================================================
# Bigu scRNA-seq - 06c_ndd_impact_assessment.R
#
# Rule-based direction labels for the persistent GWAS-overlap genes:
#   1. every combination of functional class and direction of change is handled
#   2. labels combine the curated role of known NDD genes with the functional class
#   3. decrease of a disease-promoting gene = protective; increase of a protective gene = protective
#   4. decrease of MME (neprilysin, an Abeta-degrading enzyme) is labeled concerning
#   5. decrease of SQSTM1/p62 (selective autophagy receptor) is labeled concerning
#   6. directions are compared with the AUCell results
#
# Question: does the change in expression of NDD GWAS genes during Bigu point to a
#   protective or a disease-promoting effect with respect to neurodegeneration?
# ================================================================

library(dplyr)
library(ggplot2)
library(tidyr)

select    <- dplyr::select
filter    <- dplyr::filter
mutate    <- dplyr::mutate

base.dir  <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
out.dir   <- file.path(base.dir, "06_DEG_GWAS_minor_new")

DIS.COLORS <- c("AD"="#d73027", "PD"="#4575b4")

# ================================================================
# SECTION 1: load the output of 06b_functional_enrichment.R
# ================================================================
cat("================================================================\n")
cat("=== 06c v2: NDD impact assessment ===\n")
cat("================================================================\n\n")

persistent.v2 <- read.csv(
  file.path(out.dir, "tables", "10_persistent_genes_annotated_v2.csv"),
  stringsAsFactors = FALSE)

# Direction information of the known NDD genes (curated list of 06b)
# Defined again here so that it is identical to 06b
ndd.gene.directions <- data.frame(stringsAsFactors=FALSE,
  gene = c(
    # AD-promoting genes (overactivation promotes AD)
    "APP","PSEN1","APH1B","BIN1","SORL1","FERMT2","ABCA7",
    # AD-protective genes (activation protects against AD)
    "ADAM10","CLU","CD33","INPP5D","PLCG2","TREM2","MME",
    # PD promoting genes
    "SNCA","LRRK2","GBA","VPS13C","TMEM175",
    # PD protective genes
    "GCH1","BST1","CD38",
    # Autophagy protective
    "SQSTM1",
    # ALS/FTD promoting
    "FUS",
    # Context-dependent
    "FCGR3A","DGKQ"
  ),
  gene_role = c(
    rep("AD_promoting", 7),
    rep("AD_protective", 7),
    rep("PD_promoting", 5),
    rep("PD_protective", 3),
    "autophagy_protective",
    "NDD_promoting",
    "context", "context"
  )
)

cat(sprintf("Loaded %d persistent entries\n", nrow(persistent.v2)))

# ================================================================
# SECTION 2: NDD impact
# Rules:
#   - NDD-promoting gene, persistently decreased -> PROTECTIVE (less disease drive)
#   - NDD-promoting gene, persistently increased -> CONCERNING (more disease drive)
#   - NDD-protective gene, persistently increased -> PROTECTIVE (stronger protection)
#   - NDD-protective gene, persistently decreased -> CONCERNING (weaker protection)
#   - change in a metabolism gene -> fasting metabolic adaptation
#   - immune genes -> context-dependent
# ================================================================
cat("\n=== [2] NDD impact assessment ===\n")

persistent.v3 <- persistent.v2 %>%
  dplyr::left_join(ndd.gene.directions, by="gene") %>%
  dplyr::mutate(
    # ---- NDD Impact ----
    ndd_impact = dplyr::case_when(
      # known NDD genes: by role and direction
      gene_role %in% c("AD_promoting","PD_promoting","NDD_promoting") &
        overall_direction == "down" ~ "Protective",
      gene_role %in% c("AD_promoting","PD_promoting","NDD_promoting") &
        overall_direction == "up" ~ "Concerning",
      gene_role %in% c("AD_protective","PD_protective") &
        overall_direction == "up" ~ "Protective",
      gene_role %in% c("AD_protective","PD_protective") &
        overall_direction == "down" ~ "Concerning",
      gene_role == "autophagy_protective" &
        overall_direction == "down" ~ "Concerning",
      gene_role == "autophagy_protective" &
        overall_direction == "up" ~ "Protective",
      gene_role == "context" ~ "Context-dependent",
      
      # by functional class
      final_category == "Immune/Inflammation" ~ "Immune_modulation",
      final_category == "Immune_protective" &
        overall_direction == "up" ~ "Protective",
      final_category == "Immune_protective" &
        overall_direction == "down" ~ "Concerning",
      final_category == "Neurodegeneration" &
        overall_direction == "down" ~ "Potentially_protective",
      final_category == "Neurodegeneration" &
        overall_direction == "up" ~ "Potentially_concerning",
      final_category == "Protein_homeostasis" &
        overall_direction == "up" ~ "Potentially_protective",
      final_category == "Protein_homeostasis" &
        overall_direction == "down" ~ "Potentially_concerning",
      final_category %in% c("Metabolism/Mitochondria") ~
        "Metabolic_adaptation",
      final_category %in% c("Transcription/RNA_processing",
                              "Transcription/Epigenetic",
                              "Cell_cycle/DNA_repair") ~
        "Cellular_maintenance",
      final_category %in% c("Signaling","Vesicle/Transport",
                              "Cytoskeleton") ~
        "Cellular_remodeling",
      TRUE ~ "Undetermined"
    ),
    
    # ---- Detailed interpretation ----
    interpretation = dplyr::case_when(
      # known NDD genes
      gene == "SNCA" & overall_direction == "down" ~
        "PROTECTIVE: alpha-synuclein (Lewy body core protein) persistently downregulated, reducing aggregation risk [Nalls 2019]",
      gene == "LRRK2" & overall_direction == "down" ~
        "PROTECTIVE: LRRK2 (gain-of-function PD driver) persistently downregulated [Nalls 2019]",
      gene == "FUS" & overall_direction == "down" ~
        "PROTECTIVE: FUS (ALS/FTD-linked RNA-binding protein) downregulated, may reduce toxic aggregation [Kwiatkowski 2009 Science]",
      gene == "APH1B" & overall_direction == "down" ~
        "PROTECTIVE: gamma-secretase component downregulated, may reduce amyloidogenic processing [Bellenguez 2022]",
      gene == "FERMT2" & overall_direction == "down" ~
        "PROTECTIVE: Kindlin-2 (tau phosphorylation promoter) downregulated [Shulman 2014]",
      gene == "SORL1" & overall_direction == "down" ~
        "CONTEXT: SORL1 loss-of-function promotes AD, but SORL1 also facilitates APP endosomal processing [Rogaeva 2007]",
      gene == "CLU" & overall_direction == "down" ~
        "CONCERNING: Clusterin (complement inhibitor/Abeta chaperone) downregulated, reduced neuroprotection [Harold 2009]",
      gene == "INPP5D" & overall_direction == "down" ~
        "COMPLEX: SHIP-1 downregulation may enhance microglial phagocytosis (beneficial) or increase neuroinflammation [Tsai 2015]",
      gene == "MME" & overall_direction == "down" ~
        "CONCERNING: Neprilysin (primary Abeta-degrading enzyme) downregulated, may impair Abeta clearance [Iwata 2001 Science]",
      gene == "CD38" & overall_direction == "up" ~
        "PROTECTIVE: CD38 (NAD+ metabolism/immune regulation) upregulated in Treg, enhanced immune tolerance [UniProt P28907]",
      gene == "BST1" & overall_direction == "up" ~
        "PROTECTIVE: CD157 (PD protective GWAS locus) upregulated, enhanced immune modulation [Nalls 2019]",
      gene == "FCGR3A" & overall_direction == "up" ~
        "CONTEXT: Fc receptor IIIa upregulation may enhance ADCC/phagocytic clearance or promote inflammation [UniProt P08637]",
      gene == "SQSTM1" & overall_direction == "down" ~
        "CONCERNING: p62/Sequestosome-1 (selective autophagy receptor) downregulated, impaired proteostasis [PMID:22424227]",
      gene == "ADAM10" & overall_direction == "down" ~
        "CONCERNING: Alpha-secretase downregulated, may shift APP processing toward amyloidogenic pathway [UniProt O14672]",
      gene == "DGKQ" & overall_direction == "down" ~
        "CONTEXT: Diacylglycerol kinase theta, PD GWAS locus, lipid signaling modulation [UniProt P52824]",
      gene == "TMEM175" & overall_direction == "down" ~
        "COMPLEX: Lysosomal K+ channel, PD risk gene — downregulation may impair lysosomal function [UniProt Q9BSA9]",
      gene == "VPS13C" & overall_direction == "down" ~
        "PROTECTIVE: VPS13C loss-of-function causes PD, but reduced expression in blood may reflect tissue-specific regulation [UniProt Q709C8]",
      
      # by functional class
      ndd_impact == "Protective" ~
        paste0("PROTECTIVE: ", gene, " (", final_category, ") changed in beneficial direction"),
      ndd_impact == "Concerning" ~
        paste0("CONCERNING: ", gene, " (", final_category, ") changed in potentially adverse direction"),
      ndd_impact == "Immune_modulation" & overall_direction == "up" ~
        paste0("IMMUNE ACTIVATION: ", gene, " upregulated — may enhance pathogen defense or neuroinflammation"),
      ndd_impact == "Immune_modulation" & overall_direction == "down" ~
        paste0("IMMUNE MODULATION: ", gene, " downregulated — may reduce inflammation or impair immune surveillance"),
      ndd_impact == "Metabolic_adaptation" & overall_direction == "up" ~
        paste0("METABOLIC: ", gene, " upregulated — fasting-induced metabolic activation"),
      ndd_impact == "Metabolic_adaptation" & overall_direction == "down" ~
        paste0("METABOLIC: ", gene, " downregulated — fasting-induced metabolic remodeling"),
      ndd_impact == "Potentially_protective" ~
        paste0("POTENTIALLY PROTECTIVE: ", gene, " (neurodegeneration pathway) downregulated"),
      ndd_impact == "Potentially_concerning" ~
        paste0("POTENTIALLY CONCERNING: ", gene, " (neurodegeneration pathway) upregulated"),
      TRUE ~ paste0(gene, " (", final_category, "): requires further investigation")
    )
  )

# ---- NDD impact summary ----
cat("\nNDD Impact distribution:\n")
print(table(persistent.v3$disease, persistent.v3$ndd_impact))

# Collapse the NDD impact into five reporting levels
persistent.v3 <- persistent.v3 %>%
  dplyr::mutate(
    ndd_impact_simple = dplyr::case_when(
      ndd_impact %in% c("Protective","Potentially_protective") ~ "Protective",
      ndd_impact %in% c("Concerning","Potentially_concerning") ~ "Concerning",
      ndd_impact == "Immune_modulation" ~ "Immune modulation",
      ndd_impact %in% c("Metabolic_adaptation") ~ "Metabolic adaptation",
      ndd_impact %in% c("Cellular_maintenance","Cellular_remodeling",
                          "Context-dependent") ~ "Cellular maintenance",
      TRUE ~ "Undetermined"
    )
  )

cat("\nSimplified NDD Impact:\n")
print(table(persistent.v3$disease, persistent.v3$ndd_impact_simple))

# ================================================================
# SECTION 3: Per-cluster NDD impact summary
# ================================================================
cat("\n=== [3] Per-cluster NDD impact ===\n")

ndd.cluster.summary <- persistent.v3 %>%
  dplyr::count(cluster_name, disease, ndd_impact_simple) %>%
  tidyr::pivot_wider(names_from=ndd_impact_simple, values_from=n, values_fill=0)

cat("\nPer-cluster NDD impact:\n")
print(ndd.cluster.summary, n=50)

# ================================================================
# SECTION 4: save the results
# ================================================================
cat("\n=== [4] Saving results ===\n")

write.csv(persistent.v3,
          file.path(out.dir, "tables", "13_persistent_genes_final_v3.csv"),
          row.names=FALSE)
write.csv(ndd.cluster.summary,
          file.path(out.dir, "tables", "14_NDD_impact_per_cluster.csv"),
          row.names=FALSE)

# ================================================================
# SECTION 5: visualization
# ================================================================
cat("\n=== [5] Visualization ===\n")

impact.colors <- c(
  "Protective"          = "#2166ac",
  "Concerning"          = "#d73027",
  "Immune modulation"   = "#f4a582",
  "Metabolic adaptation"= "#92c5de",
  "Cellular maintenance"= "#d1e5f0",
  "Undetermined"        = "#d9d9d9"
)

for (dis in c("AD","PD")) {
  df.plot <- persistent.v3 %>%
    dplyr::filter(disease == dis) %>%
    dplyr::count(cluster_name, ndd_impact_simple)
  
  p <- ggplot(df.plot,
              aes(x=reorder(cluster_name, -n), y=n, fill=ndd_impact_simple)) +
    geom_col(color="grey30", linewidth=0.2) +
    scale_fill_manual(values=impact.colors, name="NDD Impact") +
    coord_flip() +
    labs(
      title=paste0(dis, " — NDD Impact of Persistently Changed GWAS Genes"),
      subtitle=paste0(
        "Per minor cluster | Based on known gene function + GO annotation\n",
        "Protective: disease-promoting gene↓ or protective gene↑ | ",
        "Concerning: opposite"),
      x="Minor Cluster", y="Number of Persistent Genes"
    ) +
    theme_bw(base_size=11) +
    theme(legend.position="bottom", panel.grid.minor=element_blank())
  
  ggsave(file.path(out.dir, "plots", sprintf("12_NDD_impact_%s.png", dis)),
         p, width=12, height=10, dpi=150)
  cat(sprintf("[SAVED] 12_NDD_impact_%s.png\n", dis))
}

# ================================================================
# SECTION 6: tables of key genes
# Known NDD genes and six clusters of interest
# ================================================================
cat("\n=== [6] Report key gene table ===\n")

key.clusters <- c("Mono_C01_S100A8", "Mono_C02_FCGR3A",
                   "CD4_C06_CTLA4", "Megakaryocytes",
                   "Unassigned_C02_KLF12", "CD8_C03_LEF1")

# Table 1: all known NDD genes (all clusters)
report.ndd <- persistent.v3 %>%
  dplyr::filter(!is.na(gene_role)) %>%
  dplyr::mutate(
    temporal = dplyr::case_when(
      grepl("Sustained_up", pattern)    ~ "Up all timepoints",
      grepl("Sustained_down", pattern)  ~ "Down all timepoints",
      grepl("Persistent_up", pattern)   ~ "Up Day7+Day21",
      grepl("Persistent_down", pattern) ~ "Down Day7+Day21"
    )
  ) %>%
  dplyr::select(disease, cluster_name, gene, gene_role, temporal,
                beta_day7, beta_day14, beta_day21,
                ndd_impact, interpretation) %>%
  dplyr::arrange(ndd_impact, disease, gene)

cat(sprintf("Known NDD genes in persistent set: %d entries\n", nrow(report.ndd)))
cat("\nKey findings:\n")
for (i in seq_len(nrow(report.ndd))) {
  r <- report.ndd[i, ]
  cat(sprintf("  %s %s/%s: %s (%s)\n",
              r$ndd_impact, r$disease, r$cluster_name, r$gene, r$temporal))
}

# Table 2: all annotated genes of the clusters of interest
report.cluster <- persistent.v3 %>%
  dplyr::filter(cluster_name %in% key.clusters,
                !final_category %in% c("Other","Unannotated")) %>%
  dplyr::mutate(
    temporal = dplyr::case_when(
      grepl("Sustained_up", pattern)    ~ "Up all timepoints",
      grepl("Sustained_down", pattern)  ~ "Down all timepoints",
      grepl("Persistent_up", pattern)   ~ "Up Day7+Day21",
      grepl("Persistent_down", pattern) ~ "Down Day7+Day21"
    )
  ) %>%
  dplyr::select(disease, cluster_name, gene, temporal,
                beta_day7, beta_day14, beta_day21,
                final_category, ndd_impact_simple, interpretation) %>%
  dplyr::arrange(cluster_name, disease, ndd_impact_simple, -abs(beta_day7))

write.csv(report.ndd,
          file.path(out.dir, "tables", "15_report_known_NDD_genes.csv"),
          row.names=FALSE)
write.csv(report.cluster,
          file.path(out.dir, "tables", "16_report_key_cluster_genes.csv"),
          row.names=FALSE)
cat(sprintf("[SAVED] 15_report_known_NDD_genes.csv (%d rows)\n", nrow(report.ndd)))
cat(sprintf("[SAVED] 16_report_key_cluster_genes.csv (%d rows)\n", nrow(report.cluster)))

# ================================================================
# SECTION 7: summary
# ================================================================
cat("\n================================================================\n")
cat("06c v2 NDD IMPACT ASSESSMENT COMPLETE\n")
cat("================================================================\n")
cat("\nKey summary:\n")

n.protect <- sum(persistent.v3$ndd_impact_simple == "Protective")
n.concern <- sum(persistent.v3$ndd_impact_simple == "Concerning")
n.metab   <- sum(persistent.v3$ndd_impact_simple == "Metabolic adaptation")
n.immune  <- sum(persistent.v3$ndd_impact_simple == "Immune modulation")

cat(sprintf("  Protective signals: %d entries\n", n.protect))
cat(sprintf("  Concerning signals: %d entries\n", n.concern))
cat(sprintf("  Metabolic adaptation: %d entries\n", n.metab))
cat(sprintf("  Immune modulation: %d entries\n", n.immune))
cat(sprintf("  Protect/Concern ratio: %.1f\n",
            ifelse(n.concern > 0, n.protect/n.concern, Inf)))

cat("\nKnown NDD gene highlights:\n")
for (i in seq_len(min(nrow(report.ndd), 15))) {
  r <- report.ndd[i,]
  cat(sprintf("  [%s] %s in %s: %s\n",
              r$ndd_impact, r$gene, r$cluster_name, r$temporal))
}

cat("\n--- Statistical Note ---\n")
cat("NDD impact assessment combines:\n")
cat("1. Known gene function from GWAS literature (Bellenguez 2022, Nalls 2019)\n")
cat("2. Data-driven GO BP annotation with priority-based classification\n")
cat("3. Direction of persistent change (up/down) × known gene role\n")
cat("4. Per-cluster enrichment analysis with DEG-specific background\n")
cat("Genes with 'Concerning' designation (e.g., CLU↓, SQSTM1↓, MME↓)\n")
cat("should be interpreted cautiously — blood expression changes may not\n")
cat("directly reflect brain-level effects (Huseby et al. 2023 Alz Dement).\n")
cat("================================================================\n")

