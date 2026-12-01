# ================================================================
# Bigu scRNA-seq - 06b_functional_enrichment.R
#
# Functional classification and enrichment of the persistent GWAS-overlap genes:
#   1. GO-based classes are matched in priority order: specific classes (Immune, Neurodegeneration, ...)
#      take precedence over Metabolism, so that the generic term "metabolic process" does not dominate
#   2. per-cluster enrichment uses the DEGs of that cluster as the background
#   3. known NDD genes are classified by a curated list that overrides the data-driven class
#   4. Transcription/RNA_processing and Epigenetic are separate classes
#   5. a Cell_cycle/DNA_repair class is included
#
# Question: which genes in which minor clusters change persistently during Bigu, and is each
#   change disease-promoting or protective with respect to neurodegeneration?
# ================================================================

options(future.globals.maxSize = 2000 * 1024^2)

# ---- Repositories ----
options(BioC_mirror = "https://bioconductor.org")
options(repos = c(CRAN = "https://cran.rstudio.com/"))

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(GO.db)
library(ggplot2)
library(dplyr)
library(tidyr)
library(readxl)

select    <- dplyr::select
filter    <- dplyr::filter
mutate    <- dplyr::mutate
summarise <- dplyr::summarise
arrange   <- dplyr::arrange
group_by  <- dplyr::group_by

set.seed(42)

base.dir  <- Sys.getenv("BIGU_BASE")   # project data directory, see README
if (!nzchar(base.dir) || !dir.exists(base.dir)) stop("Set the environment variable BIGU_BASE to the project data directory (see README).")
deg.dir  <- file.path(base.dir, "DEGs")
out.dir   <- file.path(base.dir, "06_DEG_GWAS_minor_new")

DIS.COLORS <- c("AD"="#d73027", "PD"="#4575b4")

# ================================================================
# SECTION 1: load data
# ================================================================
cat("================================================================\n")
cat("=== 06b v2: Functional enrichment (corrected) ===\n")
cat("================================================================\n\n")

ann <- read.csv(file.path(out.dir, "tables", "07_overlap_annotated.csv"),
                stringsAsFactors = FALSE)

persistent <- ann %>%
  dplyr::filter(grepl("Persistent|Sustained", pattern))

cat(sprintf("Persistent entries: %d | Unique genes: %d\n",
            nrow(persistent), length(unique(persistent$gene))))

# Load the cluster mapping (for the per-cluster background)
results.rds <- readRDS(file.path(out.dir, "rds", "analysis_results.rds"))
cluster.map <- results.rds$cluster.map

# ================================================================
# SECTION 2: curated classification of known NDD genes
# ================================================================
cat("\n=== [2] Known NDD gene classification ===\n")

known.ndd.genes <- data.frame(
  gene = character(), known_category = character(),
  known_note = character(), ndd_direction = character(),
  stringsAsFactors = FALSE
)

kn <- function(g, cat, note, dir) {
  known.ndd.genes <<- rbind(known.ndd.genes,
    data.frame(gene=g, known_category=cat, known_note=note,
               ndd_direction=dir, stringsAsFactors=FALSE))
}

# ---- AD core pathway genes ----
kn("APP",    "Neurodegeneration", "Amyloid precursor protein [UniProt P05067]", "promoting")
kn("PSEN1",  "Neurodegeneration", "Presenilin 1, gamma-secretase [UniProt P49768]", "promoting")
kn("ADAM10", "Neurodegeneration", "Alpha-secretase, non-amyloidogenic cleavage [UniProt O14672]", "protective")
kn("APH1B",  "Neurodegeneration", "Gamma-secretase component [UniProt Q8WW43]", "promoting")
kn("BIN1",   "Neurodegeneration", "Endocytosis/tau propagation [Chapuis 2013 Mol Psychiatry]", "promoting")
kn("SORL1",  "Neurodegeneration", "APP trafficking receptor [Rogaeva 2007 Nat Genet]", "promoting")
kn("FERMT2", "Neurodegeneration", "Kindlin-2, tau phosphorylation [Shulman 2014]", "promoting")
kn("CLU",    "Immune_protective", "Clusterin, complement inhibition + Abeta clearance [Harold 2009 Nat Genet]", "protective")
kn("CD33",   "Immune_protective", "Siglec-3, inhibitory receptor reduces inflammation [Bradshaw 2013 Nat Neurosci]", "protective")
kn("INPP5D", "Immune_protective", "SHIP-1, negative regulator of PI3K/immune activation [Tsai 2015 Am J Hum Genet]", "protective")
kn("PLCG2",  "Immune_protective", "PLCgamma2, P522R protective variant [Sims 2017 Nat Genet]", "protective")
kn("ABCA7",  "Neurodegeneration", "ABC transporter, lipid metabolism/Abeta [Steinberg 2015]", "promoting")
kn("TREM2",  "Immune_protective", "Microglial activation, loss-of-function promotes pathology [Guerreiro 2013 NEJM]", "protective")
kn("MME",    "Neurodegeneration", "Neprilysin, Abeta-degrading enzyme [Iwata 2001 Science; UniProt P08473]", "protective")

# ---- PD core pathway genes ----
kn("SNCA",   "Neurodegeneration", "Alpha-synuclein, Lewy body core [UniProt P37840]", "promoting")
kn("LRRK2",  "Neurodegeneration", "Leucine-rich repeat kinase 2 [UniProt Q5S007]", "promoting")
kn("GBA",    "Neurodegeneration", "Glucocerebrosidase, lysosomal [UniProt P04062]", "promoting")
kn("VPS13C", "Neurodegeneration", "Vacuolar sorting, mitophagy [UniProt Q709C8]", "promoting")
kn("TMEM175","Neurodegeneration", "Lysosomal K+ channel [UniProt Q9BSA9]", "promoting")
kn("GCH1",   "Neurodegeneration", "GTP cyclohydrolase 1, dopamine synthesis [UniProt P30793]", "protective")
kn("DGKQ",   "Signaling",         "Diacylglycerol kinase theta [UniProt P52824]", "context")
kn("BST1",   "Immune_protective", "CD157, immune modulation [Nalls 2019 Lancet Neurol]", "protective")
kn("CD38",   "Immune_protective", "NAD+ metabolism/immune regulation [UniProt P28907]", "protective")
kn("FCGR3A", "Immune/Inflammation","Fc receptor IIIa, ADCC/phagocytosis [UniProt P08637; KEGG hsa04666]", "context")

# ---- Corrections of misclassified key genes ----
kn("FUS",    "Neurodegeneration", "RNA-binding protein, FUS mutations cause ALS/FTD [Kwiatkowski 2009 Science]", "promoting")
kn("SQSTM1", "Protein_homeostasis","p62/Sequestosome-1, selective autophagy receptor [PMID:22424227]", "protective")
kn("BRCA1",  "Cell_cycle/DNA_repair","DNA double-strand break repair [UniProt P38398; KEGG hsa03440]", "context")

# ---- RNA processing/splicing (otherwise misclassified as Metabolism) ----
kn("SRSF1",  "Transcription/RNA_processing", "SR splicing factor 1 [UniProt Q07955]", "context")
kn("PRPF8",  "Transcription/RNA_processing", "Pre-mRNA processing factor 8, spliceosome core [UniProt Q6P2Q9]", "context")
kn("SMG6",   "Transcription/RNA_processing", "Nonsense-mediated mRNA decay [UniProt Q86US8]", "context")
kn("EFTUD2", "Transcription/RNA_processing", "Spliceosome GTPase [UniProt Q15029]", "context")
kn("CPSF1",  "Transcription/RNA_processing", "mRNA 3'-end processing [UniProt Q10570]", "context")
kn("LSM7",   "Transcription/RNA_processing", "Sm-like protein, mRNA decay/splicing [UniProt Q9UK45]", "context")
kn("LSM12",  "Transcription/RNA_processing", "LSM domain, RNA processing [UniProt Q3MHD2]", "context")
kn("CLK2",   "Transcription/RNA_processing", "CDC-like kinase 2, splicing regulation [UniProt P49760]", "context")
kn("POLR2A", "Transcription/RNA_processing", "RNA Polymerase II largest subunit [UniProt P24928]", "context")
kn("WDR18",  "Transcription/RNA_processing", "WD repeat, ribosome biogenesis [UniProt Q9BV38]", "context")
kn("POLD1",  "Cell_cycle/DNA_repair", "DNA polymerase delta catalytic subunit [UniProt P28340]", "context")

# ---- Epigenetic/chromatin (otherwise misclassified as Metabolism) ----
kn("SRCAP",  "Transcription/Epigenetic", "SWR1 chromatin remodeling, H2A.Z deposition [UniProt Q6ZRS2]", "context")
kn("CHD3",   "Transcription/Epigenetic", "NuRD chromatin remodeling complex [UniProt Q12873]", "context")
kn("MTA1",   "Transcription/Epigenetic", "NuRD complex, metastasis-associated [UniProt Q13330]", "context")
kn("DOT1L",  "Transcription/Epigenetic", "H3K79 methyltransferase [UniProt Q8TEK3]", "context")
kn("EED",    "Transcription/Epigenetic", "PRC2 Polycomb repressive complex [UniProt O75530]", "context")
kn("JADE2",  "Transcription/Epigenetic", "HBO1 histone acetyltransferase complex [UniProt Q9NQC1]", "context")
kn("TCF25",  "Transcription/Epigenetic", "Transcription factor 25 [UniProt Q9BQ70]", "context")
kn("SUPT4H1","Transcription/Epigenetic", "Transcription elongation factor SPT4 [UniProt O00267]", "context")
kn("CCNH",   "Cell_cycle/DNA_repair", "Cyclin H, CDK-activating kinase / TFIIH [UniProt P51946]", "context")

cat(sprintf("Known NDD gene annotations: %d genes\n", nrow(known.ndd.genes)))

# ================================================================
# SECTION 3: GO-based classification by priority matching
# ================================================================
cat("\n=== [3] Improved GO-based classification ===\n")

all.persist.genes <- unique(persistent$gene)

gene.entrez <- tryCatch({
  bitr(all.persist.genes, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
}, error=function(e) data.frame(SYMBOL=character(), ENTREZID=character()))

cat(sprintf("Mapped %d / %d genes to Entrez\n",
            nrow(gene.entrez), length(all.persist.genes)))

gene.go <- tryCatch({
  AnnotationDbi::select(org.Hs.eg.db, keys=gene.entrez$ENTREZID,
                        columns=c("GOALL","ONTOLOGYALL"), keytype="ENTREZID") %>%
    dplyr::filter(ONTOLOGYALL == "BP") %>%
    dplyr::left_join(gene.entrez, by="ENTREZID")
}, error=function(e) data.frame())

if (nrow(gene.go) > 0) {
  go.terms <- AnnotationDbi::select(GO.db, keys=unique(na.omit(gene.go$GOALL)),
                                     columns="TERM", keytype="GOID")
  gene.go <- gene.go %>% dplyr::left_join(go.terms, by=c("GOALL"="GOID"))
}

# Priority keywords (earlier entries take precedence; Metabolism is matched last)
priority.keywords <- list(
  "Neurodegeneration" = c(
    "neurodegen", "amyloid", "tau protein", "synuclein",
    "dopamin", "synaptic vesicle", "axon guidance", "myelin",
    "neurotroph", "neuron death", "neuron apoptosis"
  ),
  "Immune/Inflammation" = c(
    "immune response", "inflammatory response", "innate immune",
    "adaptive immune", "cytokine", "chemokine", "interleukin",
    "interferon", "T cell activation", "B cell activation",
    "lymphocyte", "leukocyte activation", "macrophage",
    "phagocytosis", "complement activation", "antigen process",
    "antigen present", "MHC class", "toll-like receptor",
    "NF-kappa", "defense response to", "natural killer"
  ),
  "Protein_homeostasis" = c(
    "proteasom", "ubiquitin-dependent protein catabolic",
    "autophagy", "aggrephagy", "mitophagy",
    "protein folding", "unfolded protein response",
    "endoplasmic reticulum stress", "chaperone-mediated",
    "lysosomal", "protein quality control"
  ),
  "Cell_cycle/DNA_repair" = c(
    "cell cycle", "mitotic", "DNA repair", "DNA replication",
    "chromosome segregation", "chromosome condensation",
    "mismatch repair", "base excision repair",
    "nucleotide excision repair", "double-strand break"
  ),
  "Transcription/RNA_processing" = c(
    "mRNA splicing", "RNA splicing", "spliceosom",
    "mRNA processing", "RNA processing", "nonsense-mediated",
    "mRNA transport", "RNA transport", "transcription by RNA polymerase",
    "mRNA 3'-end", "mRNA capping", "RNA polymerase"
  ),
  "Transcription/Epigenetic" = c(
    "chromatin remodeling", "histone modif", "histone acetyl",
    "histone methyl", "histone deacetyl", "chromatin organization",
    "Polycomb", "epigenetic", "DNA methylation"
  ),
  "Signaling" = c(
    "signal transduction", "protein phosphorylation",
    "MAPK cascade", "Wnt signaling", "Notch signaling",
    "PI3K", "mTOR signaling", "GTPase", "Ras protein signal",
    "receptor signaling pathway", "kinase activity"
  ),
  "Vesicle/Transport" = c(
    "vesicle-mediated transport", "endocytosis", "exocytosis",
    "intracellular protein transport", "Golgi", "secretory pathway",
    "membrane trafficking", "endosome", "vesicle docking"
  ),
  "Cell_death/Apoptosis" = c(
    "apoptotic process", "programmed cell death", "necroptosis",
    "pyroptosis", "caspase"
  ),
  "Cytoskeleton" = c(
    "actin cytoskeleton", "microtubule", "cytoskeleton organization",
    "cell migration", "focal adhesion"
  ),
  # Metabolism is matched last (narrow keywords, without the generic "metabolic process")
  "Metabolism/Mitochondria" = c(
    "mitochondrial respiratory chain", "oxidative phosphorylation",
    "electron transport chain", "ATP synthesis coupled",
    "fatty acid beta-oxidation", "fatty acid metabolic",
    "lipid metabolic process", "cholesterol biosynthetic",
    "glycolytic process", "tricarboxylic acid cycle",
    "amino acid catabolic", "glucose metabolic",
    "mitochondrion organization", "mitochondrial translation"
  )
)

classify_gene_priority <- function(gene.symbol) {
  if (gene.symbol %in% known.ndd.genes$gene) {
    return(known.ndd.genes$known_category[known.ndd.genes$gene == gene.symbol][1])
  }
  terms <- gene.go %>%
    dplyr::filter(SYMBOL == gene.symbol) %>%
    dplyr::pull(TERM) %>% unique() %>% tolower()
  if (length(terms) == 0) return("Unannotated")
  
  for (cat.name in names(priority.keywords)) {
    kws <- tolower(priority.keywords[[cat.name]])
    hits <- sum(sapply(kws, function(kw) sum(grepl(kw, terms, fixed=TRUE))))
    if (hits >= 2) return(cat.name)
  }
  for (cat.name in names(priority.keywords)) {
    kws <- tolower(priority.keywords[[cat.name]])
    hits <- sum(sapply(kws, function(kw) sum(grepl(kw, terms, fixed=TRUE))))
    if (hits >= 1) return(cat.name)
  }
  return("Other")
}

cat("Classifying genes with priority logic...\n")
gene.categories.v2 <- data.frame(gene=all.persist.genes, stringsAsFactors=FALSE) %>%
  dplyr::rowwise() %>%
  dplyr::mutate(category_v2 = classify_gene_priority(gene)) %>%
  dplyr::ungroup()

# Non-coding RNA
noncoding.pat <- c("^LINC", "-AS1$", "-DT$", "^MIR", "^SNOR",
                    "^HCG", "^LOC", "STAG3L5P", "TSBP1-AS1")
is.nc <- sapply(gene.categories.v2$gene, function(g)
  any(sapply(noncoding.pat, function(p) grepl(p, g))))
gene.categories.v2$category_v2[is.nc &
  gene.categories.v2$category_v2 %in% c("Other","Unannotated")] <- "Regulatory_RNA"

cat("\nCategory distribution (v2):\n")
print(table(gene.categories.v2$category_v2))

# ================================================================
# SECTION 4: enrichment analysis
# ================================================================
cat("\n=== [4] Enrichment analysis ===\n")

run_enrichment <- function(gene.symbols, bg.symbols, label, out.prefix) {
  if (length(gene.symbols) < 5) {
    cat(sprintf("  %s: too few genes (%d), skipping\n", label, length(gene.symbols)))
    return(NULL)
  }
  gene.map <- tryCatch(
    bitr(gene.symbols, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db),
    error=function(e) NULL)
  if (is.null(gene.map) || nrow(gene.map) < 3) return(NULL)
  
  bg.entrez <- NULL
  if (!is.null(bg.symbols) && length(bg.symbols) > 0) {
    bg.map <- tryCatch(
      bitr(bg.symbols, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db),
      error=function(e) NULL)
    if (!is.null(bg.map)) bg.entrez <- unique(bg.map$ENTREZID)
  }
  cat(sprintf("  %s: %d genes (bg: %s)\n", label, nrow(gene.map),
              ifelse(is.null(bg.entrez), "genome", as.character(length(bg.entrez)))))
  entrez.ids <- unique(gene.map$ENTREZID)
  
  ego <- tryCatch(
    enrichGO(gene=entrez.ids, universe=bg.entrez, OrgDb=org.Hs.eg.db,
             ont="BP", pAdjustMethod="BH", pvalueCutoff=0.05, qvalueCutoff=0.1,
             readable=TRUE),
    error=function(e) NULL)
  ekegg <- tryCatch(
    enrichKEGG(gene=entrez.ids, organism="hsa",
               pAdjustMethod="BH", pvalueCutoff=0.05, qvalueCutoff=0.1),
    error=function(e) NULL)
  
  if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    n.show <- min(20, nrow(as.data.frame(ego)))
    p.go <- dotplot(ego, showCategory=n.show) +
      labs(title=paste0(label, " — GO Biological Process"),
           subtitle=ifelse(is.null(bg.entrez),
             paste0(nrow(gene.map), " genes | genome background"),
             paste0(nrow(gene.map), " genes | cluster DEG background (",
                    length(bg.entrez), ")"))) +
      theme(axis.text.y=element_text(size=8))
    ggsave(file.path(out.dir, "plots", paste0(out.prefix, "_GO_BP.png")),
           p.go, width=10, height=max(5, n.show*0.35), dpi=150)
    cat(sprintf("  [SAVED] %s_GO_BP.png (%d terms)\n", out.prefix, nrow(as.data.frame(ego))))
  }
  if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
    n.show <- min(20, nrow(as.data.frame(ekegg)))
    p.kegg <- dotplot(ekegg, showCategory=n.show) +
      labs(title=paste0(label, " — KEGG Pathways")) +
      theme(axis.text.y=element_text(size=8))
    ggsave(file.path(out.dir, "plots", paste0(out.prefix, "_KEGG.png")),
           p.kegg, width=10, height=max(5, n.show*0.35), dpi=150)
    cat(sprintf("  [SAVED] %s_KEGG.png (%d pathways)\n", out.prefix, nrow(as.data.frame(ekegg))))
  }
  list(GO=ego, KEGG=ekegg, gene_map=gene.map)
}

# Global enrichment
cat("\n--- Global enrichment ---\n")
for (dis in c("AD","PD")) {
  for (dir in c("up","down")) {
    genes <- persistent %>%
      dplyr::filter(disease==dis, overall_direction==dir) %>%
      dplyr::pull(gene) %>% unique()
    run_enrichment(genes, NULL, paste0(dis,"_persistent_",dir),
                   paste0("08_global_",dis,"_",dir))
  }
}

# Per-cluster enrichment with DEG background
cat("\n--- Per-cluster enrichment (DEG background) ---\n")
all.cluster.enrichment <- data.frame()

cl.counts <- persistent %>%
  dplyr::group_by(cluster_name, disease) %>%
  dplyr::summarise(n_genes=dplyr::n_distinct(gene), .groups="drop") %>%
  dplyr::filter(n_genes >= 10)

for (i in seq_len(nrow(cl.counts))) {
  ct  <- cl.counts$cluster_name[i]
  dis <- cl.counts$disease[i]
  genes <- persistent %>%
    dplyr::filter(cluster_name==ct, disease==dis) %>%
    dplyr::pull(gene) %>% unique()
  
  ct.num <- cluster.map$cluster_num[cluster.map$minor_fixed == ct]
  bg.genes <- NULL
  if (length(ct.num) == 1) {
    deg.fn <- file.path(deg.dir, paste0("cluster_", ct.num, ".xlsx"))
    if (file.exists(deg.fn)) bg.genes <- unique(readxl::read_excel(deg.fn)$outcome)
  }
  
  label <- paste0(dis, "/", ct)
  prefix <- paste0("08_cluster_", dis, "_", gsub("[^A-Za-z0-9]","",ct))
  res <- run_enrichment(genes, bg.genes, label, prefix)
  
  for (src in c("GO","KEGG")) {
    if (!is.null(res[[src]]) && nrow(as.data.frame(res[[src]])) > 0) {
      df.tmp <- as.data.frame(res[[src]])
      df.tmp$cluster_name <- ct; df.tmp$disease <- dis
      df.tmp$source <- ifelse(src=="GO","GO_BP","KEGG")
      all.cluster.enrichment <- rbind(all.cluster.enrichment,
        df.tmp[, c("cluster_name","disease","source","ID","Description",
                    "GeneRatio","pvalue","p.adjust","qvalue","geneID","Count")])
    }
  }
}

write.csv(all.cluster.enrichment,
          file.path(out.dir, "tables", "09_enrichment_per_cluster.csv"), row.names=FALSE)
cat(sprintf("\n[SAVED] 09_enrichment_per_cluster.csv (%d rows)\n", nrow(all.cluster.enrichment)))

# ================================================================
# SECTION 5: merge the classifications and save
# ================================================================
cat("\n=== [5] Merging classifications ===\n")

persistent.v2 <- persistent %>%
  dplyr::left_join(gene.categories.v2, by="gene") %>%
  dplyr::left_join(known.ndd.genes %>% dplyr::select(gene, known_category, ndd_direction),
                   by="gene") %>%
  dplyr::mutate(final_category = dplyr::case_when(
    !is.na(known_category) ~ known_category,
    TRUE ~ category_v2
  ))

cat("\nFinal category distribution (v2):\n")
print(table(persistent.v2$disease, persistent.v2$final_category))

write.csv(persistent.v2,
          file.path(out.dir, "tables", "10_persistent_genes_annotated_v2.csv"), row.names=FALSE)
write.csv(
  persistent.v2 %>%
    dplyr::group_by(cluster_name, disease, final_category) %>%
    dplyr::summarise(n_genes=n(), genes=paste(sort(unique(gene)), collapse="; "), .groups="drop") %>%
    dplyr::arrange(cluster_name, disease, -n_genes),
  file.path(out.dir, "tables", "11_category_summary_per_cluster.csv"), row.names=FALSE)
cat("[SAVED] 10_persistent_genes_annotated_v2.csv, 11_category_summary_per_cluster.csv\n")

# ================================================================
# SECTION 6: visualization
# ================================================================
cat("\n=== [6] Visualization ===\n")

cat.count <- persistent.v2 %>%
  dplyr::count(disease, final_category) %>%
  dplyr::filter(!final_category %in% c("Other","Unannotated"))

p.cat <- ggplot(cat.count, aes(x=reorder(final_category, n), y=n, fill=disease)) +
  geom_col(position="dodge", color="grey30", linewidth=0.3) +
  scale_fill_manual(values=DIS.COLORS, name="Disease") + coord_flip() +
  labs(title="Functional Categories of Persistently Changed GWAS Genes (Minor Clusters)",
       subtitle="Priority GO annotation + known NDD gene overlay | Metabolism de-prioritized",
       x="Functional Category", y="Number of Gene Entries") +
  theme_bw(base_size=12) + theme(legend.position="bottom")
ggsave(file.path(out.dir, "plots", "09_functional_categories_v2.png"),
       p.cat, width=12, height=7, dpi=150)

heat.data <- persistent.v2 %>%
  dplyr::filter(!final_category %in% c("Other","Unannotated")) %>%
  dplyr::count(cluster_name, disease, final_category) %>%
  tidyr::unite("cluster_disease", cluster_name, disease, sep=" | ")
p.heat <- ggplot(heat.data, aes(x=final_category, y=cluster_disease, fill=n)) +
  geom_tile(color="white", linewidth=0.5) +
  geom_text(aes(label=n), size=2.2) +
  scale_fill_gradient(low="#f7f7f7", high="#d73027", name="Count") +
  labs(title="Persistent GWAS Gene Categories per Minor Cluster",
       x="Functional Category", y="Cluster | Disease") +
  theme_bw(base_size=9) +
  theme(axis.text.x=element_text(angle=40, hjust=1, size=7),
        axis.text.y=element_text(size=6.5), panel.grid=element_blank())
ggsave(file.path(out.dir, "plots", "10_category_cluster_heatmap.png"),
       p.heat, width=15, height=15, dpi=150)
cat("[SAVED] 09_functional_categories_v2.png, 10_category_cluster_heatmap.png\n")

cat("\n================================================================\n")
cat("06b v2 COMPLETE\n")
cat("================================================================\n")

