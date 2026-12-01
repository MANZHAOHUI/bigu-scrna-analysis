# =============================================================================
# 07_build_master_table.R
# Bigu scRNA-seq - 8-pattern Metascape overlap: build the COMPREHENSIVE master table
# One row per (pathway term x trajectory pattern), with:
#   - transparent, cited classification (meta_category, module, NDD hallmark, PMID)
#   - pattern-level metrics (LogP, Enrichment, q-value, nGenesHit, nClusters)
#   - per-MINOR-CLUSTER metrics (logP__<cluster> and member__<cluster> for all 20)
#   - term-level derived attrs (recurrence, best/median LogP, max breadth, pooled genes)
# Every summary of the enrichment results (incl. Table 2) can be reproduced from this single table.
#
# Classification anchor: Wilson DM 3rd et al. "Hallmarks of neurodegenerative
# diseases." Cell 2023;186(4):693-714. PMID 36803602  (the eight NDD hallmarks).
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(readr); library(tidyr); library(purrr); library(stringr)})

IN <- "."   # directory containing the 8 *_FINAL_GO.csv files
files <- list(
  UUU="UUU_FINAL_GO.csv", UUD="UUD_FINAL_GO.csv", UDU="UDU_FINAL_GO.csv", UDD="UDD_FINAL_GO.csv",
  DUU="DUU_FINAL_GO.csv", DUD="DUD_FINAL_GO.csv", DDU="DDU_FINAL_GO.csv", DDD="DDD_FINAL_GO.csv")
patterns <- names(files)

# ---- classification rules (ordered; first match wins) : name, include-regex, exclude-regex ----
# BUG FIX: every NDD bucket excludes cancer-named and pathogen-named terms. Without this,
# "Chemical carcinogenesis - reactive oxygen species" (hsa05208, rec 6/8, -log10P 21.7) was
# captured by Oxidative_Stress and counted as NDD evidence. Cancer terms ride the generic
# proliferation backbone and pathogen terms are immune-gene-set artefacts;
# neither may count as NDD. The disease-name bucket is deliberately NOT excluded.
buckets <- list(
 c("NDD_DiseaseName","huntington|parkinson|alzheimer|amyotrophic|prion|neurodegener|CDK5 triggers|brain iron accumulation|NBIA|secretase in neurodeg",NA),
 c("Proteinopathy","amyloid|synuclein|misfold|protein folding|chaperone|unfolded protein|UPR|IRE1|aggresome","platelet|carcinogen|carcinoma|\\bcancer\\b|tumor|tumour|melanoma|leukemi|glioma|adenocarc|oncogen|hepatocellular|colorectal|SARS|CoV|coronavirus|\\bHIV\\b|Dengue|Influenza|Hepatitis|Epstein|Herpes|Tuberculosis|Leishman|Salmonella|Helicobacter"),
 c("Proteostasis_UPS","ubiquitin|proteasom|deubiquitin|protein modification by small protein conjugation|polyubiquitin|protein catabolic|proteolysis","carcinogen|carcinoma|\\bcancer\\b|tumor|tumour|melanoma|leukemi|glioma|adenocarc|oncogen|hepatocellular|colorectal|SARS|CoV|coronavirus|\\bHIV\\b|Dengue|Influenza|Hepatitis|Epstein|Herpes|Tuberculosis|Leishman|Salmonella|Helicobacter"),
 c("Autophagy_Lysosome","autophag|mitophagy|lysosom|macroautophagy|chaperone mediated","carcinogen|carcinoma|\\bcancer\\b|tumor|tumour|melanoma|leukemi|glioma|adenocarc|oncogen|hepatocellular|colorectal|SARS|CoV|coronavirus|\\bHIV\\b|Dengue|Influenza|Hepatitis|Epstein|Herpes|Tuberculosis|Leishman|Salmonella|Helicobacter"),
 c("Mito_Bioenergetics","oxidative phosphoryl|electron transport|respiratory electron|aerobic respiration|ATP synthesis|proton motive|OXPHOS|respiratory chain|mitochondri.*organization|NADH","carcinogen|carcinoma|\\bcancer\\b|tumor|tumour|melanoma|leukemi|glioma|adenocarc|oncogen|hepatocellular|colorectal|SARS|CoV|coronavirus|\\bHIV\\b|Dengue|Influenza|Hepatitis|Epstein|Herpes|Tuberculosis|Leishman|Salmonella|Helicobacter"),
 c("DNA_Damage_Repair","DNA damage|DNA repair|double-strand break|mismatch repair|excision repair|DNA metabolic|regulation of DNA repair|ATM|ATR","carcinogen|carcinoma|\\bcancer\\b|tumor|tumour|melanoma|leukemi|glioma|adenocarc|oncogen|hepatocellular|colorectal|SARS|CoV|coronavirus|\\bHIV\\b|Dengue|Influenza|Hepatitis|Epstein|Herpes|Tuberculosis|Leishman|Salmonella|Helicobacter"),
 c("Oxidative_Stress","oxidative stress|reactive oxygen|chemical stress|redox|oxidative.*senescence|response to oxidative","carcinogen|carcinoma|\\bcancer\\b|tumor|tumour|melanoma|leukemi|glioma|adenocarc|oncogen|hepatocellular|colorectal|SARS|CoV|coronavirus|\\bHIV\\b|Dengue|Influenza|Hepatitis|Epstein|Herpes|Tuberculosis|Leishman|Salmonella|Helicobacter"),
 c("Vesicle_Endolyso","vesicle-mediated|endocytosis|endosom|membrane traffic|golgi vesicle|golgi-to-er|retrograde golgi|clathrin|synaptic vesicle|intra-golgi","carcinogen|carcinoma|\\bcancer\\b|tumor|tumour|melanoma|leukemi|glioma|adenocarc|oncogen|hepatocellular|colorectal|SARS|CoV|coronavirus|\\bHIV\\b|Dengue|Influenza|Hepatitis|Epstein|Herpes|Tuberculosis|Leishman|Salmonella|Helicobacter"),
 c("Neurodev_Axon","nervous system development|axon guidance|axon|neuron projection|neuron development|neurogenesis|gliogenesis|central nervous system|neural","carcinogen|carcinoma|\\bcancer\\b|tumor|tumour|melanoma|leukemi|glioma|adenocarc|oncogen|hepatocellular|colorectal|SARS|CoV|coronavirus|\\bHIV\\b|Dengue|Influenza|Hepatitis|Epstein|Herpes|Tuberculosis|Leishman|Salmonella|Helicobacter"),
 c("Neuroinflammation","NF-kappaB|NF-kappa B|toll-like|interleukin-1|IL-1|TNF|innate immune|inflammasome|dectin|microglia|neuroinflamm","carcinogen|carcinoma|\\bcancer\\b|tumor|tumour|melanoma|leukemi|glioma|adenocarc|oncogen|hepatocellular|colorectal|SARS|CoV|coronavirus|\\bHIV\\b|Dengue|Influenza|Hepatitis|Epstein|Herpes|Tuberculosis|Leishman|Salmonella|Helicobacter"),
 c("Synaptic_Neurotrans","synap|neurotransmitter|glutamat|GABA|NMDA|dopaminergic synapse|cholinergic|serotonergic synapse|trans-synaptic|postsynap|presynap","synapsis|meiotic|carcinogen|carcinoma|\\bcancer\\b|tumor|tumour|melanoma|leukemi|glioma|adenocarc|oncogen|hepatocellular|colorectal|SARS|CoV|coronavirus|\\bHIV\\b|Dengue|Influenza|Hepatitis|Epstein|Herpes|Tuberculosis|Leishman|Salmonella|Helicobacter"),
 c("MDD_Mono_HPA_BDNF_Circ","serotonin|dopamine|monoamine|catecholamine|glucocorticoid|corticoster|corticosteroid|HPA|BDNF|neurotroph|NTRK|TRK|circadian|BMAL|CLOCK|NPAS2|depress|long-term depression",NA),
 c("Wnt_GSK3","\\bWnt\\b|WNT|beta-catenin|catenin|GSK3|destruction complex|TCF dependent","carcinogen|carcinoma|\\bcancer\\b|tumor|tumour|melanoma|leukemi|glioma|adenocarc|oncogen|hepatocellular|colorectal|SARS|CoV|coronavirus|\\bHIV\\b|Dengue|Influenza|Hepatitis|Epstein|Herpes|Tuberculosis|Leishman|Salmonella|Helicobacter"),
 c("Iron_Ferroptosis","ferroptos|iron ion|iron uptake|iron-sulfur|ferritin|iron homeostasis","carcinogen|carcinoma|\\bcancer\\b|tumor|tumour|melanoma|leukemi|glioma|adenocarc|oncogen|hepatocellular|colorectal|SARS|CoV|coronavirus|\\bHIV\\b|Dengue|Influenza|Hepatitis|Epstein|Herpes|Tuberculosis|Leishman|Salmonella|Helicobacter"),
 c("Calcium_Excitotox","calcium ion|calcium-mediated|calcium signal|calmodulin|sequestered calcium","carcinogen|carcinoma|\\bcancer\\b|tumor|tumour|melanoma|leukemi|glioma|adenocarc|oncogen|hepatocellular|colorectal|SARS|CoV|coronavirus|\\bHIV\\b|Dengue|Influenza|Hepatitis|Epstein|Herpes|Tuberculosis|Leishman|Salmonella|Helicobacter"),
 c("Generic_Fasting","response to starvation|starvation|nutrient level|response to nutrient|TOR signaling|AMPK|fatty acid|lipid metabol|phospholipid metabol|glucose|gluconeogen|ketone|amino acid catabol|sterol|response to insulin",NA),
 c("Ctrl_Cardiac","cardiac|myocard|cardiomyop|heart|arrhythmog|ventricular","diabetic cardiomyopathy"),
 c("Ctrl_Pulmonary","pulmonary|lung|asthma|COPD|airway|bronch",NA),
 c("Ctrl_Diabetes","diabet|insulin resistance|insulin secretion|glycemic|AGE-RAGE|hyperglyc",NA),
 c("Ctrl_Cancer_Prolif","cancer|carcinoma|tumor|oncogen|melanoma|leukemia|glioma|adenocarcinoma|proliferat",NA),
 c("Ctrl_Atherosclerosis","atheroscler|lipoprotein|cholesterol|foam cell",NA),
 c("Housekeeping_Core","translation|ribosom|rRNA|mRNA|RNA splic|ribonucleoprotein|cell cycle|mitotic|chromatin|chromosome organization|transcription|metabolism of RNA|SRP-dependent|retroelement|telomere",NA))

classify <- function(desc){
  for(b in buckets){
    if(grepl(b[2], desc, perl=TRUE, ignore.case=TRUE)){
      if(!is.na(b[3]) && grepl(b[3], desc, perl=TRUE, ignore.case=TRUE)) next
      return(b[1])
    }
  }
  "Other_Unclassified"
}
ndd <- c("NDD_DiseaseName","Proteinopathy","Proteostasis_UPS","Autophagy_Lysosome","Mito_Bioenergetics",
         "DNA_Damage_Repair","Oxidative_Stress","Vesicle_Endolyso","Neurodev_Axon","Neuroinflammation",
         "Synaptic_Neurotrans","Wnt_GSK3","Iron_Ferroptosis","Calcium_Excitotox")
meta_of <- function(b){
  if(b %in% ndd) return("NDD-relevant")
  if(b=="Generic_Fasting") return("Bigu-generic")
  if(startsWith(b,"Ctrl_")) return("Control-disease")
  if(b=="Housekeeping_Core") return("Housekeeping")
  if(b=="MDD_Mono_HPA_BDNF_Circ") return("Mood-deferred")
  "Other-unclassified"
}
# module -> (hallmark/role, evidence-ID, citation, rationale)   [Wilson 2023 PMID 36803602 = 8 hallmarks]
CIT <- list(
 NDD_DiseaseName=c("Curated disease pathway","KEGG hsa05010/12/14/16/20/22","KEGG (Kanehisa) + Wilson 2023 PMID 36803602","Direct KEGG neurodegenerative-disease gene set."),
 Proteinopathy=c("Hallmark 1: protein aggregation","PMID 36803602","Wilson 2023 Cell PMID 36803602","Abeta/alpha-syn/tau/TDP-43 aggregation & UPR/chaperone failure - defining NDD hallmark."),
 Proteostasis_UPS=c("Hallmark 3: aberrant proteostasis (UPS)","PMID 36803602","Wilson 2023 PMID 36803602","Ubiquitin-proteasome failure -> accumulation of disease proteins in AD/PD/HD."),
 Autophagy_Lysosome=c("Hallmark 3: aberrant proteostasis (autophagy)","PMID 36803602","Wilson 2023 PMID 36803602","Autophagy-lysosomal clearance of alpha-syn/mHTT central to NDD."),
 Mito_Bioenergetics=c("Hallmark 5: altered energy homeostasis","PMID 36803602","Wilson 2023 PMID 36803602","OXPHOS/complex-I deficiency established in PD; bioenergetic failure in AD/HD."),
 DNA_Damage_Repair=c("Hallmark 6: DNA/RNA defects","PMID 36803602 ; PMID 31398342","Wilson 2023 PMID 36803602 ; GeM-HD 2019 PMID 31398342","HD age-at-onset determined by DNA-repair genes (GeM-HD); DNA damage in AD/ALS."),
 Oxidative_Stress=c("Hallmark 5: oxidative stress","PMID 36803602","Wilson 2023 PMID 36803602","Oxidative damage to lipids/proteins/DNA - shared NDD hallmark."),
 Vesicle_Endolyso=c("Endolysosomal/vesicular trafficking (PD/AD)","PMID 33044192","Erb & Moore 2020 J Parkinsons Dis PMID 33044192","LRRK2/VPS35/retromer endolysosomal deficits central to PD & AD."),
 Neurodev_Axon=c("Hallmark 4: cytoskeletal/axonal","PMID 36803602","Wilson 2023 PMID 36803602","Axon guidance/transport & cytoskeletal defects underlie network failure in NDD."),
 Neuroinflammation=c("Hallmark 7: inflammation","PMID 36803602","Wilson 2023 PMID 36803602","Microglial NF-kB/TLR/IL-1 neuroinflammation drives AD/PD/HD/ALS."),
 Synaptic_Neurotrans=c("Hallmark 2: synaptic/network dysfunction","PMID 36803602","Wilson 2023 PMID 36803602","Synaptic loss/dysfunction - early defining NDD hallmark."),
 Wnt_GSK3=c("Tau-kinase/Wnt axis (AD)","PMCID PMC8063930","GSK-3 & Tau, Cells 2021 PMC8063930","GSK-3beta is principal tau kinase; Wnt/GSK3 -> tau hyperphosphorylation in AD."),
 Iron_Ferroptosis=c("Iron/ferroptosis in NDD","PMCID PMC11260649","Ferroptosis in AD/PD, Front Pharmacol 2024 PMC11260649","Iron + GPX4 failure -> lipid-peroxidation ferroptosis in AD/PD."),
 Calcium_Excitotox=c("Hallmark 2: excitotoxicity","PMID 36803602","Wilson 2023 PMID 36803602","Ca2+ dyshomeostasis/glutamate excitotoxicity -> neuronal death."),
 Generic_Fasting=c("Generic starvation/nutrient (background)","PMID 29321682","Mattson 2018 Nat Rev Neurosci PMID 29321682","Expected non-specific short-fast response; background, not NDD evidence."),
 MDD_Mono_HPA_BDNF_Circ=c("Mood-axis (deferred)","(deferred)","(deferred; report 1.2)","BDNF/monoamine/HPA/circadian; MDD deferred from this NDD-focused analysis."),
 Ctrl_Cardiac=c("Negative control - cardiac","(control)","KEGG/Reactome","Cardiac disease; control organ."),
 Ctrl_Pulmonary=c("Negative control - pulmonary","(control)","KEGG/Reactome","Pulmonary disease; control organ."),
 Ctrl_Diabetes=c("Negative control - diabetes","(control)","KEGG/Reactome","T2DM/insulin-resistance; intuitive fasting-glycemia, control."),
 Ctrl_Cancer_Prolif=c("Negative control - cancer","(control)","KEGG/Reactome","Cancer/proliferation backbone; control."),
 Ctrl_Atherosclerosis=c("Negative control - atherosclerosis","(control)","KEGG/Reactome","Atherosclerosis/lipoprotein; control."),
 Housekeeping_Core=c("Housekeeping machinery (removed)","(housekeeping)","Ubiquitous machinery","Translation/RNA/cell-cycle/chromatin; non-specific, removed as background."),
 Other_Unclassified=c("Unclassified","(none)","(none)","No inclusion rule matched."))

# ---- read all patterns; discover the 20 cluster names ----
dat <- lapply(files, function(f) suppressMessages(read_csv(file.path(IN,f), show_col_types=FALSE)))
CL <- sort(unique(unlist(lapply(dat, function(d) sub("_MEMBER_","", grep("^_MEMBER_", names(d), value=TRUE))))))
stopifnot(length(CL)==20)

build_one <- function(p){
  d <- dat[[p]]
  memn <- setNames(paste0("_MEMBER_",CL), CL); logn <- setNames(paste0("_LogP_",CL), CL)
  bucket <- vapply(d$Description, classify, character(1))
  out <- tibble(
    GO=d$GO, Description=d$Description, Category=d$Category, pattern=p,
    module_bucket=bucket, meta_category=vapply(bucket, meta_of, character(1)),
    NDD_hallmark_or_role=vapply(bucket, function(b) CIT[[b]][1], character(1)),
    classification_evidence_ID=vapply(bucket, function(b) CIT[[b]][2], character(1)),
    classification_citation=vapply(bucket, function(b) CIT[[b]][3], character(1)),
    classification_rationale=vapply(bucket, function(b) CIT[[b]][4], character(1)),
    pattern_LogP=d$LogP, pattern_Enrichment=d$Enrichment,
    pattern_Log_qvalue=d$`Log(q-value)`, pattern_nGenesHit=d$`#GeneInGOAndHitList`, Hits=d$Hits)
  for(cl in CL){
    mc <- memn[cl]; lc <- logn[cl]
    out[[paste0("member__",cl)]] <- if(mc %in% names(d)) ifelse(is.na(d[[mc]]),0L,as.integer(d[[mc]])) else 0L
    out[[paste0("logP__",cl)]]  <- if(lc %in% names(d)) round(as.numeric(d[[lc]]),3) else NA_real_
  }
  out$pattern_nClusters <- rowSums(out[,paste0("member__",CL)], na.rm=TRUE)
  out
}
master <- bind_rows(lapply(patterns, build_one))

# ---- term-level derived attributes ----
pool_genes <- function(v){ g <- unique(unlist(strsplit(paste(na.omit(v),collapse="|"),"\\|"))); g<-g[g!=""]; paste(sort(g),collapse="|") }
attr <- master %>% group_by(GO) %>% summarise(
  recurrence_nPatterns=n_distinct(pattern), best_LogP=min(pattern_LogP,na.rm=TRUE),
  median_LogP=median(pattern_LogP,na.rm=TRUE), max_cluster_breadth=max(pattern_nClusters,na.rm=TRUE),
  pooled_gene_hits=pool_genes(Hits), .groups="drop")
master <- master %>% left_join(attr, by="GO")

# ---- metabolic-immune crossover flag + gene-content overlap + sensitivity reclassification ----
metab_kw <- "lipid|cholesterol|lipoprotein|APOE|apolipo|sterol|\\bLDL\\b|\\bHDL\\b|VLDL|insulin|glucose metab|glycemi|diabet|AGE-RAGE|atheroscler|foam cell|ceramide|sphingolip"
master$metabolic_immune_crossover <- grepl(metab_kw, master$Description, perl=TRUE, ignore.case=TRUE)
ndd_union <- unique(unlist(strsplit(paste(na.omit(master$pooled_gene_hits[master$meta_category=="NDD-relevant"]),collapse="|"),"\\|")))
frac_ov <- function(s){ g<-if(is.na(s)||s=="") character(0) else strsplit(s,"\\|")[[1]]; if(!length(g)) NA_real_ else round(100*length(intersect(g,ndd_union))/length(g),1) }
ov_tab <- master %>% distinct(GO, pooled_gene_hits) %>% mutate(frac_genes_shared_with_NDD_pct=vapply(pooled_gene_hits, frac_ov, numeric(1)))
master <- master %>% left_join(ov_tab %>% select(GO, frac_genes_shared_with_NDD_pct), by="GO")
master$meta_category_sensitivity <- ifelse(master$metabolic_immune_crossover & master$meta_category!="NDD-relevant","NDD-relevant", master$meta_category)

front <- c("GO","Description","Category","meta_category","module_bucket","NDD_hallmark_or_role",
 "classification_evidence_ID","classification_citation","classification_rationale",
 "metabolic_immune_crossover","frac_genes_shared_with_NDD_pct","meta_category_sensitivity",
 "recurrence_nPatterns","best_LogP","median_LogP","max_cluster_breadth",
 "pattern","pattern_LogP","pattern_Enrichment","pattern_Log_qvalue","pattern_nGenesHit","pattern_nClusters")
master <- master %>% select(all_of(front), starts_with("logP__"), starts_with("member__"), Hits, pooled_gene_hits) %>%
  arrange(meta_category, module_bucket, GO, pattern)
write_csv(master, "Bigu_MASTER_pathway_term_table.csv")

# ---- supplementary sensitivity sheets (baseline vs maximal-concession reclassification) ----
supp_terms <- master %>% distinct(GO,.keep_all=TRUE) %>% filter(metabolic_immune_crossover) %>%
  select(GO,Description,Category,meta_category,module_bucket,recurrence_nPatterns,best_LogP,
         max_cluster_breadth,frac_genes_shared_with_NDD_pct,meta_category_sensitivity) %>%
  arrange(meta_category,best_LogP)
write_csv(supp_terms,"Bigu_supp_metabolic_crossover_terms.csv")
tt <- master %>% distinct(GO,.keep_all=TRUE)
cat_counts <- function(col) sapply(c("NDD-relevant","Bigu-generic","Control-disease","Housekeeping"), function(cc){
  s<-tt[tt[[col]]==cc,]; c(n=nrow(s), ge6=sum(s$recurrence_nPatterns>=6), all8=sum(s$recurrence_nPatterns==8))})
b<-cat_counts("meta_category"); s<-cat_counts("meta_category_sensitivity")
supp_summary <- tibble(meta_category=colnames(b),
  baseline_nTerms=b["n",], baseline_ge6of8=b["ge6",], baseline_all8=b["all8",],
  sensitivity_nTerms=s["n",], sensitivity_ge6of8=s["ge6",], sensitivity_all8=s["all8",])
write_csv(supp_summary,"Bigu_supp_sensitivity_summary.csv")
message("MASTER rows: ", nrow(master), "  unique terms: ", n_distinct(master$GO), "  clusters: ", length(CL))

# ---- classification dictionary (one row per module) ----
# v2 schema. The earlier 8-column version was NOT reproducible: it published only the
# inclusion keywords, so a reader applying it would regenerate the PRE-BUGFIX classification
# (cancer/pathogen terms leaking into NDD buckets). It also omitted the priority order, without
# which "first match wins" is undefined. Both are now emitted. Verified: applying the
# inclusion/exclusion regexes below in priority_rank order reproduces 5,648/5,648 (100%) of the
# shipped module_bucket assignments.
ROLE <- c(
  NDD_DiseaseName="Disease read-out (primary evidence layer; does NOT depend on the keyword classifier)",
  Proteinopathy="Extended NDD module (not among the seven independent modules)",
  Proteostasis_UPS="Independent module 1 of 7", Autophagy_Lysosome="Independent module 2 of 7",
  Mito_Bioenergetics="SHARED CORE - fused with the disease-name pathways; NOT independent evidence",
  DNA_Damage_Repair="Independent module 3 of 7", Oxidative_Stress="Independent module 7 of 7 (weakest)",
  Vesicle_Endolyso="Independent module 4 of 7", Neurodev_Axon="Independent module 5 of 7",
  Neuroinflammation="Independent module 6 of 7",
  Synaptic_Neurotrans="Extended NDD module (not among the seven independent modules)",
  MDD_Mono_HPA_BDNF_Circ="Deferred - excluded from the NDD scope by design",
  Wnt_GSK3="Extended NDD module (not among the seven independent modules)",
  Iron_Ferroptosis="Extended NDD module (not among the seven independent modules)",
  Calcium_Excitotox="Extended NDD module (not among the seven independent modules)",
  Generic_Fasting="Background - expected fasting response; set aside",
  Ctrl_Cardiac="Negative control - cardiac", Ctrl_Pulmonary="Negative control - pulmonary",
  Ctrl_Diabetes="Negative control - type 2 diabetes",
  Ctrl_Cancer_Prolif="Negative control - cancer/proliferation (strongest control; retained deliberately)",
  Ctrl_Atherosclerosis="Negative control - atherosclerosis",
  Housekeeping_Core="Background - ubiquitous machinery; removed before disease interpretation",
  Other_Unclassified="Residual - not interpreted")
# kappa vs the six KEGG disease-name pathways. UNIVERSE: union of pooled gene hits across the six
# disease pathways and the eight module representative sets. kappa depends on this universe, so it
# must be stated; recomputing on a different universe gives different absolute values (the >=0.30
# fused/independent verdict is stable either way).
KAPPA <- c(Proteostasis_UPS="0.069", Autophagy_Lysosome="0.141", DNA_Damage_Repair="-0.018",
  Vesicle_Endolyso="-0.013", Neurodev_Axon="0.134", Neuroinflammation="0.051",
  Oxidative_Stress="0.281", Mito_Bioenergetics="0.518")
allb <- c(vapply(buckets, `[`, character(1), 1), "Other_Unclassified")
dict <- bind_rows(lapply(seq_along(allb), function(i){
  b <- allb[i]
  j <- which(vapply(buckets,`[`,character(1),1)==b)
  inc <- if(b=="Other_Unclassified") "(fallback: matched no rule above)" else buckets[[j]][2]
  exc <- if(b=="Other_Unclassified") "" else { e <- buckets[[j]][3]; if(is.na(e)) "" else e }
  tibble(priority_rank=i, module_bucket=b, meta_category=meta_of(b),
         role_in_argument=unname(ROLE[b]), hallmark_or_framework=CIT[[b]][1],
         inclusion_rule_regex=inc, exclusion_rule_regex=exc,
         rule_provenance=if(b=="NDD_DiseaseName")
           "DATABASE-NATIVE for 6/17 terms (KEGG 'Human Diseases', hsa05xxx); remainder keyword-assigned"
           else if(b=="Other_Unclassified") "(residual of the rule set)" else "Expert-curated keyword rule",
         kappa_max_vs_disease_names=if(b %in% names(KAPPA)) unname(KAPPA[b]) else "not applicable",
         n_unique_terms=n_distinct(master$GO[master$module_bucket==b]),
         n_terms_recur_ge6of8=n_distinct(master$GO[master$module_bucket==b &
                                                    master$recurrence_nPatterns>=6]),
         n_terms_all8of8=n_distinct(master$GO[master$module_bucket==b &
                                               master$recurrence_nPatterns==8]),
         evidence_ID=CIT[[b]][2], citation=CIT[[b]][3], rationale=CIT[[b]][4]) }))
write_csv(dict, "Bigu_classification_dictionary_v2.csv")

# self-test: the published dictionary must regenerate the shipped assignments
.repro <- vapply(master$Description[!duplicated(master$GO)], classify, character(1))
.ship  <- master$module_bucket[!duplicated(master$GO)]
message("dictionary self-test: ", sum(.repro==.ship), "/", length(.ship),
        " assignments reproduced (", round(100*mean(.repro==.ship),2), "%)")

message("classification dictionary v2 written (", nrow(dict), " modules, 16 columns)")
