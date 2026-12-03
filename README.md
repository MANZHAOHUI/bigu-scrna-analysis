# Bigu fasting PBMC single-cell analysis: analysis code

R scripts for the single-cell RNA-seq analysis of peripheral blood mononuclear cells (PBMCs) collected from three participants at four time points of a 21-day Bigu (modified fasting) protocol (Day 0, the day before fasting; Day 7, the last day of fasting; Day 14, the last day of refeeding; Day 21, the sixth day of the recovery phase), and for the validation of the transcriptomic findings in public fasting datasets.

The scripts in the main folder take the annotated Seurat object and the per-subpopulation differential expression tables as input. The scripts that produced these inputs (quality control, integration, clustering, annotation, differential expression with linear mixed-effects models) and the scripts of the proteome, metabolome, microbiome and multi-omics factor analyses are in the folder `upstream/`; see [Upstream analyses](#upstream-analyses-upstream). The tables needed to run the main scripts are in the data package of this deposit; see [Data package](#data-package).

## Archive and citation

Version 1.0.0 of this code, together with the summary-level tables it reads, is archived at Zenodo: https://doi.org/10.5281/zenodo.24707266. If you use the code, please cite the article and this archive (see `CITATION.cff`).

## Requirements

- R 4.4.1 (Windows 11, RStudio) for the single-cell scripts (`02`-`08b`); R 4.6.2 (Linux) for the public-data validation (`17_*`). Any R >= 4.2 should work. The versions used for the scripts in `upstream/` are given in [Upstream analyses](#upstream-analyses-upstream).
- Package versions installed in the single-cell analysis environment:

| Package | Version | Package | Version |
|---|---|---|---|
| Seurat | 5.5.1 | SeuratObject | 5.4.0 |
| AUCell | 1.28.0 | GSEABase | 1.68.0 |
| CellChat | 1.6.1 | ComplexHeatmap | 2.22.0 |
| clusterProfiler | 4.14.6 | org.Hs.eg.db | 3.20.0 |
| lme4 | 2.0.6 | lmerTest | 3.2.1 |
| igraph | 2.3.3 | dplyr | 1.2.1 |
| ggplot2 | 4.0.3 | GO.db | 3.20.0 |

- Other CRAN packages: tidyr, tibble, forcats, scales, patchwork, ggrepel, Matrix, readxl, readr, purrr, stringr, data.table, openxlsx, MASS, future. Other Bioconductor packages: enrichplot, limma, edgeR. The Bioconductor packages were installed with BiocManager for Bioconductor 3.20.
- The GO-based gene classes of `06b_functional_enrichment.R`, which set the direction of the layer-2 scores in `06f_NDD_weighted_evidence.R`, depend on the GO.db and org.Hs.eg.db releases; with release 3.24 about one in six gene entries changes class. Use the versions above to reproduce the published values. The KEGG enrichment in `06b` queries the online KEGG database and is not used downstream.
- CellChat 1.6.1 is installed from the archived GitHub repository: `remotes::install_github("sqjin/CellChat")` (CellChat 2, at jinworks/CellChat, was not used).
- Metascape (web tool, https://metascape.org) for the enrichment of the trajectory gene lists. `17_run_all.R` writes the package versions of the validation run to `17_public_validation/logs/sessionInfo.txt`.

## Setup

All paths are relative to one project data directory, given by the environment variable `BIGU_BASE`. The `17_*` scripts also need `BIGU_SCRIPT_DIR`, the folder that contains the scripts. For example, with the data in `D:/bigu` and this repository in `D:/bigu/code`, set them once in `~/.Renviron`:

```
BIGU_BASE=D:/bigu
BIGU_SCRIPT_DIR=D:/bigu/code
```

or in the R session before running a script:

```r
Sys.setenv(BIGU_BASE = "D:/bigu", BIGU_SCRIPT_DIR = "D:/bigu/code")
```

The files are UTF-8; when sourcing on Windows use `source(file, encoding = "UTF-8")`.

## Input data (in `BIGU_BASE`)

| Path | Content |
|---|---|
| `rename.rds` | Annotated Seurat object (126,509 cells), available from the National Genomics Data Center; see the Data availability statement of the article. Metadata columns used: `sampleinf` (sample label starting with the participant code CC, LL or ZZ), `stim` (Day0, Day7, Day14, Day21), `major_cluster`, `minor_cluster`, `seurat_clusters`; normalised data in the `RNA` assay. |
| `filtered_count_feature_bc_matrix/ad.gwas.hg38.ovrlp.bellenguez.csv`, `filtered_count_feature_bc_matrix/pd.gwas.hg38.ovrlp.csv` | AD (Bellenguez et al. 2022) and PD (Nalls et al. 2019) GWAS gene lists. In the data package. |
| `DEGs/cluster_0.xlsx` ... `DEGs/cluster_19.xlsx` | Differential expression tables of the 20 subpopulations from the linear mixed-effects models of `upstream/U04_pseudobulk_mixed_model_DEG.R`: the genes with nominal P < 0.05 for the overall effect of time (281 to 3,459 genes per subpopulation; columns `outcome`, `beta.exposure7/14/21`, `se.exposure7/14/21`, `pval.exposure7/14/21`, `pval.aov.t.factor`, `fdr.aov`). In the data package. |
| Metascape results | One enrichment table per trajectory pattern (8 in total), from the gene lists written by `06e_DEG_to_Metascape_8patterns.R`; in the folder `metascape/` of the data package. `07_build_master_table.R` reads `UUU_FINAL_GO.csv` ... `DDD_FINAL_GO.csv` from its working directory; the `17_*` scripts read the same tables as `17_public_validation/data_bigu/metascape_UUU_FINAL_GO.csv` ... `metascape_DDD_FINAL_GO.csv`. The tables were computed before the annotation of 2026-11-30, so their `_MEMBER_` columns carry the earlier labels of six clusters: `CD4_C02_KLRC2` (now `NK_C01_KLRC2`), `CD4_C04_SH2D1B` (`NK_C02_SH2D1B`), `CD4_C05_KLRC1` (`gdT_KLRC1`), `Neutrophils` (`Unassigned_C01`), `CD8_C03_LEF1_C15` (`Unassigned_C02_KLF12`) and `hematopoietic_precursor_cells` (`Basophils`); `CD8_C03_LEF1_C09` is `CD8_C03_LEF1` and `DC_C02_ITCM2` is `DC_C02_ITM2C`. `07_build_master_table.R` keeps these labels in the column names of the master table; the term classification, Table 2, Fig. 4 and Fig. S4b do not depend on them. |
| `MOFA2/03_tables/factor_scores_Z.tsv`, `MOFA2/03_tables/top50_positive_negative_weights.tsv` | Output tables of the MOFA2 / MEFISTO model (factor values per sample; the 50 largest positive and negative feature weights per factor and data layer, with the metabolite annotation). Read only by `19_figure_S6_MOFA_factors.R`. In the data package. |

The public datasets (GEO GSE165149, GSE173241, GSE164461, GSE236731, GSE252872, GSE252873) and annotation tables (HGNC, MGI, ABIS signature matrix) are downloaded by `17_01_download.R`.

### Naming conventions

- Participants are coded CC, LL and ZZ (matching the GSA deposition); the scripts derive the participant from the first two characters of `sampleinf`.
- Cluster labels follow the deposited object (annotation of 2026-11-30): clusters 3 and 6 are the NK clusters `NK_C01_KLRC2` and `NK_C02_SH2D1B`, cluster 8 is `gdT_KLRC1` (kept in the CD4 + T cells group of `major_cluster`), cluster 19 is `Basophils`, and clusters 7, 15 and 20 are `Unassigned_C01`, `Unassigned_C02_KLF12` and `Unassigned_C03`. Cluster 12 (`Megakaryocytes` in the object) is `Platelets` in the manuscript.
- The Day-0 detectability strata of `02_geneset_refinement.R` and the row order of the permutation test in `06f_NDD_weighted_evidence.R` are recorded explicitly in those scripts (by cluster number and by label), so that the published gene sets and permutation P values are reproduced exactly under the present cluster labels.
- Two sets of tables in the data package were produced before the final annotation and still carry earlier cluster labels: `result_tables/cell_counts/cells_per_cluster_and_sample.csv` and the column names of the eight tables in `metascape/`. The clusters (numbers 0 to 20) and their cells are the same; only the labels differ. Labels that differ:

| Cluster | Label in these tables | Label in the code and the article |
|---|---|---|
| 3 | `CD4_C02_KLRC2` | `NK_C01_KLRC2` |
| 6 | `CD4_C04_SH2D1B` | `NK_C02_SH2D1B` |
| 7 | `Neutrophils` | `Unassigned_C01` |
| 8 | `CD4_C05_KLRC1` | `gdT_KLRC1` |
| 9 | `CD8_C03_LEF1_C09` (`metascape/` only) | `CD8_C03_LEF1` |
| 12 | `Megakaryocytes` | `Megakaryocytes` in the code, Platelets in the article |
| 15 | `CD8_C04_KLF12` (cell counts), `CD8_C03_LEF1_C15` (`metascape/`) | `Unassigned_C02_KLF12` |
| 17 | `Plasma_cells` (`metascape/` only) | `Plasma cells` |
| 18 | `DC_C02_ITCM2` | `DC_C02_ITM2C` |
| 19 | `hematopoietic precursor cells` (cell counts), `hematopoietic_precursor_cells` (`metascape/`) | `Basophils` |
| 20 | `undefined` (cell counts only) | `Unassigned_C03` |

  In `cells_per_cluster_and_sample.csv` the labels also keep the suffix after `|` of the earlier annotation (for example `|Terma` for clusters 3, 6 and 8); the code removes everything after `|` from cluster labels, and the article does not use these suffixes.

## Scripts and run order

| Step | Script | Purpose | Used for |
|---|---|---|---|
| 1 | `02_geneset_refinement.R` | Restrict the AD and PD GWAS gene lists to genes detectable in PBMCs at Day 0 | AD (453 genes) and PD (359 genes) gene sets |
| 2 | `03_AUCell_timeseries.R` | AUCell scoring of the two gene sets in every cell; participant-level summaries for the major cell types. Writes the scored object `03_AUCell_timeseries/rds/biggu_AUCell_scored.rds`, which steps 3, 4 and 9 read | AUCell scores |
| 3 | `05_AUCell_minor_clusters.R` | Participant-level summaries for the 20 subpopulations; cells per participant and time point (reliability, at least 10 cells) | reliable subpopulations |
| 4 | `06_minor_cluster_DEG_GWAS_analysis.R` | Block model `AUC ~ timepoint + participant` (primary) and mixed model (secondary) per cluster; overlap of the subpopulation DEGs with the GWAS genes; persistent genes | statistics tables, persistent genes |
| 5 | `06b_functional_enrichment.R` | Functional classification of the persistent overlap genes | gene classes |
| 6 | `06c_ndd_impact_assessment.R` | Rule-based direction labels (protective / concerning) of the persistent genes | Layer 2 input |
| 7 | `06f_NDD_weighted_evidence.R` | Dual-layer weighted evidence scores for AD and PD, permutation test, leave-one-out | Fig. 5 and 6 |
| 8 | `06g_weighted_evidence_figures.R` | Redraw of the weighted evidence figures from the CSV output of step 7 | Fig. 5c-e, 6c-e |
| 8b | `06i_layer1_sensitivity.R` | Layer-1 NET score and permutation test without the unassigned clusters and without `NK_C01_KLRC2`, from the CSV output of step 7 | Table S14 |
| 9 | `06h_AUCell_figures.R` | Heatmaps and participant trajectories of the AUCell scores | Fig. 5a-b, 6a-b |
| 10 | `06e_DEG_to_Metascape_8patterns.R` | Sort the subpopulation DEGs into 8 trajectory patterns; counts per subpopulation and pattern; Metascape input lists | Table 1, Fig. S4a, Metascape |
| 11 | `07_build_master_table.R` | Master table of the Metascape results with the term classification; classification dictionary | Table 2 |
| 12 | `07b_pathway_figures.R` | From the master table: recurrence of the terms across the 8 patterns, Jaccard overlap and Cohen's kappa of the hit-gene sets of the representative terms, enrichment of the 30 representative terms | Fig. 4a-c, Fig. S4b |
| 13 | `08_cellchat_longitudinal.R` | CellChat per time point (pooled cells), comparisons between time points; run sections 3-4 once with `group.use <- "major_cluster"` and once with `group.use <- "minor_fixed"` | CellChat results for Fig. 3 and Fig. S3 |
| 14 | `08b_cellchat_pdf_figures.R` | PDF versions of the CellChat figures from the saved objects | CellChat figures |
| 14b | `08c_cellchat_population_weighting.R` | Interaction strength with and without the population-size weighting of CellChat, from the CSV output of step 13 | Table S13 |
| 15 | `17_run_all.R` (runs `17_00_config.R` ... `17_07_supp_tables.R`) | Validation in public fasting datasets: download, gene sets, linear models, gene set tests, cell composition sensitivity analysis, figures, supplementary tables | Fig. 8, Fig. S7, Tables S6-S12 |
| 16 | `18_figure_S5_WE_framework.R` | Flow chart of the weighted evidence framework (no data) | Fig. S5 |
| 17 | `19_figure_S6_MOFA_factors.R` | Factor values of the samples and metabolite weights on factor 4, from the output tables of the MOFA2 model | Fig. S6 |
| 18 | `20_figure_S4a_trajectory_counts.R` | Heatmap of the gene counts per subpopulation and trajectory pattern, from the count matrix of step 10 | Fig. S4a |
| 19 | `21_figure_3b_S2b.R` | Interaction strength of the ten sender-receiver pairs with the largest increase from Day 7 to Day 21, from the pair table of step 14b; share of each cluster among the cells of each time point, from the cell count table of step 13 | Fig. 3b, Fig. S2b |

Outputs are written to subfolders of `BIGU_BASE` (`02_geneset_refinement/`, `03_AUCell_timeseries/`, `05_minor_cluster_AUCell_v2/`, `06_DEG_GWAS_minor_new/`, `06_NDD_DEG_GWAS/06f_weighted/`, `06_PDF_HighRes_Plots/`, `07_CellChat_Analysis/`, `17_public_validation/`, `paper/`).

`07_build_master_table.R` and `07b_pathway_figures.R` work in the R working directory: set it to the folder with the eight Metascape tables before running them. `07b_pathway_figures.R` writes its figures and tables to the subfolder `fig_pathway/` and stops if the kappa values it computes differ from those in the classification dictionary written by `07_build_master_table.R`. It redraws the panels of Fig. 4 and Fig. S4b from the master table; the values are those of the published panels, layout and fonts differ.

`17_run_all.R` writes a log per step and `sessionInfo.txt` to `17_public_validation/logs/`. Only the download step needs a network connection; it resumes after an interruption.

## Upstream analyses (`upstream/`)

The scripts in `upstream/` are the working scripts with which other members of the study team (authors of the article) produced the inputs of the main scripts and the results of the proteome, metabolome, microbiome and multi-omics analyses. For this repository their file paths were replaced by paths relative to `BIGU_BASE`, the participant codes were changed to CC, LL and ZZ, and the comments and messages were translated into English; the code is otherwise unchanged. Where a file contains only the parts of a longer working script that were used for the article, or where cluster labels listed in a script were updated to the annotation of 2026-11-30, the header of the file says so. `U02_annotate_clusters.R` was written for this repository.

| Script | Purpose | Used for |
|---|---|---|
| `U01_preprocess_integrate_cluster.R` | Quality control (more than 200 detected genes, less than 25% mitochondrial reads), normalisation, 2,000 variable genes, PCA, Harmony integration, clustering at resolution 0.6. Condensed version of the pipeline script of the run, prepared by the study team for release | integrated object, 21 clusters |
| `U02_annotate_clusters.R` | Cell type labels of the 21 clusters (annotation of 2026-11-30); writes `rename.rds` | labels of all analyses |
| `U03_subpopulation_proportions.R` | Share of each cluster among the cells of each sample; Welch's t-test between time points. With `cluster = rds$major_cluster` the same computation gives the proportions of the major cell types | Fig. 2a (Fig. 1c-d) |
| `U04_pseudobulk_mixed_model_DEG.R` | Differential expression per cluster: sample-level average expression, linear mixed-effects model with time point as fixed factor and participant as random intercept (lmerTest). Run once per cluster | `DEGs/cluster_*.xlsx`, Fig. 2b |
| `U05_figure_2b_DEG_counts.R` | Numbers of genes with nominal P < 0.05 at each time point relative to Day 0, per subpopulation | Fig. 2b |
| `U06_mixed_model_proteome.R`, `U07_mixed_model_metabolome.R`, `U08_mixed_model_genus.R` | The same mixed-effects model for plasma proteins, plasma metabolites and microbial genera | Fig. 1b |
| `U09_figure_1b_feature_counts.R` | Numbers of proteins, metabolites and genera with nominal P < 0.05 at each time point relative to Day 0 | Fig. 1b |
| `U10_mofa_prepare_scRNA_pseudobulk.R` | Pseudobulk transcriptome of the 12 samples for the factor analysis | Fig. 7, Fig. S6 |
| `U11_mofa_mefisto.R` | MOFA2 / MEFISTO model of the four data layers with sampling day as covariate (five factors); output tables in `MOFA2/` | Fig. 7a, Fig. S6 |
| `U12_mofa_factor_KEGG_enrichment.R` | KEGG over-representation analysis of the top features of each factor | Tables S1-S4, Fig. 7b |
| `U13_microbiome_function_enrichment.R` | KEGG pathways of the unigenes of the genera with the highest and lowest weights on factor 5 (Fisher's exact test) | Table S5, Fig. 7b |
| `U14_cross_factor_pathways.R` | Pathways with nominal P < 0.05 in the top features of at least two factors | Fig. 7b |

Versions of the runs for the article: `U01`, R 4.3.2 with Seurat 5.0.1 and harmony; `U09` and `U12`, R 4.4.1 (`U12` with clusterProfiler 4.14.6, AnnotationDbi 1.68.0, org.Hs.eg.db 3.20.0 and KEGGREST 1.46.0); `U11`, R 4.5.3 with MOFA2 and the Python package mofapy2 (through reticulate); for the other upstream scripts see the Methods of the article. `U03` and `U04` call `GetAssayData()` and `AverageExpression()` with the argument `slot`, which the SeuratObject version of that run accepted; with SeuratObject 5.4.0 the argument is `layer`.

Inputs of the upstream scripts that are not in the data package: the integrated object before annotation (`upstream_input/all.combined.rds`, produced by `U01`), the protein quantification table (`upstream_input/proteome/Expressed_annotation.xlsx`), the metabolite table (`upstream_input/metabolome/all_sample_data.xlsx`), the genus relative abundance table (`upstream_input/metagenome/Unigenes.relative.g.xls`) and the KEGG annotation tables of the metagenome read by `U13`. They derive from the raw data listed in the Data availability statement of the article. The scripts expect the participant codes CC, LL and ZZ in the sample columns of these tables (for example `P_CC0322` in the proteome and metabolome tables, `CC0322` in the metagenome table).

Checks after the edits: `U07`, `U08` and `U14` were run on the original input tables and reproduced the result tables of the article (largest absolute difference of the coefficients and P values below 1e-8; the same 17 cross-factor pathways). `U06` was run on the scaled protein values stored with its results and reproduced the result table (largest absolute difference 3e-5) and the counts of Fig. 1b. `U09` was run on the outputs of these runs. `U02`, `U03`, `U04` (with `layer` in place of `slot`) and `U10` were run on a synthetic object, and `U05` on the DEG tables of the data package, to check that they execute. `U01`, `U11`, `U12` and `U13` were not run again.

## Data package

`bigu-summary-tables-v1.0.0.zip`, in the Zenodo record (https://doi.org/10.5281/zenodo.24707266), holds summary-level tables only (model results, counts, enrichment results); it contains no sequence data and no cell-level data. Participants are coded CC, LL and ZZ.

| Folder | Content |
|---|---|
| `DEGs/` | The 20 differential expression tables (input of the main scripts; copy to `BIGU_BASE/DEGs/`) |
| `filtered_count_feature_bc_matrix/` | AD and PD GWAS gene lists (copy to `BIGU_BASE/filtered_count_feature_bc_matrix/`) |
| `metascape/` | The eight Metascape enrichment tables (see Input data) |
| `MOFA2/03_tables/` | Output tables of the MOFA2 / MEFISTO model: factor values, feature weights, variance explained, the 50 largest positive and negative weights per factor and layer (copy to `BIGU_BASE/MOFA2/03_tables/`) |
| `result_tables/cell_counts/` | Cells per cluster and sample; cells per cluster and time point; proportions of the major cell types per time point and per sample with the P values of Welch's t-test (Fig. 1c-d) |
| `result_tables/differential_expression/` | Numbers of differentially expressed genes per subpopulation, time point and direction (Fig. 2b) |
| `result_tables/mixed_models/` | Results of the mixed-effects models for 5,224 proteins, 2,317 metabolites and 1,110 genera (Fig. 1b) |
| `result_tables/cellchat/` | CellChat results: pathway-level communication probabilities per time point, interactions increased between time points, interaction strength with and without population-size weighting (Fig. 3, Fig. S3, Table S13) |
| `result_tables/mofa_kegg/` | KEGG pathways of the top features of the factors (30 features per direction): occurrence across factors and the 17 cross-factor pathways (Fig. 7b) |

The files of `DEGs/` were rewritten as plain workbooks (cell values only); their content is unchanged.

## Analyses not in these scripts

- Read alignment and generation of the count matrices of the single-cell data
- The marker-based assignment of cell types to the clusters (the resulting labels are in `upstream/U02_annotate_clusters.R`)
- Database search and quantification of the proteome and metabolome data; assembly, gene prediction and annotation of the metagenome
- KEGG enrichment of the changed proteins and metabolites and the pathway screening of the microbiome summarised in Fig. S1
- The assembly of the multi-panel figures

## License

MIT License, copyright (c) 2026 Zhaohui Man. See `LICENSE`.
