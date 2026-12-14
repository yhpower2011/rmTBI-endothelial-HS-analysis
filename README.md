# rmTBI endothelial heparan sulfate: analysis code

Analysis code for the manuscript on brain endothelial heparan sulfate (bEC-HS) loss after repetitive mild traumatic brain injury (rmTBI) in mice. The repository holds two parts:

- `scRNA-seq/`: R scripts for the vascular-enriched single-cell RNA sequencing dataset, from Cell Ranger output to the single-cell figure panels and supplementary tables.
- `statistics/` and `figure_graphs/`: Python scripts that computed the statistics and drew the quantification graphs of the immunofluorescence, imaging and behavior data.

No data are stored here. The single-cell sequencing data are in the Gene Expression Omnibus under accession GSE351031. The values behind the quantification graphs are in the Source Data file of the paper; the GraphPad Prism files that the Python scripts read are available from the corresponding author.

## Single-cell RNA sequencing (`scRNA-seq/`)

Design: four 10x Genomics GEM-X 3' v4 captures (WT sham, WT D3, ecEXT1 sham, ecEXT1 D3), three pooled mice per capture. Because each condition is one capture, every gene-level comparison is a descriptive pseudobulk fold change, and fgsea P values are gene-set permutation statistics on a single ranking. No replicate-level differential-expression test is performed.

The scripts run in numbered order. Each one reads the output of the earlier steps from the project folder and writes its own output folder there.

| Script | What it does | Main output |
|---|---|---|
| `01_qc_soupx_doublets_clustering.R` | Reads the eight Cell Ranger H5 files (filtered and raw matrix per capture), removes ambient RNA with SoupX, removes doublets with scDblFinder, merges the captures, normalizes, runs PCA, clustering and UMAP, and writes cluster markers | `TBI_SoupX_scDblFinder_merged_unannotated.rds`, `QC_SoupX_Doublets/` |
| `02_annotation_broad_fine.R` | Applies the reviewed cluster annotation (broad cell type and fine subtype) | `TBI_SoupX_scDblFinder_ANNOTATED.rds` |
| `03_mural_subclustering.R` | Subclusters mural cells to separate pericytes and vascular smooth muscle cells | `Mural_Subclustering/Mural_subcluster_unannotated.rds` |
| `04_mural_subcluster_review.R` | Writes the mural marker tables, dot plot and feature plots used for review | `Mural_subcluster_REVIEW_READY.rds` |
| `05_mural_subtypes_finalize.R` | Applies the reviewed mural subtypes and carries them to the main object | `TBI_SoupX_scDblFinder_ANNOTATED_MURAL_RESOLVED.rds` |
| `06_endothelial_subclustering.R` | Flags low-quality mural cells and subclusters endothelial cells | `Endothelial_Subclustering/Endothelial_subcluster_REVIEW_READY.rds` |
| `07_endothelial_subtypes_finalize.R` | Applies the reviewed endothelial subtypes (arterial, arteriolar, capillary, capillary-venous, venous, inflammatory venular, stress-responsive, fenestrated-like) | `TBI_SoupX_scDblFinder_ANNOTATED_MURAL_EC_RESOLVED.rds`, `Endothelial_subcluster_ANNOTATED.rds` |
| `08_myeloid_subclustering.R` | Subclusters microglia, border-associated macrophages, macrophages and monocytes | `Myeloid_Subclustering/Myeloid_subcluster_REVIEW_READY.rds` |
| `09_myeloid_subtypes_finalize.R` | Applies the reviewed myeloid subtypes | `TBI_SoupX_scDblFinder_ANNOTATED_MURAL_EC_MYELOID_RESOLVED.rds` |
| `10_final_annotation_freeze.R` | Freezes the final annotation, flags mixed and low-quality populations for exclusion, and writes cell counts and proportions | `TBI_FINAL_ANNOTATED_FROZEN.rds`, `FINAL_Analysis/` |
| `11_pseudobulk_expression.R` | Raw-count pseudobulk per cell type and subtype, counts per million (CPM) and log2 fold changes (D3 versus sham, pseudocount 0.5) | `FINAL_Analysis/Descriptive_Pseudobulk/` |
| `12_heparan_sulfate_genes.R` | Gene-level and module-level summaries of heparan sulfate biosynthesis, degradation, proteoglycan core proteins and sheddases (Adam10, Adam17) | `FINAL_Analysis/Heparan_Sulfate_Analysis/` |
| `13_pathway_enrichment_5_celltypes.R` | Pseudobulk ranking and fgsea (MSigDB Hallmark, Reactome, KEGG) for endothelial cells, pericytes, astrocytes, microglia and neurons | `FINAL_Analysis/Pathway_Alterations_5CellTypes/` |
| `14_manuscript_figures_tables.R` | Draws the single-cell figure panels and writes the supplementary tables from the outputs above | `FINAL_Analysis/Manuscript_Figures_scRNA/` |

Output names of script 14 use working figure numbers. They correspond to the manuscript as follows.

| Script 14 output | Manuscript |
|---|---|
| `Fig3B_UMAP_cell_types` | Fig. 2a |
| `Fig3D_EC_HS_genes` | Fig. 2b |
| `FigS1_QC_annotation` | Supplementary Fig. 3 |
| `FigS2_EC_subtypes_activation_sheddases` | Supplementary Fig. 4 |
| `FigS3_pathway_NVU_transcripts` | Supplementary Fig. 5 |
| `TableS1_scRNA_QC_per_capture` | Supplementary Table 1 |
| `TableS2_source_data_all_panels` | Supplementary Data 1 |
| `TableS3_GSEA_WT_injury_leading_edge_QC` | Supplementary Data 3 |

Supplementary Data 2 holds the pseudobulk gene-level values written by scripts 11 and 13.

### Running

1. Download the Cell Ranger output for the four captures from GEO (GSE351031) and place each capture in its own folder inside one project folder: `WT_Sham/`, `WT_D3/`, `Ve_Ext1_Sham/`, `Ve_Ext1_D3/`, each holding `filtered_feature_bc_matrix.h5`, `raw_feature_bc_matrix.h5` and `metrics_summary.csv`. The folder names are set in the `SAMPLE_INFO` table of script 01.
2. Point the scripts to the project folder, either by starting R in that folder or by setting the environment variable before starting R:

   ```bash
   export TBI_SCRNA_DIR="/path/to/project_folder"
   ```

3. Run the scripts in numbered order, for example in RStudio with Source, or from a terminal:

   ```bash
   Rscript scRNA-seq/01_qc_soupx_doublets_clustering.R
   ```

   Scripts 02, 05, 07 and 09 contain the cluster labels that were assigned after reviewing the marker output of the step before. Their cluster numbers match the clustering produced by the package versions below; with other versions the clusters can be numbered differently, and the labels must then be checked against the markers. Scripts 01, 03, 06 and 08 set the random seed 12345 before doublet detection and clustering.

### R software

R 4.5.2. Bioconductor and CRAN packages: Seurat 5.5.1, SeuratObject 5.4.0, SoupX 1.6.2, scDblFinder 1.24.10, SingleCellExperiment 1.32.0, BiocParallel 1.44.0, Matrix 1.7.6, dplyr 1.2.1, tidyr 1.3.1, stringr 1.6.0, fgsea 1.36.0, msigdbr 25.1.1 (MSigDB 2025.1), UCell 2.14.0, ComplexHeatmap 2.26.1, circlize 0.4.17, ggplot2 4.0.3, ggrepel 0.9.6, patchwork 1.3.2, scales 1.4.0, scattermore 1.2, ragg 1.5.0, svglite 2.2.2, openxlsx 4.2.8.1, officer 0.7.2, flextable 0.9.10. Upstream: Cell Ranger 9.0.1 with the mouse GRCm39 reference (2024-A).

## Statistics and graphs (Python)

The Python scripts read the GraphPad Prism archives (`.prism`, a zip file) directly and never write to them. Every number in the graphs comes from these scripts at run time; no value is typed by hand.

### `statistics/`

| Script | What it does |
|---|---|
| `statlib.py` | Shared functions: reading Prism archives, Welch's t test, one-way and two-way ANOVA, Dunnett, Tukey and Holm-Šidák adjustment, permutation tests |
| `stats_existing_panels.py` | Recomputes the statistics behind the P values printed in the figures and compares each with the value stored in Prism |
| `stats_new_panels.py` | SDC3 time course and the treatment FITC-dextran, ZO-1, claudin-5 and fear-conditioning data |
| `stats_fig7_summary.py` | Genotype-by-injury contrasts of Fig. 7b and treatment contrasts of Fig. 7e, with Holm-Šidák adjustment |
| `fc_bins_load.py`, `fc_bins_analysis.py`, `fc_reconcile.py` | Fear conditioning: loads the per-animal 60-s bins, runs the two-way repeated-measures ANOVA with Greenhouse-Geisser correction, and checks the session totals against the raw workbook |
| `build_source_data.py` | Builds the Source Data workbook from the Prism archives |
| `plot_new_panels.py` | Draws the panels of the data in `stats_new_panels.py` in the style of `figure_graphs/plot_nc.py` |
| `prism_dump.py` | Read-only text dump of a Prism archive (standard library only) |

Transformations before testing follow the Methods of the paper: log10 for fluorescence intensities and hanging-wire impulse, square root for counts and freezing episodes, logit for percentages, none for freezing time and rotarod latency.

Each script prints its usage when run without arguments, for example:

```bash
python3 statistics/stats_existing_panels.py figure_graphs "Manuscript Data 093026.prism" "1st Publication Paper Data 093026.prism" Statistics_Per_Panel.csv results/
```

### `figure_graphs/`

The pipeline that drew the quantification panels of Figs. 1 to 7 and Supplementary Figs. 2, 7 and 8.

| Script | What it does |
|---|---|
| `extract_prism.py` | Reads an unzipped Prism archive and writes every data table to `prism_tables.json`. `extract_prism_safe.py` is the same with tolerant text decoding |
| `panels.py` | Definition of every panel: Prism table, data type, design, control group and axis label |
| `stats_engine.py` | Runs the test of each panel according to its design and writes `stats_results.json` |
| `plot_nc.py` | Draws one vector PDF per panel: one point per animal, mean, SEM, exact P value |
| `trim_graphs.py` | Crops unused margins from the panel PDFs |
| `make_report.py` | Writes the per-panel statistics table and the source values |

Run in an empty folder:

```bash
cp /path/to/repo/figure_graphs/*.py .
unzip -q "1st Publication Paper Data 093026.prism" -d prism0930
python3 extract_prism.py prism0930
mv prism_tables.json tables_1st_Publication_Paper_Data_093026.json
unzip -q "Manuscript Data 093026.prism" -d prism
python3 extract_prism.py prism
python3 stats_engine.py
python3 plot_nc.py
python3 make_report.py
```

### Python software

Statistics: Python 3.9.6 with NumPy 2.0.2, SciPy 1.13.1 and statsmodels. The same results were obtained with NumPy 1.26.4 (all 3,278 stored numbers reproduced). Graphs: matplotlib 3.11.2, pandas 3.0.6, Pillow 13.0.0 and PyMuPDF (for `trim_graphs.py`). Arial must be installed for the text of the graphs to match the published panels.

## License

MIT License. See `LICENSE`.
