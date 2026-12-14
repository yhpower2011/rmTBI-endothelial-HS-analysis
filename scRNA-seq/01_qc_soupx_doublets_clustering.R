# ============================================================
# ONE-CLICK SOURCE SCRIPT
# Mouse cortex + hippocampus, D3 rmTBI
# 10x GEM-X 3' v4
#
# HOW TO USE:
#   1. Open this file in RStudio.
#   2. Click "Source".
#   3. Wait until the message:
#      "FIRST-STAGE ANALYSIS COMPLETE - STOP HERE"
#
# The script will:
#   - verify all 8 H5 input files
#   - run SoupX per sample
#   - run scDblFinder per sample
#   - remove doublets
#   - merge cleaned singlets
#   - normalize / PCA / cluster / UMAP
#   - save marker tables, UMAP, DotPlot, QC summary
#   - STOP CLEANLY before cell-type annotation
#
# It will NOT run DEG / GO / CellChat / old annotations.
# ============================================================


run_tbi_first_stage <- function() {

  # ==========================================================
  # 0. WORKING DIRECTORY
  # ==========================================================

  BASE_DIR <- Sys.getenv("TBI_SCRNA_DIR", unset = getwd())

  if (!dir.exists(BASE_DIR)) {
    stop(
      "Base directory not found:\n",
      BASE_DIR,
      "\nPlease confirm the folder path."
    )
  }

  setwd(BASE_DIR)

  message("Working directory: ", getwd())


  # ==========================================================
  # 1. REQUIRED PACKAGES
  # ==========================================================

  required_pkgs <- c(
    "Seurat",
    "SoupX",
    "scDblFinder",
    "SingleCellExperiment",
    "Matrix",
    "dplyr",
    "ggplot2"
  )

  missing_pkgs <- required_pkgs[
    !vapply(
      required_pkgs,
      requireNamespace,
      quietly = TRUE,
      FUN.VALUE = logical(1)
    )
  ]

  if (length(missing_pkgs) > 0) {
    stop(
      "Missing required package(s): ",
      paste(missing_pkgs, collapse = ", "),
      "\nInstall these first, then click Source again."
    )
  }

  suppressPackageStartupMessages({
    library(Seurat)
    library(SoupX)
    library(scDblFinder)
    library(SingleCellExperiment)
    library(Matrix)
    library(dplyr)
    library(ggplot2)
  })

  set.seed(12345)


  # ==========================================================
  # 2. SAMPLE INFORMATION
  # ==========================================================

  SAMPLE_INFO <- data.frame(

    sample_id = c(
      "WT_Sham",
      "WT_D3",
      "ecEXT1_Sham",
      "ecEXT1_D3"
    ),

    condition = c(
      "WT Sham",
      "WT D3",
      "ecEXT1 Sham",
      "ecEXT1 D3"
    ),

    raw_h5 = c(
      file.path(BASE_DIR, "WT_Sham", "raw_feature_bc_matrix.h5"),
      file.path(BASE_DIR, "WT_D3", "raw_feature_bc_matrix.h5"),
      file.path(BASE_DIR, "Ve_Ext1_Sham", "raw_feature_bc_matrix.h5"),
      file.path(BASE_DIR, "Ve_Ext1_D3", "raw_feature_bc_matrix.h5")
    ),

    filtered_h5 = c(
      file.path(BASE_DIR, "WT_Sham", "filtered_feature_bc_matrix.h5"),
      file.path(BASE_DIR, "WT_D3", "filtered_feature_bc_matrix.h5"),
      file.path(BASE_DIR, "Ve_Ext1_Sham", "filtered_feature_bc_matrix.h5"),
      file.path(BASE_DIR, "Ve_Ext1_D3", "filtered_feature_bc_matrix.h5")
    ),

    stringsAsFactors = FALSE
  )


  # ==========================================================
  # 3. VERIFY INPUT FILES
  # ==========================================================

  raw_ok <- file.exists(SAMPLE_INFO$raw_h5)
  filtered_ok <- file.exists(SAMPLE_INFO$filtered_h5)

  check_table <- data.frame(
    sample_id = SAMPLE_INFO$sample_id,
    raw_found = raw_ok,
    filtered_found = filtered_ok
  )

  print(check_table)

  if (!all(raw_ok) || !all(filtered_ok)) {
    stop(
      "One or more H5 input files were not found.\n",
      "Check the TRUE/FALSE table printed above."
    )
  }

  message("All 8 H5 files found successfully.")


  # ==========================================================
  # 4. OUTPUT DIRECTORY
  # ==========================================================

  QC_DIR <- file.path(BASE_DIR, "QC_SoupX_Doublets")

  dir.create(
    QC_DIR,
    showWarnings = FALSE,
    recursive = TRUE
  )


  # ==========================================================
  # 5. HELPER: EXTRACT GENE EXPRESSION MATRIX
  # ==========================================================

  get_gene_expression_matrix <- function(x, sample_id) {

    if (is.list(x)) {

      if ("Gene Expression" %in% names(x)) {

        x <- x[["Gene Expression"]]

      } else if (length(x) == 1) {

        x <- x[[1]]

      } else {

        stop(
          sample_id,
          ": multiple modalities returned but no 'Gene Expression' matrix found."
        )
      }
    }

    x
  }


  # ==========================================================
  # 6. PROCESS ONE SAMPLE
  # ==========================================================

  run_one_sample <- function(
      sample_id,
      condition,
      raw_h5,
      filtered_h5,
      min_features = 200,
      temporary_cluster_resolution = 0.20,
      seed = 12345
  ) {

    message("")
    message("==================================================")
    message("PROCESSING: ", sample_id)
    message("==================================================")


    # --------------------------------------------------------
    # 6A. LOAD H5 MATRICES
    # --------------------------------------------------------

    raw_counts <- Read10X_h5(raw_h5)

    filtered_counts_all <- Read10X_h5(filtered_h5)

    raw_counts <- get_gene_expression_matrix(
      raw_counts,
      sample_id
    )

    filtered_counts_all <- get_gene_expression_matrix(
      filtered_counts_all,
      sample_id
    )

    message(
      sample_id,
      " raw = ",
      nrow(raw_counts),
      " genes x ",
      ncol(raw_counts),
      " droplets"
    )

    message(
      sample_id,
      " filtered = ",
      nrow(filtered_counts_all),
      " genes x ",
      ncol(filtered_counts_all),
      " Cell Ranger cells"
    )


    # --------------------------------------------------------
    # 6B. MATCH GENE SET
    # --------------------------------------------------------

    common_genes <- intersect(
      rownames(raw_counts),
      rownames(filtered_counts_all)
    )

    if (length(common_genes) < 1000) {
      stop(
        sample_id,
        ": unexpectedly few shared genes between raw and filtered matrices."
      )
    }

    raw_counts <- raw_counts[
      common_genes,
      ,
      drop = FALSE
    ]

    filtered_counts_all <- filtered_counts_all[
      common_genes,
      ,
      drop = FALSE
    ]

    n_cellranger_cells <- ncol(
      filtered_counts_all
    )


    # --------------------------------------------------------
    # 6C. MINIMAL QC: >= 200 GENES
    # --------------------------------------------------------

    temp <- CreateSeuratObject(
      counts = filtered_counts_all,
      project = sample_id,
      min.cells = 0,
      min.features = min_features
    )

    temp[["percent.mt"]] <- PercentageFeatureSet(
      temp,
      pattern = "^mt-"
    )

    filtered_counts <- filtered_counts_all[
      ,
      Cells(temp),
      drop = FALSE
    ]

    n_cells_after_qc <- ncol(temp)

    message(
      sample_id,
      ": cells after >= ",
      min_features,
      " genes = ",
      n_cells_after_qc
    )


    # --------------------------------------------------------
    # 6D. TEMPORARY CLUSTERING FOR SOUPX
    # --------------------------------------------------------

    temp <- NormalizeData(
      temp,
      verbose = FALSE
    )

    temp <- FindVariableFeatures(
      temp,
      selection.method = "vst",
      nfeatures = 3000,
      verbose = FALSE
    )

    temp <- ScaleData(
      temp,
      features = VariableFeatures(temp),
      verbose = FALSE
    )

    n_pcs <- min(
      30,
      ncol(temp) - 1,
      length(VariableFeatures(temp)) - 1
    )

    if (n_pcs < 2) {
      stop(
        sample_id,
        ": too few cells/features for PCA."
      )
    }

    temp <- RunPCA(
      temp,
      npcs = n_pcs,
      verbose = FALSE
    )

    temp <- FindNeighbors(
      temp,
      dims = seq_len(n_pcs),
      verbose = FALSE
    )

    temp <- FindClusters(
      temp,
      resolution = temporary_cluster_resolution,
      verbose = FALSE
    )


    # --------------------------------------------------------
    # 6E. SOUPX
    # --------------------------------------------------------

    soup <- SoupChannel(
      tod = raw_counts,
      toc = filtered_counts
    )

    soup_clusters <- setNames(
      as.character(Idents(temp)),
      Cells(temp)
    )

    soup <- setClusters(
      soup,
      soup_clusters
    )

    set.seed(seed)

    soup <- autoEstCont(
      soup,
      doPlot = FALSE
    )

    rho <- unique(
      soup$metaData$rho
    )

    rho <- rho[
      is.finite(rho)
    ][1]

    if (length(rho) == 0 || is.na(rho)) {
      stop(
        sample_id,
        ": SoupX contamination estimate failed."
      )
    }

    message(
      sample_id,
      ": SoupX rho = ",
      round(rho, 4),
      " (",
      round(100 * rho, 2),
      "%)"
    )


    # Save top 100 ambient genes
    soup_profile <- soup$soupProfile

    soup_profile$gene <- rownames(
      soup_profile
    )

    soup_profile <- soup_profile[
      order(
        soup_profile$est,
        decreasing = TRUE
      ),
      ,
      drop = FALSE
    ]

    write.csv(
      head(soup_profile, 100),
      file.path(
        QC_DIR,
        paste0(
          sample_id,
          "_SoupX_top100_soup_genes.csv"
        )
      ),
      row.names = FALSE
    )


    # Correct counts
    set.seed(seed)

    corrected_counts <- adjustCounts(
      soup,
      roundToInt = TRUE
    )


    # --------------------------------------------------------
    # 6F. POST-SOUPX SEURAT OBJECT
    # --------------------------------------------------------

    seu <- CreateSeuratObject(
      counts = corrected_counts,
      project = sample_id,
      min.cells = 0,
      min.features = min_features
    )

    seu$sample_id <- sample_id

    seu$condition <- condition

    seu$soupx_rho <- rho

    seu[["percent.mt"]] <- PercentageFeatureSet(
      seu,
      pattern = "^mt-"
    )


    # --------------------------------------------------------
    # 6G. scDblFinder
    #
    # GEM-X v4 approximation:
    # 0.4% per 1,000 recovered cells.
    # --------------------------------------------------------

    expected_doublet_rate <-
      0.004 * (
        n_cellranger_cells / 1000
      )

    message(
      sample_id,
      ": expected doublet rate = ",
      round(
        expected_doublet_rate * 100,
        2
      ),
      "%"
    )

    sce <- as.SingleCellExperiment(
      seu,
      assay = "RNA"
    )

    set.seed(seed)

    sce <- scDblFinder(
      sce,
      dbr = expected_doublet_rate
    )

    seu$scDblFinder.score <-
      sce$scDblFinder.score

    seu$scDblFinder.class <-
      sce$scDblFinder.class


    # --------------------------------------------------------
    # 6H. KEEP SINGLET CELLS ONLY
    # --------------------------------------------------------

    n_doublets <- sum(
      seu$scDblFinder.class == "doublet",
      na.rm = TRUE
    )

    n_singlets <- sum(
      seu$scDblFinder.class == "singlet",
      na.rm = TRUE
    )

    called_doublet_fraction <-
      n_doublets / ncol(seu)

    message(
      sample_id,
      ": scDblFinder = ",
      n_doublets,
      " doublets; ",
      n_singlets,
      " singlets"
    )

    singlet <- subset(
      seu,
      subset = scDblFinder.class == "singlet"
    )


    # --------------------------------------------------------
    # 6I. SAVE AUDIT OBJECTS
    # --------------------------------------------------------

    saveRDS(
      soup,
      file.path(
        QC_DIR,
        paste0(
          sample_id,
          "_SoupChannel.rds"
        )
      )
    )

    saveRDS(
      seu,
      file.path(
        QC_DIR,
        paste0(
          sample_id,
          "_postSoupX_withDoubletCalls.rds"
        )
      )
    )

    saveRDS(
      singlet,
      file.path(
        QC_DIR,
        paste0(
          sample_id,
          "_SoupX_singlets.rds"
        )
      )
    )


    # --------------------------------------------------------
    # 6J. QC SUMMARY ROW
    # --------------------------------------------------------

    qc <- data.frame(

      sample_id = sample_id,

      condition = condition,

      cellranger_cells =
        n_cellranger_cells,

      cells_after_minFeature200 =
        n_cells_after_qc,

      soupx_rho =
        rho,

      soupx_percent =
        100 * rho,

      expected_doublet_rate =
        expected_doublet_rate,

      expected_doublet_percent =
        100 * expected_doublet_rate,

      called_doublets =
        n_doublets,

      called_singlets =
        n_singlets,

      called_doublet_fraction =
        called_doublet_fraction,

      called_doublet_percent =
        100 * called_doublet_fraction,

      stringsAsFactors = FALSE
    )

    list(
      singlet = singlet,
      qc = qc
    )
  }


  # ==========================================================
  # 7. RUN ALL FOUR SAMPLES
  # ==========================================================

  sample_results <- vector(
    "list",
    nrow(SAMPLE_INFO)
  )

  names(sample_results) <-
    SAMPLE_INFO$sample_id


  for (i in seq_len(nrow(SAMPLE_INFO))) {

    sample_results[[SAMPLE_INFO$sample_id[i]]] <-
      run_one_sample(

        sample_id =
          SAMPLE_INFO$sample_id[i],

        condition =
          SAMPLE_INFO$condition[i],

        raw_h5 =
          SAMPLE_INFO$raw_h5[i],

        filtered_h5 =
          SAMPLE_INFO$filtered_h5[i]
      )
  }


  # ==========================================================
  # 8. SAVE COMBINED QC SUMMARY
  # ==========================================================

  QC_SUMMARY <- bind_rows(
    lapply(
      sample_results,
      function(x) x$qc
    )
  )

  print(QC_SUMMARY)

  write.csv(
    QC_SUMMARY,
    file.path(
      QC_DIR,
      "SoupX_scDblFinder_summary_all_samples.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 9. MERGE CLEANED SINGLET OBJECTS
  # ==========================================================

  wt_sham_clean <-
    sample_results[["WT_Sham"]]$singlet

  wt_d3_clean <-
    sample_results[["WT_D3"]]$singlet

  ext1_sham_clean <-
    sample_results[["ecEXT1_Sham"]]$singlet

  ext1_d3_clean <-
    sample_results[["ecEXT1_D3"]]$singlet


  tbi_merged_obj <- merge(

    wt_sham_clean,

    y = list(
      wt_d3_clean,
      ext1_sham_clean,
      ext1_d3_clean
    ),

    add.cell.ids = c(
      "WT_Sham",
      "WT_D3",
      "ecEXT1_Sham",
      "ecEXT1_D3"
    ),

    project = "Merged_TBI_Clean"
  )


  # ==========================================================
  # 10. NORMALIZE / PCA / CLUSTER / UMAP
  # ==========================================================

  tbi_merged_obj <- NormalizeData(
    tbi_merged_obj,
    verbose = FALSE
  )

  tbi_merged_obj <- FindVariableFeatures(
    tbi_merged_obj,
    selection.method = "vst",
    nfeatures = 3000,
    verbose = FALSE
  )

  tbi_merged_obj <- ScaleData(
    tbi_merged_obj,
    verbose = FALSE
  )

  tbi_merged_obj <- RunPCA(
    tbi_merged_obj,
    npcs = 30,
    verbose = FALSE
  )

  p_elbow <- ElbowPlot(
    tbi_merged_obj,
    ndims = 30
  )

  ggsave(
    file.path(
      BASE_DIR,
      "TBI_cleaned_ElbowPlot.png"
    ),
    p_elbow,
    width = 7,
    height = 5,
    dpi = 300
  )

  tbi_merged_obj <- FindNeighbors(
    tbi_merged_obj,
    dims = 1:30,
    verbose = FALSE
  )

  tbi_merged_obj <- FindClusters(
    tbi_merged_obj,
    resolution = 0.20,
    verbose = FALSE
  )

  tbi_merged_obj <- RunUMAP(
    tbi_merged_obj,
    dims = 1:30,
    verbose = FALSE
  )


  # ==========================================================
  # 11. SAVE CLEAN MERGED UNANNOTATED OBJECT
  # ==========================================================

  saveRDS(
    tbi_merged_obj,
    file.path(
      BASE_DIR,
      "TBI_SoupX_scDblFinder_merged_unannotated.rds"
    )
  )


  # ==========================================================
  # 12. UMAP
  # ==========================================================

  p_umap <- DimPlot(
    tbi_merged_obj,
    reduction = "umap",
    label = TRUE,
    repel = TRUE
  ) +
    ggtitle(
      "TBI - SoupX + scDblFinder cleaned"
    )

  ggsave(
    file.path(
      BASE_DIR,
      "TBI_cleaned_cluster_UMAP.png"
    ),
    p_umap,
    width = 9,
    height = 7,
    dpi = 300
  )


  # ==========================================================
  # 13. CLUSTER MARKERS
  # ==========================================================

  tbi_merged_obj <- JoinLayers(
    tbi_merged_obj,
    assay = "RNA"
  )

  cluster_markers <- FindAllMarkers(
    tbi_merged_obj,
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25
  )

  write.csv(
    cluster_markers,
    file.path(
      BASE_DIR,
      "TBI_cleaned_cluster_markers_for_annotation.csv"
    ),
    row.names = FALSE
  )

  top10_markers <- cluster_markers %>%
    group_by(cluster) %>%
    slice_max(
      order_by = avg_log2FC,
      n = 10,
      with_ties = FALSE
    )

  write.csv(
    top10_markers,
    file.path(
      BASE_DIR,
      "TBI_cleaned_top10_markers_per_cluster.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 14. TRUSTED FIRST-PASS MARKER PANEL
  # ==========================================================

  marker_panel <- list(

    Endothelial = c(
      "Cldn5", "Pecam1", "Cdh5",
      "Kdr", "Flt1", "Rgcc"
    ),

    Pericyte = c(
      "Pdgfrb", "Rgs5", "Abcc9",
      "Kcnj8", "Vtn"
    ),

    VSMC = c(
      "Acta2", "Tagln", "Myh11",
      "Cnn1"
    ),

    Fibroblast_VLMC = c(
      "Col1a1", "Col1a2", "Dcn",
      "Lum"
    ),

    Astrocyte = c(
      "Aldh1l1", "Slc1a2", "Slc1a3",
      "Aqp4"
    ),

    Neuron = c(
      "Snap25", "Syt1", "Rbfox3"
    ),

    Excitatory_Neuron = c(
      "Slc17a7", "Slc17a6"
    ),

    Inhibitory_Neuron = c(
      "Gad1", "Gad2", "Slc32a1"
    ),

    OPC = c(
      "Pdgfra", "Vcan", "Olig1",
      "Olig2", "Sox10"
    ),

    Oligodendrocyte = c(
      "Mbp", "Plp1", "Mog", "Mobp"
    ),

    Microglia = c(
      "P2ry12", "Tmem119", "Sall1",
      "Hexb", "C1qa"
    ),

    BAM_PVM = c(
      "Mrc1", "Lyve1", "Cd163", "Pf4"
    ),

    Monocyte = c(
      "Ccr2", "Ly6c2", "Lyz2"
    ),

    Ependymal = c(
      "Foxj1", "Pifo", "Tmem212"
    )
  )


  marker_panel_present <- lapply(
    marker_panel,
    function(x) {
      intersect(
        x,
        rownames(tbi_merged_obj)
      )
    }
  )

  marker_panel_present <-
    marker_panel_present[
      lengths(marker_panel_present) > 0
    ]


  # ==========================================================
  # 15. MARKER DOTPLOT
  # ==========================================================

  p_marker <- DotPlot(
    tbi_merged_obj,
    features = marker_panel_present
  ) +
    RotatedAxis() +
    ggtitle(
      "Canonical markers - cleaned TBI dataset"
    )

  ggsave(
    file.path(
      BASE_DIR,
      "TBI_cleaned_marker_DotPlot.png"
    ),
    p_marker,
    width = 16,
    height = 9,
    dpi = 300
  )


  # ==========================================================
  # 16. CURRENT CLUSTERS
  # ==========================================================

  current_clusters <- sort(
    unique(
      as.character(
        Idents(tbi_merged_obj)
      )
    )
  )

  write.csv(
    data.frame(
      cluster = current_clusters
    ),
    file.path(
      BASE_DIR,
      "TBI_current_cluster_numbers.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 17. CLEAN STOP / ANNOTATION CHECKPOINT
  # ==========================================================

  message("")
  message("============================================================")
  message("FIRST-STAGE ANALYSIS COMPLETE - STOP HERE")
  message("============================================================")
  message("")
  message("The script intentionally ends here.")
  message("Do NOT reuse the old cluster-number annotations.")
  message("")
  message("Key outputs for annotation review:")
  message("1. QC_SoupX_Doublets/SoupX_scDblFinder_summary_all_samples.csv")
  message("2. TBI_cleaned_cluster_UMAP.png")
  message("3. TBI_cleaned_marker_DotPlot.png")
  message("4. TBI_cleaned_cluster_markers_for_annotation.csv")
  message("5. TBI_cleaned_top10_markers_per_cluster.csv")
  message("")
  message("Merged unannotated object saved as:")
  message("TBI_SoupX_scDblFinder_merged_unannotated.rds")
  message("")

  # Return useful objects invisibly to the R session.
  invisible(
    list(
      object = tbi_merged_obj,
      QC = QC_SUMMARY,
      markers = cluster_markers,
      top10 = top10_markers
    )
  )
}


# ============================================================
# RUN AUTOMATICALLY WHEN YOU CLICK SOURCE
# ============================================================

TBI_FIRST_STAGE_RESULTS <- run_tbi_first_stage()
