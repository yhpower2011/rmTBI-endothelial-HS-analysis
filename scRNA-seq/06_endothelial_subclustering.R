# ============================================================
# ONE-CLICK ENDOTHELIAL SUBCLUSTERING
# + mural QC label update
#
# INPUT:
#   TBI_SoupX_scDblFinder_ANNOTATED_MURAL_RESOLVED.rds
#
# FIRST:
#   Relabels:
#     "Low-contractile VSMC-like"
#       -> "Low-quality/stressed mural"
#   and flags those cells for exclusion from mural-specific DE.
#
# THEN:
#   Subsets Endothelial Cells only and reclusters them.
#
# DOES NOT:
#   - rerun SoupX
#   - rerun scDblFinder
#   - rerun global clustering
#   - force endothelial subtype labels
#
# HOW TO USE:
#   Open in RStudio -> click Source once
#
# OUTPUT:
#   Endothelial_Subclustering/
# ============================================================


run_endothelial_subclustering <- function() {

  # ==========================================================
  # 0. PATHS
  # ==========================================================

  BASE_DIR <- Sys.getenv("TBI_SCRNA_DIR", unset = getwd())

  OUT_DIR <- file.path(
    BASE_DIR,
    "Endothelial_Subclustering"
  )

  dir.create(
    OUT_DIR,
    showWarnings = FALSE,
    recursive = TRUE
  )

  setwd(BASE_DIR)


  # ==========================================================
  # 1. REQUIRED PACKAGES
  # ==========================================================

  required_pkgs <- c(
    "Seurat",
    "dplyr",
    "ggplot2",
    "tidyr"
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
      "Missing package(s): ",
      paste(
        missing_pkgs,
        collapse = ", "
      )
    )
  }

  suppressPackageStartupMessages({
    library(Seurat)
    library(dplyr)
    library(ggplot2)
    library(tidyr)
  })

  set.seed(12345)


  # ==========================================================
  # 2. LOAD CURRENT MAIN OBJECT
  # ==========================================================

  input_file <- file.path(
    BASE_DIR,
    "TBI_SoupX_scDblFinder_ANNOTATED_MURAL_RESOLVED.rds"
  )

  if (!file.exists(input_file)) {

    stop(
      "Could not find:\n",
      input_file
    )
  }

  obj <- readRDS(
    input_file
  )

  message(
    "Loaded main object: ",
    ncol(obj),
    " cells."
  )


  # ==========================================================
  # 3. UPDATE LOW-QUALITY MURAL LABEL
  #
  # Cluster 3 had:
  #   median percent.mt ~14.3%
  #   ~48% of cells >15% mt RNA
  #
  # Keep cells for traceability but do NOT treat as a
  # confident mural biological subtype.
  # ==========================================================

  if ("mural_subtype" %in%
      colnames(obj@meta.data)) {

    idx_lowq <- which(
      obj$mural_subtype ==
        "Low-contractile VSMC-like"
    )

    if (length(idx_lowq) > 0) {

      obj$mural_subtype[
        idx_lowq
      ] <-
        "Low-quality/stressed mural"

      if ("cell_subtype_resolved" %in%
          colnames(obj@meta.data)) {

        obj$cell_subtype_resolved[
          idx_lowq
        ] <-
          "Low-quality/stressed mural"
      }

      message(
        "Relabeled ",
        length(idx_lowq),
        " mural cells as Low-quality/stressed mural."
      )
    }
  }


  # Flag for mural-specific downstream DE/QC
  obj$mural_DE_include <- TRUE

  if ("mural_subtype" %in%
      colnames(obj@meta.data)) {

    obj$mural_DE_include[
      obj$mural_subtype ==
        "Low-quality/stressed mural"
    ] <- FALSE
  }


  # Save updated main object
  updated_main_file <- file.path(
    BASE_DIR,
    "TBI_SoupX_scDblFinder_ANNOTATED_MURAL_QC_UPDATED.rds"
  )

  saveRDS(
    obj,
    updated_main_file
  )


  # ==========================================================
  # 4. SUBSET ENDOTHELIAL CELLS
  # ==========================================================

  if (!"cell_type" %in%
      colnames(obj@meta.data)) {

    stop(
      "cell_type column not found."
    )
  }

  ec <- subset(
    obj,
    subset =
      cell_type ==
      "Endothelial Cells"
  )

  message(
    "Endothelial cells recovered: ",
    ncol(ec)
  )

  if (ncol(ec) < 500) {

    stop(
      "Too few endothelial cells for intended subclustering."
    )
  }


  # ==========================================================
  # 5. REPROCESS ENDOTHELIAL CELLS
  # ==========================================================

  DefaultAssay(ec) <- "RNA"

  ec <- JoinLayers(
    ec,
    assay = "RNA"
  )

  ec <- NormalizeData(
    ec,
    verbose = FALSE
  )

  ec <- FindVariableFeatures(
    ec,
    selection.method = "vst",
    nfeatures = 3000,
    verbose = FALSE
  )

  ec <- ScaleData(
    ec,
    features =
      VariableFeatures(ec),
    verbose = FALSE
  )

  ec <- RunPCA(
    ec,
    npcs = 30,
    verbose = FALSE
  )


  # ==========================================================
  # 6. PCA DIAGNOSTIC
  # ==========================================================

  p_elbow <- ElbowPlot(
    ec,
    ndims = 30
  )

  ggsave(
    file.path(
      OUT_DIR,
      "Endothelial_ElbowPlot.png"
    ),
    p_elbow,
    width = 7,
    height = 5,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 7. ENDOTHELIAL CLUSTERING
  #
  # Moderate resolution:
  # enough to separate arterial/capillary/venous +
  # injury-associated states without aggressive fragmentation.
  # ==========================================================

  ec <- FindNeighbors(
    ec,
    dims = 1:20,
    verbose = FALSE
  )

  ec <- FindClusters(
    ec,
    resolution = 0.30,
    verbose = FALSE
  )

  ec <- RunUMAP(
    ec,
    dims = 1:20,
    verbose = FALSE
  )


  # ==========================================================
  # 8. SAVE UNANNOTATED EC OBJECT
  # ==========================================================

  saveRDS(
    ec,
    file.path(
      OUT_DIR,
      "Endothelial_subcluster_unannotated.rds"
    )
  )


  # ==========================================================
  # 9. ENDOTHELIAL UMAP
  # ==========================================================

  p_umap <- DimPlot(
    ec,
    reduction = "umap",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.25
  ) +

    ggtitle(
      "Endothelial-cell subclustering"
    ) +

    theme_classic(
      base_size = 14
    )

  ggsave(
    file.path(
      OUT_DIR,
      "Endothelial_subcluster_UMAP.png"
    ),
    p_umap,
    width = 9,
    height = 7,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 10. SPLIT BY CONDITION
  # ==========================================================

  p_condition <- DimPlot(
    ec,
    reduction = "umap",
    split.by = "condition",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.18,
    ncol = 2
  ) +

    ggtitle(
      "Endothelial subclusters by condition"
    )

  ggsave(
    file.path(
      OUT_DIR,
      "Endothelial_subcluster_by_condition.png"
    ),
    p_condition,
    width = 15,
    height = 11,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 11. FIND ENDOTHELIAL SUBCLUSTER MARKERS
  # ==========================================================

  ec_markers <- FindAllMarkers(
    ec,
    only.pos = TRUE,
    min.pct = 0.20,
    logfc.threshold = 0.20
  )

  write.csv(
    ec_markers,
    file.path(
      OUT_DIR,
      "Endothelial_subcluster_markers.csv"
    ),
    row.names = FALSE
  )


  top20 <- ec_markers %>%

    group_by(
      cluster
    ) %>%

    slice_max(
      order_by = avg_log2FC,
      n = 20,
      with_ties = FALSE
    ) %>%

    ungroup()

  write.csv(
    top20,
    file.path(
      OUT_DIR,
      "Endothelial_top20_markers_per_cluster.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 12. TRUSTED ENDOTHELIAL MARKER PANEL
  #
  # IMPORTANT:
  # Every gene appears only once to avoid DotPlot duplicate
  # factor-level errors.
  # ==========================================================

  ec_marker_panel <- list(

    Pan_Endothelial = c(
      "Cldn5",
      "Pecam1",
      "Cdh5",
      "Kdr",
      "Flt1",
      "Rgcc",
      "Esam"
    ),

    Arterial = c(
      "Bmx",
      "Efnb2",
      "Gja5",
      "Gja4",
      "Sema3g",
      "Vegfc",
      "Sox17",
      "Dll4"
    ),

    Capillary = c(
      "Mfsd2a",
      "Tfrc",
      "Slco1a4",
      "Slco1c1",
      "Slc2a1",
      "Car4",
      "Ddc",
      "Lmntd1",
      "Apcdd1"
    ),

    Venous_Venular = c(
      "Nr2f2",
      "Slc38a5",
      "Ackr1",
      "Vwf"
    ),

    Activated_Inflammatory = c(
      "Sele",
      "Icam1",
      "Vcam1",
      "Ptgs2",
      "Cxcl1",
      "Cxcl2",
      "Lrg1",
      "Serpine1"
    ),

    Angiogenic = c(
      "Apln",
      "Angpt2",
      "Esm1",
      "Cxcr4"
    ),

    Mural_contamination = c(
      "Rgs5",
      "Pdgfrb",
      "Abcc9",
      "Kcnj8"
    ),

    Astrocyte_contamination = c(
      "Aqp4",
      "Slc1a2",
      "Slc1a3"
    ),

    Myeloid_contamination = c(
      "P2ry12",
      "Tmem119",
      "Lyz2"
    )
  )


  ec_marker_panel_present <- lapply(
    ec_marker_panel,
    function(x) {
      intersect(
        x,
        rownames(ec)
      )
    }
  )

  ec_marker_panel_present <-
    ec_marker_panel_present[
      lengths(
        ec_marker_panel_present
      ) > 0
    ]


  # safety check for duplicated markers
  all_panel_genes <- unlist(
    ec_marker_panel_present,
    use.names = FALSE
  )

  duplicated_genes <- unique(
    all_panel_genes[
      duplicated(
        all_panel_genes
      )
    ]
  )

  if (length(duplicated_genes) > 0) {

    stop(
      "Duplicated EC marker genes detected: ",
      paste(
        duplicated_genes,
        collapse = ", "
      )
    )
  }


  # ==========================================================
  # 13. DOTPLOT
  # ==========================================================

  p_dot <- DotPlot(
    ec,
    features =
      ec_marker_panel_present
  ) +

    RotatedAxis() +

    ggtitle(
      "Endothelial subtype marker panel"
    ) +

    theme(
      panel.background =
        element_rect(
          fill = "white",
          color = NA
        ),
      plot.background =
        element_rect(
          fill = "white",
          color = NA
        )
    )

  ggsave(
    file.path(
      OUT_DIR,
      "Endothelial_subcluster_DotPlot.png"
    ),
    p_dot,
    width = 18,
    height = 8,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 14. FEATURE PLOTS
  # ==========================================================

  feature_genes <- c(
    "Bmx",
    "Efnb2",
    "Gja5",
    "Mfsd2a",
    "Tfrc",
    "Car4",
    "Ddc",
    "Nr2f2",
    "Slc38a5",
    "Ackr1",
    "Sele",
    "Vcam1",
    "Ptgs2",
    "Apln",
    "Esm1"
  )

  feature_genes <- intersect(
    feature_genes,
    rownames(ec)
  )

  if (length(feature_genes) > 0) {

    p_features <- FeaturePlot(
      ec,
      features = feature_genes,
      ncol = 3,
      order = TRUE
    )

    ggsave(
      file.path(
        OUT_DIR,
        "Endothelial_key_marker_FeaturePlots.png"
      ),
      p_features,
      width = 13,
      height = 18,
      dpi = 300,
      bg = "white"
    )
  }


  # ==========================================================
  # 15. ENDOTHELIAL QC BY SUBCLUSTER
  # ==========================================================

  if (!"percent.mt" %in%
      colnames(ec@meta.data)) {

    ec[["percent.mt"]] <-
      PercentageFeatureSet(
        ec,
        pattern = "^mt-"
      )
  }

  ec$subcluster <- as.character(
    Idents(ec)
  )


  ec_qc <- ec@meta.data %>%

    group_by(
      subcluster
    ) %>%

    summarise(

      n_cells =
        n(),

      median_nCount_RNA =
        median(
          nCount_RNA,
          na.rm = TRUE
        ),

      median_nFeature_RNA =
        median(
          nFeature_RNA,
          na.rm = TRUE
        ),

      median_percent_mt =
        median(
          percent.mt,
          na.rm = TRUE
        ),

      mean_percent_mt =
        mean(
          percent.mt,
          na.rm = TRUE
        ),

      pct_cells_mt_gt_10 =
        100 *
        mean(
          percent.mt > 10,
          na.rm = TRUE
        ),

      pct_cells_mt_gt_15 =
        100 *
        mean(
          percent.mt > 15,
          na.rm = TRUE
        ),

      .groups =
        "drop"
    )


  write.csv(
    ec_qc,
    file.path(
      OUT_DIR,
      "Endothelial_subcluster_QC_summary.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 16. COUNTS / PROPORTIONS BY CONDITION
  # ==========================================================

  ec_counts <- as.data.frame(
    table(
      ec$subcluster,
      ec$condition
    )
  )

  colnames(
    ec_counts
  ) <- c(
    "subcluster",
    "condition",
    "n_cells"
  )

  write.csv(
    ec_counts,
    file.path(
      OUT_DIR,
      "Endothelial_subcluster_counts_by_condition.csv"
    ),
    row.names = FALSE
  )


  ec_prop <- ec_counts %>%

    group_by(
      condition
    ) %>%

    mutate(
      percent =
        100 *
        n_cells /
        sum(n_cells)
    ) %>%

    ungroup()

  write.csv(
    ec_prop,
    file.path(
      OUT_DIR,
      "Endothelial_subcluster_proportions_by_condition.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 17. LIST CLUSTERS
  # ==========================================================

  ec_clusters <- sort(
    unique(
      as.character(
        Idents(ec)
      )
    )
  )

  write.csv(
    data.frame(
      subcluster =
        ec_clusters
    ),
    file.path(
      OUT_DIR,
      "Endothelial_current_subclusters.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 18. SAVE REVIEW-READY EC OBJECT
  # ==========================================================

  saveRDS(
    ec,
    file.path(
      OUT_DIR,
      "Endothelial_subcluster_REVIEW_READY.rds"
    )
  )


  # ==========================================================
  # 19. STOP BEFORE ENDOTHELIAL LABEL ASSIGNMENT
  # ==========================================================

  message("")
  message(
    "============================================================"
  )

  message(
    "ENDOTHELIAL SUBCLUSTERING COMPLETE - STOP HERE"
  )

  message(
    "============================================================"
  )

  message("")
  message(
    "No endothelial subtype labels were forced."
  )

  message("")
  message(
    "Key outputs:"
  )

  message(
    "1. Endothelial_Subclustering/Endothelial_subcluster_UMAP.png"
  )

  message(
    "2. Endothelial_Subclustering/Endothelial_subcluster_DotPlot.png"
  )

  message(
    "3. Endothelial_Subclustering/Endothelial_key_marker_FeaturePlots.png"
  )

  message(
    "4. Endothelial_Subclustering/Endothelial_top20_markers_per_cluster.csv"
  )

  message(
    "5. Endothelial_Subclustering/Endothelial_subcluster_QC_summary.csv"
  )

  message("")
  message(
    "Updated parent object saved as:"
  )

  message(
    "TBI_SoupX_scDblFinder_ANNOTATED_MURAL_QC_UPDATED.rds"
  )

  message("")

  invisible(
    list(
      main_object =
        obj,
      endothelial_object =
        ec,
      endothelial_qc =
        ec_qc
    )
  )
}


# ============================================================
# RUN AUTOMATICALLY WHEN SOURCED
# ============================================================

ENDOTHELIAL_SUBCLUSTER_RESULTS <-
  run_endothelial_subclustering()
