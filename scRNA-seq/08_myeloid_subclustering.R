# ============================================================
# ONE-CLICK MYELOID SUBCLUSTERING
#
# INPUT:
#   TBI_SoupX_scDblFinder_ANNOTATED_MURAL_EC_RESOLVED.rds
#
# SUBSETS:
#   Microglia
#   BAM_PVM
#   Macrophages
#   Monocytes
#
# DOES NOT:
#   - rerun SoupX
#   - rerun scDblFinder
#   - alter global clustering
#   - force myeloid subtype labels
#
# OUTPUT:
#   Myeloid_Subclustering/
#
# HOW TO USE:
#   Open in RStudio -> click Source once
# ============================================================


run_myeloid_subclustering <- function() {

  # ==========================================================
  # 0. PATHS
  # ==========================================================

  BASE_DIR <- Sys.getenv("TBI_SCRNA_DIR", unset = getwd())

  OUT_DIR <- file.path(
    BASE_DIR,
    "Myeloid_Subclustering"
  )

  dir.create(
    OUT_DIR,
    showWarnings = FALSE,
    recursive = TRUE
  )

  setwd(BASE_DIR)


  # ==========================================================
  # 1. PACKAGES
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
  # 2. LOAD CURRENT PARENT OBJECT
  # ==========================================================

  input_file <- file.path(
    BASE_DIR,
    "TBI_SoupX_scDblFinder_ANNOTATED_MURAL_EC_RESOLVED.rds"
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
    "Loaded parent object: ",
    ncol(obj),
    " cells."
  )


  # ==========================================================
  # 3. CHECK BROAD CELL TYPES
  # ==========================================================

  if (!"cell_type_refined" %in%
      colnames(obj@meta.data)) {

    message(
      "cell_type_refined not found; using cell_type."
    )

    broad_col <- "cell_type"

  } else {

    broad_col <- "cell_type_refined"
  }


  message(
    "Using broad annotation column: ",
    broad_col
  )


  # ==========================================================
  # 4. SUBSET MYELOID COMPARTMENT
  #
  # Neutrophils are deliberately NOT included here.
  # ==========================================================

  myeloid_types <- c(
    "Microglia",
    "BAM_PVM",
    "Macrophages",
    "Monocytes"
  )


  keep_cells <- rownames(
    obj@meta.data
  )[
    obj@meta.data[[broad_col]] %in%
      myeloid_types
  ]


  myeloid <- subset(
    obj,
    cells = keep_cells
  )


  message(
    "Myeloid cells recovered: ",
    ncol(myeloid)
  )


  if (ncol(myeloid) < 500) {

    stop(
      "Too few myeloid cells for reliable subclustering."
    )
  }


  # ==========================================================
  # 5. REPROCESS MYELOID CELLS
  # ==========================================================

  DefaultAssay(
    myeloid
  ) <- "RNA"


  myeloid <- JoinLayers(
    myeloid,
    assay = "RNA"
  )


  myeloid <- NormalizeData(
    myeloid,
    verbose = FALSE
  )


  myeloid <- FindVariableFeatures(
    myeloid,
    selection.method = "vst",
    nfeatures = 3000,
    verbose = FALSE
  )


  myeloid <- ScaleData(
    myeloid,
    features =
      VariableFeatures(
        myeloid
      ),
    verbose = FALSE
  )


  myeloid <- RunPCA(
    myeloid,
    npcs = 30,
    verbose = FALSE
  )


  # ==========================================================
  # 6. PCA DIAGNOSTIC
  # ==========================================================

  p_elbow <- ElbowPlot(
    myeloid,
    ndims = 30
  )


  ggsave(
    file.path(
      OUT_DIR,
      "Myeloid_ElbowPlot.png"
    ),
    p_elbow,
    width = 7,
    height = 5,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 7. CLUSTERING + UMAP
  #
  # Moderate resolution to resolve biological states
  # without aggressively fragmenting the compartment.
  # ==========================================================

  myeloid <- FindNeighbors(
    myeloid,
    dims = 1:20,
    verbose = FALSE
  )


  myeloid <- FindClusters(
    myeloid,
    resolution = 0.35,
    verbose = FALSE
  )


  myeloid <- RunUMAP(
    myeloid,
    dims = 1:20,
    verbose = FALSE
  )


  # ==========================================================
  # 8. SAVE UNANNOTATED MYELOID OBJECT
  # ==========================================================

  saveRDS(
    myeloid,
    file.path(
      OUT_DIR,
      "Myeloid_subcluster_unannotated.rds"
    )
  )


  # ==========================================================
  # 9. UMAP BY SUBCLUSTER
  # ==========================================================

  p_umap <- DimPlot(
    myeloid,
    reduction = "umap",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.25
  ) +

    ggtitle(
      "Myeloid-cell subclustering"
    ) +

    theme_classic(
      base_size = 14
    )


  ggsave(
    file.path(
      OUT_DIR,
      "Myeloid_subcluster_UMAP.png"
    ),
    p_umap,
    width = 9,
    height = 7,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 10. UMAP SPLIT BY CONDITION
  # ==========================================================

  p_condition <- DimPlot(
    myeloid,
    reduction = "umap",
    split.by = "condition",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.18,
    ncol = 2
  ) +

    ggtitle(
      "Myeloid subclusters by condition"
    )


  ggsave(
    file.path(
      OUT_DIR,
      "Myeloid_subcluster_by_condition.png"
    ),
    p_condition,
    width = 15,
    height = 11,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 11. FIND SUBCLUSTER MARKERS
  # ==========================================================

  myeloid_markers <- FindAllMarkers(
    myeloid,
    only.pos = TRUE,
    min.pct = 0.20,
    logfc.threshold = 0.20
  )


  write.csv(
    myeloid_markers,
    file.path(
      OUT_DIR,
      "Myeloid_subcluster_markers.csv"
    ),
    row.names = FALSE
  )


  top20 <- myeloid_markers %>%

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
      "Myeloid_top20_markers_per_cluster.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 12. TRUSTED MYELOID MARKER PANEL
  #
  # IMPORTANT:
  # Every gene appears only once across groups to avoid
  # DotPlot duplicate-factor errors.
  # ==========================================================

  myeloid_marker_panel <- list(

    Homeostatic_Microglia = c(
      "P2ry12",
      "Tmem119",
      "Sall1",
      "Fcrls",
      "Siglech",
      "Gpr34"
    ),

    Microglia_Core = c(
      "Hexb",
      "Cx3cr1",
      "Trem2",
      "C1qa",
      "C1qb",
      "C1qc"
    ),

    BAM_PVM = c(
      "Mrc1",
      "Lyve1",
      "Folr2",
      "Pf4",
      "Cd163",
      "F13a1",
      "Cbr2"
    ),

    Monocyte = c(
      "Ccr2",
      "Ly6c2",
      "Plac8",
      "Chil3",
      "Sell",
      "Clec12a"
    ),

    Macrophage = c(
      "Adgre1",
      "Cd68",
      "Mertk",
      "Ms4a7",
      "Apoe",
      "Lgals3",
      "Ctsd"
    ),

    Activated_DAM_like = c(
      "Lpl",
      "Cst7",
      "Itgax",
      "Gpnmb",
      "Spp1",
      "Axl",
      "Fabp5"
    ),

    Inflammatory = c(
      "Il1b",
      "Tnf",
      "Ccl2",
      "Ccl3",
      "Ccl4",
      "Cxcl2",
      "Nfkbia"
    ),

    Interferon_Response = c(
      "Isg15",
      "Ifit1",
      "Ifit2",
      "Ifit3",
      "Irf7",
      "Oasl2",
      "Stat1"
    ),

    MHCII_APC = c(
      "H2-Aa",
      "H2-Ab1",
      "H2-Eb1",
      "Cd74",
      "Ciita"
    ),

    Cycling = c(
      "Mki67",
      "Top2a",
      "Pclaf"
    ),

    Neutrophil_check = c(
      "Ly6g",
      "Retnlg",
      "S100a8",
      "S100a9",
      "Cxcr2",
      "Mmp8"
    ),

    Endothelial_check = c(
      "Cldn5",
      "Pecam1",
      "Cdh5"
    ),

    Astrocyte_check = c(
      "Aqp4",
      "Slc1a2"
    )
  )


  myeloid_marker_panel_present <- lapply(
    myeloid_marker_panel,
    function(x) {

      intersect(
        x,
        rownames(
          myeloid
        )
      )
    }
  )


  myeloid_marker_panel_present <-
    myeloid_marker_panel_present[
      lengths(
        myeloid_marker_panel_present
      ) > 0
    ]


  # safety check
  all_panel_genes <- unlist(
    myeloid_marker_panel_present,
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
      "Duplicated myeloid marker genes detected: ",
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
    myeloid,
    features =
      myeloid_marker_panel_present
  ) +

    RotatedAxis() +

    ggtitle(
      "Myeloid subtype marker panel"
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
      "Myeloid_subcluster_DotPlot.png"
    ),
    p_dot,
    width = 20,
    height = 9,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 14. FEATURE PLOTS FOR KEY MARKERS
  # ==========================================================

  feature_genes <- c(
    "P2ry12",
    "Tmem119",
    "Sall1",
    "Mrc1",
    "Folr2",
    "Pf4",
    "Ccr2",
    "Ly6c2",
    "Apoe",
    "Lgals3",
    "Lpl",
    "Cst7",
    "Itgax",
    "Spp1",
    "Il1b",
    "Ccl2",
    "Isg15",
    "H2-Ab1"
  )


  feature_genes <- intersect(
    feature_genes,
    rownames(
      myeloid
    )
  )


  if (length(feature_genes) > 0) {

    p_features <- FeaturePlot(
      myeloid,
      features =
        feature_genes,
      ncol = 3,
      order = TRUE
    )


    ggsave(
      file.path(
        OUT_DIR,
        "Myeloid_key_marker_FeaturePlots.png"
      ),
      p_features,
      width = 13,
      height = 20,
      dpi = 300,
      bg = "white"
    )
  }


  # ==========================================================
  # 15. QC BY SUBCLUSTER
  # ==========================================================

  if (!"percent.mt" %in%
      colnames(
        myeloid@meta.data
      )) {

    myeloid[["percent.mt"]] <-
      PercentageFeatureSet(
        myeloid,
        pattern = "^mt-"
      )
  }


  myeloid$subcluster <-
    as.character(
      Idents(
        myeloid
      )
    )


  myeloid_qc <- myeloid@meta.data %>%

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
    myeloid_qc,
    file.path(
      OUT_DIR,
      "Myeloid_subcluster_QC_summary.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 16. COUNTS / PROPORTIONS BY CONDITION
  #
  # Descriptive unless biological replicates are available.
  # ==========================================================

  myeloid_counts <- as.data.frame(
    table(
      myeloid$subcluster,
      myeloid$condition
    )
  )


  colnames(
    myeloid_counts
  ) <- c(
    "subcluster",
    "condition",
    "n_cells"
  )


  write.csv(
    myeloid_counts,
    file.path(
      OUT_DIR,
      "Myeloid_subcluster_counts_by_condition.csv"
    ),
    row.names = FALSE
  )


  myeloid_prop <- myeloid_counts %>%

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
    myeloid_prop,
    file.path(
      OUT_DIR,
      "Myeloid_subcluster_proportions_by_condition.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 17. CURRENT CLUSTER LIST
  # ==========================================================

  current_clusters <- sort(
    unique(
      as.character(
        Idents(
          myeloid
        )
      )
    )
  )


  write.csv(
    data.frame(
      subcluster =
        current_clusters
    ),
    file.path(
      OUT_DIR,
      "Myeloid_current_subclusters.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 18. SAVE REVIEW-READY OBJECT
  # ==========================================================

  saveRDS(
    myeloid,
    file.path(
      OUT_DIR,
      "Myeloid_subcluster_REVIEW_READY.rds"
    )
  )


  # ==========================================================
  # 19. STOP FOR BIOLOGICAL REVIEW
  # ==========================================================

  message("")
  message(
    "============================================================"
  )

  message(
    "MYELOID SUBCLUSTERING COMPLETE - STOP HERE"
  )

  message(
    "============================================================"
  )

  message("")
  message(
    "No myeloid subtype labels were forced."
  )

  message("")
  message(
    "Key outputs:"
  )

  message(
    "1. Myeloid_Subclustering/Myeloid_subcluster_UMAP.png"
  )

  message(
    "2. Myeloid_Subclustering/Myeloid_subcluster_DotPlot.png"
  )

  message(
    "3. Myeloid_Subclustering/Myeloid_key_marker_FeaturePlots.png"
  )

  message(
    "4. Myeloid_Subclustering/Myeloid_top20_markers_per_cluster.csv"
  )

  message(
    "5. Myeloid_Subclustering/Myeloid_subcluster_QC_summary.csv"
  )

  message("")

  invisible(
    list(
      myeloid_object =
        myeloid,

      myeloid_qc =
        myeloid_qc
    )
  )
}


# ============================================================
# RUN AUTOMATICALLY WHEN SOURCED
# ============================================================

MYELOID_SUBCLUSTER_RESULTS <-
  run_myeloid_subclustering()
