# ============================================================
# ONE-CLICK: FINALIZE MURAL SUBTYPES + PROPAGATE TO MAIN OBJECT
#
# Uses:
#   TBI_SoupX_scDblFinder_ANNOTATED.rds
#   Mural_Subclustering/Mural_subcluster_REVIEW_READY.rds
#
# Mural annotation:
#   0 = Contractile VSMC
#   1 = Activated VSMC
#   2 = Pericyte
#   3 = Low-contractile VSMC-like / transitional mural
#
# ALSO:
#   - calculates QC by mural subcluster
#   - propagates mural_subtype into the parent Seurat object
#   - saves updated annotated object
#   - makes mural UMAP and QC plots
#
# DOES NOT rerun:
#   SoupX / scDblFinder / PCA / global clustering
#
# HOW TO USE:
#   Open in RStudio -> click Source once
# ============================================================


finalize_mural_subtypes <- function() {

  # ==========================================================
  # 0. PATHS
  # ==========================================================

  BASE_DIR <- Sys.getenv("TBI_SCRNA_DIR", unset = getwd())

  MURAL_DIR <- file.path(
    BASE_DIR,
    "Mural_Subclustering"
  )

  setwd(BASE_DIR)


  # ==========================================================
  # 1. PACKAGES
  # ==========================================================

  required_pkgs <- c(
    "Seurat",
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
      "Missing package(s): ",
      paste(missing_pkgs, collapse = ", ")
    )
  }

  suppressPackageStartupMessages({
    library(Seurat)
    library(dplyr)
    library(ggplot2)
  })


  # ==========================================================
  # 2. LOAD OBJECTS
  # ==========================================================

  main_file <- file.path(
    BASE_DIR,
    "TBI_SoupX_scDblFinder_ANNOTATED.rds"
  )

  mural_file <- file.path(
    MURAL_DIR,
    "Mural_subcluster_REVIEW_READY.rds"
  )

  if (!file.exists(main_file)) {
    stop(
      "Main annotated object not found:\n",
      main_file
    )
  }

  if (!file.exists(mural_file)) {
    stop(
      "Mural review-ready object not found:\n",
      mural_file
    )
  }

  obj <- readRDS(
    main_file
  )

  mural <- readRDS(
    mural_file
  )

  message(
    "Main object cells: ",
    ncol(obj)
  )

  message(
    "Mural cells: ",
    ncol(mural)
  )


  # ==========================================================
  # 3. VERIFY MURAL SUBCLUSTERS
  # ==========================================================

  mural_clusters <- sort(
    unique(
      as.character(
        Idents(mural)
      )
    )
  )

  expected_clusters <- c(
    "0", "1", "2", "3"
  )

  if (!identical(
    mural_clusters,
    expected_clusters
  )) {

    stop(
      "Mural cluster IDs are not exactly 0,1,2,3.\n",
      "Observed: ",
      paste(mural_clusters, collapse = ", ")
    )
  }


  # ==========================================================
  # 4. ASSIGN REVIEWED MURAL SUBTYPES
  # ==========================================================

  mural_map <- c(

    "0" =
      "Contractile VSMC",

    "1" =
      "Activated VSMC",

    "2" =
      "Pericyte",

    "3" =
      "Low-contractile VSMC-like"
  )


  mural$mural_subcluster <-
    as.character(
      Idents(mural)
    )

  mural$mural_subtype <-
    unname(
      mural_map[
        mural$mural_subcluster
      ]
    )


  if (any(
    is.na(
      mural$mural_subtype
    )
  )) {

    stop(
      "NA mural subtype detected."
    )
  }


  # ==========================================================
  # 5. MURAL QC BY SUBCLUSTER
  #
  # This is especially useful for cluster 3.
  # ==========================================================

  if (!"percent.mt" %in%
      colnames(mural@meta.data)) {

    mural[["percent.mt"]] <-
      PercentageFeatureSet(
        mural,
        pattern = "^mt-"
      )
  }


  mural_qc <- mural@meta.data %>%

    mutate(
      mural_subcluster =
        mural$mural_subcluster,

      mural_subtype =
        mural$mural_subtype
    ) %>%

    group_by(
      mural_subcluster,
      mural_subtype
    ) %>%

    summarise(

      n_cells = n(),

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

      .groups = "drop"
    )


  print(
    mural_qc
  )

  write.csv(
    mural_qc,
    file.path(
      MURAL_DIR,
      "Mural_subtype_QC_summary.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 6. SAVE MURAL ANNOTATION KEY
  # ==========================================================

  mural_key <- data.frame(

    mural_subcluster =
      names(mural_map),

    mural_subtype =
      unname(mural_map),

    stringsAsFactors =
      FALSE
  )

  write.csv(
    mural_key,
    file.path(
      MURAL_DIR,
      "Mural_subcluster_annotation_key.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 7. ANNOTATED MURAL UMAP
  # ==========================================================

  p_mural <- DimPlot(
    mural,
    reduction = "umap",
    group.by = "mural_subtype",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.55
  ) +

    ggtitle(
      "Mural-cell subtypes"
    ) +

    theme_classic(
      base_size = 14
    )


  ggsave(
    file.path(
      MURAL_DIR,
      "Mural_ANNOTATED_UMAP.png"
    ),
    p_mural,
    width = 9,
    height = 7,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 8. QC VIOLIN PLOTS
  # ==========================================================

  p_qc <- VlnPlot(
    mural,
    features = c(
      "nCount_RNA",
      "nFeature_RNA",
      "percent.mt"
    ),
    group.by = "mural_subtype",
    ncol = 3,
    pt.size = 0
  )


  ggsave(
    file.path(
      MURAL_DIR,
      "Mural_subtype_QC_ViolinPlots.png"
    ),
    p_qc,
    width = 15,
    height = 6,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 9. COUNTS BY CONDITION
  # ==========================================================

  mural_counts <- as.data.frame(
    table(
      mural$mural_subtype,
      mural$condition
    )
  )

  colnames(
    mural_counts
  ) <- c(
    "mural_subtype",
    "condition",
    "n_cells"
  )

  mural_prop <- mural_counts %>%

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
    mural_counts,
    file.path(
      MURAL_DIR,
      "Mural_ANNOTATED_counts_by_condition.csv"
    ),
    row.names = FALSE
  )

  write.csv(
    mural_prop,
    file.path(
      MURAL_DIR,
      "Mural_ANNOTATED_proportions_by_condition.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 10. PROPAGATE MURAL SUBTYPE TO MAIN OBJECT
  # ==========================================================

  obj$mural_subtype <- NA_character_

  mural_cells <- Cells(
    mural
  )

  missing_from_parent <- setdiff(
    mural_cells,
    Cells(obj)
  )

  if (length(
    missing_from_parent
  ) > 0) {

    stop(
      "Some mural cells were not found in parent object: ",
      length(missing_from_parent)
    )
  }


  obj$mural_subtype[
    match(
      mural_cells,
      Cells(obj)
    )
  ] <- mural$mural_subtype


  # ==========================================================
  # 11. OPTIONAL MORE DETAILED CELL-SUBTYPE COLUMN
  #
  # Preserve original cell_subtype for non-mural cells.
  # Replace the broad mural label with resolved mural subtype.
  # ==========================================================

  obj$cell_subtype_resolved <-
    as.character(
      obj$cell_subtype
    )

  is_mural <- !is.na(
    obj$mural_subtype
  )

  obj$cell_subtype_resolved[
    is_mural
  ] <- obj$mural_subtype[
    is_mural
  ]


  # ==========================================================
  # 12. SAVE UPDATED MAIN OBJECT
  # ==========================================================

  updated_main_file <- file.path(
    BASE_DIR,
    "TBI_SoupX_scDblFinder_ANNOTATED_MURAL_RESOLVED.rds"
  )

  saveRDS(
    obj,
    updated_main_file
  )


  saveRDS(
    mural,
    file.path(
      MURAL_DIR,
      "Mural_subcluster_ANNOTATED.rds"
    )
  )


  # ==========================================================
  # 13. MAIN UMAP WITH RESOLVED SUBTYPES
  # ==========================================================

  p_main <- DimPlot(
    obj,
    reduction = "umap",
    group.by =
      "cell_subtype_resolved",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.22
  ) +

    ggtitle(
      "TBI scRNA-seq - Mural subtypes resolved"
    )


  ggsave(
    file.path(
      BASE_DIR,
      "TBI_UMAP_MURAL_RESOLVED.png"
    ),
    p_main,
    width = 15,
    height = 9,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 14. FINISH
  # ==========================================================

  message("")
  message(
    "============================================================"
  )

  message(
    "MURAL SUBTYPE ANNOTATION COMPLETE"
  )

  message(
    "============================================================"
  )

  message("")
  message(
    "Mural labels:"
  )

  message(
    "0 = Contractile VSMC"
  )

  message(
    "1 = Activated VSMC"
  )

  message(
    "2 = Pericyte"
  )

  message(
    "3 = Low-contractile VSMC-like"
  )

  message("")
  message(
    "Updated main object:"
  )

  message(
    "TBI_SoupX_scDblFinder_ANNOTATED_MURAL_RESOLVED.rds"
  )

  message("")
  message(
    "Please review:"
  )

  message(
    "1. Mural_Subclustering/Mural_ANNOTATED_UMAP.png"
  )

  message(
    "2. Mural_Subclustering/Mural_subtype_QC_summary.csv"
  )

  message(
    "3. Mural_Subclustering/Mural_subtype_QC_ViolinPlots.png"
  )

  message("")
  message(
    "NEXT STEP: endothelial-cell subclustering."
  )

  message("")

  invisible(
    list(
      main_object = obj,
      mural_object = mural,
      mural_qc = mural_qc
    )
  )
}


# ============================================================
# RUN AUTOMATICALLY WHEN SOURCED
# ============================================================

MURAL_FINAL_RESULTS <-
  finalize_mural_subtypes()
