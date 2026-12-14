# ============================================================
# ONE-CLICK: FINALIZE MYELOID SUBTYPES
# + propagate reviewed myeloid labels back to parent object
#
# INPUTS:
#   TBI_SoupX_scDblFinder_ANNOTATED_MURAL_EC_RESOLVED.rds
#   Myeloid_Subclustering/Myeloid_subcluster_REVIEW_READY.rds
#
# Reviewed mapping:
#   0 = Homeostatic Cst3/Sparc Microglia
#   1 = Ccl4+ Activated Microglia
#   2 = Astrocyte-mixed Myeloid (exclude)
#   3 = IEG/Stress-response Microglia
#   4 = BAM/PVM
#   5 = Inflammatory Macrophages
#   6 = Classical Ly6C-high Monocytes
#   7 = Dendritic/APC-like Cells
#   8 = Mixed Endothelial/Granulocyte-like (exclude)
#   9 = Nonclassical Monocytes
#
# DOES NOT rerun:
#   SoupX / scDblFinder / global clustering / myeloid clustering
#
# HOW TO USE:
#   Open in RStudio -> click Source once
# ============================================================


finalize_myeloid_subtypes <- function() {

  # ==========================================================
  # 0. PATHS
  # ==========================================================

  BASE_DIR <- Sys.getenv("TBI_SCRNA_DIR", unset = getwd())

  MYELOID_DIR <- file.path(
    BASE_DIR,
    "Myeloid_Subclustering"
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
  })


  # ==========================================================
  # 2. LOAD OBJECTS
  # ==========================================================

  parent_file <- file.path(
    BASE_DIR,
    "TBI_SoupX_scDblFinder_ANNOTATED_MURAL_EC_RESOLVED.rds"
  )

  myeloid_file <- file.path(
    MYELOID_DIR,
    "Myeloid_subcluster_REVIEW_READY.rds"
  )

  if (!file.exists(parent_file)) {
    stop(
      "Parent object not found:\n",
      parent_file
    )
  }

  if (!file.exists(myeloid_file)) {
    stop(
      "Myeloid review-ready object not found:\n",
      myeloid_file
    )
  }

  obj <- readRDS(
    parent_file
  )

  myeloid <- readRDS(
    myeloid_file
  )

  message(
    "Parent object cells: ",
    ncol(obj)
  )

  message(
    "Myeloid subset cells: ",
    ncol(myeloid)
  )


  # ==========================================================
  # 3. VERIFY SUBCLUSTERS
  # ==========================================================

  myeloid_clusters <- sort(
    unique(
      as.character(
        Idents(myeloid)
      )
    )
  )

  expected_clusters <- as.character(
    0:9
  )

  if (!identical(
    myeloid_clusters,
    expected_clusters
  )) {

    stop(
      "Myeloid cluster IDs do not match reviewed 0-9 mapping.\n",
      "Observed: ",
      paste(
        myeloid_clusters,
        collapse = ", "
      )
    )
  }


  # ==========================================================
  # 4. REVIEWED MYELOID SUBTYPE MAP
  # ==========================================================

  myeloid_map <- c(

    "0" =
      "Homeostatic Cst3_Sparc Microglia",

    "1" =
      "Ccl4+ Activated Microglia",

    "2" =
      "Astrocyte-mixed Myeloid",

    "3" =
      "IEG_Stress-response Microglia",

    "4" =
      "BAM_PVM",

    "5" =
      "Inflammatory Macrophages",

    "6" =
      "Classical Ly6C-high Monocytes",

    "7" =
      "Dendritic_APC-like Cells",

    "8" =
      "Mixed Endothelial_Granulocyte-like",

    "9" =
      "Nonclassical Monocytes"
  )


  # Broad myeloid class map
  myeloid_class_map <- c(

    "0" = "Microglia",
    "1" = "Microglia",
    "2" = "Mixed_contaminant",
    "3" = "Microglia",
    "4" = "BAM_PVM",
    "5" = "Macrophages",
    "6" = "Monocytes",
    "7" = "Dendritic_APC",
    "8" = "Mixed_contaminant",
    "9" = "Monocytes"
  )


  # ==========================================================
  # 5. ADD MYELOID ANNOTATIONS
  # ==========================================================

  myeloid$myeloid_subcluster <-
    as.character(
      Idents(myeloid)
    )

  myeloid$myeloid_subtype <-
    unname(
      myeloid_map[
        myeloid$myeloid_subcluster
      ]
    )

  myeloid$myeloid_class <-
    unname(
      myeloid_class_map[
        myeloid$myeloid_subcluster
      ]
    )


  if (any(
    is.na(
      myeloid$myeloid_subtype
    )
  )) {
    stop(
      "NA myeloid subtype detected."
    )
  }


  # ==========================================================
  # 6. ANALYSIS FLAGS
  # ==========================================================

  # Exclude mixed/contaminating clusters 2 and 8
  myeloid$myeloid_analysis_include <-
    !myeloid$myeloid_subcluster %in%
      c("2", "8")


  # Clean microglia-only set
  myeloid$microglia_analysis_include <-
    myeloid$myeloid_subcluster %in%
      c("0", "1", "3")


  # Monocyte/macrophage/BAM/DC set
  myeloid$peripheral_myeloid_include <-
    myeloid$myeloid_subcluster %in%
      c("4", "5", "6", "7", "9")


  # IEG state is biologically retained but flagged as
  # dissociation-sensitive / immediate-early response.
  myeloid$IEG_dissociation_sensitive <-
    myeloid$myeloid_subcluster ==
      "3"


  # ==========================================================
  # 7. SAVE ANNOTATION KEY
  # ==========================================================

  myeloid_key <- data.frame(

    myeloid_subcluster =
      names(myeloid_map),

    myeloid_subtype =
      unname(myeloid_map),

    myeloid_class =
      unname(
        myeloid_class_map
      ),

    analysis_include =
      !names(myeloid_map) %in%
        c("2", "8"),

    microglia_include =
      names(myeloid_map) %in%
        c("0", "1", "3"),

    stringsAsFactors =
      FALSE
  )


  write.csv(
    myeloid_key,
    file.path(
      MYELOID_DIR,
      "Myeloid_subcluster_annotation_key.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 8. ANNOTATED MYELOID UMAP
  # ==========================================================

  p_myeloid <- DimPlot(
    myeloid,
    reduction = "umap",
    group.by = "myeloid_subtype",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.20
  ) +

    ggtitle(
      "Myeloid subtypes"
    ) +

    theme_classic(
      base_size = 13
    )


  ggsave(
    file.path(
      MYELOID_DIR,
      "Myeloid_ANNOTATED_UMAP.png"
    ),
    p_myeloid,
    width = 13,
    height = 8,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 9. UMAP SPLIT BY CONDITION
  # ==========================================================

  p_split <- DimPlot(
    myeloid,
    reduction = "umap",
    group.by = "myeloid_subtype",
    split.by = "condition",
    label = FALSE,
    pt.size = 0.14,
    ncol = 2
  ) +

    ggtitle(
      "Myeloid subtypes by condition"
    )


  ggsave(
    file.path(
      MYELOID_DIR,
      "Myeloid_ANNOTATED_split_by_condition.png"
    ),
    p_split,
    width = 16,
    height = 11,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 10. QC SUMMARY WITH FINAL LABELS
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


  myeloid_qc <- myeloid@meta.data %>%

    group_by(
      myeloid_subcluster,
      myeloid_subtype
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
      MYELOID_DIR,
      "Myeloid_FINAL_QC_summary.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 11. COUNTS / PROPORTIONS BY CONDITION
  #
  # Descriptive with one capture per condition.
  # ==========================================================

  all_counts <- as.data.frame(
    table(
      myeloid$myeloid_subtype,
      myeloid$condition
    )
  )

  colnames(
    all_counts
  ) <- c(
    "myeloid_subtype",
    "condition",
    "n_cells"
  )


  write.csv(
    all_counts,
    file.path(
      MYELOID_DIR,
      "Myeloid_ANNOTATED_counts_by_condition_ALL.csv"
    ),
    row.names = FALSE
  )


  clean_meta <- myeloid@meta.data %>%
    filter(
      myeloid_analysis_include
    )


  clean_counts <- as.data.frame(
    table(
      clean_meta$myeloid_subtype,
      clean_meta$condition
    )
  )

  colnames(
    clean_counts
  ) <- c(
    "myeloid_subtype",
    "condition",
    "n_cells"
  )


  clean_prop <- clean_counts %>%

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
    clean_counts,
    file.path(
      MYELOID_DIR,
      "Myeloid_ANNOTATED_counts_by_condition_CLEAN.csv"
    ),
    row.names = FALSE
  )


  write.csv(
    clean_prop,
    file.path(
      MYELOID_DIR,
      "Myeloid_ANNOTATED_proportions_by_condition_CLEAN.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 12. MICROGLIA-ONLY STATE PROPORTIONS
  # ==========================================================

  micro_meta <- myeloid@meta.data %>%
    filter(
      microglia_analysis_include
    )


  micro_counts <- as.data.frame(
    table(
      micro_meta$myeloid_subtype,
      micro_meta$condition
    )
  )

  colnames(
    micro_counts
  ) <- c(
    "microglia_state",
    "condition",
    "n_cells"
  )


  micro_prop <- micro_counts %>%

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
    micro_prop,
    file.path(
      MYELOID_DIR,
      "Microglia_state_proportions_by_condition.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 13. PROPAGATE LABELS TO PARENT OBJECT
  # ==========================================================

  obj$myeloid_subtype <- NA_character_

  obj$myeloid_class <- NA_character_

  obj$myeloid_analysis_include <- NA


  myeloid_cells <- Cells(
    myeloid
  )


  parent_index <- match(
    myeloid_cells,
    Cells(obj)
  )


  if (any(
    is.na(
      parent_index
    )
  )) {

    stop(
      "Some myeloid cells were not found in parent object."
    )
  }


  obj$myeloid_subtype[
    parent_index
  ] <- myeloid$myeloid_subtype


  obj$myeloid_class[
    parent_index
  ] <- myeloid$myeloid_class


  obj$myeloid_analysis_include[
    parent_index
  ] <- myeloid$myeloid_analysis_include


  # ==========================================================
  # 14. REFINE GLOBAL CELL-TYPE/SUBTYPE COLUMNS
  # ==========================================================

  if (!"cell_type_refined" %in%
      colnames(
        obj@meta.data
      )) {

    obj$cell_type_refined <-
      as.character(
        obj$cell_type
      )
  }


  if (!"cell_subtype_refined" %in%
      colnames(
        obj@meta.data
      )) {

    if ("cell_subtype_resolved" %in%
        colnames(
          obj@meta.data
        )) {

      obj$cell_subtype_refined <-
        as.character(
          obj$cell_subtype_resolved
        )

    } else {

      obj$cell_subtype_refined <-
        as.character(
          obj$cell_subtype
        )
    }
  }


  # Clean biological myeloid cells
  clean_cells <- myeloid_cells[
    myeloid$myeloid_analysis_include
  ]


  clean_index <- match(
    clean_cells,
    Cells(obj)
  )


  obj$cell_type_refined[
    clean_index
  ] <- myeloid$myeloid_class[
    myeloid$myeloid_analysis_include
  ]


  obj$cell_subtype_refined[
    clean_index
  ] <- myeloid$myeloid_subtype[
    myeloid$myeloid_analysis_include
  ]


  # Mixed cluster 2
  mixed2_cells <- myeloid_cells[
    myeloid$myeloid_subcluster ==
      "2"
  ]

  mixed2_index <- match(
    mixed2_cells,
    Cells(obj)
  )

  obj$cell_type_refined[
    mixed2_index
  ] <- "Mixed_contaminant"

  obj$cell_subtype_refined[
    mixed2_index
  ] <- "Astrocyte-mixed Myeloid"


  # Mixed cluster 8
  mixed8_cells <- myeloid_cells[
    myeloid$myeloid_subcluster ==
      "8"
  ]

  mixed8_index <- match(
    mixed8_cells,
    Cells(obj)
  )

  obj$cell_type_refined[
    mixed8_index
  ] <- "Mixed_contaminant"

  obj$cell_subtype_refined[
    mixed8_index
  ] <- "Mixed Endothelial_Granulocyte-like"


  # ==========================================================
  # 15. SAVE UPDATED OBJECTS
  # ==========================================================

  saveRDS(
    myeloid,
    file.path(
      MYELOID_DIR,
      "Myeloid_subcluster_ANNOTATED.rds"
    )
  )


  updated_parent_file <- file.path(
    BASE_DIR,
    "TBI_SoupX_scDblFinder_ANNOTATED_MURAL_EC_MYELOID_RESOLVED.rds"
  )


  saveRDS(
    obj,
    updated_parent_file
  )


  # ==========================================================
  # 16. MAIN UMAP WITH MYELOID STATES RESOLVED
  # ==========================================================

  p_main <- DimPlot(
    obj,
    reduction = "umap",
    group.by =
      "cell_subtype_refined",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.16
  ) +

    ggtitle(
      "TBI scRNA-seq - Vascular + Myeloid subtypes resolved"
    )


  ggsave(
    file.path(
      BASE_DIR,
      "TBI_UMAP_MURAL_EC_MYELOID_RESOLVED.png"
    ),
    p_main,
    width = 17,
    height = 10,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 17. FINISH
  # ==========================================================

  message("")
  message(
    "============================================================"
  )

  message(
    "MYELOID SUBTYPE ANNOTATION COMPLETE"
  )

  message(
    "============================================================"
  )

  message("")
  message(
    "Reviewed myeloid labels:"
  )

  for (k in names(myeloid_map)) {

    message(
      k,
      " = ",
      myeloid_map[[k]]
    )
  }

  message("")
  message(
    "Clusters 2 and 8 are retained for traceability,"
  )

  message(
    "but excluded from clean myeloid analyses."
  )

  message("")
  message(
    "Cluster 3 IEG/stress microglia is retained,"
  )

  message(
    "but should be interpreted cautiously because"
  )

  message(
    "immediate-early genes can be dissociation-sensitive."
  )

  message("")
  message(
    "Updated parent object:"
  )

  message(
    "TBI_SoupX_scDblFinder_ANNOTATED_MURAL_EC_MYELOID_RESOLVED.rds"
  )

  message("")
  message(
    "NEXT STEP:"
  )

  message(
    "Freeze the annotation and generate condition-comparison tables/plots,"
  )

  message(
    "then perform exploratory cell-type-specific DE with explicit"
  )

  message(
    "pseudoreplication caveats if each condition has only one 10x capture."
  )

  message("")

  invisible(
    list(
      parent_object =
        obj,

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

MYELOID_FINAL_RESULTS <-
  finalize_myeloid_subtypes()
