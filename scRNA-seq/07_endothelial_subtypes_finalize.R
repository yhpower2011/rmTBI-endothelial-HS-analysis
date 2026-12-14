# ============================================================
# ONE-CLICK: FINALIZE ENDOTHELIAL SUBTYPES
# + propagate reviewed EC labels back to the parent object
#
# INPUTS:
#   TBI_SoupX_scDblFinder_ANNOTATED_MURAL_QC_UPDATED.rds
#   Endothelial_Subclustering/Endothelial_subcluster_REVIEW_READY.rds
#
# Reviewed EC mapping:
#   0 = Venous EC
#   1 = Capillary-Venous EC
#   2 = Arteriolar EC
#   3 = Stress-responsive EC
#   4 = Capillary EC
#   5 = Inflammatory Venular EC
#   6 = Myeloid-like contaminant
#   7 = Arterial EC
#   8 = Mural-like contaminant
#   9 = PLVAP+ Fenestrated-like EC
#
# Notes:
#   - clusters 6 and 8 are excluded from endothelial analyses
#   - cluster 3 is retained as an EC state, but excluded from
#     pure arteriovenous zonation analyses
#   - cluster 9 is retained as a rare fenestrated-like EC state
#
# DOES NOT rerun:
#   SoupX / scDblFinder / global clustering / EC clustering
#
# HOW TO USE:
#   Open in RStudio -> click Source once
# ============================================================


finalize_endothelial_subtypes <- function() {

  # ==========================================================
  # 0. PATHS
  # ==========================================================

  BASE_DIR <- Sys.getenv("TBI_SCRNA_DIR", unset = getwd())

  EC_DIR <- file.path(
    BASE_DIR,
    "Endothelial_Subclustering"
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

  parent_file <- file.path(
    BASE_DIR,
    "TBI_SoupX_scDblFinder_ANNOTATED_MURAL_QC_UPDATED.rds"
  )

  ec_file <- file.path(
    EC_DIR,
    "Endothelial_subcluster_REVIEW_READY.rds"
  )

  if (!file.exists(parent_file)) {
    stop(
      "Parent object not found:\n",
      parent_file
    )
  }

  if (!file.exists(ec_file)) {
    stop(
      "Endothelial review-ready object not found:\n",
      ec_file
    )
  }

  obj <- readRDS(
    parent_file
  )

  ec <- readRDS(
    ec_file
  )

  message(
    "Parent object cells: ",
    ncol(obj)
  )

  message(
    "Endothelial-subset cells: ",
    ncol(ec)
  )


  # ==========================================================
  # 3. VERIFY EC SUBCLUSTERS
  # ==========================================================

  ec_clusters <- sort(
    unique(
      as.character(
        Idents(ec)
      )
    )
  )

  expected_clusters <- as.character(
    0:9
  )

  if (!identical(
    ec_clusters,
    expected_clusters
  )) {

    stop(
      "Endothelial cluster IDs do not match reviewed 0-9 mapping.\n",
      "Observed: ",
      paste(
        ec_clusters,
        collapse = ", "
      )
    )
  }


  # ==========================================================
  # 4. REVIEWED ENDOTHELIAL SUBTYPE MAP
  # ==========================================================

  ec_map <- c(

    "0" =
      "Venous EC",

    "1" =
      "Capillary-Venous EC",

    "2" =
      "Arteriolar EC",

    "3" =
      "Stress-responsive EC",

    "4" =
      "Capillary EC",

    "5" =
      "Inflammatory Venular EC",

    "6" =
      "Myeloid-like contaminant",

    "7" =
      "Arterial EC",

    "8" =
      "Mural-like contaminant",

    "9" =
      "PLVAP+ Fenestrated-like EC"
  )


  # ==========================================================
  # 5. ADD EC ANNOTATIONS
  # ==========================================================

  ec$endothelial_subcluster <-
    as.character(
      Idents(ec)
    )

  ec$endothelial_subtype <-
    unname(
      ec_map[
        ec$endothelial_subcluster
      ]
    )


  if (any(
    is.na(
      ec$endothelial_subtype
    )
  )) {

    stop(
      "NA endothelial subtype detected."
    )
  }


  # Main EC analysis:
  # remove obvious myeloid and mural contaminants.
  ec$endothelial_analysis_include <-
    !ec$endothelial_subcluster %in%
    c("6", "8")


  # Pure arteriovenous zonation:
  # exclude stress state, contaminants, rare fenestrated-like EC.
  ec$endothelial_zonation_include <-
    ec$endothelial_subcluster %in%
    c(
      "0", "1", "2",
      "4", "5", "7"
    )


  # State classification
  ec$endothelial_category <-
    dplyr::case_when(

      ec$endothelial_subcluster %in%
        c("0", "1", "2", "4", "5", "7") ~
        "Arteriovenous zonation",

      ec$endothelial_subcluster == "3" ~
        "Stress state",

      ec$endothelial_subcluster == "9" ~
        "Fenestrated-like rare EC",

      ec$endothelial_subcluster %in%
        c("6", "8") ~
        "Non-EC contaminant",

      TRUE ~
        "Other"
    )


  # ==========================================================
  # 6. SAVE ANNOTATION KEY
  # ==========================================================

  ec_key <- data.frame(

    endothelial_subcluster =
      names(ec_map),

    endothelial_subtype =
      unname(ec_map),

    analysis_include =
      !names(ec_map) %in%
      c("6", "8"),

    zonation_include =
      names(ec_map) %in%
      c(
        "0", "1", "2",
        "4", "5", "7"
      ),

    stringsAsFactors =
      FALSE
  )

  write.csv(
    ec_key,
    file.path(
      EC_DIR,
      "Endothelial_subcluster_annotation_key.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 7. ANNOTATED ENDOTHELIAL UMAP
  # ==========================================================

  p_ec <- DimPlot(
    ec,
    reduction = "umap",
    group.by =
      "endothelial_subtype",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.22
  ) +

    ggtitle(
      "Endothelial subtypes"
    ) +

    theme_classic(
      base_size = 13
    )


  ggsave(
    file.path(
      EC_DIR,
      "Endothelial_ANNOTATED_UMAP.png"
    ),
    p_ec,
    width = 12,
    height = 8,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 8. ENDOTHELIAL UMAP BY CONDITION
  # ==========================================================

  p_split <- DimPlot(
    ec,
    reduction = "umap",
    group.by =
      "endothelial_subtype",
    split.by =
      "condition",
    label = FALSE,
    pt.size = 0.15,
    ncol = 2
  ) +

    ggtitle(
      "Endothelial subtypes by condition"
    )


  ggsave(
    file.path(
      EC_DIR,
      "Endothelial_ANNOTATED_split_by_condition.png"
    ),
    p_split,
    width = 16,
    height = 11,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 9. QC SUMMARY WITH FINAL EC LABELS
  # ==========================================================

  if (!"percent.mt" %in%
      colnames(ec@meta.data)) {

    ec[["percent.mt"]] <-
      PercentageFeatureSet(
        ec,
        pattern = "^mt-"
      )
  }


  ec_qc <- ec@meta.data %>%

    group_by(
      endothelial_subcluster,
      endothelial_subtype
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
      EC_DIR,
      "Endothelial_FINAL_QC_summary.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 10. COUNTS / PROPORTIONS BY CONDITION
  #
  # First: all subclusters for transparency.
  # Second: endothelial-only analysis excluding clusters 6/8.
  # ==========================================================

  ec_counts_all <- as.data.frame(
    table(
      ec$endothelial_subtype,
      ec$condition
    )
  )

  colnames(
    ec_counts_all
  ) <- c(
    "endothelial_subtype",
    "condition",
    "n_cells"
  )


  write.csv(
    ec_counts_all,
    file.path(
      EC_DIR,
      "Endothelial_ANNOTATED_counts_by_condition_ALL.csv"
    ),
    row.names = FALSE
  )


  ec_valid_meta <- ec@meta.data %>%
    filter(
      endothelial_analysis_include
    )


  ec_counts_valid <- as.data.frame(
    table(
      ec_valid_meta$endothelial_subtype,
      ec_valid_meta$condition
    )
  )

  colnames(
    ec_counts_valid
  ) <- c(
    "endothelial_subtype",
    "condition",
    "n_cells"
  )


  ec_prop_valid <- ec_counts_valid %>%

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
    ec_counts_valid,
    file.path(
      EC_DIR,
      "Endothelial_ANNOTATED_counts_by_condition_EC_ONLY.csv"
    ),
    row.names = FALSE
  )

  write.csv(
    ec_prop_valid,
    file.path(
      EC_DIR,
      "Endothelial_ANNOTATED_proportions_by_condition_EC_ONLY.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 11. ZONATION-ONLY COUNTS/PROPORTIONS
  # ==========================================================

  ec_zone_meta <- ec@meta.data %>%
    filter(
      endothelial_zonation_include
    )


  ec_zone_counts <- as.data.frame(
    table(
      ec_zone_meta$endothelial_subtype,
      ec_zone_meta$condition
    )
  )

  colnames(
    ec_zone_counts
  ) <- c(
    "endothelial_subtype",
    "condition",
    "n_cells"
  )


  ec_zone_prop <- ec_zone_counts %>%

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
    ec_zone_prop,
    file.path(
      EC_DIR,
      "Endothelial_ZONATION_proportions_by_condition.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 12. PROPAGATE EC LABELS TO PARENT OBJECT
  # ==========================================================

  obj$endothelial_subtype <- NA_character_

  obj$endothelial_analysis_include <- NA

  obj$endothelial_zonation_include <- NA


  ec_cells <- Cells(
    ec
  )

  parent_index <- match(
    ec_cells,
    Cells(obj)
  )

  if (any(
    is.na(
      parent_index
    )
  )) {

    stop(
      "Some endothelial subset cells were not found in parent object."
    )
  }


  obj$endothelial_subtype[
    parent_index
  ] <- ec$endothelial_subtype

  obj$endothelial_analysis_include[
    parent_index
  ] <- ec$endothelial_analysis_include

  obj$endothelial_zonation_include[
    parent_index
  ] <- ec$endothelial_zonation_include


  # ==========================================================
  # 13. CREATE REFINED CELL-TYPE + SUBTYPE COLUMNS
  #
  # Keep original columns untouched.
  # ==========================================================

  obj$cell_type_refined <-
    as.character(
      obj$cell_type
    )


  if ("cell_subtype_resolved" %in%
      colnames(obj@meta.data)) {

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


  # Replace genuine EC cells with reviewed EC subtype
  genuine_ec <- ec$endothelial_analysis_include

  genuine_ec_cells <- ec_cells[
    genuine_ec
  ]

  genuine_ec_index <- match(
    genuine_ec_cells,
    Cells(obj)
  )

  obj$cell_subtype_refined[
    genuine_ec_index
  ] <- ec$endothelial_subtype[
    genuine_ec
  ]


  # Cluster 6 = myeloid-like contamination
  myeloid_cells <- ec_cells[
    ec$endothelial_subcluster ==
      "6"
  ]

  myeloid_index <- match(
    myeloid_cells,
    Cells(obj)
  )

  obj$cell_type_refined[
    myeloid_index
  ] <- "Myeloid-like"

  obj$cell_subtype_refined[
    myeloid_index
  ] <- "Myeloid-like contaminant"


  # Cluster 8 = mural-like contamination / possible mixed cells
  mural_like_cells <- ec_cells[
    ec$endothelial_subcluster ==
      "8"
  ]

  mural_like_index <- match(
    mural_like_cells,
    Cells(obj)
  )

  obj$cell_type_refined[
    mural_like_index
  ] <- "Mural-like"

  obj$cell_subtype_refined[
    mural_like_index
  ] <- "Mural-like contaminant"


  # ==========================================================
  # 14. SAVE UPDATED PARENT + EC OBJECTS
  # ==========================================================

  saveRDS(
    ec,
    file.path(
      EC_DIR,
      "Endothelial_subcluster_ANNOTATED.rds"
    )
  )


  updated_parent_file <- file.path(
    BASE_DIR,
    "TBI_SoupX_scDblFinder_ANNOTATED_MURAL_EC_RESOLVED.rds"
  )

  saveRDS(
    obj,
    updated_parent_file
  )


  # ==========================================================
  # 15. MAIN UMAP WITH EC SUBTYPES RESOLVED
  # ==========================================================

  p_main <- DimPlot(
    obj,
    reduction = "umap",
    group.by =
      "cell_subtype_refined",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.18
  ) +

    ggtitle(
      "TBI scRNA-seq - Mural + Endothelial subtypes resolved"
    )


  ggsave(
    file.path(
      BASE_DIR,
      "TBI_UMAP_MURAL_EC_RESOLVED.png"
    ),
    p_main,
    width = 16,
    height = 10,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 16. FINISH
  # ==========================================================

  message("")
  message(
    "============================================================"
  )

  message(
    "ENDOTHELIAL SUBTYPE ANNOTATION COMPLETE"
  )

  message(
    "============================================================"
  )

  message("")
  message(
    "Reviewed endothelial labels:"
  )

  for (k in names(ec_map)) {
    message(
      k,
      " = ",
      ec_map[[k]]
    )
  }

  message("")
  message(
    "Clusters 6 and 8 are excluded from EC analyses."
  )

  message(
    "Cluster 3 is retained as a stress-responsive EC state,"
  )

  message(
    "but excluded from pure zonation analyses."
  )

  message(
    "Cluster 9 is retained as rare PLVAP+ fenestrated-like EC."
  )

  message("")
  message(
    "Updated parent object:"
  )

  message(
    "TBI_SoupX_scDblFinder_ANNOTATED_MURAL_EC_RESOLVED.rds"
  )

  message("")
  message(
    "NEXT recommended step:"
  )

  message(
    "Myeloid subclustering: microglia / BAM / macrophage / CCR2+ monocyte states."
  )

  message("")

  invisible(
    list(
      parent_object = obj,
      endothelial_object = ec,
      endothelial_qc = ec_qc
    )
  )
}


# ============================================================
# RUN AUTOMATICALLY WHEN SOURCED
# ============================================================

ENDOTHELIAL_FINAL_RESULTS <-
  finalize_endothelial_subtypes()
