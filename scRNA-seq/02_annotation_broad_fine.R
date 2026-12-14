# ============================================================
# ONE-CLICK FINAL BROAD + FINE ANNOTATION
# Uses the EXISTING SoupX + original scDblFinder cleaned object.
#
# IMPORTANT:
#   - DOES NOT rerun Cell Ranger
#   - DOES NOT rerun SoupX
#   - DOES NOT rerun scDblFinder
#   - DOES NOT change clustering
#
# It:
#   1. Loads TBI_SoupX_scDblFinder_merged_unannotated.rds
#   2. Applies the reviewed cluster annotations
#   3. Creates BOTH:
#        cell_type    = broad biological class
#        cell_subtype = finer cluster-level annotation
#   4. Saves annotated RDS
#   5. Saves broad/fine UMAPs and cell-count tables
#   6. Stops before endothelial/mural/myeloid subclustering
#
# HOW TO USE:
#   Open in RStudio -> click Source once.
# ============================================================


run_final_annotation <- function() {

  # ==========================================================
  # 0. PATHS + PACKAGES
  # ==========================================================

  BASE_DIR <- Sys.getenv("TBI_SCRNA_DIR", unset = getwd())

  setwd(BASE_DIR)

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
      paste(missing_pkgs, collapse = ", "),
      "\nInstall them and Source again."
    )
  }

  suppressPackageStartupMessages({
    library(Seurat)
    library(dplyr)
    library(ggplot2)
    library(tidyr)
  })


  # ==========================================================
  # 1. LOAD THE CLEANED, UNANNOTATED OBJECT
  # ==========================================================

  object_path <- file.path(
    BASE_DIR,
    "TBI_SoupX_scDblFinder_merged_unannotated.rds"
  )

  if (!file.exists(object_path)) {
    stop(
      "Could not find:\n",
      object_path
    )
  }

  obj <- readRDS(
    object_path
  )

  message(
    "Loaded cleaned object with ",
    ncol(obj),
    " cells."
  )


  # ==========================================================
  # 2. GET CURRENT CLUSTERS
  # ==========================================================

  current_clusters <- sort(
    unique(
      as.character(
        Idents(obj)
      )
    )
  )

  message(
    "Current clusters: ",
    paste(
      current_clusters,
      collapse = ", "
    )
  )

  expected_clusters <- as.character(
    0:22
  )

  missing_clusters <- setdiff(
    expected_clusters,
    current_clusters
  )

  unexpected_clusters <- setdiff(
    current_clusters,
    expected_clusters
  )

  if (length(missing_clusters) > 0 ||
      length(unexpected_clusters) > 0) {

    stop(
      "Cluster IDs do not match the reviewed 0-22 mapping.\n",
      "Missing: ",
      paste(missing_clusters, collapse = ", "),
      "\nUnexpected: ",
      paste(unexpected_clusters, collapse = ", "),
      "\nDo not continue until reviewed."
    )
  }


  # ==========================================================
  # 3. FINE / SUBTYPE ANNOTATION
  #
  # Conservative names are used for unusual populations.
  # Cluster 9 remains "Mural Cells (VSMC-rich)" until we
  # separately recluster mural cells for pericyte vs VSMC.
  # ==========================================================

  fine_map <- c(

    "0" =
      "Capillary Endothelial",

    "1" =
      "Arterial Endothelial",

    "2" =
      "Homeostatic Microglia",

    "3" =
      "Astrocytes",

    "4" =
      "Activated Microglia",

    "5" =
      "Venous_Activated Endothelial",

    "6" =
      "Choroid Plexus Epithelial",

    "7" =
      "Ciliated Ependymal_CP-like",

    "8" =
      "BAM_PVM",

    "9" =
      "Mural Cells (VSMC-rich)",

    "10" =
      "Activated Macrophages",

    "11" =
      "CCR2+ Monocytes",

    "12" =
      "Inhibitory Neurons",

    "13" =
      "T_NK Cells",

    "14" =
      "Neutrophils",

    "15" =
      "Fibroblast_VLMC",

    "16" =
      "Astrocytes_Npas3_Gpc5",

    "17" =
      "B Cells",

    "18" =
      "Cycling Neural-like Cells",

    "19" =
      "Oligodendrocytes",

    "20" =
      "Erythrocytes",

    "21" =
      "Peripheral Glia-like",

    "22" =
      "Platelets"
  )


  # ==========================================================
  # 4. BROAD CELL-TYPE ANNOTATION
  #
  # This is the column recommended for broad composition plots
  # and most first-pass cell-type-specific comparisons.
  # ==========================================================

  broad_map <- c(

    "0" =
      "Endothelial Cells",

    "1" =
      "Endothelial Cells",

    "2" =
      "Microglia",

    "3" =
      "Astrocytes",

    "4" =
      "Microglia",

    "5" =
      "Endothelial Cells",

    "6" =
      "Choroid Plexus",

    "7" =
      "Ependymal Cells",

    "8" =
      "BAM_PVM",

    "9" =
      "Mural Cells",

    "10" =
      "Macrophages",

    "11" =
      "Monocytes",

    "12" =
      "Neurons",

    "13" =
      "T_NK Cells",

    "14" =
      "Neutrophils",

    "15" =
      "Fibroblast_VLMC",

    "16" =
      "Astrocytes",

    "17" =
      "B Cells",

    "18" =
      "Cycling Neural-like",

    "19" =
      "Oligodendrocytes",

    "20" =
      "Erythrocytes",

    "21" =
      "Peripheral Glia-like",

    "22" =
      "Platelets"
  )


  # ==========================================================
  # 5. ADD ANNOTATIONS
  # ==========================================================

  cluster_ids <- as.character(
    Idents(obj)
  )

  obj$cluster_id <- cluster_ids

  obj$cell_subtype <- unname(
    fine_map[
      cluster_ids
    ]
  )

  obj$cell_type <- unname(
    broad_map[
      cluster_ids
    ]
  )


  # Safety check
  if (any(is.na(obj$cell_subtype))) {
    stop(
      "NA values found in cell_subtype annotation."
    )
  }

  if (any(is.na(obj$cell_type))) {
    stop(
      "NA values found in cell_type annotation."
    )
  }


  # ==========================================================
  # 6. SAVE ANNOTATION KEY
  # ==========================================================

  annotation_key <- data.frame(

    cluster =
      expected_clusters,

    cell_subtype =
      unname(
        fine_map[
          expected_clusters
        ]
      ),

    cell_type =
      unname(
        broad_map[
          expected_clusters
        ]
      ),

    stringsAsFactors =
      FALSE
  )

  write.csv(
    annotation_key,
    file.path(
      BASE_DIR,
      "TBI_cluster_annotation_key.csv"
    ),
    row.names = FALSE
  )

  print(
    annotation_key
  )


  # ==========================================================
  # 7. CELL COUNTS BY ANNOTATION
  # ==========================================================

  broad_counts <- as.data.frame(
    table(
      obj$cell_type,
      obj$condition
    )
  )

  colnames(
    broad_counts
  ) <- c(
    "cell_type",
    "condition",
    "n_cells"
  )

  write.csv(
    broad_counts,
    file.path(
      BASE_DIR,
      "TBI_cell_counts_BROAD_by_condition.csv"
    ),
    row.names = FALSE
  )


  fine_counts <- as.data.frame(
    table(
      obj$cell_subtype,
      obj$condition
    )
  )

  colnames(
    fine_counts
  ) <- c(
    "cell_subtype",
    "condition",
    "n_cells"
  )

  write.csv(
    fine_counts,
    file.path(
      BASE_DIR,
      "TBI_cell_counts_FINE_by_condition.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 8. CELL PROPORTIONS
  # ==========================================================

  broad_prop <- broad_counts %>%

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
    broad_prop,
    file.path(
      BASE_DIR,
      "TBI_cell_proportions_BROAD_by_condition.csv"
    ),
    row.names = FALSE
  )


  fine_prop <- fine_counts %>%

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
    fine_prop,
    file.path(
      BASE_DIR,
      "TBI_cell_proportions_FINE_by_condition.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 9. BROAD UMAP
  # ==========================================================

  p_broad <- DimPlot(
    obj,
    reduction = "umap",
    group.by = "cell_type",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.25
  ) +

    ggtitle(
      "TBI scRNA-seq - Broad Cell Types"
    ) +

    theme_classic(
      base_size = 13
    )


  ggsave(
    file.path(
      BASE_DIR,
      "TBI_UMAP_BROAD_CellTypes.png"
    ),
    p_broad,
    width = 12,
    height = 8,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 10. FINE/SUBTYPE UMAP
  # ==========================================================

  p_fine <- DimPlot(
    obj,
    reduction = "umap",
    group.by = "cell_subtype",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.25
  ) +

    ggtitle(
      "TBI scRNA-seq - Fine Cell Annotations"
    ) +

    theme_classic(
      base_size = 12
    )


  ggsave(
    file.path(
      BASE_DIR,
      "TBI_UMAP_FINE_CellSubtypes.png"
    ),
    p_fine,
    width = 15,
    height = 9,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 11. BROAD UMAP SPLIT BY CONDITION
  # ==========================================================

  p_split <- DimPlot(
    obj,
    reduction = "umap",
    group.by = "cell_type",
    split.by = "condition",
    label = FALSE,
    pt.size = 0.2,
    ncol = 2
  ) +

    ggtitle(
      "TBI scRNA-seq - Broad Cell Types by Condition"
    )


  ggsave(
    file.path(
      BASE_DIR,
      "TBI_UMAP_BROAD_split_by_condition.png"
    ),
    p_split,
    width = 16,
    height = 11,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 12. BROAD COMPOSITION PLOT
  # ==========================================================

  p_comp <- ggplot(
    broad_prop,
    aes(
      x = condition,
      y = percent,
      fill = cell_type
    )
  ) +

    geom_col(
      width = 0.8
    ) +

    labs(
      title =
        "Cell-Type Composition by Condition",
      x =
        NULL,
      y =
        "Cells (%)",
      fill =
        "Cell Type"
    ) +

    theme_classic(
      base_size = 13
    ) +

    theme(
      axis.text.x =
        element_text(
          angle = 25,
          hjust = 1
        )
    )


  ggsave(
    file.path(
      BASE_DIR,
      "TBI_CellType_Composition_BROAD.png"
    ),
    p_comp,
    width = 11,
    height = 7,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 13. REVIEWED MARKER PANEL WITH ANNOTATED LABELS
  # ==========================================================

  marker_panel <- list(

    Endothelial = c(
      "Cldn5",
      "Pecam1",
      "Cdh5",
      "Kdr",
      "Flt1",
      "Rgcc"
    ),

    Pericyte_Mural = c(
      "Pdgfrb",
      "Rgs5",
      "Abcc9",
      "Kcnj8",
      "Vtn"
    ),

    VSMC = c(
      "Acta2",
      "Tagln",
      "Myh11",
      "Cnn1"
    ),

    Fibroblast_VLMC = c(
      "Col1a1",
      "Col1a2",
      "Dcn",
      "Lum"
    ),

    Astrocyte = c(
      "Aldh1l1",
      "Slc1a2",
      "Slc1a3",
      "Aqp4"
    ),

    Neuron = c(
      "Snap25",
      "Syt1",
      "Rbfox3",
      "Gad1",
      "Gad2"
    ),

    Oligodendrocyte = c(
      "Mbp",
      "Plp1",
      "Mog",
      "Mobp"
    ),

    Microglia = c(
      "P2ry12",
      "Tmem119",
      "Sall1",
      "Hexb",
      "C1qa"
    ),

    BAM_PVM = c(
      "Mrc1",
      "Lyve1",
      "Cd163",
      "Pf4"
    ),

    Monocyte_Macrophage = c(
      "Ccr2",
      "Ly6c2",
      "Lyz2",
      "Cd68"
    ),

    Ependymal_CP = c(
      "Foxj1",
      "Pifo",
      "Tmem212",
      "Ttr",
      "Aqp1"
    )
  )


  marker_panel_present <- lapply(
    marker_panel,
    function(x) {
      intersect(
        x,
        rownames(obj)
      )
    }
  )

  marker_panel_present <-
    marker_panel_present[
      lengths(
        marker_panel_present
      ) > 0
    ]


  p_dot <- DotPlot(
    obj,
    features =
      marker_panel_present,
    group.by =
      "cell_subtype"
  ) +

    RotatedAxis() +

    ggtitle(
      "Canonical Markers by Fine Annotation"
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
      BASE_DIR,
      "TBI_Annotated_Marker_DotPlot_WHITE.png"
    ),
    p_dot,
    width = 17,
    height = 10,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 14. SAVE FINAL ANNOTATED OBJECT
  # ==========================================================

  saveRDS(
    obj,
    file.path(
      BASE_DIR,
      "TBI_SoupX_scDblFinder_ANNOTATED.rds"
    )
  )


  # ==========================================================
  # 15. FINISH
  # ==========================================================

  message("")
  message(
    "============================================================"
  )

  message(
    "ANNOTATION COMPLETE - STOP HERE"
  )

  message(
    "============================================================"
  )

  message("")
  message(
    "Final annotated object:"
  )

  message(
    "TBI_SoupX_scDblFinder_ANNOTATED.rds"
  )

  message("")
  message(
    "Important columns added:"
  )

  message(
    "  cell_type    = broad cell class"
  )

  message(
    "  cell_subtype = reviewed fine annotation"
  )

  message("")
  message(
    "NEXT recommended step:"
  )

  message(
    "Subcluster Mural Cells to resolve Pericyte vs VSMC,"
  )

  message(
    "then subcluster Endothelial Cells and Myeloid populations."
  )

  message("")

  invisible(
    obj
  )
}


# ============================================================
# RUN AUTOMATICALLY WHEN SOURCED
# ============================================================

TBI_ANNOTATED_OBJECT <-
  run_final_annotation()
