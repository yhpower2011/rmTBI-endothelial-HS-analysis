# ============================================================
# ONE-CLICK MURAL-CELL SUBCLUSTERING
# Purpose: resolve Pericytes vs VSMCs within broad "Mural Cells"
#
# INPUT:
#   TBI_SoupX_scDblFinder_ANNOTATED.rds
#
# DOES NOT:
#   - rerun SoupX
#   - rerun scDblFinder
#   - alter the main annotated object
#
# OUTPUT:
#   Mural_Subclustering/
#     Mural_subcluster_UMAP.png
#     Mural_subcluster_DotPlot.png
#     Mural_subcluster_markers.csv
#     Mural_top20_markers_per_cluster.csv
#     Mural_subcluster_by_condition.png
#     Mural_subcluster_counts_by_condition.csv
#     Mural_subcluster_proportions_by_condition.csv
#     Mural_subcluster_unannotated.rds
#
# HOW TO USE:
#   Open in RStudio -> click Source once.
# ============================================================


run_mural_subclustering <- function() {

  # ==========================================================
  # 0. PATHS
  # ==========================================================

  BASE_DIR <- Sys.getenv("TBI_SCRNA_DIR", unset = getwd())

  setwd(BASE_DIR)

  OUT_DIR <- file.path(
    BASE_DIR,
    "Mural_Subclustering"
  )

  dir.create(
    OUT_DIR,
    showWarnings = FALSE,
    recursive = TRUE
  )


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
  # 2. LOAD MAIN ANNOTATED OBJECT
  # ==========================================================

  object_file <- file.path(
    BASE_DIR,
    "TBI_SoupX_scDblFinder_ANNOTATED.rds"
  )

  if (!file.exists(object_file)) {

    stop(
      "Could not find annotated object:\n",
      object_file
    )
  }

  obj <- readRDS(
    object_file
  )

  if (!"cell_type" %in%
      colnames(obj@meta.data)) {

    stop(
      "cell_type column not found in annotated object."
    )
  }


  # ==========================================================
  # 3. SUBSET MURAL CELLS ONLY
  # ==========================================================

  mural <- subset(
    obj,
    subset = cell_type == "Mural Cells"
  )

  message(
    "Mural cells recovered: ",
    ncol(mural)
  )

  if (ncol(mural) < 100) {

    stop(
      "Too few mural cells for reliable subclustering."
    )
  }


  # ==========================================================
  # 4. RESET IDENTITY + REPROCESS MURAL CELLS
  # ==========================================================

  DefaultAssay(
    mural
  ) <- "RNA"

  mural <- JoinLayers(
    mural,
    assay = "RNA"
  )

  mural <- NormalizeData(
    mural,
    verbose = FALSE
  )

  mural <- FindVariableFeatures(
    mural,
    selection.method = "vst",
    nfeatures = 2500,
    verbose = FALSE
  )

  mural <- ScaleData(
    mural,
    features = VariableFeatures(mural),
    verbose = FALSE
  )

  mural <- RunPCA(
    mural,
    npcs = 25,
    verbose = FALSE
  )


  # ==========================================================
  # 5. PCA DIAGNOSTIC
  # ==========================================================

  p_elbow <- ElbowPlot(
    mural,
    ndims = 25
  )

  ggsave(
    file.path(
      OUT_DIR,
      "Mural_ElbowPlot.png"
    ),
    p_elbow,
    width = 7,
    height = 5,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 6. NEIGHBORS / CLUSTERING / UMAP
  #
  # Resolution 0.30 is deliberately modest:
  # enough to separate major mural states without
  # over-fragmenting a relatively small population.
  # ==========================================================

  mural <- FindNeighbors(
    mural,
    dims = 1:20,
    verbose = FALSE
  )

  mural <- FindClusters(
    mural,
    resolution = 0.30,
    verbose = FALSE
  )

  mural <- RunUMAP(
    mural,
    dims = 1:20,
    verbose = FALSE
  )


  # ==========================================================
  # 7. SAVE UNANNOTATED MURAL OBJECT
  # ==========================================================

  saveRDS(
    mural,
    file.path(
      OUT_DIR,
      "Mural_subcluster_unannotated.rds"
    )
  )


  # ==========================================================
  # 8. UMAP BY SUBCLUSTER
  # ==========================================================

  p_umap <- DimPlot(
    mural,
    reduction = "umap",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.5
  ) +

    ggtitle(
      "Mural-cell subclustering"
    ) +

    theme_classic(
      base_size = 14
    )

  ggsave(
    file.path(
      OUT_DIR,
      "Mural_subcluster_UMAP.png"
    ),
    p_umap,
    width = 8,
    height = 7,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 9. UMAP SPLIT BY CONDITION
  # ==========================================================

  p_condition <- DimPlot(
    mural,
    reduction = "umap",
    split.by = "condition",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.4,
    ncol = 2
  ) +

    ggtitle(
      "Mural subclusters by condition"
    )

  ggsave(
    file.path(
      OUT_DIR,
      "Mural_subcluster_by_condition.png"
    ),
    p_condition,
    width = 14,
    height = 10,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 10. FIND SUBCLUSTER MARKERS
  # ==========================================================

  mural_markers <- FindAllMarkers(
    mural,
    only.pos = TRUE,
    min.pct = 0.20,
    logfc.threshold = 0.20
  )

  write.csv(
    mural_markers,
    file.path(
      OUT_DIR,
      "Mural_subcluster_markers.csv"
    ),
    row.names = FALSE
  )


  top20 <- mural_markers %>%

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
      "Mural_top20_markers_per_cluster.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 11. TRUSTED MURAL MARKER PANEL
  #
  # Pericyte core:
  #   Rgs5 / Pdgfrb plus Abcc9 / Kcnj8 / Vtn / Atp13a5
  #
  # VSMC core:
  #   Acta2 / Tagln / Myh11 / Cnn1 / Myocd
  #
  # Arterial/contractile mural:
  #   Acta2 / Tagln / Myh11 / Cnn1 / Myl9
  #
  # Fibroblast/VLMC contamination:
  #   Col1a1 / Col1a2 / Dcn / Lum
  #
  # Endothelial contamination:
  #   Cldn5 / Pecam1 / Cdh5
  # ==========================================================

  mural_marker_panel <- list(

    Pericyte = c(
      "Rgs5",
      "Pdgfrb",
      "Abcc9",
      "Kcnj8",
      "Vtn",
      "Atp13a5",
      "Cspg4"
    ),

    VSMC = c(
      "Acta2",
      "Tagln",
      "Myh11",
      "Cnn1",
      "Myocd",
      "Myl9",
      "Des"
    ),

    Contractile_Mural = c(
      "Acta2",
      "Tagln",
      "Myh11",
      "Cnn1",
      "Myl9"
    ),

    Fibroblast_VLMC = c(
      "Col1a1",
      "Col1a2",
      "Col3a1",
      "Dcn",
      "Lum"
    ),

    Endothelial = c(
      "Cldn5",
      "Pecam1",
      "Cdh5",
      "Kdr"
    ),

    OPC_check = c(
      "Pdgfra",
      "Vcan",
      "Olig1",
      "Olig2",
      "Sox10"
    )
  )


  mural_marker_panel_present <- lapply(
    mural_marker_panel,
    function(x) {
      intersect(
        x,
        rownames(mural)
      )
    }
  )

  mural_marker_panel_present <-
    mural_marker_panel_present[
      lengths(
        mural_marker_panel_present
      ) > 0
    ]


  # ==========================================================
  # 12. DOTPLOT
  # ==========================================================

  p_dot <- DotPlot(
    mural,
    features =
      mural_marker_panel_present
  ) +

    RotatedAxis() +

    ggtitle(
      "Mural-cell markers: Pericyte vs VSMC"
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
      "Mural_subcluster_DotPlot.png"
    ),
    p_dot,
    width = 13,
    height = 7,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 13. FEATURE PLOTS FOR KEY DISCRIMINATING GENES
  # ==========================================================

  key_genes <- c(
    "Abcc9",
    "Kcnj8",
    "Pdgfrb",
    "Rgs5",
    "Vtn",
    "Acta2",
    "Tagln",
    "Myh11",
    "Cnn1"
  )

  key_genes <- intersect(
    key_genes,
    rownames(mural)
  )

  if (length(key_genes) > 0) {

    p_features <- FeaturePlot(
      mural,
      features = key_genes,
      ncol = 3,
      order = TRUE
    )

    ggsave(
      file.path(
        OUT_DIR,
        "Mural_key_marker_FeaturePlots.png"
      ),
      p_features,
      width = 12,
      height = 12,
      dpi = 300,
      bg = "white"
    )
  }


  # ==========================================================
  # 14. COUNTS / PROPORTIONS BY CONDITION
  #
  # DESCRIPTIVE ONLY unless there are biological replicates.
  # ==========================================================

  mural$subcluster <- as.character(
    Idents(mural)
  )

  mural_counts <- as.data.frame(
    table(
      mural$subcluster,
      mural$condition
    )
  )

  colnames(
    mural_counts
  ) <- c(
    "subcluster",
    "condition",
    "n_cells"
  )

  write.csv(
    mural_counts,
    file.path(
      OUT_DIR,
      "Mural_subcluster_counts_by_condition.csv"
    ),
    row.names = FALSE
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
    mural_prop,
    file.path(
      OUT_DIR,
      "Mural_subcluster_proportions_by_condition.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 15. CURRENT SUBCLUSTER LIST
  # ==========================================================

  mural_clusters <- sort(
    unique(
      as.character(
        Idents(mural)
      )
    )
  )

  write.csv(
    data.frame(
      subcluster =
        mural_clusters
    ),
    file.path(
      OUT_DIR,
      "Mural_current_subclusters.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 16. STOP BEFORE ASSIGNING PERICYTE / VSMC LABELS
  # ==========================================================

  message("")
  message(
    "============================================================"
  )

  message(
    "MURAL SUBCLUSTERING COMPLETE - STOP HERE"
  )

  message(
    "============================================================"
  )

  message("")
  message(
    "No Pericyte/VSMC labels have been forced yet."
  )

  message("")
  message(
    "Key outputs:"
  )

  message(
    "1. Mural_Subclustering/Mural_subcluster_UMAP.png"
  )

  message(
    "2. Mural_Subclustering/Mural_subcluster_DotPlot.png"
  )

  message(
    "3. Mural_Subclustering/Mural_key_marker_FeaturePlots.png"
  )

  message(
    "4. Mural_Subclustering/Mural_top20_markers_per_cluster.csv"
  )

  message(
    "5. Mural_Subclustering/Mural_subcluster_markers.csv"
  )

  message("")

  invisible(
    mural
  )
}


# ============================================================
# RUN WHEN SOURCED
# ============================================================

MURAL_SUBCLUSTER_OBJECT <-
  run_mural_subclustering()
