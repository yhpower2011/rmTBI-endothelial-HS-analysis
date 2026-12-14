# ============================================================
# RESUME MURAL-CELL ANALYSIS AFTER DOTPLOT DUPLICATE-LEVEL ERROR
#
# This script DOES NOT rerun the mural subclustering.
# It loads:
#   Mural_Subclustering/Mural_subcluster_unannotated.rds
#
# Then:
#   - regenerates markers if needed
#   - makes a corrected DotPlot with NO duplicated genes
#   - makes key FeaturePlots
#   - saves subcluster counts/proportions
#   - stops for biological review
#
# HOW TO USE:
#   Open in RStudio -> click Source once.
# ============================================================


resume_mural_analysis <- function() {

  # ==========================================================
  # 0. PATHS
  # ==========================================================

  BASE_DIR <- Sys.getenv("TBI_SCRNA_DIR", unset = getwd())

  OUT_DIR <- file.path(
    BASE_DIR,
    "Mural_Subclustering"
  )

  setwd(BASE_DIR)

  mural_file <- file.path(
    OUT_DIR,
    "Mural_subcluster_unannotated.rds"
  )

  if (!file.exists(mural_file)) {
    stop(
      "Could not find saved mural object:\n",
      mural_file,
      "\nThe earlier script may have stopped before saving it."
    )
  }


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
      paste(missing_pkgs, collapse = ", ")
    )
  }

  suppressPackageStartupMessages({
    library(Seurat)
    library(dplyr)
    library(ggplot2)
    library(tidyr)
  })


  # ==========================================================
  # 2. LOAD ALREADY-CLUSTERED MURAL OBJECT
  # ==========================================================

  mural <- readRDS(
    mural_file
  )

  message(
    "Loaded mural object with ",
    ncol(mural),
    " cells."
  )

  message(
    "Mural subclusters: ",
    paste(
      sort(
        unique(
          as.character(
            Idents(mural)
          )
        )
      ),
      collapse = ", "
    )
  )


  # ==========================================================
  # 3. SAVE/REMAKE UMAP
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
  # 4. SPLIT BY CONDITION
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
  # 5. MARKERS
  # ==========================================================

  marker_file <- file.path(
    OUT_DIR,
    "Mural_subcluster_markers.csv"
  )

  top20_file <- file.path(
    OUT_DIR,
    "Mural_top20_markers_per_cluster.csv"
  )

  if (file.exists(marker_file)) {

    message(
      "Using existing mural marker table."
    )

    mural_markers <- read.csv(
      marker_file,
      stringsAsFactors = FALSE
    )

  } else {

    message(
      "Marker table not found; calculating FindAllMarkers now."
    )

    mural <- JoinLayers(
      mural,
      assay = "RNA"
    )

    mural_markers <- FindAllMarkers(
      mural,
      only.pos = TRUE,
      min.pct = 0.20,
      logfc.threshold = 0.20
    )

    write.csv(
      mural_markers,
      marker_file,
      row.names = FALSE
    )
  }


  if (!file.exists(top20_file)) {

    top20 <- mural_markers %>%
      group_by(cluster) %>%
      slice_max(
        order_by = avg_log2FC,
        n = 20,
        with_ties = FALSE
      ) %>%
      ungroup()

    write.csv(
      top20,
      top20_file,
      row.names = FALSE
    )

  } else {

    top20 <- read.csv(
      top20_file,
      stringsAsFactors = FALSE
    )
  }


  # ==========================================================
  # 6. CORRECTED MURAL MARKER PANEL
  #
  # IMPORTANT:
  # Every gene appears ONLY ONCE across the marker categories.
  # This prevents duplicated factor levels in Seurat DotPlot.
  # ==========================================================

  mural_marker_panel <- list(

    Pericyte_specific = c(
      "Abcc9",
      "Kcnj8",
      "Vtn",
      "Atp13a5"
    ),

    Shared_mural = c(
      "Rgs5",
      "Pdgfrb",
      "Cspg4",
      "Notch3"
    ),

    VSMC_contractile = c(
      "Acta2",
      "Tagln",
      "Myh11",
      "Cnn1",
      "Myocd",
      "Myl9",
      "Des"
    ),

    Fibroblast_VLMC_check = c(
      "Col1a1",
      "Col1a2",
      "Col3a1",
      "Dcn",
      "Lum"
    ),

    Endothelial_check = c(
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


  # Keep genes present in object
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


  # Extra safety: verify NO duplicated genes
  all_marker_genes <- unlist(
    mural_marker_panel_present,
    use.names = FALSE
  )

  duplicated_genes <- unique(
    all_marker_genes[
      duplicated(
        all_marker_genes
      )
    ]
  )

  if (length(duplicated_genes) > 0) {
    stop(
      "Duplicated marker genes still present: ",
      paste(
        duplicated_genes,
        collapse = ", "
      )
    )
  }


  # ==========================================================
  # 7. CORRECTED DOTPLOT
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

  print(
    p_dot
  )

  ggsave(
    file.path(
      OUT_DIR,
      "Mural_subcluster_DotPlot_FIXED.png"
    ),
    p_dot,
    width = 14,
    height = 7,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 8. KEY FEATURE PLOTS
  # ==========================================================

  key_genes <- c(
    "Abcc9",
    "Kcnj8",
    "Vtn",
    "Atp13a5",
    "Rgs5",
    "Pdgfrb",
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
        "Mural_key_marker_FeaturePlots_FIXED.png"
      ),
      p_features,
      width = 12,
      height = 14,
      dpi = 300,
      bg = "white"
    )
  }


  # ==========================================================
  # 9. VIOLIN PLOTS FOR KEY PERICYTE VS VSMC MARKERS
  # ==========================================================

  violin_genes <- c(
    "Abcc9",
    "Kcnj8",
    "Vtn",
    "Acta2",
    "Tagln",
    "Myh11",
    "Cnn1"
  )

  violin_genes <- intersect(
    violin_genes,
    rownames(mural)
  )

  if (length(violin_genes) > 0) {

    p_violin <- VlnPlot(
      mural,
      features = violin_genes,
      ncol = 3,
      pt.size = 0
    )

    ggsave(
      file.path(
        OUT_DIR,
        "Mural_key_marker_ViolinPlots.png"
      ),
      p_violin,
      width = 12,
      height = 11,
      dpi = 300,
      bg = "white"
    )
  }


  # ==========================================================
  # 10. COUNTS / PROPORTIONS BY CONDITION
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
    group_by(condition) %>%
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
  # 11. SUBCLUSTER LIST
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
  # 12. SAVE RESUMED OBJECT
  # ==========================================================

  saveRDS(
    mural,
    file.path(
      OUT_DIR,
      "Mural_subcluster_REVIEW_READY.rds"
    )
  )


  # ==========================================================
  # 13. FINISH
  # ==========================================================

  message("")
  message(
    "============================================================"
  )

  message(
    "MURAL ANALYSIS RESUMED SUCCESSFULLY - STOP HERE"
  )

  message(
    "============================================================"
  )

  message("")
  message(
    "No clustering was rerun."
  )

  message(
    "The duplicate-factor DotPlot error was fixed."
  )

  message("")
  message(
    "Key outputs:"
  )

  message(
    "1. Mural_Subclustering/Mural_subcluster_UMAP.png"
  )

  message(
    "2. Mural_Subclustering/Mural_subcluster_DotPlot_FIXED.png"
  )

  message(
    "3. Mural_Subclustering/Mural_key_marker_FeaturePlots_FIXED.png"
  )

  message(
    "4. Mural_Subclustering/Mural_key_marker_ViolinPlots.png"
  )

  message(
    "5. Mural_Subclustering/Mural_top20_markers_per_cluster.csv"
  )

  message("")

  invisible(
    mural
  )
}


# ============================================================
# RUN AUTOMATICALLY WHEN SOURCED
# ============================================================

MURAL_REVIEW_OBJECT <-
  resume_mural_analysis()
