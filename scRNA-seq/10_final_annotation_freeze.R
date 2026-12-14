# ============================================================
# ONE-CLICK: FREEZE FINAL ANNOTATION + DESCRIPTIVE COMPARISONS
#
# INPUT:
#   TBI_SoupX_scDblFinder_ANNOTATED_MURAL_EC_MYELOID_RESOLVED.rds
#
# PURPOSE:
#   1. Freeze final broad + fine annotation
#   2. Preserve all cells for traceability
#   3. Flag mixed / low-quality populations for exclusion
#   4. Create final counts and proportions
#   5. Create descriptive WT and ecEXT1 D3-vs-Sham shifts
#
# IMPORTANT:
#   This script does NOT perform inferential DE.
#   With one 10x capture per condition, cell-level p-values
#   would be pseudoreplication.
#
# HOW TO USE:
#   Open in RStudio -> click Source once.
# ============================================================


freeze_final_annotation <- function() {

  # ==========================================================
  # 0. PATHS
  # ==========================================================

  BASE_DIR <- Sys.getenv("TBI_SCRNA_DIR", unset = getwd())

  OUT_DIR <- file.path(
    BASE_DIR,
    "FINAL_Analysis"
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


  # ==========================================================
  # 2. LOAD LATEST REVIEWED OBJECT
  # ==========================================================

  input_file <- file.path(
    BASE_DIR,
    "TBI_SoupX_scDblFinder_ANNOTATED_MURAL_EC_MYELOID_RESOLVED.rds"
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
    "Loaded reviewed object with ",
    ncol(obj),
    " cells."
  )


  # ==========================================================
  # 3. CHECK REQUIRED ANNOTATION COLUMNS
  # ==========================================================

  required_meta <- c(
    "condition",
    "cell_type_refined",
    "cell_subtype_refined"
  )

  missing_meta <- setdiff(
    required_meta,
    colnames(
      obj@meta.data
    )
  )

  if (length(missing_meta) > 0) {

    stop(
      "Missing metadata column(s): ",
      paste(
        missing_meta,
        collapse = ", "
      )
    )
  }


  # ==========================================================
  # 4. FREEZE FINAL ANNOTATION
  # ==========================================================

  obj$final_cell_type <-
    as.character(
      obj$cell_type_refined
    )

  obj$final_cell_subtype <-
    as.character(
      obj$cell_subtype_refined
    )


  # ==========================================================
  # 5. ADD EXPERIMENTAL DESIGN COLUMNS
  # ==========================================================

  obj$genotype <- dplyr::case_when(

    obj$condition %in%
      c(
        "WT Sham",
        "WT D3"
      ) ~
      "WT",

    obj$condition %in%
      c(
        "ecEXT1 Sham",
        "ecEXT1 D3"
      ) ~
      "ecEXT1",

    TRUE ~
      NA_character_
  )


  obj$injury <- dplyr::case_when(

    obj$condition %in%
      c(
        "WT D3",
        "ecEXT1 D3"
      ) ~
      "D3",

    obj$condition %in%
      c(
        "WT Sham",
        "ecEXT1 Sham"
      ) ~
      "Sham",

    TRUE ~
      NA_character_
  )


  if (any(
    is.na(
      obj$genotype
    )
  ) ||
      any(
        is.na(
          obj$injury
        )
      )) {

    stop(
      "Could not assign genotype/injury to all cells. ",
      "Check condition labels."
    )
  }


  # ==========================================================
  # 6. GLOBAL ANALYSIS-INCLUSION FLAG
  #
  # Keep these cells in the master object for traceability,
  # but exclude them from clean cell-type-specific analyses.
  # ==========================================================

  exclusion_subtypes <- c(

    "Low-quality/stressed mural",

    "Astrocyte-mixed Myeloid",

    "Mixed Endothelial_Granulocyte-like",

    "Myeloid-like contaminant",

    "Mural-like contaminant"
  )


  obj$final_analysis_include <- TRUE

  obj$final_exclusion_reason <- NA_character_


  for (x in exclusion_subtypes) {

    idx <- which(
      obj$final_cell_subtype ==
        x
    )

    if (length(idx) > 0) {

      obj$final_analysis_include[
        idx
      ] <- FALSE

      obj$final_exclusion_reason[
        idx
      ] <- x
    }
  }


  # Also exclude anything explicitly labeled Mixed_contaminant
  idx_mixed <- which(
    obj$final_cell_type ==
      "Mixed_contaminant"
  )

  if (length(idx_mixed) > 0) {

    obj$final_analysis_include[
      idx_mixed
    ] <- FALSE

    empty_reason <- is.na(
      obj$final_exclusion_reason[
        idx_mixed
      ]
    )

    obj$final_exclusion_reason[
      idx_mixed[
        empty_reason
      ]
    ] <- "Mixed_contaminant"
  }


  message(
    "Cells retained for clean analysis: ",
    sum(
      obj$final_analysis_include
    ),
    " / ",
    ncol(obj)
  )


  # ==========================================================
  # 7. SAVE PER-CELL ANNOTATION / AUDIT TABLE
  # ==========================================================

  final_metadata <- obj@meta.data %>%

    mutate(
      cell_barcode =
        rownames(
          obj@meta.data
        )
    ) %>%

    select(
      cell_barcode,
      sample_id,
      condition,
      genotype,
      injury,
      cluster_id,
      final_cell_type,
      final_cell_subtype,
      final_analysis_include,
      final_exclusion_reason,
      nCount_RNA,
      nFeature_RNA,
      percent.mt
    )


  write.csv(
    final_metadata,
    file.path(
      OUT_DIR,
      "FINAL_cell_metadata.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 8. EXCLUSION SUMMARY
  # ==========================================================

  exclusion_summary <- obj@meta.data %>%

    mutate(
      status =
        ifelse(
          final_analysis_include,
          "Included",
          "Excluded"
        )
    ) %>%

    count(
      condition,
      status,
      final_exclusion_reason,
      name = "n_cells"
    )


  write.csv(
    exclusion_summary,
    file.path(
      OUT_DIR,
      "FINAL_exclusion_summary.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 9. CLEAN META FOR COMPOSITION ANALYSIS
  # ==========================================================

  clean_meta <- obj@meta.data %>%

    filter(
      final_analysis_include
    )


  # ==========================================================
  # 10. FINAL BROAD CELL-TYPE COUNTS
  # ==========================================================

  broad_counts <- clean_meta %>%

    count(
      condition,
      genotype,
      injury,
      final_cell_type,
      name = "n_cells"
    )


  broad_totals <- broad_counts %>%

    group_by(
      condition
    ) %>%

    summarise(
      total_cells =
        sum(
          n_cells
        ),
      .groups =
        "drop"
    )


  broad_prop <- broad_counts %>%

    left_join(
      broad_totals,
      by = "condition"
    ) %>%

    mutate(
      percent =
        100 *
        n_cells /
        total_cells,

      proportion =
        n_cells /
        total_cells
    )


  write.csv(
    broad_counts,
    file.path(
      OUT_DIR,
      "FINAL_broad_celltype_counts.csv"
    ),
    row.names = FALSE
  )


  write.csv(
    broad_prop,
    file.path(
      OUT_DIR,
      "FINAL_broad_celltype_proportions.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 11. FINAL SUBTYPE COUNTS
  # ==========================================================

  subtype_counts <- clean_meta %>%

    count(
      condition,
      genotype,
      injury,
      final_cell_type,
      final_cell_subtype,
      name = "n_cells"
    )


  subtype_totals <- subtype_counts %>%

    group_by(
      condition
    ) %>%

    summarise(
      total_cells =
        sum(
          n_cells
        ),
      .groups =
        "drop"
    )


  subtype_prop <- subtype_counts %>%

    left_join(
      subtype_totals,
      by = "condition"
    ) %>%

    mutate(
      percent =
        100 *
        n_cells /
        total_cells,

      proportion =
        n_cells /
        total_cells
    )


  write.csv(
    subtype_counts,
    file.path(
      OUT_DIR,
      "FINAL_subtype_counts.csv"
    ),
    row.names = FALSE
  )


  write.csv(
    subtype_prop,
    file.path(
      OUT_DIR,
      "FINAL_subtype_proportions.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 12. FINAL ANNOTATION DICTIONARY
  # ==========================================================

  annotation_dictionary <- clean_meta %>%

    count(
      final_cell_type,
      final_cell_subtype,
      name =
        "n_cells_total"
    ) %>%

    arrange(
      final_cell_type,
      desc(
        n_cells_total
      )
    )


  write.csv(
    annotation_dictionary,
    file.path(
      OUT_DIR,
      "FINAL_annotation_dictionary.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 13. BROAD COMPOSITION PLOT
  # ==========================================================

  condition_order <- c(
    "WT Sham",
    "WT D3",
    "ecEXT1 Sham",
    "ecEXT1 D3"
  )


  broad_prop$condition <- factor(
    broad_prop$condition,
    levels =
      condition_order
  )


  p_broad <- ggplot(
    broad_prop,
    aes(
      x =
        condition,
      y =
        percent,
      fill =
        final_cell_type
    )
  ) +

    geom_col(
      width = 0.82
    ) +

    labs(
      title =
        "Final Broad Cell-Type Composition",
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
      OUT_DIR,
      "FINAL_broad_celltype_composition.png"
    ),
    p_broad,
    width = 12,
    height = 8,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 14. TOP-20 SUBTYPE COMPOSITION PLOT
  # ==========================================================

  top_subtypes <- subtype_counts %>%

    group_by(
      final_cell_subtype
    ) %>%

    summarise(
      total =
        sum(
          n_cells
        ),
      .groups =
        "drop"
    ) %>%

    arrange(
      desc(
        total
      )
    ) %>%

    slice_head(
      n = 20
    ) %>%

    pull(
      final_cell_subtype
    )


  subtype_top_plot_df <- subtype_prop %>%

    filter(
      final_cell_subtype %in%
        top_subtypes
    )


  subtype_top_plot_df$condition <- factor(
    subtype_top_plot_df$condition,
    levels =
      condition_order
  )


  p_subtype <- ggplot(
    subtype_top_plot_df,
    aes(
      x =
        condition,
      y =
        percent,
      fill =
        final_cell_subtype
    )
  ) +

    geom_col(
      width = 0.82
    ) +

    labs(
      title =
        "Top 20 Final Cell Subtypes by Condition",
      x =
        NULL,
      y =
        "Cells (%)",
      fill =
        "Subtype"
    ) +

    theme_classic(
      base_size = 12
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
      OUT_DIR,
      "FINAL_top20_subtype_composition.png"
    ),
    p_subtype,
    width = 14,
    height = 9,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 15. BROAD DESCRIPTIVE D3-vs-SHAM CHANGES
  #
  # NO P-VALUES.
  # These are descriptive because there is only one capture
  # per condition.
  # ==========================================================

  broad_wide <- broad_prop %>%

    select(
      final_cell_type,
      condition,
      percent
    ) %>%

    tidyr::pivot_wider(
      names_from =
        condition,
      values_from =
        percent,
      values_fill =
        0
    )


  # Make sure all expected columns exist
  expected_condition_cols <- c(
    "WT Sham",
    "WT D3",
    "ecEXT1 Sham",
    "ecEXT1 D3"
  )

  for (cc in expected_condition_cols) {

    if (!cc %in%
        colnames(
          broad_wide
        )) {

      broad_wide[[cc]] <- 0
    }
  }


  broad_change <- broad_wide %>%

    mutate(

      WT_D3_minus_Sham_pp =
        `WT D3` -
        `WT Sham`,

      ecEXT1_D3_minus_Sham_pp =
        `ecEXT1 D3` -
        `ecEXT1 Sham`,

      descriptive_interaction_pp =
        ecEXT1_D3_minus_Sham_pp -
        WT_D3_minus_Sham_pp
    ) %>%

    arrange(
      desc(
        abs(
          descriptive_interaction_pp
        )
      )
    )


  write.csv(
    broad_change,
    file.path(
      OUT_DIR,
      "FINAL_broad_celltype_DESCRIPTIVE_changes.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 16. SUBTYPE DESCRIPTIVE D3-vs-SHAM CHANGES
  # ==========================================================

  subtype_wide <- subtype_prop %>%

    select(
      final_cell_type,
      final_cell_subtype,
      condition,
      percent
    ) %>%

    tidyr::pivot_wider(
      names_from =
        condition,
      values_from =
        percent,
      values_fill =
        0
    )


  for (cc in expected_condition_cols) {

    if (!cc %in%
        colnames(
          subtype_wide
        )) {

      subtype_wide[[cc]] <- 0
    }
  }


  subtype_change <- subtype_wide %>%

    mutate(

      WT_D3_minus_Sham_pp =
        `WT D3` -
        `WT Sham`,

      ecEXT1_D3_minus_Sham_pp =
        `ecEXT1 D3` -
        `ecEXT1 Sham`,

      descriptive_interaction_pp =
        ecEXT1_D3_minus_Sham_pp -
        WT_D3_minus_Sham_pp
    ) %>%

    arrange(
      desc(
        abs(
          descriptive_interaction_pp
        )
      )
    )


  write.csv(
    subtype_change,
    file.path(
      OUT_DIR,
      "FINAL_subtype_DESCRIPTIVE_changes.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 17. DESCRIPTIVE CHANGE PLOT FOR BROAD CELL TYPES
  # ==========================================================

  broad_delta_long <- broad_change %>%

    select(
      final_cell_type,
      WT_D3_minus_Sham_pp,
      ecEXT1_D3_minus_Sham_pp
    ) %>%

    pivot_longer(
      cols = c(
        WT_D3_minus_Sham_pp,
        ecEXT1_D3_minus_Sham_pp
      ),
      names_to =
        "comparison",
      values_to =
        "delta_percentage_points"
    )


  broad_delta_long$comparison <- factor(
    broad_delta_long$comparison,
    levels = c(
      "WT_D3_minus_Sham_pp",
      "ecEXT1_D3_minus_Sham_pp"
    ),
    labels = c(
      "WT: D3 - Sham",
      "ecEXT1: D3 - Sham"
    )
  )


  p_delta <- ggplot(
    broad_delta_long,
    aes(
      x =
        delta_percentage_points,
      y =
        reorder(
          final_cell_type,
          delta_percentage_points
        ),
      shape =
        comparison
    )
  ) +

    geom_vline(
      xintercept = 0,
      linetype = 2
    ) +

    geom_point(
      size = 3
    ) +

    facet_wrap(
      ~ comparison,
      scales = "free_y"
    ) +

    labs(
      title =
        "Descriptive Cell-Type Change After rmTBI",
      subtitle =
        "Percentage-point change only; no replicate-level inference",
      x =
        "D3 - Sham (percentage points)",
      y =
        NULL,
      shape =
        NULL
    ) +

    theme_classic(
      base_size = 12
    )


  ggsave(
    file.path(
      OUT_DIR,
      "FINAL_broad_DESCRIPTIVE_D3_vs_Sham_changes.png"
    ),
    p_delta,
    width = 12,
    height = 9,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 18. FINAL CLEAN UMAP
  # ==========================================================

  p_final_umap <- DimPlot(
    obj,
    reduction = "umap",
    group.by =
      "final_cell_subtype",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.15
  ) +

    ggtitle(
      "TBI scRNA-seq - Final Frozen Annotation"
    )


  ggsave(
    file.path(
      OUT_DIR,
      "FINAL_frozen_annotation_UMAP.png"
    ),
    p_final_umap,
    width = 18,
    height = 11,
    dpi = 300,
    bg = "white"
  )


  # ==========================================================
  # 19. SAVE FINAL FROZEN OBJECT
  # ==========================================================

  final_object_file <- file.path(
    BASE_DIR,
    "TBI_FINAL_ANNOTATED_FROZEN.rds"
  )

  saveRDS(
    obj,
    final_object_file
  )


  # ==========================================================
  # 20. WRITE README / ANALYSIS NOTE
  # ==========================================================

  note_lines <- c(

    "TBI scRNA-seq final annotation freeze",

    "",

    paste0(
      "Total cells in master object: ",
      ncol(obj)
    ),

    paste0(
      "Cells included in clean analyses: ",
      sum(
        obj$final_analysis_include
      )
    ),

    paste0(
      "Cells flagged/excluded: ",
      sum(
        !obj$final_analysis_include
      )
    ),

    "",

    "Important statistical limitation:",

    "There is one 10x capture per experimental condition in the current dataset.",

    "Cell counts are not independent biological replicates.",

    "Composition changes in this folder are descriptive only.",

    "Do not interpret cell-level differential-expression P values as replicate-level inference.",

    "For publication-grade differential expression, biological replicates and pseudobulk analysis are preferred.",

    "",

    "Frozen object:",

    "TBI_FINAL_ANNOTATED_FROZEN.rds"
  )


  writeLines(
    note_lines,
    file.path(
      OUT_DIR,
      "README_FINAL_ANALYSIS.txt"
    )
  )


  # ==========================================================
  # 21. FINISH
  # ==========================================================

  message("")
  message(
    "============================================================"
  )

  message(
    "FINAL ANNOTATION FREEZE COMPLETE"
  )

  message(
    "============================================================"
  )

  message("")
  message(
    "Frozen object:"
  )

  message(
    "TBI_FINAL_ANNOTATED_FROZEN.rds"
  )

  message("")
  message(
    "Final analysis folder:"
  )

  message(
    "FINAL_Analysis/"
  )

  message("")
  message(
    "Key outputs:"
  )

  message(
    "1. FINAL_Analysis/FINAL_broad_celltype_DESCRIPTIVE_changes.csv"
  )

  message(
    "2. FINAL_Analysis/FINAL_subtype_DESCRIPTIVE_changes.csv"
  )

  message(
    "3. FINAL_Analysis/FINAL_broad_celltype_composition.png"
  )

  message(
    "4. FINAL_Analysis/FINAL_broad_DESCRIPTIVE_D3_vs_Sham_changes.png"
  )

  message("")
  message(
    "After reviewing those, the next step will be"
  )

  message(
    "exploratory cell-type-specific gene-expression ranking,"
  )

  message(
    "without invalid replicate-level P-value claims."
  )

  message("")

  invisible(
    list(
      object =
        obj,

      broad_proportions =
        broad_prop,

      subtype_proportions =
        subtype_prop,

      broad_changes =
        broad_change,

      subtype_changes =
        subtype_change
    )
  )
}


# ============================================================
# RUN AUTOMATICALLY WHEN SOURCED
# ============================================================

FINAL_FREEZE_RESULTS <-
  freeze_final_annotation()
