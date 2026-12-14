# ============================================================
# ONE-CLICK DESCRIPTIVE PSEUDOBULK GENE-EXPRESSION RANKING
#
# INPUT:
#   TBI_FINAL_ANNOTATED_FROZEN.rds
#
# PURPOSE:
#   Rank gene-expression changes WITHOUT invalid cell-level
#   inferential P values.
#
# For each eligible cell type/subtype:
#   WT:      D3 vs Sham descriptive log2FC
#   ecEXT1:  D3 vs Sham descriptive log2FC
#   Difference of log2FCs:
#       ecEXT1_log2FC - WT_log2FC
#
# IMPORTANT:
#   There is one 10x capture per condition.
#   These are descriptive pseudobulk rankings only.
#
# HOW TO USE:
#   Open in RStudio -> click Source once.
# ============================================================


run_descriptive_pseudobulk <- function() {

  # ==========================================================
  # 0. PATHS
  # ==========================================================

  BASE_DIR <- Sys.getenv("TBI_SCRNA_DIR", unset = getwd())

  OUT_DIR <- file.path(
    BASE_DIR,
    "FINAL_Analysis",
    "Descriptive_Pseudobulk"
  )

  BROAD_DIR <- file.path(
    OUT_DIR,
    "Broad_CellTypes"
  )

  SUBTYPE_DIR <- file.path(
    OUT_DIR,
    "Subtypes"
  )

  PLOT_DIR <- file.path(
    OUT_DIR,
    "Plots"
  )

  dir.create(
    BROAD_DIR,
    recursive = TRUE,
    showWarnings = FALSE
  )

  dir.create(
    SUBTYPE_DIR,
    recursive = TRUE,
    showWarnings = FALSE
  )

  dir.create(
    PLOT_DIR,
    recursive = TRUE,
    showWarnings = FALSE
  )

  setwd(BASE_DIR)


  # ==========================================================
  # 1. PACKAGES
  # ==========================================================

  required_pkgs <- c(
    "Seurat",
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
      "Missing package(s): ",
      paste(
        missing_pkgs,
        collapse = ", "
      )
    )
  }

  suppressPackageStartupMessages({
    library(Seurat)
    library(Matrix)
    library(dplyr)
    library(ggplot2)
  })


  # ==========================================================
  # 2. LOAD FROZEN OBJECT
  # ==========================================================

  object_file <- file.path(
    BASE_DIR,
    "TBI_FINAL_ANNOTATED_FROZEN.rds"
  )

  if (!file.exists(object_file)) {
    stop(
      "Could not find:\n",
      object_file
    )
  }

  obj <- readRDS(
    object_file
  )

  message(
    "Loaded frozen object with ",
    ncol(obj),
    " cells."
  )


  # ==========================================================
  # 3. CHECK REQUIRED METADATA
  # ==========================================================

  required_meta <- c(
    "condition",
    "final_cell_type",
    "final_cell_subtype",
    "final_analysis_include"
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
  # 4. JOIN RNA LAYERS AND GET RAW COUNTS
  # ==========================================================

  DefaultAssay(obj) <- "RNA"

  obj <- JoinLayers(
    obj,
    assay = "RNA"
  )

  counts <- GetAssayData(
    obj,
    assay = "RNA",
    layer = "counts"
  )

  md <- obj@meta.data


  # ==========================================================
  # 5. EXPECTED CONDITIONS
  # ==========================================================

  CONDITIONS <- c(
    "WT Sham",
    "WT D3",
    "ecEXT1 Sham",
    "ecEXT1 D3"
  )


  # ==========================================================
  # 6. HELPER FUNCTIONS
  # ==========================================================

  safe_name <- function(x) {

    x <- gsub(
      "[^A-Za-z0-9]+",
      "_",
      x
    )

    x <- gsub(
      "_+",
      "_",
      x
    )

    x <- gsub(
      "^_|_$",
      "",
      x
    )

    return(x)
  }


  biological_gene_flag <- function(genes) {

    bad <- grepl(
      "^mt-|^Rpl|^Rps|^Hba-|^Hbb-|^Gm[0-9]|^Gm$|^Malat1$",
      genes,
      ignore.case = FALSE
    )

    return(!bad)
  }


  rank_one_unit <- function(
      unit_col,
      unit_value,
      min_cells = 50,
      output_dir
  ) {

    idx <- which(
      md[[unit_col]] == unit_value &
        md$final_analysis_include
    )

    unit_cells <- rownames(
      md
    )[idx]

    if (length(unit_cells) == 0) {

      return(
        list(
          eligible = FALSE,
          reason = "No included cells",
          n_by_condition = NULL,
          ranking = NULL,
          top = NULL
        )
      )
    }


    unit_md <- md[
      unit_cells,
      ,
      drop = FALSE
    ]


    n_by_condition <- table(
      factor(
        unit_md$condition,
        levels = CONDITIONS
      )
    )


    n_vector <- as.numeric(
      n_by_condition
    )

    names(n_vector) <- CONDITIONS


    if (any(
      n_vector < min_cells
    )) {

      return(
        list(
          eligible = FALSE,
          reason = paste0(
            "At least one condition has < ",
            min_cells,
            " cells"
          ),
          n_by_condition = n_vector,
          ranking = NULL,
          top = NULL
        )
      )
    }


    # --------------------------------------------------------
    # Pseudobulk raw-count sums by condition
    # --------------------------------------------------------

    pb_list <- lapply(
      CONDITIONS,
      function(cond) {

        these_cells <- rownames(
          unit_md
        )[
          unit_md$condition == cond
        ]

        Matrix::rowSums(
          counts[
            ,
            these_cells,
            drop = FALSE
          ]
        )
      }
    )


    pb_counts <- do.call(
      cbind,
      pb_list
    )

    colnames(
      pb_counts
    ) <- CONDITIONS

    rownames(
      pb_counts
    ) <- rownames(
      counts
    )


    # --------------------------------------------------------
    # CPM normalization
    # --------------------------------------------------------

    lib_sizes <- colSums(
      pb_counts
    )

    if (any(
      lib_sizes <= 0
    )) {

      return(
        list(
          eligible = FALSE,
          reason = "Zero pseudobulk library size",
          n_by_condition = n_vector,
          ranking = NULL,
          top = NULL
        )
      )
    }


    cpm <- sweep(
      pb_counts,
      2,
      lib_sizes,
      "/"
    ) * 1e6


    # Small CPM pseudocount only for descriptive fold change
    PC <- 0.5


    wt_log2fc <- log2(
      (
        cpm[, "WT D3"] +
          PC
      ) /
        (
          cpm[, "WT Sham"] +
            PC
        )
    )


    ext_log2fc <- log2(
      (
        cpm[, "ecEXT1 D3"] +
          PC
      ) /
        (
          cpm[, "ecEXT1 Sham"] +
            PC
        )
    )


    interaction_delta <- ext_log2fc -
      wt_log2fc


    total_counts <- rowSums(
      pb_counts
    )

    max_cpm <- apply(
      cpm,
      1,
      max
    )


    ranking <- data.frame(

      gene =
        rownames(
          pb_counts
        ),

      WT_Sham_CPM =
        cpm[, "WT Sham"],

      WT_D3_CPM =
        cpm[, "WT D3"],

      ecEXT1_Sham_CPM =
        cpm[, "ecEXT1 Sham"],

      ecEXT1_D3_CPM =
        cpm[, "ecEXT1 D3"],

      WT_D3_vs_Sham_log2FC =
        wt_log2fc,

      ecEXT1_D3_vs_Sham_log2FC =
        ext_log2fc,

      descriptive_delta_log2FC =
        interaction_delta,

      total_pseudobulk_counts =
        total_counts,

      max_CPM =
        max_cpm,

      biological_gene =
        biological_gene_flag(
          rownames(
            pb_counts
          )
        ),

      stringsAsFactors =
        FALSE
    )


    # Require some minimum abundance for ranking stability
    ranking$ranking_eligible <-
      ranking$total_pseudobulk_counts >= 20 &
      ranking$max_CPM >= 1 &
      ranking$biological_gene


    ranking_filtered <- ranking %>%

      filter(
        ranking_eligible
      )


    # --------------------------------------------------------
    # Top genes for each descriptive contrast
    # --------------------------------------------------------

    top_wt_up <- ranking_filtered %>%
      arrange(
        desc(
          WT_D3_vs_Sham_log2FC
        )
      ) %>%
      slice_head(
        n = 50
      ) %>%
      mutate(
        ranking = "WT_D3_up"
      )


    top_wt_down <- ranking_filtered %>%
      arrange(
        WT_D3_vs_Sham_log2FC
      ) %>%
      slice_head(
        n = 50
      ) %>%
      mutate(
        ranking = "WT_D3_down"
      )


    top_ext_up <- ranking_filtered %>%
      arrange(
        desc(
          ecEXT1_D3_vs_Sham_log2FC
        )
      ) %>%
      slice_head(
        n = 50
      ) %>%
      mutate(
        ranking = "ecEXT1_D3_up"
      )


    top_ext_down <- ranking_filtered %>%
      arrange(
        ecEXT1_D3_vs_Sham_log2FC
      ) %>%
      slice_head(
        n = 50
      ) %>%
      mutate(
        ranking = "ecEXT1_D3_down"
      )


    top_interaction_pos <- ranking_filtered %>%
      arrange(
        desc(
          descriptive_delta_log2FC
        )
      ) %>%
      slice_head(
        n = 50
      ) %>%
      mutate(
        ranking =
          "ecEXT1_more_positive_than_WT"
      )


    top_interaction_neg <- ranking_filtered %>%
      arrange(
        descriptive_delta_log2FC
      ) %>%
      slice_head(
        n = 50
      ) %>%
      mutate(
        ranking =
          "WT_more_positive_than_ecEXT1"
      )


    top_all <- bind_rows(
      top_wt_up,
      top_wt_down,
      top_ext_up,
      top_ext_down,
      top_interaction_pos,
      top_interaction_neg
    )


    unit_safe <- safe_name(
      unit_value
    )


    write.csv(
      ranking,
      file.path(
        output_dir,
        paste0(
          unit_safe,
          "_ALL_GENES_descriptive_pseudobulk.csv"
        )
      ),
      row.names = FALSE
    )


    write.csv(
      top_all,
      file.path(
        output_dir,
        paste0(
          unit_safe,
          "_TOP_GENES_descriptive_pseudobulk.csv"
        )
      ),
      row.names = FALSE
    )


    # --------------------------------------------------------
    # WT versus ecEXT1 response scatter
    # --------------------------------------------------------

    plot_df <- ranking_filtered %>%

      filter(
        abs(
          WT_D3_vs_Sham_log2FC
        ) <= 8,
        abs(
          ecEXT1_D3_vs_Sham_log2FC
        ) <= 8
      )


    p <- ggplot(
      plot_df,
      aes(
        x =
          WT_D3_vs_Sham_log2FC,
        y =
          ecEXT1_D3_vs_Sham_log2FC
      )
    ) +

      geom_hline(
        yintercept = 0,
        linetype = 2
      ) +

      geom_vline(
        xintercept = 0,
        linetype = 2
      ) +

      geom_abline(
        slope = 1,
        intercept = 0,
        linetype = 3
      ) +

      geom_point(
        alpha = 0.35,
        size = 1
      ) +

      labs(
        title =
          paste0(
            unit_value,
            ": descriptive injury-response comparison"
          ),

        subtitle =
          "Each point = gene; no replicate-level statistical inference",

        x =
          "WT: D3 vs Sham log2FC",

        y =
          "ecEXT1: D3 vs Sham log2FC"
      ) +

      theme_classic(
        base_size = 12
      )


    ggsave(
      file.path(
        PLOT_DIR,
        paste0(
          unit_safe,
          "_WT_vs_ecEXT1_response_scatter.png"
        )
      ),
      p,
      width = 7,
      height = 7,
      dpi = 300,
      bg = "white"
    )


    return(
      list(
        eligible = TRUE,
        reason = "Eligible",
        n_by_condition = n_vector,
        ranking = ranking,
        top = top_all
      )
    )
  }


  # ==========================================================
  # 7. BROAD CELL TYPES TO ANALYZE
  # ==========================================================

  focus_broad <- c(
    "Endothelial Cells",
    "Microglia",
    "Astrocytes",
    "Monocytes",
    "Macrophages",
    "BAM_PVM",
    "Mural Cells",
    "Fibroblast_VLMC"
  )


  # ==========================================================
  # 8. REVIEWED SUBTYPES TO ANALYZE
  # ==========================================================

  focus_subtypes <- c(

    # Endothelial
    "Venous EC",
    "Capillary-Venous EC",
    "Capillary EC",
    "Arteriolar EC",
    "Arterial EC",
    "Inflammatory Venular EC",
    "Stress-responsive EC",

    # Microglia / myeloid
    "Homeostatic Cst3_Sparc Microglia",
    "Ccl4+ Activated Microglia",
    "IEG_Stress-response Microglia",
    "BAM_PVM",
    "Inflammatory Macrophages",
    "Classical Ly6C-high Monocytes",
    "Nonclassical Monocytes",
    "Dendritic_APC-like Cells",

    # Vascular support / glial
    "Contractile VSMC",
    "Activated VSMC",
    "Pericyte",
    "Astrocytes",
    "Astrocytes_Npas3_Gpc5",
    "Fibroblast_VLMC"
  )


  # ==========================================================
  # 9. RUN BROAD CELL-TYPE RANKINGS
  # ==========================================================

  eligibility_rows <- list()

  combined_top <- list()

  counter <- 1


  for (unit_value in focus_broad) {

    message(
      "Broad cell type: ",
      unit_value
    )

    res <- rank_one_unit(
      unit_col =
        "final_cell_type",

      unit_value =
        unit_value,

      min_cells =
        50,

      output_dir =
        BROAD_DIR
    )


    nvec <- res$n_by_condition

    eligibility_rows[[counter]] <- data.frame(

      level =
        "Broad",

      unit =
        unit_value,

      eligible =
        res$eligible,

      reason =
        res$reason,

      WT_Sham_n =
        ifelse(
          is.null(nvec),
          NA,
          nvec["WT Sham"]
        ),

      WT_D3_n =
        ifelse(
          is.null(nvec),
          NA,
          nvec["WT D3"]
        ),

      ecEXT1_Sham_n =
        ifelse(
          is.null(nvec),
          NA,
          nvec["ecEXT1 Sham"]
        ),

      ecEXT1_D3_n =
        ifelse(
          is.null(nvec),
          NA,
          nvec["ecEXT1 D3"]
        ),

      stringsAsFactors =
        FALSE
    )


    if (res$eligible) {

      tmp <- res$top

      tmp$analysis_level <-
        "Broad"

      tmp$analysis_unit <-
        unit_value

      combined_top[[length(
        combined_top
      ) + 1]] <- tmp
    }


    counter <- counter + 1
  }


  # ==========================================================
  # 10. RUN SUBTYPE RANKINGS
  # ==========================================================

  available_subtypes <- unique(
    md$final_cell_subtype
  )


  for (unit_value in focus_subtypes) {

    if (!unit_value %in%
        available_subtypes) {

      eligibility_rows[[counter]] <- data.frame(

        level =
          "Subtype",

        unit =
          unit_value,

        eligible =
          FALSE,

        reason =
          "Subtype not present",

        WT_Sham_n =
          NA,

        WT_D3_n =
          NA,

        ecEXT1_Sham_n =
          NA,

        ecEXT1_D3_n =
          NA,

        stringsAsFactors =
          FALSE
      )

      counter <- counter + 1

      next
    }


    message(
      "Subtype: ",
      unit_value
    )


    res <- rank_one_unit(
      unit_col =
        "final_cell_subtype",

      unit_value =
        unit_value,

      min_cells =
        50,

      output_dir =
        SUBTYPE_DIR
    )


    nvec <- res$n_by_condition


    eligibility_rows[[counter]] <- data.frame(

      level =
        "Subtype",

      unit =
        unit_value,

      eligible =
        res$eligible,

      reason =
        res$reason,

      WT_Sham_n =
        ifelse(
          is.null(nvec),
          NA,
          nvec["WT Sham"]
        ),

      WT_D3_n =
        ifelse(
          is.null(nvec),
          NA,
          nvec["WT D3"]
        ),

      ecEXT1_Sham_n =
        ifelse(
          is.null(nvec),
          NA,
          nvec["ecEXT1 Sham"]
        ),

      ecEXT1_D3_n =
        ifelse(
          is.null(nvec),
          NA,
          nvec["ecEXT1 D3"]
        ),

      stringsAsFactors =
        FALSE
    )


    if (res$eligible) {

      tmp <- res$top

      tmp$analysis_level <-
        "Subtype"

      tmp$analysis_unit <-
        unit_value

      combined_top[[length(
        combined_top
      ) + 1]] <- tmp
    }


    counter <- counter + 1
  }


  # ==========================================================
  # 11. SAVE ELIGIBILITY TABLE
  # ==========================================================

  eligibility <- bind_rows(
    eligibility_rows
  )


  write.csv(
    eligibility,
    file.path(
      OUT_DIR,
      "PSEUDOBULK_eligibility_by_celltype_subtype.csv"
    ),
    row.names = FALSE
  )


  # ==========================================================
  # 12. SAVE COMBINED TOP-GENE TABLE
  # ==========================================================

  if (length(
    combined_top
  ) > 0) {

    combined_top_df <- bind_rows(
      combined_top
    )


    write.csv(
      combined_top_df,
      file.path(
        OUT_DIR,
        "PSEUDOBULK_TOP_GENES_ALL_ELIGIBLE_UNITS.csv"
      ),
      row.names = FALSE
    )

  } else {

    combined_top_df <- data.frame()
  }


  # ==========================================================
  # 13. CREATE PRIORITY SUMMARY
  #
  # Top 20 genes by absolute genotype-difference in injury
  # response for each eligible unit.
  # ==========================================================

  priority_list <- list()


  eligible_rows <- eligibility %>%

    filter(
      eligible
    )


  for (i in seq_len(
    nrow(
      eligible_rows
    )
  )) {

    level_i <- eligible_rows$level[i]

    unit_i <- eligible_rows$unit[i]

    folder_i <- if (
      level_i == "Broad"
    ) {
      BROAD_DIR
    } else {
      SUBTYPE_DIR
    }


    ranking_file <- file.path(
      folder_i,
      paste0(
        safe_name(
          unit_i
        ),
        "_ALL_GENES_descriptive_pseudobulk.csv"
      )
    )


    if (!file.exists(
      ranking_file
    )) {
      next
    }


    x <- read.csv(
      ranking_file,
      stringsAsFactors = FALSE
    )


    x <- x %>%

      filter(
        ranking_eligible
      ) %>%

      arrange(
        desc(
          abs(
            descriptive_delta_log2FC
          )
        )
      ) %>%

      slice_head(
        n = 20
      )


    x$analysis_level <-
      level_i

    x$analysis_unit <-
      unit_i


    priority_list[[length(
      priority_list
    ) + 1]] <- x
  }


  if (length(
    priority_list
  ) > 0) {

    priority_df <- bind_rows(
      priority_list
    )


    write.csv(
      priority_df,
      file.path(
        OUT_DIR,
        "PSEUDOBULK_PRIORITY_GENOTYPE_DIFFERENCE_TOP20.csv"
      ),
      row.names = FALSE
    )
  }


  # ==========================================================
  # 14. README
  # ==========================================================

  note_lines <- c(

    "Descriptive pseudobulk gene-expression ranking",

    "",

    "No inferential P values were calculated.",

    "Each experimental condition currently corresponds to one 10x capture.",

    "Cells are not independent biological replicates.",

    "",

    "WT_D3_vs_Sham_log2FC:",

    "  descriptive pseudobulk CPM fold change in WT.",

    "",

    "ecEXT1_D3_vs_Sham_log2FC:",

    "  descriptive pseudobulk CPM fold change in ecEXT1.",

    "",

    "descriptive_delta_log2FC:",

    "  ecEXT1 injury log2FC minus WT injury log2FC.",

    "  Positive values indicate a more positive injury response in ecEXT1.",

    "  Negative values indicate a more positive injury response in WT.",

    "",

    "These rankings are hypothesis-generating, not replicate-level statistical tests."
  )


  writeLines(
    note_lines,
    file.path(
      OUT_DIR,
      "README_PSEUDOBULK.txt"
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
    "DESCRIPTIVE PSEUDOBULK RANKING COMPLETE"
  )

  message(
    "============================================================"
  )

  message("")
  message(
    "Output folder:"
  )

  message(
    "FINAL_Analysis/Descriptive_Pseudobulk/"
  )

  message("")
  message(
    "Key outputs:"
  )

  message(
    "1. PSEUDOBULK_eligibility_by_celltype_subtype.csv"
  )

  message(
    "2. PSEUDOBULK_PRIORITY_GENOTYPE_DIFFERENCE_TOP20.csv"
  )

  message(
    "3. PSEUDOBULK_TOP_GENES_ALL_ELIGIBLE_UNITS.csv"
  )

  message("")
  message(
    "Additional broad cell-type outputs:"
  )

  message(
    "Broad_CellTypes/Endothelial_Cells_TOP_GENES_descriptive_pseudobulk.csv"
  )

  message(
    "Broad_CellTypes/Microglia_TOP_GENES_descriptive_pseudobulk.csv"
  )

  message(
    "Broad_CellTypes/Astrocytes_TOP_GENES_descriptive_pseudobulk.csv"
  )

  message("")

  invisible(
    list(
      eligibility =
        eligibility,

      combined_top =
        combined_top_df
    )
  )
}


# ============================================================
# RUN AUTOMATICALLY WHEN SOURCED
# ============================================================

DESCRIPTIVE_PSEUDOBULK_RESULTS <-
  run_descriptive_pseudobulk()
