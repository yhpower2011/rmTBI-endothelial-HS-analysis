# ============================================================
# ONE-CLICK HEPARAN SULFATE / HSPG PATHWAY ANALYSIS
#
# Project:
#   Mouse brain microvessel-enriched scRNA-seq
#   WT Sham / WT D3 / ecEXT1 Sham / ecEXT1 D3
#
# INPUT:
#   TBI_FINAL_ANNOTATED_FROZEN.rds
#
# PRIMARY PURPOSE:
#   Direct, targeted analysis of heparan sulfate biology:
#
#   1. GAG linker formation
#   2. HS chain initiation / polymerization
#   3. N-sulfation + epimerization
#   4. O-sulfation
#   5. PAPS / sulfate-donor handling
#   6. Extracellular HS editing / degradation
#   7. HSPG shedding / proteolysis (ADAM10, ADAM17)
#   8. HSPG core proteins
#
# SOURCES USED TO DEFINE THE PANEL:
#   Reactome mouse:
#     R-MMU-1638091  Heparan sulfate/heparin metabolism
#     R-MMU-2022928  HS-GAG biosynthesis
#
#   KEGG mouse:
#     mmu00534  Glycosaminoglycan biosynthesis -
#               heparan sulfate / heparin
#
# IMPORTANT:
#   There is one 10x capture per condition.
#   All comparisons below are DESCRIPTIVE.
#   No cell-level inferential P values are generated.
#
# NOTE ABOUT EXT1:
#   In a conditional Ext1 model, Ext1 RNA abundance does not
#   necessarily report residual HS synthetic activity.
#   Depending on the deleted exon and 3' capture position,
#   Ext1 transcript may still be detected despite functional
#   loss of EXT1 activity.
#
# HOW TO USE:
#   Open in RStudio -> click Source once.
# ============================================================


run_heparan_sulfate_analysis <- function() {

  # ==========================================================
  # 0. PATHS
  # ==========================================================

  BASE_DIR <- Sys.getenv("TBI_SCRNA_DIR", unset = getwd())

  OUT_DIR <- file.path(
    BASE_DIR,
    "FINAL_Analysis",
    "Heparan_Sulfate_Analysis"
  )

  TABLE_DIR <- file.path(
    OUT_DIR,
    "Tables"
  )

  PLOT_DIR <- file.path(
    OUT_DIR,
    "Plots"
  )

  dir.create(
    TABLE_DIR,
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
    "tidyr",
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
    library(tidyr)
    library(ggplot2)
  })


  # ==========================================================
  # 2. LOAD FINAL FROZEN OBJECT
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
    "Loaded frozen object: ",
    ncol(obj),
    " cells."
  )


  # ==========================================================
  # 3. PREPARE RNA COUNTS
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


  required_meta <- c(
    "condition",
    "final_cell_type",
    "final_cell_subtype",
    "final_analysis_include"
  )

  missing_meta <- setdiff(
    required_meta,
    colnames(md)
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
  # 4. CURATED HEPARAN SULFATE GENE PANEL
  #
  # Every gene belongs to only ONE category here, so the same
  # panel can safely be used with Seurat DotPlot.
  # ==========================================================

  HS_PANEL <- list(

    GAG_Linker = c(
      "Xylt1",
      "Xylt2",
      "B4galt7",
      "B3galt6",
      "B3gat3"
    ),

    HS_Initiation_Polymerization = c(
      "Extl3",
      "Ext1",
      "Ext2"
    ),

    N_Sulfation_Epimerization = c(
      "Ndst1",
      "Ndst2",
      "Ndst3",
      "Ndst4",
      "Glce"
    ),

    O_Sulfation = c(
      "Hs2st1",
      "Hs6st1",
      "Hs6st2",
      "Hs6st3",
      "Hs3st1",
      "Hs3st2",
      "Hs3st3a1",
      "Hs3st3b1",
      "Hs3st4",
      "Hs3st5",
      "Hs3st6"
    ),

    Sulfate_Donor = c(
      "Slc35b2",
      "Papss1",
      "Papss2"
    ),

    HS_Editing_Degradation = c(
      "Sulf1",
      "Sulf2",
      "Hpse"
    ),

    HSPG_Shedding = c(
      "Adam10",
      "Adam17"
    ),

    HSPG_Core_Proteins = c(
      "Hspg2",
      "Agrn",
      "Col18a1",
      "Sdc1",
      "Sdc2",
      "Sdc3",
      "Sdc4",
      "Gpc1",
      "Gpc2",
      "Gpc3",
      "Gpc4",
      "Gpc5",
      "Gpc6"
    )
  )


  # ==========================================================
  # 5. RECORD WHICH CURATED GENES ARE ACTUALLY PRESENT
  # ==========================================================

  hs_gene_table <- bind_rows(

    lapply(
      names(HS_PANEL),
      function(pathway_name) {

        data.frame(
          pathway =
            pathway_name,

          gene =
            HS_PANEL[[pathway_name]],

          present_in_dataset =
            HS_PANEL[[pathway_name]] %in%
              rownames(counts),

          stringsAsFactors =
            FALSE
        )
      }
    )
  )


  write.csv(
    hs_gene_table,
    file.path(
      TABLE_DIR,
      "HS_curated_gene_panel_and_dataset_presence.csv"
    ),
    row.names = FALSE
  )


  HS_PANEL_PRESENT <- lapply(
    HS_PANEL,
    function(x) {

      intersect(
        x,
        rownames(counts)
      )
    }
  )


  HS_PANEL_PRESENT <- HS_PANEL_PRESENT[
    lengths(
      HS_PANEL_PRESENT
    ) > 0
  ]


  HS_GENES <- unique(
    unlist(
      HS_PANEL_PRESENT,
      use.names = FALSE
    )
  )


  message(
    "Curated HS genes detected in dataset: ",
    length(HS_GENES)
  )


  # ==========================================================
  # 6. CONDITIONS
  # ==========================================================

  CONDITIONS <- c(
    "WT Sham",
    "WT D3",
    "ecEXT1 Sham",
    "ecEXT1 D3"
  )


  # ==========================================================
  # 7. ANALYSIS UNITS
  #
  # Strong emphasis on endothelial biology because ecEXT1 is
  # the experimental genotype, while also checking key
  # neurovascular / inflammatory compartments.
  # ==========================================================

  BROAD_UNITS <- c(
    "Endothelial Cells",
    "Mural Cells",
    "Astrocytes",
    "Microglia",
    "Fibroblast_VLMC",
    "BAM_PVM"
  )


  SUBTYPE_UNITS <- c(

    # Endothelium
    "Venous EC",
    "Capillary-Venous EC",
    "Capillary EC",
    "Arteriolar EC",
    "Arterial EC",
    "Inflammatory Venular EC",
    "Stress-responsive EC",
    "PLVAP+ Fenestrated-like EC",

    # Vascular support
    "Pericyte",
    "Contractile VSMC",
    "Activated VSMC",

    # Other neurovascular / inflammatory
    "Astrocytes",
    "Astrocytes_Npas3_Gpc5",
    "Homeostatic Cst3_Sparc Microglia",
    "Ccl4+ Activated Microglia",
    "BAM_PVM",
    "Inflammatory Macrophages"
  )


  # ==========================================================
  # 8. HELPER FUNCTIONS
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

    x
  }


  gene_to_pathway <- setNames(
    hs_gene_table$pathway,
    hs_gene_table$gene
  )


  # ==========================================================
  # 9. PROCESS ONE CELL TYPE / SUBTYPE
  # ==========================================================

  process_unit <- function(
      unit_level,
      unit_value,
      min_cells = 30
  ) {

    unit_col <- if (
      unit_level == "Broad"
    ) {
      "final_cell_type"
    } else {
      "final_cell_subtype"
    }


    selected <- which(
      md[[unit_col]] == unit_value &
        md$final_analysis_include
    )


    cells <- rownames(md)[
      selected
    ]


    if (length(cells) == 0) {

      return(
        list(
          eligible = FALSE,
          reason = "No included cells",
          n_by_condition = NULL,
          genes = NULL,
          pathways = NULL
        )
      )
    }


    unit_md <- md[
      cells,
      ,
      drop = FALSE
    ]


    n_by_condition <- table(
      factor(
        unit_md$condition,
        levels = CONDITIONS
      )
    )


    nvec <- as.numeric(
      n_by_condition
    )

    names(nvec) <- CONDITIONS


    if (any(
      nvec < min_cells
    )) {

      return(
        list(
          eligible = FALSE,
          reason = paste0(
            "At least one condition has < ",
            min_cells,
            " cells"
          ),
          n_by_condition = nvec,
          genes = NULL,
          pathways = NULL
        )
      )
    }


    # --------------------------------------------------------
    # Pseudobulk count sums for HS genes
    # --------------------------------------------------------

    pb <- matrix(
      0,
      nrow = length(HS_GENES),
      ncol = length(CONDITIONS),
      dimnames = list(
        HS_GENES,
        CONDITIONS
      )
    )


    pct <- matrix(
      0,
      nrow = length(HS_GENES),
      ncol = length(CONDITIONS),
      dimnames = list(
        HS_GENES,
        CONDITIONS
      )
    )


    for (cond in CONDITIONS) {

      cond_cells <- rownames(
        unit_md
      )[
        unit_md$condition == cond
      ]


      pb[, cond] <- Matrix::rowSums(
        counts[
          HS_GENES,
          cond_cells,
          drop = FALSE
        ]
      )


      pct[, cond] <- 100 *
        Matrix::rowSums(
          counts[
            HS_GENES,
            cond_cells,
            drop = FALSE
          ] > 0
        ) /
        length(cond_cells)
    }


    # Need whole-transcriptome library sizes for CPM
    all_pb_lib <- numeric(
      length(CONDITIONS)
    )

    names(all_pb_lib) <- CONDITIONS


    for (cond in CONDITIONS) {

      cond_cells <- rownames(
        unit_md
      )[
        unit_md$condition == cond
      ]

      all_pb_lib[cond] <- sum(
        counts[
          ,
          cond_cells,
          drop = FALSE
        ]
      )
    }


    cpm <- sweep(
      pb,
      2,
      all_pb_lib,
      "/"
    ) * 1e6


    # --------------------------------------------------------
    # Five descriptive contrasts
    # --------------------------------------------------------

    PC <- 0.5


    WT_injury <- log2(
      (
        cpm[, "WT D3"] +
          PC
      ) /
        (
          cpm[, "WT Sham"] +
            PC
        )
    )


    ecEXT1_injury <- log2(
      (
        cpm[, "ecEXT1 D3"] +
          PC
      ) /
        (
          cpm[, "ecEXT1 Sham"] +
            PC
        )
    )


    genotype_at_Sham <- log2(
      (
        cpm[, "ecEXT1 Sham"] +
          PC
      ) /
        (
          cpm[, "WT Sham"] +
            PC
        )
    )


    genotype_at_D3 <- log2(
      (
        cpm[, "ecEXT1 D3"] +
          PC
      ) /
        (
          cpm[, "WT D3"] +
            PC
        )
    )


    injury_interaction <-
      ecEXT1_injury -
      WT_injury


    gene_results <- data.frame(

      analysis_level =
        unit_level,

      analysis_unit =
        unit_value,

      pathway =
        unname(
          gene_to_pathway[
            HS_GENES
          ]
        ),

      gene =
        HS_GENES,

      WT_Sham_CPM =
        cpm[, "WT Sham"],

      WT_D3_CPM =
        cpm[, "WT D3"],

      ecEXT1_Sham_CPM =
        cpm[, "ecEXT1 Sham"],

      ecEXT1_D3_CPM =
        cpm[, "ecEXT1 D3"],

      WT_Sham_pct =
        pct[, "WT Sham"],

      WT_D3_pct =
        pct[, "WT D3"],

      ecEXT1_Sham_pct =
        pct[, "ecEXT1 Sham"],

      ecEXT1_D3_pct =
        pct[, "ecEXT1 D3"],

      WT_D3_vs_Sham_log2FC =
        WT_injury,

      ecEXT1_D3_vs_Sham_log2FC =
        ecEXT1_injury,

      ecEXT1_vs_WT_at_Sham_log2FC =
        genotype_at_Sham,

      ecEXT1_vs_WT_at_D3_log2FC =
        genotype_at_D3,

      injury_response_delta_log2FC =
        injury_interaction,

      stringsAsFactors =
        FALSE
    )


    # Flag genes with enough expression to interpret
    gene_results$interpret_gene <- (
      rowSums(
        cpm >= 1
      ) >= 2
    )


    # --------------------------------------------------------
    # Pathway-level robust summary
    #
    # Median gene log2FC is used rather than mean so a single
    # highly sparse transcript does not dominate a pathway.
    # --------------------------------------------------------

    pathway_results <- gene_results %>%

      filter(
        interpret_gene
      ) %>%

      group_by(
        analysis_level,
        analysis_unit,
        pathway
      ) %>%

      summarise(

        n_interpretable_genes =
          n(),

        median_WT_injury_log2FC =
          median(
            WT_D3_vs_Sham_log2FC,
            na.rm = TRUE
          ),

        median_ecEXT1_injury_log2FC =
          median(
            ecEXT1_D3_vs_Sham_log2FC,
            na.rm = TRUE
          ),

        median_ecEXT1_vs_WT_Sham_log2FC =
          median(
            ecEXT1_vs_WT_at_Sham_log2FC,
            na.rm = TRUE
          ),

        median_ecEXT1_vs_WT_D3_log2FC =
          median(
            ecEXT1_vs_WT_at_D3_log2FC,
            na.rm = TRUE
          ),

        median_injury_response_delta_log2FC =
          median(
            injury_response_delta_log2FC,
            na.rm = TRUE
          ),

        .groups =
          "drop"
      )


    # --------------------------------------------------------
    # Save unit-specific gene table
    # --------------------------------------------------------

    unit_safe <- safe_name(
      unit_value
    )


    write.csv(
      gene_results,
      file.path(
        TABLE_DIR,
        paste0(
          unit_level,
          "_",
          unit_safe,
          "_HS_gene_level.csv"
        )
      ),
      row.names = FALSE
    )


    write.csv(
      pathway_results,
      file.path(
        TABLE_DIR,
        paste0(
          unit_level,
          "_",
          unit_safe,
          "_HS_pathway_summary.csv"
        )
      ),
      row.names = FALSE
    )


    return(
      list(
        eligible = TRUE,
        reason = "Eligible",
        n_by_condition = nvec,
        genes = gene_results,
        pathways = pathway_results
      )
    )
  }


  # ==========================================================
  # 10. RUN ALL REQUESTED UNITS
  # ==========================================================

  eligibility_rows <- list()
  all_gene_results <- list()
  all_pathway_results <- list()

  counter <- 1


  run_unit_set <- function(
      units,
      level_name
  ) {

    for (unit_value in units) {

      available_values <- if (
        level_name == "Broad"
      ) {
        unique(
          md$final_cell_type
        )
      } else {
        unique(
          md$final_cell_subtype
        )
      }


      if (!unit_value %in%
          available_values) {

        eligibility_rows[[counter]] <<-
          data.frame(

            analysis_level =
              level_name,

            analysis_unit =
              unit_value,

            eligible =
              FALSE,

            reason =
              "Not present in frozen object",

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

        counter <<- counter + 1

        next
      }


      message(
        "HS analysis: ",
        level_name,
        " / ",
        unit_value
      )


      res <- process_unit(
        unit_level =
          level_name,

        unit_value =
          unit_value,

        min_cells =
          30
      )


      nvec <- res$n_by_condition


      eligibility_rows[[counter]] <<-
        data.frame(

          analysis_level =
            level_name,

          analysis_unit =
            unit_value,

          eligible =
            res$eligible,

          reason =
            res$reason,

          WT_Sham_n =
            if (
              is.null(nvec)
            ) {
              NA
            } else {
              unname(
                nvec["WT Sham"]
              )
            },

          WT_D3_n =
            if (
              is.null(nvec)
            ) {
              NA
            } else {
              unname(
                nvec["WT D3"]
              )
            },

          ecEXT1_Sham_n =
            if (
              is.null(nvec)
            ) {
              NA
            } else {
              unname(
                nvec["ecEXT1 Sham"]
              )
            },

          ecEXT1_D3_n =
            if (
              is.null(nvec)
            ) {
              NA
            } else {
              unname(
                nvec["ecEXT1 D3"]
              )
            },

          stringsAsFactors =
            FALSE
        )


      if (res$eligible) {

        all_gene_results[[
          length(
            all_gene_results
          ) + 1
        ]] <<- res$genes


        all_pathway_results[[
          length(
            all_pathway_results
          ) + 1
        ]] <<- res$pathways
      }


      counter <<- counter + 1
    }
  }


  run_unit_set(
    BROAD_UNITS,
    "Broad"
  )


  run_unit_set(
    SUBTYPE_UNITS,
    "Subtype"
  )


  # ==========================================================
  # 11. SAVE COMBINED TABLES
  # ==========================================================

  eligibility <- bind_rows(
    eligibility_rows
  )


  write.csv(
    eligibility,
    file.path(
      OUT_DIR,
      "HS_analysis_eligibility.csv"
    ),
    row.names = FALSE
  )


  combined_genes <- if (
    length(
      all_gene_results
    ) > 0
  ) {

    bind_rows(
      all_gene_results
    )

  } else {

    data.frame()
  }


  combined_pathways <- if (
    length(
      all_pathway_results
    ) > 0
  ) {

    bind_rows(
      all_pathway_results
    )

  } else {

    data.frame()
  }


  if (nrow(
    combined_genes
  ) > 0) {

    write.csv(
      combined_genes,
      file.path(
        OUT_DIR,
        "HS_ALL_GENE_LEVEL_RESULTS.csv"
      ),
      row.names = FALSE
    )
  }


  if (nrow(
    combined_pathways
  ) > 0) {

    write.csv(
      combined_pathways,
      file.path(
        OUT_DIR,
        "HS_ALL_PATHWAY_SUMMARIES.csv"
      ),
      row.names = FALSE
    )
  }


  # ==========================================================
  # 12. ENDOTHELIAL-SPECIFIC GENE HEATMAP
  #
  # Uses descriptive pseudobulk log2(CPM + 0.5).
  # ==========================================================

  if (nrow(
    combined_genes
  ) > 0) {

    endo_gene <- combined_genes %>%

      filter(
        analysis_level == "Broad",
        analysis_unit == "Endothelial Cells",
        interpret_gene
      )


    if (nrow(
      endo_gene
    ) > 0) {

      heat_long <- endo_gene %>%

        select(
          pathway,
          gene,
          WT_Sham_CPM,
          WT_D3_CPM,
          ecEXT1_Sham_CPM,
          ecEXT1_D3_CPM
        ) %>%

        pivot_longer(

          cols = c(
            WT_Sham_CPM,
            WT_D3_CPM,
            ecEXT1_Sham_CPM,
            ecEXT1_D3_CPM
          ),

          names_to =
            "condition",

          values_to =
            "CPM"
        )


      heat_long$condition <- factor(
        heat_long$condition,
        levels = c(
          "WT_Sham_CPM",
          "WT_D3_CPM",
          "ecEXT1_Sham_CPM",
          "ecEXT1_D3_CPM"
        ),
        labels = CONDITIONS
      )


      heat_long <- heat_long %>%

        group_by(
          gene
        ) %>%

        mutate(

          logCPM =
            log2(
              CPM +
                0.5
            ),

          gene_z =
            if (
              sd(
                logCPM
              ) > 0
            ) {
              as.numeric(
                scale(
                  logCPM
                )
              )
            } else {
              0
            }
        ) %>%

        ungroup()


      heat_long$gene <- factor(
        heat_long$gene,
        levels =
          unique(
            endo_gene$gene
          )
      )


      p_heat <- ggplot(
        heat_long,
        aes(
          x =
            condition,
          y =
            gene,
          fill =
            gene_z
        )
      ) +

        geom_tile() +

        facet_grid(
          pathway ~ .,
          scales = "free_y",
          space = "free_y"
        ) +

        labs(
          title =
            "Endothelial Heparan Sulfate Pathway Expression",

          subtitle =
            "Gene-wise Z score of descriptive pseudobulk log2(CPM + 0.5)",

          x =
            NULL,

          y =
            NULL,

          fill =
            "Gene Z"
        ) +

        theme_classic(
          base_size = 10
        ) +

        theme(
          strip.text.y =
            element_text(
              angle = 0
            ),

          axis.text.x =
            element_text(
              angle = 30,
              hjust = 1
            )
        )


      ggsave(
        file.path(
          PLOT_DIR,
          "Endothelial_HS_gene_heatmap.png"
        ),
        p_heat,
        width = 10,
        height = 14,
        dpi = 300,
        bg = "white"
      )
    }
  }


  # ==========================================================
  # 13. ENDOTHELIAL PATHWAY-LEVEL CONTRAST PLOT
  # ==========================================================

  if (nrow(
    combined_pathways
  ) > 0) {

    endo_path <- combined_pathways %>%

      filter(
        analysis_level == "Broad",
        analysis_unit == "Endothelial Cells"
      )


    if (nrow(
      endo_path
    ) > 0) {

      plot_df <- endo_path %>%

        select(
          pathway,
          median_WT_injury_log2FC,
          median_ecEXT1_injury_log2FC,
          median_ecEXT1_vs_WT_Sham_log2FC,
          median_ecEXT1_vs_WT_D3_log2FC,
          median_injury_response_delta_log2FC
        ) %>%

        pivot_longer(

          cols =
            starts_with(
              "median_"
            ),

          names_to =
            "contrast",

          values_to =
            "median_log2FC"
        )


      plot_df$contrast <- factor(

        plot_df$contrast,

        levels = c(
          "median_WT_injury_log2FC",
          "median_ecEXT1_injury_log2FC",
          "median_ecEXT1_vs_WT_Sham_log2FC",
          "median_ecEXT1_vs_WT_D3_log2FC",
          "median_injury_response_delta_log2FC"
        ),

        labels = c(
          "WT D3-Sham",
          "ecEXT1 D3-Sham",
          "ecEXT1-WT at Sham",
          "ecEXT1-WT at D3",
          "Injury-response Delta"
        )
      )


      p_path <- ggplot(
        plot_df,
        aes(
          x =
            median_log2FC,
          y =
            pathway,
          shape =
            contrast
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
          ~ contrast,
          ncol = 1
        ) +

        labs(
          title =
            "Endothelial Heparan Sulfate Pathway Shifts",

          subtitle =
            "Median descriptive gene-level log2FC within each curated HS module",

          x =
            "Median descriptive log2FC",

          y =
            NULL,

          shape =
            NULL
        ) +

        theme_classic(
          base_size = 11
        )


      ggsave(
        file.path(
          PLOT_DIR,
          "Endothelial_HS_pathway_contrasts.png"
        ),
        p_path,
        width = 11,
        height = 14,
        dpi = 300,
        bg = "white"
      )
    }
  }


  # ==========================================================
  # 14. EXT1 / EXT2 / EXTL3 FOCUSED TABLE
  # ==========================================================

  key_polymerization_genes <- intersect(
    c(
      "Ext1",
      "Ext2",
      "Extl3",
      "Ndst1",
      "Glce",
      "Hs2st1",
      "Hs6st1",
      "Sulf1",
      "Sulf2",
      "Hpse",
      "Adam10",
      "Adam17"
    ),
    HS_GENES
  )


  if (nrow(
    combined_genes
  ) > 0) {

    key_gene_results <- combined_genes %>%

      filter(
        gene %in%
          key_polymerization_genes
      )


    write.csv(
      key_gene_results,
      file.path(
        OUT_DIR,
        "HS_KEY_GENES_Ext1_axis_ALL_UNITS.csv"
      ),
      row.names = FALSE
    )
  }


  # ==========================================================
  # 15. ENDOTHELIAL DOTPLOT
  #
  # This is visualization only; pseudobulk tables above should
  # be used for quantitative interpretation.
  # ==========================================================

  ec_cells <- rownames(md)[
    md$final_cell_type ==
      "Endothelial Cells" &
      md$final_analysis_include
  ]


  if (length(
    ec_cells
  ) > 0) {

    ec_obj <- subset(
      obj,
      cells = ec_cells
    )


    ec_obj <- NormalizeData(
      ec_obj,
      verbose = FALSE
    )


    dot_panel <- lapply(
      HS_PANEL_PRESENT,
      function(x) {
        intersect(
          x,
          rownames(
            ec_obj
          )
        )
      }
    )


    dot_panel <- dot_panel[
      lengths(
        dot_panel
      ) > 0
    ]


    # Verify no duplicated genes across groups
    dot_genes <- unlist(
      dot_panel,
      use.names = FALSE
    )


    if (!any(
      duplicated(
        dot_genes
      )
    )) {

      p_dot <- DotPlot(
        ec_obj,
        features =
          dot_panel,
        group.by =
          "condition"
      ) +

        RotatedAxis() +

        ggtitle(
          "Endothelial HS/HSPG Gene Panel by Condition"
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
          PLOT_DIR,
          "Endothelial_HS_DotPlot_by_condition.png"
        ),
        p_dot,
        width = 18,
        height = 8,
        dpi = 300,
        bg = "white"
      )
    }
  }


  # ==========================================================
  # 16. README
  # ==========================================================

  readme <- c(

    "Targeted heparan sulfate / HSPG pathway analysis",

    "",

    "Curated pathway sources:",
    "Reactome mouse R-MMU-1638091: Heparan sulfate/heparin (HS-GAG) metabolism",
    "Reactome mouse R-MMU-2022928: HS-GAG biosynthesis",
    "KEGG mouse mmu00534: Glycosaminoglycan biosynthesis - heparan sulfate/heparin",

    "",

    "Curated modules:",
    "1. GAG linker formation",
    "2. HS initiation/polymerization",
    "3. N-sulfation/epimerization",
    "4. O-sulfation",
    "5. sulfate-donor handling",
    "6. HS editing/degradation",
    "7. HSPG shedding / proteolysis (ADAM10, ADAM17)",
    "8. HSPG core proteins",

    "",

    "Key comparisons:",
    "WT injury = WT D3 / WT Sham",
    "ecEXT1 injury = ecEXT1 D3 / ecEXT1 Sham",
    "Baseline genotype = ecEXT1 Sham / WT Sham",
    "D3 genotype = ecEXT1 D3 / WT D3",
    "Injury-response delta = ecEXT1 injury log2FC - WT injury log2FC",

    "",

    "Important:",
    "All contrasts are descriptive because there is one 10x capture per condition.",

    "",

    "Important EXT1 interpretation caveat:",
    "A conditional Ext1 knockout can abolish functional HS polymerization without necessarily eliminating detectable Ext1 3-prime RNA.",
    "Therefore the entire HS biosynthetic/modification program should be interpreted together rather than using Ext1 RNA alone."
  )


  writeLines(
    readme,
    file.path(
      OUT_DIR,
      "README_HS_ANALYSIS.txt"
    )
  )


  # ==========================================================
  # 17. FINISH
  # ==========================================================

  message("")
  message(
    "============================================================"
  )

  message(
    "HEPARAN SULFATE ANALYSIS COMPLETE"
  )

  message(
    "============================================================"
  )

  message("")
  message(
    "Key outputs:"
  )

  message(
    "1. HS_ALL_PATHWAY_SUMMARIES.csv"
  )

  message(
    "2. HS_KEY_GENES_Ext1_axis_ALL_UNITS.csv"
  )

  message(
    "3. Tables/Broad_Endothelial_Cells_HS_gene_level.csv"
  )

  message(
    "4. Plots/Endothelial_HS_gene_heatmap.png"
  )

  message(
    "5. Plots/Endothelial_HS_pathway_contrasts.png"
  )

  message(
    "6. Plots/Endothelial_HS_DotPlot_by_condition.png"
  )

  message("")

  invisible(
    list(
      eligibility =
        eligibility,

      gene_results =
        combined_genes,

      pathway_results =
        combined_pathways
    )
  )
}


# ============================================================
# RUN AUTOMATICALLY WHEN SOURCED
# ============================================================

HS_ANALYSIS_RESULTS <-
  run_heparan_sulfate_analysis()
