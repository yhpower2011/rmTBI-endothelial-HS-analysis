# ============================================================
# ONE-CLICK MANUSCRIPT FIGURES AND TABLES (scRNA-seq)
#
#   Fig. 3B   UMAP of all included cells (36,682), coloured by cell class,
#             direct-labelled by final cell type
#   Fig. 3D   Endothelial HS / HSPG / sheddase genes, WT sham vs WT D3
#
#   Supp. Fig. S1  QC and annotation
#        A  canonical marker dot plot by final cell type
#        B  genes and UMIs per cell by capture (included cells)
#        C  cell-class composition by capture (descriptive)
#   Supp. Fig. S2  Endothelial subtypes, activation genes, sheddases
#        A  UMAP of WT ECs by subtype   B  subtype abundance
#        C  Lrg1/Ackr1/Lcn2/Selp/Sele   D  Adam10/Adam17/Timp3 by EC subtype
#        E  Adam10/Adam17 by cell population
#   Supp. Fig. S3  Pathway-level and neurovascular-unit transcripts
#        A  EC gene-set enrichment: HS/GAG and inflammatory/vascular sets
#        B  BBB and pericyte-recruitment transcripts
#        C  microglial activation transcripts
#        D  microglial gene-set enrichment
#
#   Supp. Table S1  per-capture QC
#   Supp. Table S2  source data for every panel (one sheet per panel)
#   Supp. Table S3  GSEA (WT D3 vs WT sham, five cell types) with
#                   leading-edge QC flags
#
# Output names use working figure numbers; README.md maps them to the
# figure and table numbers of the manuscript.
#
# INPUT: existing outputs in this project folder (see paths below) and
#        TBI_FINAL_ANNOTATED_FROZEN.rds (UMAP, marker expression, QC metadata).
#        No differential-expression or GSEA statistics are recomputed.
#
# STATISTICAL NOTE: one 10x capture per condition. All values are
# descriptive pseudobulk CPM / log2FC (pseudocount 0.5); fgsea P values
# are gene-set permutation statistics on a single ranking.
# ============================================================

make_manuscript_scrna_figures <- function() {

  suppressPackageStartupMessages({
    library(ggplot2); library(patchwork); library(ggrepel); library(scales); library(Matrix)
  })

  # ---------------- 0. PATHS ----------------
  BASE_DIR <- Sys.getenv("TBI_SCRNA_DIR", unset = getwd())
  if (!dir.exists(BASE_DIR)) stop("Project folder not found: ", BASE_DIR)
  FA      <- file.path(BASE_DIR, "FINAL_Analysis")
  PB_DIR  <- file.path(FA, "Descriptive_Pseudobulk")
  HS_DIR  <- file.path(FA, "Heparan_Sulfate_Analysis")
  PW_DIR  <- file.path(FA, "Pathway_Alterations_5CellTypes")
  EC_DIR  <- file.path(BASE_DIR, "Endothelial_Subclustering")
  MY_DIR  <- file.path(BASE_DIR, "Myeloid_Subclustering")
  QC_DIR  <- file.path(BASE_DIR, "QC_SoupX_Doublets")
  FIG_DIR <- file.path(FA, "Manuscript_Figures_scRNA")
  dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
  unlink(list.files(FIG_DIR, pattern = "^source_.*\\.csv$", full.names = TRUE))   # no stale source files

  # ---------------- 1. STYLE ----------------
  COND_COLS <- c("WT sham" = "#5AA2D8", "WT D3" = "#08519C")     # validated pair
  SUBTYPE_COLS <- c("Arterial" = "#2a78d6", "Arteriolar" = "#eb6834", "Capillary" = "#1baf7a",
                    "Capillary-venous" = "#eda100", "Venous" = "#e87ba4",
                    "Inflammatory venular" = "#008300", "Stress-responsive" = "#4a3aa7",
                    "PLVAP+ fenestrated-like" = "#BDBDBD")                # validated order
  CLASS_COLS <- c("Endothelial cells" = "#D55E00", "Mural cells" = "#E69F00", "Astrocytes" = "#009E73",
                  "Microglia" = "#CC79A7", "Neurons" = "#0072B2",
                  "BAM/PVM, macrophages, monocytes" = "#56B4E9", "Oligodendrocytes" = "#7B3294",
                  "Fibroblast-like (VLMC)" = "#A6761D",                    # 8 validated hues
                  "Other immune cells" = "#9E9E9E", "Epithelial and other" = "#CFCFCF")  # folded greys
  CLASS_OF <- c("Endothelial Cells" = "Endothelial cells", "Mural Cells" = "Mural cells",
                "Astrocytes" = "Astrocytes", "Microglia" = "Microglia", "Neurons" = "Neurons",
                "BAM_PVM" = "BAM/PVM, macrophages, monocytes", "Macrophages" = "BAM/PVM, macrophages, monocytes",
                "Monocytes" = "BAM/PVM, macrophages, monocytes", "Oligodendrocytes" = "Oligodendrocytes",
                "Fibroblast_VLMC" = "Fibroblast-like (VLMC)", "Neutrophils" = "Other immune cells",
                "T_NK Cells" = "Other immune cells", "B Cells" = "Other immune cells",
                "Dendritic_APC" = "Other immune cells", "Platelets" = "Other immune cells",
                "Erythrocytes" = "Other immune cells", "Choroid Plexus" = "Epithelial and other",
                "Ependymal Cells" = "Epithelial and other", "Cycling Neural-like" = "Epithelial and other",
                "Peripheral Glia-like" = "Epithelial and other")
  TYPE_LABEL <- c("Endothelial Cells" = "Endothelial", "Mural Cells" = "Mural", "Fibroblast_VLMC" = "Fibroblast/VLMC",
                  "Astrocytes" = "Astrocytes", "Oligodendrocytes" = "Oligodendrocytes", "Neurons" = "Neurons",
                  "Cycling Neural-like" = "Cycling neural-like", "Peripheral Glia-like" = "Peripheral glia-like",
                  "Microglia" = "Microglia", "BAM_PVM" = "BAM/PVM", "Macrophages" = "Macrophages",
                  "Monocytes" = "Monocytes", "Neutrophils" = "Neutrophils", "Dendritic_APC" = "DC/APC",
                  "T_NK Cells" = "T/NK", "B Cells" = "B cells", "Platelets" = "Platelets",
                  "Erythrocytes" = "Erythrocytes", "Choroid Plexus" = "Choroid plexus", "Ependymal Cells" = "Ependymal")
  CAPTURES <- c("WT Sham" = "WT sham", "WT D3" = "WT D3", "ecEXT1 Sham" = "ecExt1+/- sham", "ecEXT1 D3" = "ecExt1+/- D3")
  PC <- 0.5; PT_SIZE <- 1.9
  MINUS <- function(x) gsub("-", "−", x)

  theme_pub <- function(base_size = 7.5) {
    theme_classic(base_size = base_size, base_family = "Helvetica") +
      theme(text = element_text(colour = "black"),
            axis.text = element_text(colour = "black", size = base_size),
            axis.title = element_text(size = base_size, colour = "black"),
            axis.line = element_line(linewidth = 0.35, colour = "black"),
            axis.ticks = element_line(linewidth = 0.35, colour = "black"),
            axis.ticks.length = unit(1.5, "pt"),
            legend.text = element_text(size = base_size - 0.5),
            legend.title = element_text(size = base_size),
            legend.key.size = unit(0.3, "cm"),
            legend.background = element_blank(),
            plot.title = element_text(size = base_size, face = "bold", hjust = 0),
            plot.subtitle = element_text(size = base_size - 0.5, colour = "grey30"),
            strip.background = element_blank(),
            strip.text = element_text(size = base_size, face = "bold", colour = "black"),
            plot.tag = element_text(size = base_size + 3, face = "bold"),
            panel.grid.major.x = element_line(linewidth = 0.2, colour = "grey90"),
            plot.margin = margin(4, 6, 4, 4))
  }
  open_pdf <- function(filename, width, height, ...) {
    if (isTRUE(capabilities("aqua"))) {
      grDevices::quartz(file = filename, type = "pdf", width = width, height = height, family = "Helvetica", bg = "white")
    } else grDevices::cairo_pdf(filename, width = width, height = height, family = "Helvetica")
  }
  save_fig <- function(plot, name, width_mm, height_mm, dpi = 600) {
    w <- width_mm / 25.4; h <- height_mm / 25.4
    ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), plot, width = w, height = h, device = open_pdf, bg = "white")
    ggsave(file.path(FIG_DIR, paste0(name, ".png")), plot, width = w, height = h, device = ragg::agg_png, dpi = dpi, bg = "white")
    ggsave(file.path(FIG_DIR, paste0(name, ".svg")), plot, width = w, height = h, device = svglite::svglite, bg = "white")
    message("  saved: ", name, ".pdf / .png / .svg")
  }
  rd <- function(p) utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE)
  lfc <- function(d3, sham) log2((d3 + PC) / (sham + PC))
  SRC <- list()   # source data sheets -> Supplementary Table S2

  long_cond <- function(d, id_cols) {
    a <- d[, c(id_cols, "WT_Sham_CPM")]; names(a)[ncol(a)] <- "CPM"; a$condition <- "WT sham"
    b <- d[, c(id_cols, "WT_D3_CPM")];   names(b)[ncol(b)] <- "CPM"; b$condition <- "WT D3"
    out <- rbind(a, b); out$condition <- factor(out$condition, levels = names(COND_COLS)); out
  }
  ringed <- function(data, x, y) geom_point(data = data, aes(x = .data[[x]], y = .data[[y]], fill = condition),
                                            shape = 21, colour = "white", stroke = 0.3, size = PT_SIZE)
  cond_fill <- scale_fill_manual(values = COND_COLS, name = NULL, drop = FALSE)

  # generic module dumbbell with log2FC column (Fig. 3D style)
  module_dumbbell <- function(d, modules, x_title, xlim = c(0.04, 2500), text_x = 9000,
                              breaks = c(0.1, 1, 10, 100, 1000), labels = c("0.1", "1", "10", "100", "1,000")) {
    mk <- function(m, first, last) {
      dd <- d[d$module == m, ]
      dd$gene <- factor(dd$gene, levels = rev(modules[[m]]))
      dl <- long_cond(dd, "gene")
      p <- ggplot() +
        geom_segment(data = dd, aes(x = WT_Sham_CPM, xend = WT_D3_CPM, y = gene, yend = gene), colour = "grey65", linewidth = 0.45) +
        ringed(dl, "CPM", "gene") +
        geom_text(data = dd, aes(x = text_x, y = gene, label = MINUS(sprintf("%+.2f", log2FC))),
                  hjust = 1, size = 7 / .pt, family = "Helvetica") +
        scale_x_log10(breaks = breaks, labels = labels) +
        coord_cartesian(xlim = xlim, clip = "off") + cond_fill +
        labs(title = m, x = if (last) x_title else NULL, y = NULL) +
        theme_pub() + theme(axis.text.y = element_text(face = "italic"), plot.margin = margin(1, 30, 1, 4))
      if (first) p <- p + geom_text(data = data.frame(gene = factor(modules[[m]][1], levels = levels(dd$gene)), x = text_x),
                                    aes(x = x, y = gene), label = "log2FC", nudge_y = 0.75, hjust = 1, vjust = 0,
                                    size = 7 / .pt, family = "Helvetica", fontface = "bold")
      if (!last) p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank())
      p
    }
    ms <- names(modules)
    wrap_plots(lapply(seq_along(ms), function(i) mk(ms[i], i == 1, i == length(ms))), ncol = 1,
               heights = sapply(modules, length) + 0.2)
  }
  get_genes <- function(tab, modules) {
    do.call(rbind, lapply(names(modules), function(m) {
      g <- modules[[m]]; dd <- tab[match(g, tab$gene), c("gene", "WT_Sham_CPM", "WT_D3_CPM", "WT_D3_vs_Sham_log2FC")]
      if (anyNA(dd$gene)) stop("Missing genes: ", paste(g[is.na(dd$gene)], collapse = ", "))
      dd$module <- m; dd$log2FC <- dd$WT_D3_vs_Sham_log2FC
      stopifnot(max(abs(lfc(dd$WT_D3_CPM, dd$WT_Sham_CPM) - dd$log2FC)) < 1e-6)
      dd
    }))
  }

  # ---------------- 2. TABLES ----------------
  ec_all <- rd(file.path(PB_DIR, "Broad_CellTypes", "Endothelial_Cells_ALL_GENES_descriptive_pseudobulk.csv"))
  mural  <- rd(file.path(PB_DIR, "Broad_CellTypes", "Mural_Cells_ALL_GENES_descriptive_pseudobulk.csv"))
  hs_ec  <- rd(file.path(HS_DIR, "Tables", "Broad_Endothelial_Cells_HS_gene_level.csv"))
  hs_all <- rd(file.path(HS_DIR, "HS_ALL_GENE_LEVEL_RESULTS.csv"))
  mg5    <- rd(file.path(PW_DIR, "01_Pseudobulk", "Microglia_ALL_GENES_descriptive_pseudobulk.csv"))
  as5    <- rd(file.path(PW_DIR, "01_Pseudobulk", "Astrocytes_ALL_GENES_descriptive_pseudobulk.csv"))
  gsea   <- rd(file.path(PW_DIR, "02_GSEA_Tables", "ALL_GSEA_RESULTS_5CellTypes.csv"))
  EC_UNITS <- c("All ECs" = NA, "Arterial" = "Arterial_EC", "Arteriolar" = "Arteriolar_EC", "Capillary" = "Capillary_EC",
                "Capillary-venous" = "Capillary_Venous_EC", "Venous" = "Venous_EC",
                "Inflammatory venular" = "Inflammatory_Venular_EC", "Stress-responsive" = "Stress_responsive_EC")
  ec_units <- do.call(rbind, lapply(names(EC_UNITS), function(u) {
    d <- if (is.na(EC_UNITS[[u]])) ec_all else rd(file.path(PB_DIR, "Subtypes", paste0(EC_UNITS[[u]], "_ALL_GENES_descriptive_pseudobulk.csv")))
    d$unit <- u; d[, c("unit", "gene", "WT_Sham_CPM", "WT_D3_CPM", "WT_D3_vs_Sham_log2FC")]
  }))

  # ======================================================================
  # FIG. 3D
  # ======================================================================
  M3D <- list("HS biosynthesis" = c("Extl3", "Ext1", "Ext2", "Ndst1", "Glce", "Hs2st1", "Hs3st1"),
              "HSPG core proteins" = c("Sdc1", "Sdc2", "Sdc3", "Sdc4", "Agrn", "Hspg2"),
              "HS degradation" = c("Hpse"),
              "HSPG shedding" = c("Adam10", "Adam17", "Mmp2", "Mmp9", "Mmp14"))
  f3 <- get_genes(ec_all, M3D)
  f3$pct_sham <- hs_ec$WT_Sham_pct[match(f3$gene, hs_ec$gene)]; f3$pct_D3 <- hs_ec$WT_D3_pct[match(f3$gene, hs_ec$gene)]
  SRC[["Fig3D"]] <- f3[, c("module", "gene", "WT_Sham_CPM", "WT_D3_CPM", "log2FC", "pct_sham", "pct_D3")]
  fig3d <- module_dumbbell(f3, M3D, "Pseudobulk expression in ECs (CPM, log scale)") +
    plot_layout(guides = "collect") & theme(legend.position = "bottom")
  save_fig(fig3d, "Fig3D_EC_HS_genes", 95, 118)

  # ======================================================================
  # FROZEN OBJECT: UMAP, markers, QC metadata
  # ======================================================================
  message("Loading frozen object ...")
  o <- readRDS(file.path(BASE_DIR, "TBI_FINAL_ANNOTATED_FROZEN.rds"))
  inc <- colnames(o)[o$final_analysis_include %in% TRUE]
  meta <- o@meta.data[inc, c("condition", "final_cell_type", "final_cell_subtype", "nCount_RNA", "nFeature_RNA")]
  umap <- as.data.frame(SeuratObject::Embeddings(o, "umap")[inc, 1:2]); names(umap) <- c("UMAP_1", "UMAP_2")
  MARKERS <- list("Endothelial" = c("Cldn5", "Pecam1", "Flt1"), "Mural" = c("Pdgfrb", "Rgs5", "Acta2"),
                  "Fibroblast/VLMC" = c("Col1a1", "Dcn"), "Astrocytes" = c("Aldh1l1", "Aqp4", "Slc1a3"),
                  "Oligodendrocytes" = c("Mbp", "Plp1"), "Neurons" = c("Snap25", "Gad1"),
                  "Cycling" = c("Mki67", "Top2a"), "Peripheral glia" = c("Mpz", "Prx"),
                  "Microglia" = c("P2ry12", "Tmem119", "Hexb"), "BAM/PVM" = c("Mrc1", "Lyve1"),
                  "Macrophages/monocytes" = c("Lyz2", "Ccr2"), "Neutrophils" = c("S100a8", "Retnlg"),
                  "DC/APC" = c("Cd209a", "H2-Ab1"), "T/NK" = c("Cd3e", "Nkg7"), "B cells" = c("Cd79a", "Ms4a1"),
                  "Platelets" = c("Ppbp", "Itga2b"), "Erythrocytes" = c("Hba-a1", "Hbb-bs"),
                  "Choroid plexus" = c("Ttr", "Kl"), "Ependymal" = c("Foxj1", "Tmem212"))
  mg <- unlist(MARKERS, use.names = FALSE)
  lays <- SeuratObject::Layers(o[["RNA"]], search = "data")
  X <- do.call(cbind, lapply(lays, function(l) {
    m <- SeuratObject::LayerData(o, assay = "RNA", layer = l)
    m[mg, intersect(colnames(m), inc), drop = FALSE]
  }))
  X <- X[, inc]
  rm(o); invisible(gc())

  # ---------------- Fig. 3B ----------------
  meta$class <- factor(CLASS_OF[meta$final_cell_type], levels = names(CLASS_COLS))
  meta$type_label <- TYPE_LABEL[meta$final_cell_type]
  stopifnot(!anyNA(meta$class), !anyNA(meta$type_label))
  u <- cbind(umap, meta[, c("class", "type_label", "condition", "final_cell_subtype")])
  u$label_group <- ifelse(u$type_label %in% c("Microglia", "Astrocytes"), u$final_cell_subtype, u$type_label)
  SRC[["Fig3B_cell_counts"]] <- as.data.frame.matrix(table(meta$type_label, CAPTURES[meta$condition]))
  SRC[["Fig3B_cell_counts"]] <- cbind(cell_type = rownames(SRC[["Fig3B_cell_counts"]]), SRC[["Fig3B_cell_counts"]])
  set.seed(1); u <- u[sample(nrow(u)), ]
  lab <- aggregate(cbind(UMAP_1, UMAP_2) ~ label_group + type_label + class, data = u, FUN = median)
  lab <- lab[!(lab$label_group == "IEG_Stress-response Microglia"), ]   # shares the Ccl4-high island
  # publication style: true UMAP geometry, rasterised points (scattermore; text stays vector/editable),
  # numbered clusters (number placed on the cell nearest each island's median) + numbered key by cell class
  ORDER_3B <- c("Endothelial", "Mural", "Astrocytes", "Microglia", "Neurons", "BAM/PVM", "Macrophages", "Monocytes",
                "Oligodendrocytes", "Fibroblast/VLMC", "Neutrophils", "T/NK", "B cells", "DC/APC", "Platelets",
                "Erythrocytes", "Choroid plexus", "Ependymal", "Cycling neural-like", "Peripheral glia-like")
  stopifnot(setequal(ORDER_3B, unique(u$type_label)))
  num3b <- stats::setNames(seq_along(ORDER_3B), ORDER_3B)
  anchor <- do.call(rbind, lapply(split(u, u$label_group), function(g) {
    m <- c(stats::median(g$UMAP_1), stats::median(g$UMAP_2))
    k <- which.min((g$UMAP_1 - m[1])^2 + (g$UMAP_2 - m[2])^2)
    data.frame(label_group = g$label_group[1], type_label = g$type_label[1], UMAP_1 = g$UMAP_1[k], UMAP_2 = g$UMAP_2[k])
  }))
  anchor <- anchor[anchor$label_group != "IEG_Stress-response Microglia", ]   # shares the Ccl4-high island
  anchor$num <- num3b[anchor$type_label]
  rx <- range(u$UMAP_1); ry <- range(u$UMAP_2)
  ax0 <- c(rx[1] - 0.03 * diff(rx), ry[1] - 0.03 * diff(ry)); al <- 0.15 * min(diff(rx), diff(ry))
  p_umap <- ggplot(u, aes(UMAP_1, UMAP_2, colour = class)) +
    scattermore::geom_scattermore(pointsize = 2.2, pixels = c(1600, 1600), alpha = 0.85, interpolate = TRUE) +
    geom_text_repel(data = anchor, aes(label = num), colour = "black", size = 6 / .pt, family = "Helvetica",
                    fontface = "bold", bg.color = "white", bg.r = 0.15, seed = 5, force = 0.2, force_pull = 2,
                    box.padding = 0.05, point.padding = 0, min.segment.length = Inf, max.overlaps = Inf) +
    annotate("segment", x = ax0[1], xend = ax0[1] + al, y = ax0[2], yend = ax0[2], linewidth = 0.3,
             arrow = grid::arrow(length = grid::unit(1, "mm"), type = "closed")) +
    annotate("segment", x = ax0[1], xend = ax0[1], y = ax0[2], yend = ax0[2] + al, linewidth = 0.3,
             arrow = grid::arrow(length = grid::unit(1, "mm"), type = "closed")) +
    annotate("text", x = ax0[1], y = ax0[2] - 0.03 * diff(ry), label = "UMAP 1", size = 5.5 / .pt,
             family = "Helvetica", hjust = 0, vjust = 1) +
    annotate("text", x = ax0[1] - 0.03 * diff(rx), y = ax0[2], label = "UMAP 2", size = 5.5 / .pt,
             family = "Helvetica", angle = 90, hjust = 0, vjust = 0) +
    annotate("text", x = rx[1], y = ry[2] + 0.03 * diff(ry), hjust = 0, vjust = 0, size = 6 / .pt, family = "Helvetica",
             label = sprintf("%s cells, 4 captures", format(nrow(u), big.mark = ",")), colour = "grey25") +
    scale_colour_manual(values = CLASS_COLS, guide = "none") +
    coord_fixed(clip = "off") + theme_void(base_family = "Helvetica") + theme(plot.margin = margin(6, 2, 7, 7))
  key <- unique(data.frame(type_label = u$type_label, class = u$class))
  key <- key[order(num3b[key$type_label]), ]
  key$num <- num3b[key$type_label]
  key$y <- -(seq_len(nrow(key)) + 0.55 * (as.integer(factor(key$class, levels = names(CLASS_COLS))) - 1))
  key$name <- ifelse(key$type_label == "Mural", "Mural (pericytes, VSMC)",
               ifelse(key$type_label == "Neurons", "Neurons (inhibitory)", key$type_label))
  p_key <- ggplot(key, aes(y = y)) +
    geom_point(aes(x = 0, colour = class), size = 1.6) +
    geom_text(aes(x = 1.45, label = num), hjust = 1, size = 6 / .pt, family = "Helvetica", fontface = "bold") +
    geom_text(aes(x = 1.7, label = name), hjust = 0, size = 6 / .pt, family = "Helvetica") +
    scale_colour_manual(values = CLASS_COLS, guide = "none") +
    scale_x_continuous(limits = c(-0.3, 10.8), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(add = 0.6)) +
    theme_void(base_family = "Helvetica") + theme(plot.margin = margin(6, 2, 6, 2))
  SRC[["Fig3B_key"]] <- key[, c("num", "type_label", "class")]
  fig3b <- p_umap + p_key + plot_layout(widths = c(1.75, 1))
  save_fig(fig3b, "Fig3B_UMAP_cell_types", 90, 60)

  # ======================================================================
  # SUPP. FIG. S1: QC and annotation
  # ======================================================================
  TYPE_ORDER <- c("Endothelial", "Mural", "Fibroblast/VLMC", "Astrocytes", "Oligodendrocytes", "Neurons",
                  "Cycling neural-like", "Peripheral glia-like", "Microglia", "BAM/PVM", "Macrophages", "Monocytes",
                  "Neutrophils", "DC/APC", "T/NK", "B cells", "Platelets", "Erythrocytes", "Choroid plexus", "Ependymal")
  grp <- factor(meta$type_label, levels = TYPE_ORDER)
  dp <- do.call(rbind, lapply(levels(grp), function(t) {
    cols <- which(grp == t); sub <- X[, cols, drop = FALSE]
    data.frame(cell_type = t, gene = rownames(X), mean_expr = Matrix::rowMeans(sub),
               pct = 100 * Matrix::rowSums(sub > 0) / length(cols))
  }))
  dp$z <- ave(dp$mean_expr, dp$gene, FUN = function(v) { s <- stats::sd(v); if (s == 0) 0 * v else (v - mean(v)) / s })
  dp$z <- pmin(pmax(dp$z, -1.5), 2.5)
  dp$gene <- factor(dp$gene, levels = mg); dp$cell_type <- factor(dp$cell_type, levels = rev(TYPE_ORDER))
  SRC[["S1A_marker_dotplot"]] <- dp
  s1a <- ggplot(dp, aes(gene, cell_type)) +
    geom_point(aes(size = pct, colour = z)) +
    scale_size_area(max_size = 3, breaks = c(10, 50, 90), name = "% expressing") +
    scale_colour_gradient(low = "#EDEDED", high = "#08306B", name = "Scaled mean\nexpression") +
    labs(x = NULL, y = NULL) + theme_pub() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
          panel.grid.major.x = element_blank(), legend.position = "right")
  qc <- data.frame(capture = factor(CAPTURES[meta$condition], levels = CAPTURES),
                   genes = meta$nFeature_RNA, umis = meta$nCount_RNA)
  qcl <- rbind(data.frame(capture = qc$capture, metric = "Genes per cell", value = qc$genes),
               data.frame(capture = qc$capture, metric = "UMIs per cell", value = qc$umis))
  SRC[["S1B_QC_medians"]] <- aggregate(value ~ capture + metric, qcl, median)
  qcl$capture <- factor(qcl$capture, levels = rev(CAPTURES))
  s1b <- ggplot(qcl, aes(x = value, y = capture)) +
    geom_violin(fill = "#9ECAE1", colour = "grey30", linewidth = 0.25, scale = "width", orientation = "y") +
    stat_summary(fun = median, geom = "point", size = 1, colour = "black", orientation = "y") +
    facet_wrap(~metric, scales = "free_x", ncol = 1) + scale_x_log10(labels = label_comma()) +
    labs(x = "Per cell (log scale); dot = median", y = NULL) + theme_pub() +
    theme(panel.spacing = unit(3, "mm"))
  comp <- as.data.frame(table(capture = factor(CAPTURES[meta$condition], levels = CAPTURES), class = meta$class))
  comp$pct <- 100 * comp$Freq / ave(comp$Freq, comp$capture, FUN = sum)
  SRC[["S1C_composition"]] <- comp
  s1c <- ggplot(comp, aes(x = pct, y = factor(capture, levels = rev(CAPTURES)), fill = class)) +
    geom_col(width = 0.7, colour = "white", linewidth = 0.3) +
    scale_fill_manual(values = CLASS_COLS, name = NULL) +
    scale_x_continuous(expand = c(0, 0), limits = c(0, 100.01)) +
    labs(x = "% of included cells (descriptive)", y = NULL) + theme_pub() +
    theme(legend.position = "bottom") + guides(fill = guide_legend(ncol = 2))
  figS1 <- s1a / (s1b + s1c + plot_layout(widths = c(1, 1.3))) + plot_layout(heights = c(1.5, 1)) +
    plot_annotation(tag_levels = "A")
  save_fig(figS1, "FigS1_QC_annotation", 180, 200)

  # ======================================================================
  # SUPP. FIG. S2: endothelial subtypes, activation genes, sheddases
  # ======================================================================
  ec <- readRDS(file.path(EC_DIR, "Endothelial_subcluster_ANNOTATED.rds"))
  red <- if ("umap" %in% SeuratObject::Reductions(ec)) "umap" else grep("umap", SeuratObject::Reductions(ec), ignore.case = TRUE, value = TRUE)[1]
  emb <- as.data.frame(SeuratObject::Embeddings(ec, red)[, 1:2]); names(emb) <- c("UMAP_1", "UMAP_2")
  emb$cell_barcode <- rownames(emb); rm(ec); invisible(gc())
  mm <- data.frame(cell_barcode = inc, condition = meta$condition, final_cell_type = meta$final_cell_type,
                   final_cell_subtype = meta$final_cell_subtype)
  ecu <- merge(emb, mm[mm$final_cell_type == "Endothelial Cells" & mm$condition %in% c("WT Sham", "WT D3"), ], by = "cell_barcode")
  if (nrow(ecu) < 5000) stop("EC UMAP join failed")
  sub_map <- c("Arterial EC" = "Arterial", "Arteriolar EC" = "Arteriolar", "Capillary EC" = "Capillary",
               "Capillary-Venous EC" = "Capillary-venous", "Venous EC" = "Venous",
               "Inflammatory Venular EC" = "Inflammatory venular", "Stress-responsive EC" = "Stress-responsive",
               "PLVAP+ Fenestrated-like EC" = "PLVAP+ fenestrated-like")
  ecu$subtype <- factor(sub_map[ecu$final_cell_subtype], levels = names(SUBTYPE_COLS)); stopifnot(!anyNA(ecu$subtype))
  ecu$condition <- factor(CAPTURES[ecu$condition], levels = names(COND_COLS))
  nb <- table(ecu$condition)
  ecu$panel <- factor(paste0(ecu$condition, " (", format(as.integer(nb[as.character(ecu$condition)]), big.mark = ","), " ECs)"),
                      levels = paste0(names(COND_COLS), " (", format(as.integer(nb[names(COND_COLS)]), big.mark = ","), " ECs)"))
  SRC[["S2A_EC_umap"]] <- ecu[, c("cell_barcode", "condition", "subtype", "UMAP_1", "UMAP_2")]
  set.seed(1); ecu <- ecu[sample(nrow(ecu)), ]
  lab2 <- aggregate(cbind(UMAP_1, UMAP_2) ~ subtype + panel, data = ecu[ecu$subtype != "PLVAP+ fenestrated-like", ], FUN = median)
  lab2 <- lab2[lab2$panel == levels(ecu$panel)[1], ]
  s2a <- ggplot(ecu, aes(UMAP_1, UMAP_2, colour = subtype)) +
    geom_point(size = 0.25, alpha = 0.85, stroke = 0) +
    geom_text_repel(data = lab2, aes(label = subtype), colour = "black", size = 6.5 / .pt, family = "Helvetica",
                    bg.color = "white", bg.r = 0.12, seed = 7, min.segment.length = 0.2, segment.size = 0.25, max.overlaps = Inf) +
    facet_wrap(~panel, nrow = 1) + scale_colour_manual(values = SUBTYPE_COLS, guide = "none") +
    labs(x = "UMAP 1", y = "UMAP 2") + theme_pub() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid.major.x = element_blank())
  prop <- rd(file.path(EC_DIR, "Endothelial_ANNOTATED_proportions_by_condition_EC_ONLY.csv"))
  prop <- prop[prop$condition %in% c("WT Sham", "WT D3") & prop$endothelial_subtype != "PLVAP+ Fenestrated-like EC", ]
  prop$subtype <- factor(sub_map[prop$endothelial_subtype], levels = rev(names(SUBTYPE_COLS)[1:7]))
  prop$condition <- factor(CAPTURES[prop$condition], levels = names(COND_COLS))
  prop <- prop[order(prop$condition), ]
  pw <- reshape(prop[, c("subtype", "condition", "percent")], idvar = "subtype", timevar = "condition", direction = "wide")
  names(pw) <- c("subtype", "sham", "D3")
  SRC[["S2B_EC_subtype_percent"]] <- prop[, c("subtype", "condition", "n_cells", "percent")]
  s2b <- ggplot() +
    geom_segment(data = pw, aes(x = sham, xend = D3, y = subtype, yend = subtype), colour = "grey65", linewidth = 0.45) +
    ringed(prop, "percent", "subtype") + cond_fill +
    scale_x_continuous(limits = c(0, 25), breaks = seq(0, 25, 5), expand = expansion(mult = c(0, 0.02))) +
    labs(x = "% of endothelial cells", y = NULL) + theme_pub()
  ec_dumbbell <- function(genes, title, pseudo = TRUE) {
    d <- ec_units[ec_units$gene %in% genes, ]
    miss <- setdiff(genes, unique(d$gene)); if (length(miss)) stop("Missing: ", paste(miss, collapse = ", "))
    d$unit <- factor(d$unit, levels = rev(names(EC_UNITS))); d$gene <- factor(d$gene, levels = genes)
    dl <- long_cond(d, c("unit", "gene"))
    list(data = d, plot = ggplot() +
      geom_segment(data = d, aes(x = WT_Sham_CPM, xend = WT_D3_CPM, y = unit, yend = unit), colour = "grey65", linewidth = 0.45) +
      ringed(dl, "CPM", "unit") + facet_wrap(~gene, nrow = 1) +
      (if (pseudo) scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10),
                                      breaks = c(0, 10, 100, 1000), labels = c("0", "10", "100", "1,000"))
       else scale_x_log10(breaks = c(10, 100, 1000), labels = c("10", "100", "1,000"), limits = c(20, 3000))) +
      cond_fill + geom_hline(yintercept = length(EC_UNITS) - 0.5, linewidth = 0.25, colour = "grey40", linetype = "22") +
      labs(title = title, x = if (pseudo) "Pseudobulk CPM (pseudo-log scale)" else "Pseudobulk CPM (log scale)", y = NULL) +
      theme_pub() + theme(strip.text = element_text(face = "bold.italic"), panel.spacing = unit(3, "mm")))
  }
  cC <- ec_dumbbell(c("Lrg1", "Ackr1", "Lcn2", "Selp", "Sele"), "Endothelial injury-response genes")
  cD <- ec_dumbbell(c("Adam10", "Adam17", "Timp3"), "Sheddases and TIMP3 across EC subtypes", pseudo = FALSE)
  SRC[["S2C_EC_activation_genes"]] <- cC$data; SRC[["S2D_Adam_Timp3_EC_subtypes"]] <- cD$data
  CT <- c("Endothelial Cells" = "Endothelial cells", "Mural Cells" = "Mural cells", "Astrocytes" = "Astrocytes",
          "Microglia" = "Microglia", "Fibroblast_VLMC" = "Fibroblast-like (VLMC)", "BAM_PVM" = "BAM/PVM")
  e <- hs_all[hs_all$analysis_level == "Broad" & hs_all$gene %in% c("Adam10", "Adam17") & hs_all$analysis_unit %in% names(CT), ]
  e$unit <- factor(CT[e$analysis_unit], levels = rev(CT)); e$gene <- factor(e$gene, levels = c("Adam10", "Adam17"))
  SRC[["S2E_Adam_celltypes"]] <- e[, c("unit", "gene", "WT_Sham_CPM", "WT_D3_CPM", "WT_Sham_pct", "WT_D3_pct", "WT_D3_vs_Sham_log2FC")]
  s2e <- ggplot() +
    geom_segment(data = e, aes(x = WT_Sham_CPM, xend = WT_D3_CPM, y = unit, yend = unit), colour = "grey65", linewidth = 0.45) +
    ringed(long_cond(e, c("unit", "gene")), "CPM", "unit") + facet_wrap(~gene, nrow = 1) +
    scale_x_log10(breaks = c(10, 100, 1000), labels = c("10", "100", "1,000"), limits = c(10, 1000)) + cond_fill +
    labs(title = "Sheddases across cell populations", x = "Pseudobulk CPM (log scale)", y = NULL) +
    theme_pub() + theme(strip.text = element_text(face = "bold.italic"), panel.spacing = unit(7, "mm"))
  figS2 <- (s2a + s2b + plot_layout(widths = c(2.1, 1))) / cC$plot / (cD$plot + s2e + plot_layout(widths = c(3, 2))) +
    plot_layout(heights = c(1.15, 1, 1), guides = "collect") + plot_annotation(tag_levels = "A") &
    theme(legend.position = "top", legend.justification = "left")
  save_fig(figS2, "FigS2_EC_subtypes_activation_sheddases", 180, 200)

  # ======================================================================
  # LEADING-EDGE QC of GSEA (WT D3 vs WT sham) -> Supp. Table S3
  # ======================================================================
  IEG <- c("Fos", "Fosb", "Jun", "Junb", "Jund", "Egr1", "Egr2", "Egr3", "Egr4", "Ier2", "Ier3", "Ier5", "Ier5l", "Atf3",
           "Dusp1", "Dusp6", "Nr4a1", "Nr4a2", "Nr4a3", "Klf2", "Klf4", "Klf6", "Zfp36", "Zfp36l1", "Btg2", "Ppp1r15a",
           "Cebpd", "Cebpb", "Gadd45b", "Gadd45g", "Socs3", "Rhob", "Ccn1", "Cyr61", "Hspa1a", "Hspa1b", "Hsp90aa1",
           "Hspb1", "Dnajb1", "Mt1", "Mt2", "Maff", "Fosl2", "Sik1", "Arc", "Npas4", "Nfkbia", "Tnfaip3", "Irf1", "Myc",
           "Ccl2", "Cxcl1", "Cxcl2", "Plk2", "Trib1", "Tiparp", "Per1", "Sgk1", "Gem", "Nfkbiz", "Csrnp1")
  own <- list("Endothelial cells" = "Endothelial_cells", "Astrocytes" = "Astrocytes", "Microglia" = "Microglia",
              "Neurons" = "Neurons", "Pericytes" = "Pericytes")
  own_tab <- lapply(own, function(f) rd(file.path(PW_DIR, "01_Pseudobulk", paste0(f, "_ALL_GENES_descriptive_pseudobulk.csv"))))
  others <- c("Astrocytes", "BAM_PVM", "Endothelial_Cells", "Fibroblast_VLMC", "Macrophages", "Microglia", "Monocytes", "Mural_Cells")
  oth_tab <- lapply(others, function(f) { d <- rd(file.path(PB_DIR, "Broad_CellTypes", paste0(f, "_ALL_GENES_descriptive_pseudobulk.csv")))
                                          stats::setNames(pmax(d$WT_Sham_CPM, d$WT_D3_CPM), d$gene) }); names(oth_tab) <- others
  exclude_self <- list("Endothelial cells" = "Endothelial_Cells", "Astrocytes" = "Astrocytes", "Microglia" = "Microglia",
                       "Neurons" = character(0), "Pericytes" = "Mural_Cells")
  g_wt <- gsea[gsea$contrast == "WT", ]
  qc_rows <- lapply(seq_len(nrow(g_wt)), function(i) {
    r <- g_wt[i, ]; le <- strsplit(r$leadingEdge, ";")[[1]]; t <- own_tab[[r$cell_type]]
    s <- t$WT_Sham_CPM[match(le, t$gene)]; dd <- t$WT_D3_CPM[match(le, t$gene)]
    mx <- pmax(s, dd, na.rm = TRUE); mn <- pmin(s, dd, na.rm = TRUE)
    onoff <- !is.na(mx) & mx >= 5 & mn < 0.1 * mx
    oo <- setdiff(others, exclude_self[[r$cell_type]])
    M <- vapply(oo, function(k) { v <- unname(oth_tab[[k]][le]); ifelse(is.na(v), 0, v) }, numeric(length(le)))
    omax <- apply(matrix(M, nrow = length(le)), 1, max)
    leak <- !is.na(mx) & omax >= 20 & mx < 0.05 * omax
    data.frame(n_leading_edge = length(le), ieg_frac = mean(le %in% IEG), onoff_frac = mean(onoff), leakage_frac = mean(leak))
  })
  g_wt <- cbind(g_wt, do.call(rbind, qc_rows))
  g_wt$interpretable <- g_wt$padj < 0.05 & g_wt$ieg_frac < 0.2 & g_wt$onoff_frac < 0.2 & g_wt$leakage_frac < 0.2
  g_wt$qc_note <- ifelse(g_wt$padj >= 0.05, "not significant",
                   ifelse(g_wt$interpretable, "passes leading-edge QC",
                    paste0("flagged:", ifelse(g_wt$ieg_frac >= 0.2, " IEG/dissociation", ""),
                           ifelse(g_wt$onoff_frac >= 0.2, " capture-specific on/off", ""),
                           ifelse(g_wt$leakage_frac >= 0.2, " lineage leakage", ""))))
  tabS3 <- g_wt[order(g_wt$cell_type, g_wt$library, g_wt$padj),
                c("cell_type", "library", "pathway", "NES", "pval", "padj", "size", "n_leading_edge",
                  "ieg_frac", "onoff_frac", "leakage_frac", "interpretable", "qc_note", "leadingEdge", "low_cell_number_flag")]
  qc_sum <- aggregate(cbind(significant = padj < 0.05, interpretable = interpretable) ~ cell_type, data = g_wt, FUN = sum)
  print(qc_sum)

  # ======================================================================
  # SUPP. FIG. S3: pathway-level and NVU transcripts
  # ======================================================================
  SETS_EC <- list(
    "HS / GAG" = c(
      "KEGG_GLYCOSAMINOGLYCAN_BIOSYNTHESIS_HEPARAN_SULFATE" = "GAG biosynthesis, heparan sulfate (K)",
      "REACTOME_HS_GAG_BIOSYNTHESIS" = "HS-GAG biosynthesis (R)",
      "REACTOME_HS_GAG_DEGRADATION" = "HS-GAG degradation (R)",
      "REACTOME_HEPARAN_SULFATE_HEPARIN_HS_GAG_METABOLISM" = "HS/heparin metabolism (R)",
      "REACTOME_GLYCOSAMINOGLYCAN_METABOLISM" = "GAG metabolism (R)",
      "KEGG_GLYCOSAMINOGLYCAN_DEGRADATION" = "GAG degradation (K)",
      "REACTOME_SYNDECAN_INTERACTIONS" = "Syndecan interactions (R)"),
    "Inflammatory / vascular" = c(
      "HALLMARK_INFLAMMATORY_RESPONSE" = "Inflammatory response",
      "HALLMARK_TNFA_SIGNALING_VIA_NFKB" = "TNF-α signaling via NF-κB",
      "HALLMARK_IL6_JAK_STAT3_SIGNALING" = "IL-6/JAK/STAT3 signaling",
      "HALLMARK_INTERFERON_GAMMA_RESPONSE" = "Interferon-γ response",
      "HALLMARK_INTERFERON_ALPHA_RESPONSE" = "Interferon-α response",
      "REACTOME_CELL_SURFACE_INTERACTIONS_AT_THE_VASCULAR_WALL" = "Vascular-wall cell surface interactions (R)",
      "HALLMARK_ANGIOGENESIS" = "Angiogenesis",
      "HALLMARK_COAGULATION" = "Coagulation"))
  SIG_SHAPES <- scale_shape_manual(values = c("padj < 0.05" = 21, "n.s." = 1), name = "GSEA", drop = FALSE)
  lollipop <- function(ct, sets, title = NULL) {
    d <- do.call(rbind, lapply(names(sets), function(gname) {
      s <- sets[[gname]]; x <- g_wt[g_wt$cell_type == ct & g_wt$pathway %in% names(s), ]
      miss <- setdiff(names(s), x$pathway); if (length(miss)) stop("Missing sets: ", paste(miss, collapse = ", "))
      x$label <- unname(s[x$pathway]); x$group <- gname; x
    }))
    d$label <- factor(d$label, levels = rev(unlist(lapply(sets, unname), use.names = FALSE)))
    d$group <- factor(d$group, levels = names(sets))
    d$sig <- factor(ifelse(d$padj < 0.05, "padj < 0.05", "n.s."), levels = c("padj < 0.05", "n.s."))
    d$ptxt <- ifelse(d$padj < 0.001, "<0.001", sprintf("%.2f", d$padj))
    hdr <- d[d$label == unname(sets[[1]][1]), ]
    p <- ggplot(d, aes(y = label)) +
      geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
      geom_segment(aes(x = 0, xend = NES, yend = label), colour = "grey65", linewidth = 0.45) +
      geom_point(aes(x = NES, shape = sig), fill = "#08519C", colour = "#08519C", size = 1.9, stroke = 0.6) +
      geom_text(aes(x = Inf, label = ptxt), hjust = -0.25, size = 7 / .pt, family = "Helvetica") +
      geom_text(data = hdr, aes(x = Inf, y = label), label = "padj", nudge_y = 0.8, hjust = -0.25, vjust = 0,
                size = 7 / .pt, family = "Helvetica", fontface = "bold") +
      SIG_SHAPES + scale_x_continuous(breaks = -2:2, labels = MINUS(as.character(-2:2))) +
      coord_cartesian(xlim = c(-2.6, 2.6), clip = "off") +
      labs(title = title, x = "NES (WT D3 vs WT sham)", y = NULL) + theme_pub() +
      theme(plot.margin = margin(12, 30, 2, 4))
    if (length(sets) > 1) p <- p + facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
      theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90))
    list(data = d, plot = p)
  }
  dumbbell_lfc <- function(d, genes, labels_expr, title, x_title, xlim, breaks, blabels, sep_after = NULL) {
    d$gene <- factor(d$gene, levels = rev(genes)); dl <- long_cond(d, "gene")
    tx <- 10^(log10(xlim[2]) + 0.75)
    p <- ggplot() +
      geom_segment(data = d, aes(x = WT_Sham_CPM, xend = WT_D3_CPM, y = gene, yend = gene), colour = "grey65", linewidth = 0.45) +
      ringed(dl, "CPM", "gene") +
      geom_text(data = d, aes(x = Inf, y = gene, label = MINUS(sprintf("%+.2f", log2FC))), hjust = -0.2, size = 7 / .pt, family = "Helvetica") +
      geom_text(data = d[d$gene == genes[1], ], aes(x = Inf, y = gene), label = "log2FC", nudge_y = 0.8, hjust = -0.1, vjust = 0,
                size = 7 / .pt, family = "Helvetica", fontface = "bold") +
      scale_x_log10(breaks = breaks, labels = blabels) + scale_y_discrete(labels = labels_expr) +
      coord_cartesian(xlim = xlim, clip = "off") + cond_fill +
      labs(title = title, x = x_title, y = NULL) + theme_pub() + theme(plot.margin = margin(12, 30, 2, 4))
    if (!is.null(sep_after)) p <- p + geom_hline(yintercept = sep_after, linewidth = 0.25, colour = "grey40", linetype = "22")
    p
  }
  it <- function(g, suffix = NULL) if (is.null(suffix)) bquote(italic(.(g))) else bquote(italic(.(g)) ~ .(suffix))

  s3a <- lollipop("Endothelial cells", SETS_EC)
  SRC[["S3A_EC_GSEA"]] <- s3a$data[, c("group", "label", "pathway", "NES", "padj", "size", "n_leading_edge", "qc_note")]

  NVU_EC <- c("Tjp1", "Ocln", "Cldn5", "Cdh5", "Lsr", "Mfsd2a", "Abcb1a", "Slc2a1", "Pdgfb")
  nvu <- rbind(get_genes(ec_all, list("Endothelial cells" = NVU_EC)), get_genes(mural, list("Mural cells" = "Pdgfrb")))
  SRC[["S3B_BBB_pericyte_genes"]] <- nvu[, c("module", "gene", "WT_Sham_CPM", "WT_D3_CPM", "log2FC")]
  nvu_genes <- c(NVU_EC, "Pdgfrb")
  nvu_lab <- stats::setNames(c(lapply(NVU_EC, it), list(it("Pdgfrb", "(mural cells)"))), nvu_genes)
  s3b <- dumbbell_lfc(nvu, nvu_genes, nvu_lab, "BBB and pericyte-recruitment transcripts",
                      "Pseudobulk CPM (log scale)", c(60, 4000), c(100, 1000), c("100", "1,000"), sep_after = 1.5)

  MG_GENES <- c("P2ry12", "Tmem119", "Cx3cr1", "Aif1", "Cd68", "Clec7a", "Itgax")
  glia <- get_genes(mg5, list("Microglia" = MG_GENES))
  SRC[["S3C_microglia_markers"]] <- glia[, c("module", "gene", "WT_Sham_CPM", "WT_D3_CPM", "log2FC")]
  s3c <- dumbbell_lfc(glia, MG_GENES, stats::setNames(lapply(MG_GENES, it), MG_GENES), "Microglial transcripts",
                      "Pseudobulk CPM in microglia (log scale)", c(3, 3000), c(10, 100, 1000), c("10", "100", "1,000"))

  SETS_MG <- list("Microglia" = c("HALLMARK_E2F_TARGETS" = "E2F targets", "HALLMARK_G2M_CHECKPOINT" = "G2/M checkpoint",
                                  "HALLMARK_GLYCOLYSIS" = "Glycolysis", "HALLMARK_INFLAMMATORY_RESPONSE" = "Inflammatory response"))
  s3d <- lollipop("Microglia", SETS_MG, title = "Microglial gene sets")
  SRC[["S3D_microglia_GSEA"]] <- s3d$data[, c("label", "pathway", "NES", "padj", "size", "n_leading_edge", "qc_note")]

  nolg <- function(p) wrap_elements(full = p + theme(legend.position = "none"))
  leg_df <- data.frame(x = 1, y = 1, condition = factor(names(COND_COLS), levels = names(COND_COLS)),
                       sig = factor(c("padj < 0.05", "n.s."), levels = c("padj < 0.05", "n.s.")))
  leg_plot <- ggplot(leg_df) +
    geom_point(aes(x, y, fill = condition), shape = 21, colour = "white", stroke = 0.3, size = PT_SIZE) +
    geom_point(aes(x, y, shape = sig), fill = "#08519C", colour = "#08519C", size = 1.9, stroke = 0.6) +
    cond_fill + SIG_SHAPES + coord_cartesian(xlim = c(10, 11), ylim = c(10, 11)) +
    theme_void(base_family = "Helvetica", base_size = 7.5) +
    theme(legend.position = "top", legend.text = element_text(size = 7), legend.title = element_text(size = 7))
  figS3 <- (nolg(s3a$plot + labs(title = "Endothelial gene sets")) | nolg(s3b)) /
    (nolg(s3c) | nolg(s3d$plot)) / leg_plot +
    plot_layout(heights = c(1.45, 0.8, 0.06)) + plot_annotation(tag_levels = list(c("A", "B", "C", "D", ""))) &
    theme(plot.tag = element_text(size = 10.5, face = "bold", family = "Helvetica"))
  save_fig(figS3, "FigS3_pathway_NVU_transcripts", 180, 165)

  # ======================================================================
  # SUPP. TABLE S1: per-capture QC
  # ======================================================================
  sx <- rd(file.path(QC_DIR, "SoupX_scDblFinder_summary_all_samples.csv"))
  ex <- rd(file.path(FA, "FINAL_exclusion_summary.csv"))
  cr_dir <- c("WT_Sham" = "WT_Sham", "WT_D3" = "WT_D3", "ecEXT1_Sham" = "Ve_Ext1_Sham", "ecEXT1_D3" = "Ve_Ext1_D3")
  num <- function(v) as.numeric(gsub("[,%]", "", v))
  t1 <- do.call(rbind, lapply(seq_len(nrow(sx)), function(i) {
    s <- sx[i, ]; m <- rd(file.path(BASE_DIR, cr_dir[[s$sample_id]], "metrics_summary.csv"))
    inc_m <- meta[meta$condition == s$condition, ]
    data.frame(capture = CAPTURES[[s$condition]],
               cellranger_cells = num(m[["Estimated Number of Cells"]]), mean_reads_per_cell = num(m[["Mean Reads per Cell"]]),
               cellranger_median_genes = num(m[["Median Genes per Cell"]]), cellranger_median_UMIs = num(m[["Median UMI Counts per Cell"]]),
               sequencing_saturation_pct = num(m[["Sequencing Saturation"]]),
               cells_min200_genes = s$cells_after_minFeature200, soupx_contamination_pct = s$soupx_percent,
               doublets_removed = s$called_doublets, doublet_pct = round(s$called_doublet_percent, 2), singlets = s$called_singlets,
               excluded_mixed_or_low_quality = sum(ex$n_cells[ex$condition == s$condition & ex$status == "Excluded"]),
               included_cells = nrow(inc_m), included_median_genes = stats::median(inc_m$nFeature_RNA),
               included_median_UMIs = stats::median(inc_m$nCount_RNA))
  }))
  stopifnot(all(t1$singlets - t1$excluded_mixed_or_low_quality == t1$included_cells))
  utils::write.csv(t1, file.path(FIG_DIR, "TableS1_scRNA_QC_per_capture.csv"), row.names = FALSE)
  utils::write.csv(tabS3, file.path(FIG_DIR, "TableS3_GSEA_WT_injury_leading_edge_QC.csv"), row.names = FALSE)
  if (requireNamespace("openxlsx", quietly = TRUE)) {
    openxlsx::write.xlsx(list(TableS1_QC = t1), file.path(FIG_DIR, "TableS1_scRNA_QC_per_capture.xlsx"))
    names(SRC) <- substr(names(SRC), 1, 31)
    openxlsx::write.xlsx(SRC, file.path(FIG_DIR, "TableS2_source_data_all_panels.xlsx"))
    openxlsx::write.xlsx(list(README = data.frame(note = c(
      "GSEA: fgsea on pseudobulk log2FC rankings (WT D3 vs WT sham), MSigDB Hallmark/Reactome/KEGG; BH-adjusted within collection and cell type.",
      "One 10x capture per condition: P values are gene-set permutation statistics on a single ranking (descriptive).",
      "Leading-edge QC: ieg_frac = fraction of immediate-early/dissociation genes; onoff_frac = fraction of genes with >=10-fold on/off",
      "difference between captures (>=5 CPM in one); leakage_frac = fraction of genes expressed at >=20-fold higher CPM in another annotated population.",
      "interpretable = padj < 0.05 and all three fractions < 0.2. Pericytes: 24-34 cells per WT capture (low confidence).")),
      GSEA_WT_injury = tabS3), file.path(FIG_DIR, "TableS3_GSEA_WT_injury_leading_edge_QC.xlsx"))
  }
  for (n in names(SRC)) utils::write.csv(SRC[[n]], file.path(FIG_DIR, paste0("source_", n, ".csv")), row.names = FALSE)

  writeLines(c("Manuscript scRNA-seq figures and tables", paste("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M")),
               "Script: 14_manuscript_figures_tables.R", "",
               "Fig3B_UMAP_cell_types, Fig3D_EC_HS_genes -> manuscript Fig. 3B and 3D",
               "FigS1_QC_annotation, FigS2_EC_subtypes_activation_sheddases, FigS3_pathway_NVU_transcripts -> Supplementary Figs. S1-S3 (provisional numbers)",
               "TableS1 (QC per capture), TableS2 (source data, one sheet per panel), TableS3 (GSEA with leading-edge QC)",
               "WT sham #5AA2D8 / WT D3 #08519C; all values descriptive (one capture per condition).",
               "", "GSEA leading-edge QC summary (WT D3 vs WT sham):",
               utils::capture.output(print(qc_sum, row.names = FALSE))), file.path(FIG_DIR, "README.txt"))
  message("Done. Output: ", FIG_DIR)
  invisible(list(qc_sum = qc_sum, t1 = t1))
}

res <- make_manuscript_scrna_figures()
