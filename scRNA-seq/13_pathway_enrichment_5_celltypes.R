# ============================================================
# ONE-CLICK PUBLICATION-GRADE PATHWAY ALTERATIONS
# in five neurovascular-unit cell types after TBI
#
#   Endothelial cells | Pericytes | Astrocytes | Microglia | Neurons
#
# INPUT:
#   TBI_FINAL_ANNOTATED_FROZEN.rds
#
# CONTRASTS (per cell type):
#   WT      = WT TBI D3 vs WT sham           (pseudobulk log2FC)
#   ecEXT1  = ecEXT1 TBI D3 vs ecEXT1 sham   (pseudobulk log2FC)
#   Delta   = ecEXT1 injury log2FC - WT injury log2FC
#             (genotype-dependent injury response)
#
# METHODS (identical to the existing descriptive pipeline):
#   - raw-count pseudobulk per condition -> CPM -> log2FC (pc 0.5)
#   - robust expression filters before ranking
#   - fgsea (multilevel) on MSigDB Hallmark, Reactome, KEGG
#   - UCell per-cell Hallmark scores as an orthogonal,
#     composition-independent check (effect sizes only)
#
# OUTPUT:
#   FINAL_Analysis/Pathway_Alterations_5CellTypes/
#     01_Pseudobulk/        per-cell-type pseudobulk tables + ranks
#     02_GSEA_Tables/       fgsea results (CSV) per unit/contrast/library
#     03_Figures/           PDF (vector) + PNG (600 dpi) main/supp figures
#     04_UCell/             per-cell scores + summaries
#     Supplementary_Tables_Pathway_Alterations.xlsx
#     FIGURE_LEGENDS.md, METHODS.md, README.txt
#
# IMPORTANT STATISTICAL NOTE:
#   One 10x capture per condition. fgsea P values are gene-set
#   permutation statistics on a single pseudobulk ranking and do
#   NOT represent biological-replicate uncertainty. All results
#   are descriptive / hypothesis-generating.
#
#   Pericytes have < 50 cells in three conditions (24-76 cells);
#   they are analysed with a relaxed threshold (>= 20 cells) and
#   flagged as LOW-CELL-NUMBER throughout.
#
# HOW TO USE:
#   Open in RStudio -> click Source once.
#   A cache (RESULTS_CACHE.rds) allows re-running the figure part
#   without recomputing GSEA: set FORCE_RECOMPUTE <- TRUE to redo.
# ============================================================

run_pathway_alterations_5ct <- function(FORCE_RECOMPUTE = FALSE) {

  # ==========================================================
  # 0. PATHS
  # ==========================================================

  BASE_DIR <- Sys.getenv("TBI_SCRNA_DIR", unset = getwd())
  if (!dir.exists(BASE_DIR)) stop("Project folder not found: ", BASE_DIR)

  OBJECT_FILE <- file.path(BASE_DIR, "TBI_FINAL_ANNOTATED_FROZEN.rds")
  if (!file.exists(OBJECT_FILE)) stop("Could not find: ", OBJECT_FILE)

  OUT_DIR   <- file.path(BASE_DIR, "FINAL_Analysis", "Pathway_Alterations_5CellTypes")
  PB_DIR    <- file.path(OUT_DIR, "01_Pseudobulk")
  GSEA_DIR  <- file.path(OUT_DIR, "02_GSEA_Tables")
  FIG_DIR   <- file.path(OUT_DIR, "03_Figures")
  UCELL_DIR <- file.path(OUT_DIR, "04_UCell")
  for (d in c(OUT_DIR, PB_DIR, GSEA_DIR, FIG_DIR, UCELL_DIR))
    dir.create(d, recursive = TRUE, showWarnings = FALSE)

  CACHE_FILE <- file.path(OUT_DIR, "RESULTS_CACHE.rds")
  setwd(BASE_DIR)

  # ==========================================================
  # 1. PACKAGES
  # ==========================================================

  required_pkgs <- c("Seurat", "Matrix", "dplyr", "tidyr", "ggplot2",
                     "msigdbr", "fgsea", "patchwork", "ComplexHeatmap",
                     "circlize", "grid", "scales", "UCell", "openxlsx",
                     "ragg", "stringr")
  missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace,
                                        quietly = TRUE, FUN.VALUE = logical(1))]
  if (length(missing_pkgs) > 0)
    stop("Missing package(s): ", paste(missing_pkgs, collapse = ", "))

  suppressPackageStartupMessages({
    library(Seurat); library(Matrix); library(dplyr); library(tidyr)
    library(ggplot2); library(msigdbr); library(fgsea); library(patchwork)
    library(ComplexHeatmap); library(circlize); library(grid)
    library(scales); library(UCell); library(openxlsx); library(stringr)
  })
  ht_opt$message <- FALSE

  # ==========================================================
  # 2. DESIGN CONSTANTS
  # ==========================================================

  CONDITIONS <- c("WT Sham", "WT D3", "ecEXT1 Sham", "ecEXT1 D3")
  COND_LABELS <- c("WT Sham" = "WT sham", "WT D3" = "WT TBI D3",
                   "ecEXT1 Sham" = "ecEXT1 sham", "ecEXT1 D3" = "ecEXT1 TBI D3")
  COND_COLS <- c("WT sham" = "#9ECAE1", "WT TBI D3" = "#2171B5",
                 "ecEXT1 sham" = "#FCAE91", "ecEXT1 TBI D3" = "#CB181D")

  CONTRASTS <- c("WT", "ecEXT1", "Delta")
  CONTRAST_LABELS <- c("WT" = "WT: TBI D3 vs sham",
                       "ecEXT1" = "ecEXT1: TBI D3 vs sham",
                       "Delta" = "Δ genotype (ecEXT1 − WT)")
  CONTRAST_COLS <- c("WT" = "#2171B5", "ecEXT1" = "#CB181D", "Delta" = "#6A3D9A")

  # Analysis units, in neurovascular-unit order
  UNITS <- list(
    "Endothelial cells" = list(col = "final_cell_type",    value = "Endothelial Cells", min_cells = 50),
    "Pericytes"         = list(col = "final_cell_subtype", value = "Pericyte",          min_cells = 20),
    "Astrocytes"        = list(col = "final_cell_type",    value = "Astrocytes",        min_cells = 50),
    "Microglia"         = list(col = "final_cell_type",    value = "Microglia",         min_cells = 50),
    "Neurons"           = list(col = "final_cell_type",    value = "Neurons",           min_cells = 50)
  )
  UNIT_ORDER <- names(UNITS)
  # Okabe-Ito based, colour-blind safe
  UNIT_COLS <- c("Endothelial cells" = "#D55E00", "Pericytes" = "#E69F00",
                 "Astrocytes" = "#009E73", "Microglia" = "#CC79A7",
                 "Neurons" = "#0072B2")
  LOW_N_UNITS <- "Pericytes"

  PADJ_CUT <- 0.05
  SIG_LEVELS <- c("padj < 0.05", "n.s.")
  SEED <- 12345

  # ==========================================================
  # 3. HALLMARK LABELS AND CATEGORIES (Liberzon et al. 2015)
  # ==========================================================

  HALLMARK_LABELS <- c(
    HALLMARK_ADIPOGENESIS = "Adipogenesis",
    HALLMARK_ALLOGRAFT_REJECTION = "Allograft rejection",
    HALLMARK_ANDROGEN_RESPONSE = "Androgen response",
    HALLMARK_ANGIOGENESIS = "Angiogenesis",
    HALLMARK_APICAL_JUNCTION = "Apical junction",
    HALLMARK_APICAL_SURFACE = "Apical surface",
    HALLMARK_APOPTOSIS = "Apoptosis",
    HALLMARK_BILE_ACID_METABOLISM = "Bile acid metabolism",
    HALLMARK_CHOLESTEROL_HOMEOSTASIS = "Cholesterol homeostasis",
    HALLMARK_COAGULATION = "Coagulation",
    HALLMARK_COMPLEMENT = "Complement",
    HALLMARK_DNA_REPAIR = "DNA repair",
    HALLMARK_E2F_TARGETS = "E2F targets",
    HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION = "Epithelial–mesenchymal transition",
    HALLMARK_ESTROGEN_RESPONSE_EARLY = "Estrogen response (early)",
    HALLMARK_ESTROGEN_RESPONSE_LATE = "Estrogen response (late)",
    HALLMARK_FATTY_ACID_METABOLISM = "Fatty acid metabolism",
    HALLMARK_G2M_CHECKPOINT = "G2/M checkpoint",
    HALLMARK_GLYCOLYSIS = "Glycolysis",
    HALLMARK_HEDGEHOG_SIGNALING = "Hedgehog signaling",
    HALLMARK_HEME_METABOLISM = "Heme metabolism",
    HALLMARK_HYPOXIA = "Hypoxia",
    HALLMARK_IL2_STAT5_SIGNALING = "IL-2/STAT5 signaling",
    HALLMARK_IL6_JAK_STAT3_SIGNALING = "IL-6/JAK/STAT3 signaling",
    HALLMARK_INFLAMMATORY_RESPONSE = "Inflammatory response",
    HALLMARK_INTERFERON_ALPHA_RESPONSE = "Interferon-α response",
    HALLMARK_INTERFERON_GAMMA_RESPONSE = "Interferon-γ response",
    HALLMARK_KRAS_SIGNALING_DN = "KRAS signaling (down)",
    HALLMARK_KRAS_SIGNALING_UP = "KRAS signaling (up)",
    HALLMARK_MITOTIC_SPINDLE = "Mitotic spindle",
    HALLMARK_MTORC1_SIGNALING = "mTORC1 signaling",
    HALLMARK_MYC_TARGETS_V1 = "MYC targets V1",
    HALLMARK_MYC_TARGETS_V2 = "MYC targets V2",
    HALLMARK_MYOGENESIS = "Myogenesis",
    HALLMARK_NOTCH_SIGNALING = "Notch signaling",
    HALLMARK_OXIDATIVE_PHOSPHORYLATION = "Oxidative phosphorylation",
    HALLMARK_P53_PATHWAY = "p53 pathway",
    HALLMARK_PANCREAS_BETA_CELLS = "Pancreas β cells",
    HALLMARK_PEROXISOME = "Peroxisome",
    HALLMARK_PI3K_AKT_MTOR_SIGNALING = "PI3K/AKT/mTOR signaling",
    HALLMARK_PROTEIN_SECRETION = "Protein secretion",
    HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY = "Reactive oxygen species",
    HALLMARK_SPERMATOGENESIS = "Spermatogenesis",
    HALLMARK_TGF_BETA_SIGNALING = "TGF-β signaling",
    HALLMARK_TNFA_SIGNALING_VIA_NFKB = "TNF-α signaling via NF-κB",
    HALLMARK_UNFOLDED_PROTEIN_RESPONSE = "Unfolded protein response",
    HALLMARK_UV_RESPONSE_DN = "UV response (down)",
    HALLMARK_UV_RESPONSE_UP = "UV response (up)",
    HALLMARK_WNT_BETA_CATENIN_SIGNALING = "Wnt/β-catenin signaling",
    HALLMARK_XENOBIOTIC_METABOLISM = "Xenobiotic metabolism"
  )

  HALLMARK_CATEGORY <- c(
    HALLMARK_ALLOGRAFT_REJECTION = "Immune", HALLMARK_COAGULATION = "Immune",
    HALLMARK_COMPLEMENT = "Immune", HALLMARK_INTERFERON_ALPHA_RESPONSE = "Immune",
    HALLMARK_INTERFERON_GAMMA_RESPONSE = "Immune", HALLMARK_IL6_JAK_STAT3_SIGNALING = "Immune",
    HALLMARK_INFLAMMATORY_RESPONSE = "Immune",
    HALLMARK_ANDROGEN_RESPONSE = "Signaling", HALLMARK_ESTROGEN_RESPONSE_EARLY = "Signaling",
    HALLMARK_ESTROGEN_RESPONSE_LATE = "Signaling", HALLMARK_IL2_STAT5_SIGNALING = "Signaling",
    HALLMARK_KRAS_SIGNALING_UP = "Signaling", HALLMARK_KRAS_SIGNALING_DN = "Signaling",
    HALLMARK_MTORC1_SIGNALING = "Signaling", HALLMARK_NOTCH_SIGNALING = "Signaling",
    HALLMARK_PI3K_AKT_MTOR_SIGNALING = "Signaling", HALLMARK_HEDGEHOG_SIGNALING = "Signaling",
    HALLMARK_TGF_BETA_SIGNALING = "Signaling", HALLMARK_TNFA_SIGNALING_VIA_NFKB = "Signaling",
    HALLMARK_WNT_BETA_CATENIN_SIGNALING = "Signaling",
    HALLMARK_APOPTOSIS = "Stress", HALLMARK_HYPOXIA = "Stress",
    HALLMARK_PROTEIN_SECRETION = "Stress", HALLMARK_UNFOLDED_PROTEIN_RESPONSE = "Stress",
    HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY = "Stress",
    HALLMARK_DNA_REPAIR = "DNA damage", HALLMARK_UV_RESPONSE_DN = "DNA damage",
    HALLMARK_UV_RESPONSE_UP = "DNA damage",
    HALLMARK_E2F_TARGETS = "Proliferation", HALLMARK_G2M_CHECKPOINT = "Proliferation",
    HALLMARK_MYC_TARGETS_V1 = "Proliferation", HALLMARK_MYC_TARGETS_V2 = "Proliferation",
    HALLMARK_P53_PATHWAY = "Proliferation", HALLMARK_MITOTIC_SPINDLE = "Proliferation",
    HALLMARK_BILE_ACID_METABOLISM = "Metabolism", HALLMARK_CHOLESTEROL_HOMEOSTASIS = "Metabolism",
    HALLMARK_FATTY_ACID_METABOLISM = "Metabolism", HALLMARK_GLYCOLYSIS = "Metabolism",
    HALLMARK_HEME_METABOLISM = "Metabolism", HALLMARK_OXIDATIVE_PHOSPHORYLATION = "Metabolism",
    HALLMARK_XENOBIOTIC_METABOLISM = "Metabolism",
    HALLMARK_ADIPOGENESIS = "Development", HALLMARK_ANGIOGENESIS = "Development",
    HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION = "Development", HALLMARK_MYOGENESIS = "Development",
    HALLMARK_SPERMATOGENESIS = "Development", HALLMARK_PANCREAS_BETA_CELLS = "Development",
    HALLMARK_APICAL_JUNCTION = "Cellular component", HALLMARK_APICAL_SURFACE = "Cellular component",
    HALLMARK_PEROXISOME = "Cellular component"
  )
  CATEGORY_ORDER <- c("Immune", "Signaling", "Stress", "DNA damage", "Proliferation",
                      "Metabolism", "Development", "Cellular component")
  CATEGORY_COLS <- c("Immune" = "#B2182B", "Signaling" = "#E08214", "Stress" = "#8073AC",
                     "DNA damage" = "#4393C3", "Proliferation" = "#1B7837",
                     "Metabolism" = "#A6611A", "Development" = "#C51B7D",
                     "Cellular component" = "#878787")

  # ==========================================================
  # 4. HELPERS
  # ==========================================================

  safe_name <- function(x) {
    x <- gsub("[^A-Za-z0-9]+", "_", x); x <- gsub("_+", "_", x); gsub("^_|_$", "", x)
  }

  biological_gene_flag <- function(genes) {
    !grepl("^mt-|^Rpl|^Rps|^Hba-|^Hbb-|^Gm[0-9]|^Gm$|^Malat1$", genes)
  }

  # pretty labels for Reactome / KEGG
  ACRONYMS <- c("rna" = "RNA", "dna" = "DNA", "mrna" = "mRNA", "trna" = "tRNA", "rrna" = "rRNA",
                "mhc" = "MHC", "nf kb" = "NF-κB", "nfkb" = "NF-κB", "tnf" = "TNF",
                "tnfr" = "TNFR", "il" = "IL", "atp" = "ATP", "gtpase" = "GTPase", "gtp" = "GTP",
                "mapk" = "MAPK", "erk" = "ERK", "jnk" = "JNK", "tgf" = "TGF", "ecm" = "ECM",
                "vegf" = "VEGF", "vegfa" = "VEGFA", "vegfr2" = "VEGFR2", "pdgf" = "PDGF",
                "egfr" = "EGFR", "fgfr" = "FGFR", "notch" = "Notch", "wnt" = "Wnt",
                "tlr" = "TLR", "tcr" = "TCR", "bcr" = "BCR", "fcgr" = "FCGR", "fc" = "Fc",
                "nadph" = "NADPH", "nad" = "NAD", "hif" = "HIF", "hsp90" = "HSP90",
                "hsf1" = "HSF1", "atf4" = "ATF4", "atf6" = "ATF6", "ire1" = "IRE1",
                "perk" = "PERK", "sars cov 2" = "SARS-CoV-2", "hiv" = "HIV", "ii" = "II",
                "iii" = "III", "iv" = "IV", "g2 m" = "G2/M", "g1 s" = "G1/S", "s phase" = "S phase",
                "m phase" = "M phase", "pi3k" = "PI3K", "akt" = "AKT", "mtor" = "mTOR",
                "mtorc1" = "mTORC1", "jak" = "JAK", "stat" = "STAT", "ifn" = "IFN",
                "ppar" = "PPAR", "srebp" = "SREBP", "srebf" = "SREBF", "ldl" = "LDL",
                "hdl" = "HDL", "cd28" = "CD28", "ctla4" = "CTLA4", "pd 1" = "PD-1",
                "ros" = "ROS", "rns" = "RNS", "no" = "NO", "camp" = "cAMP", "pka" = "PKA",
                "pkc" = "PKC", "ca2" = "Ca2+", "ampk" = "AMPK", "e2f" = "E2F", "myc" = "MYC",
                "p53" = "p53", "tp53" = "TP53", "rb" = "RB", "cdk" = "CDK", "cdc" = "CDC",
                "aurka" = "AURKA", "plk1" = "PLK1", "ap 1" = "AP-1", "creb" = "CREB",
                "ncam" = "NCAM", "ephrin" = "Ephrin", "eph" = "Eph", "robo" = "ROBO",
                "gpcr" = "GPCR", "gpvi" = "GPVI", "cxcr" = "CXCR", "ccr" = "CCR",
                "smad" = "SMAD", "bmp" = "BMP", "tca" = "TCA", "gaba" = "GABA",
                "nmda" = "NMDA", "ampa" = "AMPA", "mecp2" = "MECP2", "ubiquitin" = "ubiquitin",
                "hla" = "HLA", "class i" = "class I", "class ii" = "class II",
                "l1" = "L1", "cd" = "CD", "kegg" = "KEGG", "ecm receptor" = "ECM–receptor",
                "jak stat" = "JAK–STAT", "abc" = "ABC", "vldl" = "VLDL",
                "apc c" = "APC/C", "cdh1" = "CDH1", "cdc20" = "CDC20", "eif2ak1" = "EIF2AK1", "hri" = "HRI",
                "hdr" = "HDR", "hrr" = "HRR", "atr" = "ATR", "atm" = "ATM", "rac1" = "RAC1", "rho" = "RHO",
                "rhoa" = "RHOA", "cdc42" = "CDC42", "g alpha 12 13" = "Gα12/13", "g alpha i" = "Gαi",
                "g alpha s" = "Gαs", "g alpha q" = "Gαq", "complex i" = "complex I",
                "y family" = "Y-family", "runx1" = "RUNX1", "runx2" = "RUNX2", "runx3" = "RUNX3",
                "foxo" = "FOXO", "yap1" = "YAP1", "wwtr1" = "WWTR1", "taz" = "TAZ",
                "erbb2" = "ERBB2", "erbb4" = "ERBB4", "igf1r" = "IGF1R", "met" = "MET", "kit" = "KIT",
                "nr1h2" = "NR1H2", "nr1h3" = "NR1H3", "lxr" = "LXR", "rxr" = "RXR",
                "nrf2" = "NRF2", "keap1" = "KEAP1", "nfe2l2" = "NFE2L2", "cyp" = "CYP", "cox" = "COX",
                "mtorc2" = "mTORC2", "s6k" = "S6K", "eif4" = "EIF4", "eif2" = "EIF2", "pi3k akt" = "PI3K/AKT",
                "sema3a" = "SEMA3A", "sema4d" = "SEMA4D", "cd22" = "CD22", "tgfb" = "TGFβ", "tgfbr" = "TGFβR",
                "hs gag" = "HS-GAG", "cs ds" = "CS/DS", "hspg" = "HSPG", "gag" = "GAG", "mmp" = "MMP",
                "adam" = "ADAM", "timp" = "TIMP", "srp" = "SRP", "er" = "ER", "golgi" = "Golgi",
                "ub" = "Ub", "sumo" = "SUMO", "sumoylation" = "SUMOylation", "ncam1" = "NCAM1",
                "slit" = "SLIT", "dcc" = "DCC", "netrin 1" = "netrin-1", "il 4" = "IL-4", "il 13" = "IL-13",
                "il 6" = "IL-6", "il 10" = "IL-10", "il 1" = "IL-1", "il 17" = "IL-17", "il 2" = "IL-2",
                "il 12" = "IL-12", "il 21" = "IL-21", "ddx58" = "DDX58", "ifih1" = "IFIH1", "rig i" = "RIG-I",
                "mda5" = "MDA5", "sting" = "STING", "cgas" = "cGAS", "isg15" = "ISG15", "oas" = "OAS",
                "erythrocytes" = "erythrocytes", "o2" = "O2", "co2" = "CO2")

  pretty_pathway <- function(x, max_chars = 52) {
    y <- gsub("^(HALLMARK|REACTOME|KEGG|KEGG_MEDICUS)_", "", x)
    y <- tolower(gsub("_", " ", y))
    # word-level acronym restoration (longest keys first)
    keys <- names(ACRONYMS)[order(-nchar(names(ACRONYMS)))]
    for (k in keys) {
      y <- gsub(paste0("(^|\\s)", k, "(\\s|$)"),
                paste0("\\1", ACRONYMS[[k]], "\\2"), y, perl = TRUE)
      y <- gsub(paste0("(^|\\s)", k, "(\\s|$)"),
                paste0("\\1", ACRONYMS[[k]], "\\2"), y, perl = TRUE)
    }
    # sentence case, unless the first word is already a restored acronym (e.g. mRNA, p53)
    first_word <- sub("\\s.*$", "", y)
    cap <- !(first_word %in% ACRONYMS)
    y[cap] <- paste0(toupper(substr(y[cap], 1, 1)), substr(y[cap], 2, nchar(y[cap])))
    y <- gsub("\\s+", " ", y)
    ifelse(nchar(y) > max_chars, paste0(substr(y, 1, max_chars - 1), "…"), y)
  }

  hallmark_label <- function(x) {
    out <- unname(HALLMARK_LABELS[x]); out[is.na(out)] <- pretty_pathway(x[is.na(out)]); out
  }

  sig_stars <- function(p) {
    ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ""))))
  }

  # publication theme (Helvetica, 7-8 pt, black axes)
  theme_pub <- function(base_size = 7.5) {
    theme_classic(base_size = base_size, base_family = "Helvetica") +
      theme(
        text = element_text(colour = "black"),
        axis.text = element_text(colour = "black", size = base_size),
        axis.title = element_text(size = base_size, colour = "black"),
        axis.line = element_line(linewidth = 0.35, colour = "black"),
        axis.ticks = element_line(linewidth = 0.35, colour = "black"),
        axis.ticks.length = unit(1.5, "pt"),
        legend.text = element_text(size = base_size - 0.5),
        legend.title = element_text(size = base_size),
        legend.key.size = unit(0.3, "cm"),
        legend.background = element_blank(),
        plot.title = element_text(size = base_size + 1, face = "bold", hjust = 0),
        plot.subtitle = element_text(size = base_size - 0.5, colour = "grey30"),
        strip.background = element_blank(),
        strip.text = element_text(size = base_size, face = "bold", colour = "black"),
        plot.tag = element_text(size = base_size + 3, face = "bold"),
        plot.margin = margin(4, 6, 4, 4)
      )
  }

  # Vector PDF device with full Unicode + embedded Helvetica.
  # macOS: Quartz (no X11/XQuartz needed). Elsewhere: cairo_pdf.
  open_pdf <- function(filename, width, height, ...) {
    if (isTRUE(capabilities("aqua"))) {
      grDevices::quartz(file = filename, type = "pdf", width = width, height = height,
                        family = "Helvetica", bg = "white")
    } else {
      grDevices::cairo_pdf(filename, width = width, height = height, family = "Helvetica")
    }
  }

  save_fig <- function(plot, name, width_mm, height_mm, is_heatmap = FALSE, dpi = 600) {
    pdf_file <- file.path(FIG_DIR, paste0(name, ".pdf"))
    png_file <- file.path(FIG_DIR, paste0(name, ".png"))
    w_in <- width_mm / 25.4; h_in <- height_mm / 25.4
    if (is_heatmap) {
      open_pdf(pdf_file, w_in, h_in)
      ComplexHeatmap::draw(plot, merge_legend = TRUE, heatmap_legend_side = "right",
                           annotation_legend_side = "right")
      dev.off()
      ragg::agg_png(png_file, width = w_in, height = h_in, units = "in", res = dpi, background = "white")
      ComplexHeatmap::draw(plot, merge_legend = TRUE, heatmap_legend_side = "right",
                           annotation_legend_side = "right")
      dev.off()
    } else {
      ggsave(pdf_file, plot, width = w_in, height = h_in, device = open_pdf, bg = "white")
      ggsave(png_file, plot, width = w_in, height = h_in, device = ragg::agg_png, dpi = dpi, bg = "white")
    }
    if (!file.exists(pdf_file)) warning("PDF was not written: ", pdf_file)
    message("  saved: ", basename(pdf_file), " / .png")
  }

  # ==========================================================
  # 5. COMPUTE (or load cache)
  # ==========================================================

  if (file.exists(CACHE_FILE) && !FORCE_RECOMPUTE) {

    message("Loading cached results: ", CACHE_FILE)
    RES <- readRDS(CACHE_FILE)

  } else {

    # --------------------------------------------------------
    # 5.1 Load object
    # --------------------------------------------------------
    message("Loading frozen object (this takes ~1 min) ...")
    obj <- readRDS(OBJECT_FILE)
    DefaultAssay(obj) <- "RNA"
    obj <- JoinLayers(obj, assay = "RNA")
    counts <- LayerData(obj, assay = "RNA", layer = "counts")
    md <- obj@meta.data
    md$final_analysis_include <- as.logical(md$final_analysis_include)
    rm(obj); invisible(gc())
    message("Counts matrix: ", nrow(counts), " genes x ", ncol(counts), " cells")

    # --------------------------------------------------------
    # 5.2 Cell numbers per unit
    # --------------------------------------------------------
    cell_index <- list(); cell_numbers <- list()
    for (u in UNIT_ORDER) {
      spec <- UNITS[[u]]
      idx <- which(md[[spec$col]] == spec$value & md$final_analysis_include)
      cells <- rownames(md)[idx]
      n_by <- table(factor(md$condition[idx], levels = CONDITIONS))
      cell_index[[u]] <- split(cells, factor(md$condition[idx], levels = CONDITIONS))
      cell_numbers[[u]] <- data.frame(
        cell_type = u, condition = CONDITIONS, n_cells = as.integer(n_by),
        median_UMI = as.numeric(tapply(md$nCount_RNA[idx], factor(md$condition[idx], levels = CONDITIONS), median)),
        total_UMI = as.numeric(tapply(md$nCount_RNA[idx], factor(md$condition[idx], levels = CONDITIONS), sum)),
        min_cells_required = spec$min_cells,
        eligible = all(n_by >= spec$min_cells),
        low_cell_number_flag = any(n_by < 50),
        stringsAsFactors = FALSE)
      message(sprintf("  %-18s %s", u, paste(sprintf("%s=%d", CONDITIONS, as.integer(n_by)), collapse = "  ")))
    }
    cell_numbers <- bind_rows(cell_numbers)
    write.csv(cell_numbers, file.path(OUT_DIR, "CELL_NUMBERS_by_unit_condition.csv"), row.names = FALSE)

    # --------------------------------------------------------
    # 5.3 Pseudobulk (raw sums -> CPM -> log2FC, pc 0.5)
    # --------------------------------------------------------
    PC <- 0.5
    pseudobulk <- list()
    for (u in UNIT_ORDER) {
      if (!cell_numbers$eligible[cell_numbers$cell_type == u][1]) {
        warning(u, " not eligible; skipped."); next
      }
      pb <- sapply(CONDITIONS, function(cond) Matrix::rowSums(counts[, cell_index[[u]][[cond]], drop = FALSE]))
      cpm <- sweep(pb, 2, colSums(pb), "/") * 1e6
      df <- data.frame(
        gene = rownames(pb),
        WT_Sham_CPM = cpm[, "WT Sham"], WT_D3_CPM = cpm[, "WT D3"],
        ecEXT1_Sham_CPM = cpm[, "ecEXT1 Sham"], ecEXT1_D3_CPM = cpm[, "ecEXT1 D3"],
        WT_D3_vs_Sham_log2FC = log2((cpm[, "WT D3"] + PC) / (cpm[, "WT Sham"] + PC)),
        ecEXT1_D3_vs_Sham_log2FC = log2((cpm[, "ecEXT1 D3"] + PC) / (cpm[, "ecEXT1 Sham"] + PC)),
        total_pseudobulk_counts = rowSums(pb),
        max_CPM = apply(cpm, 1, max),
        biological_gene = biological_gene_flag(rownames(pb)),
        stringsAsFactors = FALSE)
      df$descriptive_delta_log2FC <- df$ecEXT1_D3_vs_Sham_log2FC - df$WT_D3_vs_Sham_log2FC
      df$ranking_eligible <- df$total_pseudobulk_counts >= 20 & df$max_CPM >= 1 & df$biological_gene
      write.csv(df, file.path(PB_DIR, paste0(safe_name(u), "_ALL_GENES_descriptive_pseudobulk.csv")), row.names = FALSE)
      pseudobulk[[u]] <- df
    }

    # --------------------------------------------------------
    # 5.4 Robust ranks (same filters as the existing pipeline)
    # --------------------------------------------------------
    make_ranks <- function(df, contrast) {
      if (contrast == "WT") {
        keep <- df$biological_gene & df$total_pseudobulk_counts >= 50 &
          ((df$WT_Sham_CPM + df$WT_D3_CPM) / 2) >= 2 & pmax(df$WT_Sham_CPM, df$WT_D3_CPM) >= 2
        score <- df$WT_D3_vs_Sham_log2FC
      } else if (contrast == "ecEXT1") {
        keep <- df$biological_gene & df$total_pseudobulk_counts >= 50 &
          ((df$ecEXT1_Sham_CPM + df$ecEXT1_D3_CPM) / 2) >= 2 & pmax(df$ecEXT1_Sham_CPM, df$ecEXT1_D3_CPM) >= 2
        score <- df$ecEXT1_D3_vs_Sham_log2FC
      } else {
        mean_cpm <- (df$WT_Sham_CPM + df$WT_D3_CPM + df$ecEXT1_Sham_CPM + df$ecEXT1_D3_CPM) / 4
        n_expr <- (df$WT_Sham_CPM >= 0.5) + (df$WT_D3_CPM >= 0.5) + (df$ecEXT1_Sham_CPM >= 0.5) + (df$ecEXT1_D3_CPM >= 0.5)
        keep <- df$biological_gene & df$total_pseudobulk_counts >= 100 & mean_cpm >= 2 & n_expr >= 3
        score <- df$descriptive_delta_log2FC
      }
      r <- data.frame(gene = df$gene[keep], score = score[keep], stringsAsFactors = FALSE)
      r <- r[is.finite(r$score) & !is.na(r$gene) & r$gene != "", ]
      r <- r %>% group_by(gene) %>% slice_max(order_by = abs(score), n = 1, with_ties = FALSE) %>% ungroup()
      ranks <- r$score; names(ranks) <- r$gene
      sort(ranks, decreasing = TRUE)
    }

    ranks_all <- list()
    for (u in names(pseudobulk)) for (ctr in CONTRASTS) {
      rk <- make_ranks(pseudobulk[[u]], ctr)
      ranks_all[[u]][[ctr]] <- rk
      write.csv(data.frame(gene = names(rk), score = as.numeric(rk)),
                file.path(PB_DIR, paste0(safe_name(u), "_", ctr, "_ROBUST_RANKS.csv")), row.names = FALSE)
      message(sprintf("  ranks  %-18s %-7s %5d genes", u, ctr, length(rk)))
    }

    # --------------------------------------------------------
    # 5.5 Gene sets
    # --------------------------------------------------------
    message("Loading MSigDB gene sets (mouse orthologs) ...")
    gs_hallmark <- msigdbr(species = "Mus musculus", collection = "H")
    gs_reactome <- msigdbr(species = "Mus musculus", collection = "C2", subcollection = "CP:REACTOME")
    gs_kegg     <- msigdbr(species = "Mus musculus", collection = "C2", subcollection = "CP:KEGG_LEGACY")
    GENESETS <- list(
      Hallmark = split(gs_hallmark$gene_symbol, gs_hallmark$gs_name),
      Reactome = split(gs_reactome$gene_symbol, gs_reactome$gs_name),
      KEGG     = split(gs_kegg$gene_symbol, gs_kegg$gs_name))
    GENESETS <- lapply(GENESETS, function(l) lapply(l, unique))

    # --------------------------------------------------------
    # 5.6 fgsea
    # --------------------------------------------------------
    run_fgsea <- function(pathways, ranks, nperm) {
      if (length(ranks) < 200) return(NULL)
      set.seed(SEED)
      fg <- suppressWarnings(fgsea::fgseaMultilevel(pathways = pathways, stats = ranks, minSize = 10,
                                                    maxSize = 500, eps = 0, nPermSimple = nperm))
      fg <- as.data.frame(fg)
      if (nrow(fg) == 0) return(NULL)
      # fgsea returns NA NES/pval when the P value cannot be estimated from
      # nPermSimple permutations (unbalanced positive/negative statistics).
      # Re-estimate those gene sets with many more permutations, then
      # recompute BH adjustment across the whole collection.
      fg$p_reestimated <- FALSE
      bad <- which(is.na(fg$NES) | is.na(fg$pval))
      if (length(bad) > 0) {
        set.seed(SEED)
        fg2 <- suppressWarnings(fgsea::fgseaMultilevel(pathways = pathways[fg$pathway[bad]], stats = ranks,
                                                       minSize = 10, maxSize = 500, eps = 0, nPermSimple = 100000))
        fg2 <- as.data.frame(fg2)
        m <- match(fg2$pathway, fg$pathway)
        for (cn in c("pval", "log2err", "ES", "NES")) fg[[cn]][m] <- fg2[[cn]]
        fg$leadingEdge[m] <- fg2$leadingEdge
        fg$p_reestimated[m] <- TRUE
        fg$padj <- p.adjust(fg$pval, method = "BH")
      }
      fg$leadingEdge <- vapply(fg$leadingEdge, paste, collapse = ";", FUN.VALUE = character(1))
      fg
    }

    gsea_all <- list()
    for (lib in names(GENESETS)) {
      nperm <- if (lib == "Hallmark") 10000 else 2000
      for (u in names(ranks_all)) for (ctr in CONTRASTS) {
        message(sprintf("  fgsea  %-9s %-18s %s", lib, u, ctr))
        fg <- run_fgsea(GENESETS[[lib]], ranks_all[[u]][[ctr]], nperm)
        if (is.null(fg)) next
        fg$cell_type <- u; fg$contrast <- ctr; fg$library <- lib
        fg$n_ranked_genes <- length(ranks_all[[u]][[ctr]])
        fg$low_cell_number_flag <- u %in% LOW_N_UNITS
        fg <- fg %>% arrange(desc(abs(NES)))
        write.csv(fg, file.path(GSEA_DIR, paste0(safe_name(u), "_", ctr, "_", lib, ".csv")), row.names = FALSE)
        gsea_all[[length(gsea_all) + 1]] <- fg
      }
    }
    gsea_all <- bind_rows(gsea_all)
    gsea_all$pathway_label <- ifelse(gsea_all$library == "Hallmark",
                                     hallmark_label(gsea_all$pathway), pretty_pathway(gsea_all$pathway, 80))
    write.csv(gsea_all, file.path(GSEA_DIR, "ALL_GSEA_RESULTS_5CellTypes.csv"), row.names = FALSE)

    # --------------------------------------------------------
    # 5.7 UCell per-cell Hallmark scores (orthogonal check)
    # --------------------------------------------------------
    message("Computing UCell Hallmark scores per cell ...")
    all_cells <- unlist(lapply(cell_index[names(pseudobulk)], unlist), use.names = FALSE)
    cell_unit <- rep(names(pseudobulk), times = sapply(cell_index[names(pseudobulk)], function(l) length(unlist(l))))
    sub_counts <- counts[, all_cells, drop = FALSE]
    set.seed(SEED)
    uc <- UCell::ScoreSignatures_UCell(matrix = sub_counts, features = GENESETS$Hallmark,
                                       maxRank = 1500, ncores = 4, name = "")
    uc <- as.data.frame(uc)
    uc$cell_type <- cell_unit
    uc$condition <- md[all_cells, "condition"]
    uc$cell_barcode <- all_cells
    saveRDS(uc, file.path(UCELL_DIR, "UCell_Hallmark_per_cell_scores.rds"))

    uc_long <- uc %>% pivot_longer(cols = all_of(names(GENESETS$Hallmark)), names_to = "pathway", values_to = "score")
    uc_summary <- uc_long %>% group_by(cell_type, condition, pathway) %>%
      summarise(n = n(), mean = mean(score), sd = sd(score), median = median(score), .groups = "drop")
    cohen_d <- function(x, y) { nx <- length(x); ny <- length(y)
      sp <- sqrt(((nx - 1) * var(x) + (ny - 1) * var(y)) / (nx + ny - 2)); (mean(x) - mean(y)) / sp }
    uc_effect <- uc_long %>% group_by(cell_type, pathway) %>%
      summarise(
        d_WT_injury = cohen_d(score[condition == "WT D3"], score[condition == "WT Sham"]),
        d_ecEXT1_injury = cohen_d(score[condition == "ecEXT1 D3"], score[condition == "ecEXT1 Sham"]),
        delta_mean_WT = mean(score[condition == "WT D3"]) - mean(score[condition == "WT Sham"]),
        delta_mean_ecEXT1 = mean(score[condition == "ecEXT1 D3"]) - mean(score[condition == "ecEXT1 Sham"]),
        .groups = "drop") %>%
      mutate(d_difference_ecEXT1_minus_WT = d_ecEXT1_injury - d_WT_injury,
             pathway_label = hallmark_label(pathway))
    write.csv(uc_summary, file.path(UCELL_DIR, "UCell_Hallmark_summary_by_unit_condition.csv"), row.names = FALSE)
    write.csv(uc_effect, file.path(UCELL_DIR, "UCell_Hallmark_injury_effect_sizes.csv"), row.names = FALSE)

    RES <- list(cell_numbers = cell_numbers, pseudobulk = pseudobulk, ranks = ranks_all,
                genesets = GENESETS, gsea = gsea_all, ucell_long = uc_long,
                ucell_summary = uc_summary, ucell_effect = uc_effect)
    saveRDS(RES, CACHE_FILE)
    rm(counts, sub_counts); invisible(gc())
  }

  # ==========================================================
  # 6. FIGURES
  # ==========================================================

  gsea <- RES$gsea
  units_present <- intersect(UNIT_ORDER, unique(gsea$cell_type))
  gsea$cell_type <- factor(gsea$cell_type, levels = units_present)
  gsea$contrast <- factor(gsea$contrast, levels = CONTRASTS)
  unit_display <- setNames(ifelse(units_present %in% LOW_N_UNITS,
                                  paste0(units_present, "†"), units_present), units_present)
  # two-line variant for narrow facet strips
  unit_display2 <- setNames(sub("Endothelial cells", "Endothelial\ncells", unit_display), units_present)

  NES_COL <- circlize::colorRamp2(c(-3, -1.5, 0, 1.5, 3),
                                  c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"))
  # keep a null device current so grob sizing never opens a stray Rplots.pdf
  if (!interactive()) { grDevices::pdf(NULL); on.exit(try(dev.off(), silent = TRUE), add = TRUE) }
  message("\nMaking figures ...")

  # ----------------------------------------------------------
  # FIGURE 1: Hallmark landscape heatmap (NES, 5 cell types x 3 contrasts)
  # ----------------------------------------------------------
  hm <- gsea %>% filter(library == "Hallmark")
  hm_sig_paths <- hm %>% filter(padj < PADJ_CUT) %>% pull(pathway) %>% unique()
  hm_paths <- names(HALLMARK_LABELS)[names(HALLMARK_LABELS) %in% hm_sig_paths]
  col_keys <- expand.grid(cell_type = units_present, contrast = CONTRASTS, stringsAsFactors = FALSE)
  col_keys <- col_keys[order(match(col_keys$contrast, CONTRASTS), match(col_keys$cell_type, units_present)), ]
  col_ids <- paste(col_keys$cell_type, col_keys$contrast, sep = "|")
  nes_mat <- matrix(NA_real_, nrow = length(hm_paths), ncol = length(col_ids), dimnames = list(hm_paths, col_ids))
  padj_mat <- nes_mat
  for (i in seq_len(nrow(hm))) {
    key <- paste(hm$cell_type[i], hm$contrast[i], sep = "|")
    if (hm$pathway[i] %in% hm_paths && key %in% col_ids) {
      nes_mat[hm$pathway[i], key] <- hm$NES[i]; padj_mat[hm$pathway[i], key] <- hm$padj[i]
    }
  }
  row_cat <- factor(HALLMARK_CATEGORY[hm_paths], levels = CATEGORY_ORDER)
  CONTRAST_TITLES <- c("WT" = "WT injury\n(TBI D3 vs sham)",
                       "ecEXT1" = "ecEXT1 injury\n(TBI D3 vs sham)",
                       "Delta" = "Δ genotype\n(ecEXT1 − WT)")
  col_split <- factor(CONTRAST_TITLES[col_keys$contrast], levels = CONTRAST_TITLES)
  top_anno <- HeatmapAnnotation(
    `Cell type` = factor(col_keys$cell_type, levels = units_present),
    col = list(`Cell type` = UNIT_COLS[units_present]),
    show_annotation_name = FALSE, simple_anno_size = unit(2.5, "mm"),
    annotation_legend_param = list(`Cell type` = list(title_gp = gpar(fontsize = 7, fontface = "bold"),
                                                       labels_gp = gpar(fontsize = 6.5), grid_height = unit(3, "mm"))))
  left_anno <- rowAnnotation(
    Category = row_cat, col = list(Category = CATEGORY_COLS),
    show_annotation_name = FALSE, simple_anno_size = unit(2, "mm"),
    annotation_legend_param = list(Category = list(title_gp = gpar(fontsize = 7, fontface = "bold"),
                                                   labels_gp = gpar(fontsize = 6.5), grid_height = unit(3, "mm"))))
  ht1 <- Heatmap(
    nes_mat, name = "NES", col = NES_COL, na_col = "grey92",
    cluster_rows = TRUE, cluster_row_slices = FALSE, show_row_dend = FALSE,
    cluster_columns = FALSE,
    row_split = row_cat, row_title_rot = 0, row_title_gp = gpar(fontsize = 6.5, fontface = "bold"),
    row_gap = unit(1.2, "mm"),
    column_split = col_split, column_title_gp = gpar(fontsize = 7, fontface = "bold"),
    column_gap = unit(2.5, "mm"),
    row_labels = hallmark_label(hm_paths), row_names_gp = gpar(fontsize = 6.5),
    row_names_side = "right",
    column_labels = unit_display[col_keys$cell_type], column_names_gp = gpar(fontsize = 6.5),
    column_names_rot = 45,
    top_annotation = top_anno, left_annotation = left_anno,
    rect_gp = gpar(col = "white", lwd = 0.6),
    width = unit(ncol(nes_mat) * 5.2, "mm"), height = unit(nrow(nes_mat) * 3.4, "mm"),
    cell_fun = function(j, i, x, y, w, h, fill) {
      s <- sig_stars(padj_mat[i, j])
      if (s != "") grid.text(s, x, y - unit(0.35, "mm"), gp = gpar(fontsize = 6, col = "black"))
    },
    heatmap_legend_param = list(title = "NES", at = c(-3, -1.5, 0, 1.5, 3),
                                title_gp = gpar(fontsize = 7, fontface = "bold"),
                                labels_gp = gpar(fontsize = 6.5), legend_height = unit(2.2, "cm"),
                                grid_width = unit(3, "mm")))
  fig1_h <- max(120, nrow(nes_mat) * 3.4 + 50)
  save_fig(ht1, "Figure1_Hallmark_NES_landscape_5CellTypes", width_mm = 185, height_mm = fig1_h, is_heatmap = TRUE)

  # ----------------------------------------------------------
  # FIGURE 2: Injury response per cell type - WT vs ecEXT1 dumbbell (Hallmark)
  # ----------------------------------------------------------
  # shared, symmetric NES axis across panels
  nes_lim <- ceiling(max(abs(hm$NES[hm$contrast != "Delta"]), na.rm = TRUE) * 10) / 10 + 0.2
  nes_breaks <- seq(-3, 3, 1)

  # assemble 5 panels + collected legend in the 6th slot (2 columns)
  assemble_5 <- function(plots, legend_pos = "left") {
    Reduce(`+`, plots) + guide_area() +
      plot_layout(ncol = 2, guides = "collect") +
      plot_annotation(tag_levels = "A") &
      theme(plot.tag = element_text(size = 10, face = "bold"),
            legend.position = legend_pos, legend.box = "vertical",
            legend.justification = c(0, 0.5), legend.spacing.y = unit(2, "mm"))
  }

  make_dumbbell <- function(u, n_top = 14, pad_to = 8) {
    d <- hm %>% filter(cell_type == u, contrast %in% c("WT", "ecEXT1")) %>%
      select(pathway, contrast, NES, padj)
    summ <- d %>% group_by(pathway) %>%
      summarise(any_sig = any(padj < PADJ_CUT, na.rm = TRUE), max_abs = max(abs(NES)), .groups = "drop") %>%
      arrange(desc(any_sig), desc(max_abs))
    cand <- summ %>% filter(any_sig) %>% slice_head(n = n_top) %>% pull(pathway)
    # sparse panels (e.g. pericytes): pad with the strongest non-significant sets (open symbols)
    if (length(cand) < pad_to) cand <- summ %>% slice_head(n = pad_to) %>% pull(pathway)
    if (length(cand) == 0) return(NULL)
    d <- d %>% filter(pathway %in% cand) %>%
      mutate(sig = factor(ifelse(!is.na(padj) & padj < PADJ_CUT, "padj < 0.05", "n.s."), levels = SIG_LEVELS))
    wide <- d %>% select(pathway, contrast, NES) %>% pivot_wider(names_from = contrast, values_from = NES)
    ord <- wide$pathway[order(wide$WT)]
    d$label <- factor(hallmark_label(d$pathway), levels = hallmark_label(ord))
    wide$label <- factor(hallmark_label(wide$pathway), levels = hallmark_label(ord))
    d$contrast <- factor(d$contrast, levels = c("WT", "ecEXT1"))
    ggplot() +
      geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey55") +
      geom_segment(data = wide, aes(x = WT, xend = ecEXT1, y = label, yend = label),
                   colour = "grey60", linewidth = 0.5) +
      geom_point(data = d, aes(x = NES, y = label, fill = contrast, shape = sig),
                 size = 2.1, stroke = 0.5, colour = "black", show.legend = TRUE) +
      scale_fill_manual(values = c(WT = CONTRAST_COLS[["WT"]], ecEXT1 = CONTRAST_COLS[["ecEXT1"]]),
                        breaks = c("WT", "ecEXT1"), name = "Genotype (TBI D3 vs sham)",
                        guide = guide_legend(override.aes = list(shape = 21), order = 1)) +
      scale_shape_manual(values = c("padj < 0.05" = 21, "n.s." = 1), drop = FALSE, name = "GSEA significance",
                         guide = guide_legend(override.aes = list(fill = "grey45"), order = 2)) +
      scale_x_continuous(limits = c(-nes_lim, nes_lim), breaks = nes_breaks) +
      labs(x = "NES (TBI D3 vs sham)", y = NULL, title = unit_display[[u]]) +
      theme_pub() +
      theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
            plot.title = element_text(colour = UNIT_COLS[[u]]))
  }
  p2 <- lapply(units_present, make_dumbbell); names(p2) <- units_present
  p2 <- p2[!sapply(p2, is.null)]
  fig2 <- assemble_5(p2)
  save_fig(fig2, "Figure2_Hallmark_injury_response_WT_vs_ecEXT1_per_CellType", width_mm = 180, height_mm = 200)

  # ----------------------------------------------------------
  # FIGURE 3: Genotype-dependent injury response (Delta) per cell type
  # ----------------------------------------------------------
  delta_lim <- ceiling(max(abs(hm$NES[hm$contrast == "Delta"]), na.rm = TRUE) * 10) / 10 + 0.5
  make_delta_bar <- function(u, n_each = 8) {
    d <- hm %>% filter(cell_type == u, contrast == "Delta")
    pos <- d %>% filter(NES > 0) %>% arrange(desc(NES)) %>% slice_head(n = n_each)
    neg <- d %>% filter(NES < 0) %>% arrange(NES) %>% slice_head(n = n_each)
    d <- bind_rows(pos, neg)
    if (nrow(d) == 0) return(NULL)
    d$label <- factor(hallmark_label(d$pathway), levels = hallmark_label(d$pathway[order(d$NES)]))
    d$dir <- factor(ifelse(d$NES > 0, "Enhanced in ecEXT1", "Attenuated in ecEXT1"),
                    levels = c("Enhanced in ecEXT1", "Attenuated in ecEXT1"))
    d$sig <- factor(ifelse(!is.na(d$padj) & d$padj < PADJ_CUT, "padj < 0.05", "n.s."), levels = SIG_LEVELS)
    d$stars <- sig_stars(d$padj)
    d$hjust <- ifelse(d$NES > 0, -0.15, 1.15)
    ggplot(d, aes(x = NES, y = label)) +
      geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
      geom_col(aes(fill = dir, alpha = sig), width = 0.72, colour = NA, show.legend = TRUE) +
      geom_text(aes(label = stars, hjust = hjust), size = 2.2, vjust = 0.75) +
      scale_fill_manual(values = c("Enhanced in ecEXT1" = "#CB181D", "Attenuated in ecEXT1" = "#2171B5"),
                        drop = FALSE, name = "Injury response relative to WT",
                        guide = guide_legend(order = 1)) +
      scale_alpha_manual(values = c("padj < 0.05" = 1, "n.s." = 0.35), drop = FALSE, name = "GSEA significance",
                         guide = guide_legend(override.aes = list(fill = "grey30"), order = 2)) +
      scale_x_continuous(limits = c(-delta_lim, delta_lim), breaks = nes_breaks) +
      labs(x = "Δ NES (ecEXT1 − WT)", y = NULL, title = unit_display[[u]]) +
      theme_pub() +
      theme(plot.title = element_text(colour = UNIT_COLS[[u]]))
  }
  p3 <- lapply(units_present, make_delta_bar); names(p3) <- units_present
  p3 <- p3[!sapply(p3, is.null)]
  fig3 <- assemble_5(p3)
  save_fig(fig3, "Figure3_Genotype_dependent_injury_response_Delta_Hallmark", width_mm = 180, height_mm = 200)

  # ----------------------------------------------------------
  # FIGURE 4 / S2: Reactome and KEGG dot plots per cell type
  # ----------------------------------------------------------
  make_dotplot <- function(u, lib, n_each = 6, n_max = 16, pad_to = 8) {
    d <- gsea %>% filter(cell_type == u, library == lib) %>% filter(!is.na(NES))
    cand_df <- bind_rows(
      d %>% filter(contrast == "WT", padj < PADJ_CUT, NES > 0) %>% arrange(desc(NES)) %>% slice_head(n = n_each),
      d %>% filter(contrast == "WT", padj < PADJ_CUT, NES < 0) %>% arrange(NES) %>% slice_head(n = n_each),
      d %>% filter(contrast == "ecEXT1", padj < PADJ_CUT, NES > 0) %>% arrange(desc(NES)) %>% slice_head(n = n_each),
      d %>% filter(contrast == "ecEXT1", padj < PADJ_CUT, NES < 0) %>% arrange(NES) %>% slice_head(n = n_each))
    cand <- if (nrow(cand_df) > 0) {
      cand_df %>% group_by(pathway) %>% summarise(m = max(abs(NES)), .groups = "drop") %>%
        arrange(desc(m)) %>% slice_head(n = n_max) %>% pull(pathway)
    } else character(0)
    # sparse panels: pad with the strongest non-significant injury-contrast sets (grey outline)
    if (length(cand) < pad_to) {
      extra <- d %>% filter(contrast %in% c("WT", "ecEXT1"), !pathway %in% cand) %>%
        group_by(pathway) %>% summarise(m = max(abs(NES)), .groups = "drop") %>%
        arrange(desc(m)) %>% slice_head(n = pad_to - length(cand)) %>% pull(pathway)
      cand <- c(cand, extra)
    }
    if (length(cand) == 0) return(NULL)
    d <- d %>% filter(pathway %in% cand) %>%
      mutate(sig = factor(ifelse(!is.na(padj) & padj < PADJ_CUT, "padj < 0.05", "n.s."), levels = SIG_LEVELS),
             neglog = pmin(-log10(padj), 6))
    ord <- d %>% filter(contrast == "WT") %>% arrange(NES) %>% pull(pathway)
    ord <- c(ord, setdiff(cand, ord))
    lab_map <- setNames(make.unique(pretty_pathway(ord, 40), sep = " "), ord)
    d$label <- factor(lab_map[d$pathway], levels = lab_map[ord])
    d$contrast_lab <- factor(c(WT = "WT", ecEXT1 = "ecEXT1", Delta = "Δ")[as.character(d$contrast)],
                             levels = c("WT", "ecEXT1", "Δ"))
    ggplot(d, aes(x = contrast_lab, y = label)) +
      geom_point(aes(size = neglog, fill = NES, colour = sig), shape = 21, stroke = 0.45, show.legend = TRUE) +
      scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
                           limits = c(-3, 3), oob = squish, name = "NES",
                           guide = guide_colourbar(order = 1, barheight = unit(2.2, "cm"), barwidth = unit(3, "mm"))) +
      scale_colour_manual(values = c("padj < 0.05" = "black", "n.s." = "grey70"), drop = FALSE, name = "Outline",
                          guide = guide_legend(override.aes = list(size = 2.6, fill = "white"), order = 3)) +
      scale_size_continuous(range = c(0.8, 3.4), limits = c(0, 6), breaks = c(1, 2, 4, 6),
                            labels = c("1", "2", "4", "≥6"), name = "−log10 padj",
                            guide = guide_legend(order = 2)) +
      scale_x_discrete(expand = expansion(add = 0.6), drop = FALSE) +
      labs(x = NULL, y = NULL, title = unit_display[[u]]) +
      theme_pub() +
      theme(panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
            plot.title = element_text(colour = UNIT_COLS[[u]]),
            axis.text.x = element_text(size = 6.5), axis.text.y = element_text(size = 6.5))
  }
  for (lib in c("Reactome", "KEGG")) {
    pl <- lapply(units_present, make_dotplot, lib = lib); names(pl) <- units_present
    pl <- pl[!sapply(pl, is.null)]
    if (length(pl) == 0) next
    fig <- assemble_5(pl)
    nm <- if (lib == "Reactome") "Figure4_Reactome_pathways_per_CellType" else "FigureS2_KEGG_pathways_per_CellType"
    save_fig(fig, nm, width_mm = 180, height_mm = 225)
  }

  # ----------------------------------------------------------
  # FIGURE 5: Leading-edge genes of core shared Hallmark pathways
  # ----------------------------------------------------------
  core <- hm %>% filter(contrast %in% c("WT", "ecEXT1")) %>%
    group_by(pathway) %>%
    summarise(n_sig = sum(padj < PADJ_CUT, na.rm = TRUE), mean_abs = mean(abs(NES), na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(n_sig), desc(mean_abs)) %>% slice_head(n = 4) %>% pull(pathway)
  le_panels <- list()
  for (pw in core) {
    le <- hm %>% filter(pathway == pw, contrast %in% c("WT", "ecEXT1")) %>%
      select(cell_type, contrast, leadingEdge, padj)
    le_genes <- lapply(seq_len(nrow(le)), function(i) strsplit(le$leadingEdge[i], ";")[[1]])
    names(le_genes) <- paste(le$cell_type, le$contrast, sep = "|")
    gene_tab <- table(unlist(le_genes))
    lfc <- list()
    for (u in units_present) {
      pbu <- RES$pseudobulk[[u]]
      g <- names(gene_tab)
      lfc[[u]] <- data.frame(
        gene = g,
        cell_type = u,
        WT = pbu$WT_D3_vs_Sham_log2FC[match(g, pbu$gene)],
        ecEXT1 = pbu$ecEXT1_D3_vs_Sham_log2FC[match(g, pbu$gene)],
        stringsAsFactors = FALSE)
      # grey out genes that did not pass the robust ranking filter in this unit
      lfc[[u]]$WT[!g %in% names(RES$ranks[[u]][["WT"]])] <- NA
      lfc[[u]]$ecEXT1[!g %in% names(RES$ranks[[u]][["ecEXT1"]])] <- NA
    }
    lfc <- bind_rows(lfc) %>% pivot_longer(cols = c(WT, ecEXT1), names_to = "contrast", values_to = "log2FC")
    lfc$in_le <- mapply(function(g, u, c) g %in% (le_genes[[paste(u, c, sep = "|")]] %||% character(0)),
                        lfc$gene, lfc$cell_type, lfc$contrast)
    top_genes <- lfc %>% group_by(gene) %>%
      summarise(n_le = sum(in_le), mean_abs = mean(abs(log2FC), na.rm = TRUE), .groups = "drop") %>%
      arrange(desc(n_le), desc(mean_abs)) %>% slice_head(n = 22) %>% pull(gene)
    lfc <- lfc %>% filter(gene %in% top_genes)
    gene_ord <- lfc %>% group_by(gene) %>% summarise(m = mean(log2FC, na.rm = TRUE), .groups = "drop") %>%
      arrange(m) %>% pull(gene)
    lfc$gene <- factor(lfc$gene, levels = gene_ord)
    lfc$cell_type <- factor(lfc$cell_type, levels = units_present)
    lfc$contrast <- factor(lfc$contrast, levels = c("WT", "ecEXT1"))
    le_panels[[pw]] <- ggplot(lfc, aes(x = contrast, y = gene)) +
      geom_tile(aes(fill = log2FC), colour = "white", linewidth = 0.4) +
      geom_tile(data = lfc %>% filter(in_le), fill = NA, colour = "black", linewidth = 0.45) +
      facet_grid(. ~ cell_type, labeller = labeller(cell_type = function(x) unit_display2[x])) +
      scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
                           limits = c(-3, 3), oob = squish, na.value = "grey90",
                           name = "log2FC\n(TBI D3 vs sham)") +
      scale_x_discrete(labels = c("WT", "ecEXT1")) +
      labs(x = NULL, y = NULL, title = hallmark_label(pw)) +
      theme_pub() +
      theme(axis.text.y = element_text(face = "italic", size = 6.2),
            axis.text.x = element_text(size = 6.2, angle = 45, hjust = 1),
            axis.line = element_blank(), axis.ticks = element_blank(),
            strip.text = element_text(size = 6.3), strip.clip = "off",
            panel.spacing.x = unit(1.2, "mm"),
            legend.position = "right")
  }
  fig5 <- wrap_plots(le_panels, ncol = 2, guides = "collect") +
    plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(size = 10, face = "bold"),
                                              legend.position = "right")
  save_fig(fig5, "Figure5_LeadingEdge_genes_core_Hallmark_pathways", width_mm = 180, height_mm = 175)

  # ----------------------------------------------------------
  # FIGURE 6: GSEA running-sum curves (top pathway per cell type, WT vs ecEXT1)
  # ----------------------------------------------------------
  make_curve <- function(u) {
    d <- hm %>% filter(cell_type == u, contrast %in% c("WT", "ecEXT1"), padj < PADJ_CUT)
    if (nrow(d) == 0) return(NULL)
    pw <- d %>% group_by(pathway) %>% summarise(m = mean(abs(NES), na.rm = TRUE), n = n(), .groups = "drop") %>%
      arrange(desc(n), desc(m)) %>% slice_head(n = 1) %>% pull(pathway)
    curves <- list(); ticks <- list(); ann <- list()
    for (ctr in c("WT", "ecEXT1")) {
      rk <- RES$ranks[[u]][[ctr]]
      pd <- fgsea::plotEnrichmentData(pathway = RES$genesets$Hallmark[[pw]], stats = rk)
      cv <- as.data.frame(pd$curve); cv$contrast <- ctr; cv$rank_frac <- cv$rank / length(rk)
      tk <- as.data.frame(pd$ticks); tk$contrast <- ctr; tk$rank_frac <- tk$rank / length(rk)
      curves[[ctr]] <- cv; ticks[[ctr]] <- tk
      st <- hm %>% filter(cell_type == u, contrast == ctr, pathway == pw)
      ann[[ctr]] <- data.frame(contrast = ctr, NES = st$NES, padj = st$padj)
    }
    curves <- bind_rows(curves); ticks <- bind_rows(ticks); ann <- bind_rows(ann)
    curves$contrast <- factor(curves$contrast, levels = c("WT", "ecEXT1"))
    ticks$contrast <- factor(ticks$contrast, levels = c("WT", "ecEXT1"))
    ticks$y0 <- ifelse(ticks$contrast == "WT", -0.06, -0.14); ticks$y1 <- ticks$y0 - 0.07
    ymin <- min(curves$ES)
    fmt_p <- function(p) ifelse(p < 1e-3, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))
    ann_txt <- paste0(ann$contrast, ": NES ", sprintf("%.2f", ann$NES), ", padj ", fmt_p(ann$padj))
    ggplot() +
      geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
      geom_line(data = curves, aes(x = rank_frac, y = ES, colour = contrast), linewidth = 0.7) +
      geom_segment(data = ticks, aes(x = rank_frac, xend = rank_frac, y = y0 + min(ymin, 0), yend = y1 + min(ymin, 0),
                                     colour = contrast), linewidth = 0.25, alpha = 0.7) +
      scale_colour_manual(values = c(WT = CONTRAST_COLS[["WT"]], ecEXT1 = CONTRAST_COLS[["ecEXT1"]]),
                          breaks = c("WT", "ecEXT1"), name = "Genotype (TBI D3 vs sham)") +
      scale_x_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = 0.01)) +
      labs(x = "Gene rank (TBI D3 vs sham log2FC, decreasing)", y = "Running enrichment score",
           title = unit_display[[u]],
           subtitle = paste0(hallmark_label(pw), "\n", paste(ann_txt, collapse = "\n"))) +
      theme_pub() +
      theme(plot.title = element_text(colour = UNIT_COLS[[u]]),
            plot.subtitle = element_text(colour = "black", face = "plain", size = 6.5, lineheight = 1.15))
  }
  p6 <- lapply(units_present, make_curve); names(p6) <- units_present
  p6 <- p6[!sapply(p6, is.null)]
  fig6 <- assemble_5(p6)
  save_fig(fig6, "Figure6_GSEA_enrichment_curves_top_pathway_per_CellType", width_mm = 180, height_mm = 190)

  # ----------------------------------------------------------
  # FIGURE 7: UCell per-cell Hallmark scores (single-cell level, 4 conditions)
  # ----------------------------------------------------------
  ucl <- RES$ucell_long
  uc_paths <- hm %>% filter(contrast %in% c("WT", "ecEXT1")) %>%
    group_by(pathway) %>% summarise(n_sig = sum(padj < PADJ_CUT, na.rm = TRUE), m = mean(abs(NES), na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(n_sig), desc(m)) %>% slice_head(n = 6) %>% pull(pathway)
  ucl <- ucl %>% filter(pathway %in% uc_paths, cell_type %in% units_present)
  ucl$pathway_lab <- factor(hallmark_label(ucl$pathway), levels = hallmark_label(uc_paths))
  ucl$cell_type <- factor(ucl$cell_type, levels = units_present)
  ucl$cond_lab <- factor(COND_LABELS[ucl$condition], levels = COND_LABELS)
  med <- ucl %>% group_by(pathway_lab, cell_type, cond_lab) %>% summarise(m = median(score), .groups = "drop")
  fig7 <- ggplot(ucl, aes(x = cond_lab, y = score, fill = cond_lab)) +
    geom_violin(colour = NA, scale = "width", width = 0.85, alpha = 0.85, trim = TRUE) +
    geom_boxplot(width = 0.18, outlier.shape = NA, fill = "white", colour = "black", linewidth = 0.3) +
    facet_grid(pathway_lab ~ cell_type, scales = "free_y",
               labeller = labeller(cell_type = function(x) unit_display[x],
                                   pathway_lab = label_wrap_gen(18))) +
    scale_fill_manual(values = COND_COLS, name = NULL) +
    labs(x = NULL, y = "UCell score (per cell)") +
    theme_pub(7) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          legend.position = "bottom", legend.direction = "horizontal",
          strip.text.y = element_text(angle = 0, hjust = 0, size = 6.5),
          panel.spacing = unit(1.2, "mm"),
          panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3)) +
    guides(fill = guide_legend(nrow = 1, override.aes = list(alpha = 1)))
  save_fig(fig7, "Figure7_UCell_singlecell_Hallmark_scores_by_condition", width_mm = 180, height_mm = 165)

  # ----------------------------------------------------------
  # FIGURE S1: Concordance pseudobulk GSEA (NES) vs single-cell UCell effect size
  # ----------------------------------------------------------
  conc <- hm %>% filter(contrast %in% c("WT", "ecEXT1")) %>%
    select(cell_type, contrast, pathway, NES, padj) %>%
    left_join(RES$ucell_effect %>%
                pivot_longer(cols = c(d_WT_injury, d_ecEXT1_injury), names_to = "contrast", values_to = "cohen_d") %>%
                mutate(contrast = ifelse(contrast == "d_WT_injury", "WT", "ecEXT1")) %>%
                select(cell_type, contrast, pathway, cohen_d),
              by = c("cell_type", "contrast", "pathway"))
  conc <- conc %>% filter(!is.na(NES), !is.na(cohen_d))
  conc$cell_type <- factor(conc$cell_type, levels = units_present)
  conc$sig <- !is.na(conc$padj) & conc$padj < PADJ_CUT
  cors <- conc %>% group_by(cell_type, contrast) %>%
    summarise(r = cor(NES, cohen_d, method = "spearman", use = "complete.obs"), .groups = "drop") %>%
    mutate(lab = paste0("ρ = ", sprintf("%.2f", r)))
  conc$contrast_lab <- factor(ifelse(conc$contrast == "WT", "WT: TBI D3 vs sham", "ecEXT1: TBI D3 vs sham"),
                              levels = c("WT: TBI D3 vs sham", "ecEXT1: TBI D3 vs sham"))
  cors$contrast_lab <- factor(ifelse(cors$contrast == "WT", "WT: TBI D3 vs sham", "ecEXT1: TBI D3 vs sham"),
                              levels = levels(conc$contrast_lab))
  figS1 <- ggplot(conc, aes(x = NES, y = cohen_d)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
    geom_point(aes(fill = cell_type, shape = sig), size = 1.7, stroke = 0.35, colour = "black", alpha = 0.9) +
    geom_text(data = cors, aes(label = lab), x = -Inf, y = Inf, hjust = -0.15, vjust = 1.4,
              size = 2.3, family = "Helvetica", inherit.aes = FALSE) +
    facet_grid(contrast_lab ~ cell_type, labeller = labeller(cell_type = function(x) unit_display[x])) +
    scale_fill_manual(values = UNIT_COLS, guide = "none") +
    scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 1), labels = c("padj < 0.05", "n.s."),
                       breaks = c(TRUE, FALSE), name = "Pseudobulk GSEA",
                       guide = guide_legend(override.aes = list(fill = "grey45", size = 2.2))) +
    labs(x = "Pseudobulk GSEA NES", y = "Single-cell UCell effect size (Cohen's d, TBI D3 vs sham)") +
    theme_pub() + theme(legend.position = "bottom", panel.spacing = unit(1.5, "mm"))
  save_fig(figS1, "FigureS1_Concordance_pseudobulkGSEA_vs_UCell", width_mm = 180, height_mm = 95)

  # ----------------------------------------------------------
  # FIGURE S3: Vascular / microglial subtype-level Hallmark NES (composition check)
  # ----------------------------------------------------------
  sub_dir <- file.path(BASE_DIR, "FINAL_Analysis", "Robust_Pathway_Analysis", "Hallmark")
  sub_units <- c("Arterial EC" = "Arterial_EC", "Arteriolar EC" = "Arteriolar_EC", "Capillary EC" = "Capillary_EC",
                 "Capillary-Venous EC" = "Capillary_Venous_EC", "Venous EC" = "Venous_EC",
                 "Inflammatory Venular EC" = "Inflammatory_Venular_EC", "Stress-responsive EC" = "Stress_responsive_EC",
                 "Homeostatic microglia" = "Homeostatic_Cst3_Sparc_Microglia",
                 "Ccl4+ activated microglia" = "Ccl4_Activated_Microglia",
                 "IEG/stress microglia" = "IEG_Stress_response_Microglia",
                 "Astrocytes Npas3/Gpc5" = "Astrocytes_Npas3_Gpc5", "Contractile VSMC" = "Contractile_VSMC")
  sub_files <- expand.grid(unit = names(sub_units), contrast = CONTRASTS, stringsAsFactors = FALSE)
  sub_files$file <- file.path(sub_dir, paste0(sub_units[sub_files$unit], "_", sub_files$contrast, "_HALLMARK.csv"))
  sub_files <- sub_files[file.exists(sub_files$file), ]
  if (nrow(sub_files) > 0) {
    sub_res <- bind_rows(lapply(seq_len(nrow(sub_files)), function(i) {
      x <- read.csv(sub_files$file[i], stringsAsFactors = FALSE)
      data.frame(unit = sub_files$unit[i], contrast = sub_files$contrast[i], pathway = x$pathway,
                 NES = x$NES, padj = x$fgsea_rank_padj, stringsAsFactors = FALSE)
    }))
    sub_units_present <- names(sub_units)[names(sub_units) %in% unique(sub_res$unit)]
    sub_group <- ifelse(grepl("EC$|VSMC$", sub_units_present), "Vascular",
                        ifelse(grepl("microglia", sub_units_present), "Microglia", "Astrocyte"))
    s_paths <- hm_paths
    sk <- expand.grid(unit = sub_units_present, contrast = CONTRASTS, stringsAsFactors = FALSE)
    sk <- sk[order(match(sk$contrast, CONTRASTS), match(sk$unit, sub_units_present)), ]
    s_ids <- paste(sk$unit, sk$contrast, sep = "|")
    s_nes <- matrix(NA_real_, length(s_paths), length(s_ids), dimnames = list(s_paths, s_ids)); s_padj <- s_nes
    for (i in seq_len(nrow(sub_res))) {
      key <- paste(sub_res$unit[i], sub_res$contrast[i], sep = "|")
      if (sub_res$pathway[i] %in% s_paths && key %in% s_ids) {
        s_nes[sub_res$pathway[i], key] <- sub_res$NES[i]; s_padj[sub_res$pathway[i], key] <- sub_res$padj[i] }
    }
    grp_cols <- c("Vascular" = "#D55E00", "Microglia" = "#CC79A7", "Astrocyte" = "#009E73")
    htS3 <- Heatmap(
      s_nes, name = "NES", col = NES_COL, na_col = "grey92",
      cluster_rows = TRUE, cluster_row_slices = FALSE, show_row_dend = FALSE, cluster_columns = FALSE,
      row_split = factor(HALLMARK_CATEGORY[s_paths], levels = CATEGORY_ORDER), row_title_rot = 0,
      row_title_gp = gpar(fontsize = 6.5, fontface = "bold"), row_gap = unit(1.2, "mm"),
      column_split = factor(CONTRAST_LABELS[sk$contrast], levels = CONTRAST_LABELS),
      column_title_gp = gpar(fontsize = 7, fontface = "bold"), column_gap = unit(2, "mm"),
      row_labels = hallmark_label(s_paths), row_names_gp = gpar(fontsize = 6.2),
      column_labels = sk$unit, column_names_gp = gpar(fontsize = 6), column_names_rot = 60,
      top_annotation = HeatmapAnnotation(Lineage = sub_group[match(sk$unit, sub_units_present)],
                                         col = list(Lineage = grp_cols), show_annotation_name = FALSE,
                                         simple_anno_size = unit(2.5, "mm"),
                                         annotation_legend_param = list(Lineage = list(title_gp = gpar(fontsize = 7, fontface = "bold"),
                                                                                       labels_gp = gpar(fontsize = 6.5)))),
      rect_gp = gpar(col = "white", lwd = 0.5),
      width = unit(ncol(s_nes) * 3.4, "mm"), height = unit(nrow(s_nes) * 3.2, "mm"),
      cell_fun = function(j, i, x, y, w, h, fill) {
        s <- sig_stars(s_padj[i, j]); if (s != "") grid.text(s, x, y - unit(0.3, "mm"), gp = gpar(fontsize = 5))
      },
      heatmap_legend_param = list(title = "NES", at = c(-3, -1.5, 0, 1.5, 3), title_gp = gpar(fontsize = 7, fontface = "bold"),
                                  labels_gp = gpar(fontsize = 6.5), legend_height = unit(2.2, "cm"), grid_width = unit(3, "mm")))
    save_fig(htS3, "FigureS3_Subtype_level_Hallmark_NES_vascular_microglia", width_mm = 200,
             height_mm = max(130, nrow(s_nes) * 3.2 + 70), is_heatmap = TRUE)
  }

  # ==========================================================
  # 7. SUPPLEMENTARY EXCEL WORKBOOK
  # ==========================================================

  message("Writing supplementary workbook ...")
  wb <- createWorkbook()
  hs <- createStyle(fontName = "Arial", fontSize = 10, textDecoration = "bold", fgFill = "#DDEBF7", border = "bottom")
  add_sheet <- function(name, df, widths = NULL) {
    addWorksheet(wb, name)
    writeData(wb, name, df, headerStyle = hs, withFilter = TRUE)
    freezePane(wb, name, firstRow = TRUE)
    if (is.null(widths)) widths <- pmin(pmax(nchar(colnames(df)) + 2, 10), 40)
    setColWidths(wb, name, cols = seq_along(df), widths = widths)
  }
  readme_df <- data.frame(Item = c(
    "Dataset", "Design", "Cell types", "Pseudobulk", "Ranking filters", "GSEA",
    "Contrasts", "Delta interpretation", "UCell", "Effect size", "Pericytes",
    "STATISTICAL CAVEAT", "Significance marks"),
    Description = c(
      "Mouse brain scRNA-seq (10x), SoupX-corrected, scDblFinder-filtered, frozen annotation (36,682 included cells).",
      "2 genotypes (WT, ecEXT1) x 2 conditions (sham, TBI day 3); one 10x capture per condition.",
      "Endothelial cells, Pericytes, Astrocytes, Microglia, Neurons (inhibitory) from final_cell_type / final_cell_subtype.",
      "Raw UMI counts summed per cell type x condition -> CPM -> log2FC = log2((CPM_D3+0.5)/(CPM_sham+0.5)).",
      "Non-mitochondrial/ribosomal/haemoglobin/Gm genes; total pseudobulk counts >= 50 (>= 100 for Delta); mean CPM >= 2.",
      "fgsea multilevel (minSize 10, maxSize 500, eps 0, nPermSimple 10000 Hallmark / 2000 Reactome, KEGG; gene sets whose P value could not be estimated were re-run with 100,000 permutations, flagged p_reestimated = TRUE); MSigDB v2025.1 mouse orthologs.",
      "WT = WT TBI D3 vs WT sham; ecEXT1 = ecEXT1 TBI D3 vs ecEXT1 sham; Delta = ecEXT1 log2FC minus WT log2FC (per gene).",
      "Delta NES > 0: pathway induction relatively enhanced in ecEXT1; Delta NES < 0: relatively attenuated in ecEXT1 (or enhanced in WT).",
      "Per-cell Hallmark gene-set scores (UCell, maxRank 1500) on raw counts of the same cells; composition-independent orthogonal check.",
      "Cohen's d of UCell score, TBI D3 vs sham within each genotype. No cell-level P values are reported (cells are not replicates).",
      "24-76 cells per condition (below the 50-cell threshold used elsewhere); analysed with >= 20-cell threshold and flagged (dagger) - interpret cautiously.",
      "fgsea P/padj are gene-set permutation statistics on a single pseudobulk ranking. They do NOT reflect biological-replicate variability. All findings are descriptive / hypothesis-generating.",
      "* padj < 0.05; ** padj < 0.01; *** padj < 0.001 (BH-adjusted within each library x cell type x contrast)."))
  add_sheet("README", readme_df, widths = c(22, 120))
  add_sheet("Table S1 Cell numbers", RES$cell_numbers)
  gs_out <- gsea %>% mutate(cell_type = as.character(cell_type), contrast = as.character(contrast)) %>%
    select(library, cell_type, contrast, pathway, pathway_label, NES, ES, pval, padj, size,
           n_ranked_genes, p_reestimated, low_cell_number_flag, leadingEdge) %>%
    arrange(library, cell_type, contrast, desc(abs(NES)))
  add_sheet("Table S2 Hallmark GSEA", gs_out %>% filter(library == "Hallmark"))
  add_sheet("Table S3 Reactome GSEA", gs_out %>% filter(library == "Reactome"))
  add_sheet("Table S4 KEGG GSEA", gs_out %>% filter(library == "KEGG"))
  add_sheet("Table S5 UCell effect sizes", RES$ucell_effect %>% select(cell_type, pathway, pathway_label, everything()))
  add_sheet("Table S6 UCell summary", RES$ucell_summary)
  saveWorkbook(wb, file.path(OUT_DIR, "Supplementary_Tables_Pathway_Alterations_5CellTypes.xlsx"), overwrite = TRUE)

  # ==========================================================
  # 8. LEGENDS, METHODS, README
  # ==========================================================

  core_labels <- hallmark_label(core)
  uc_labels <- hallmark_label(uc_paths)
  cell_tab <- RES$cell_numbers %>%
    mutate(condition = COND_LABELS[condition]) %>%
    select(cell_type, condition, n_cells) %>%
    pivot_wider(names_from = condition, values_from = n_cells) %>%
    mutate(cell_type = ifelse(cell_type %in% LOW_N_UNITS, paste0(cell_type, "†"), cell_type)) %>%
    rename(`Cell type` = cell_type) %>% as.data.frame()

  # ---- structured legend text (single source for .md and .docx) ----
  LEGENDS <- list(
    list(id = "Figure 1", title = "Hallmark pathway landscape across neurovascular-unit cell types after TBI.",
         body = paste0("Heat map of normalized enrichment scores (NES; fgsea on pseudobulk log2 fold-change rankings) for MSigDB Hallmark gene sets ",
           "in endothelial cells, pericytes, astrocytes, microglia and neurons. Columns are grouped by contrast: injury response in WT ",
           "(TBI day 3 vs sham), injury response in ecEXT1 (TBI day 3 vs sham), and the genotype-dependent difference in injury response ",
           "(Δ = ecEXT1 − WT per-gene log2FC ranking). Rows are grouped by Hallmark process category and clustered within category. ",
           "Only gene sets reaching padj < 0.05 in at least one cell type/contrast are shown (", nrow(nes_mat), " of 50). Grey, gene set not testable ",
           "(< 10 ranked genes). *padj < 0.05, **padj < 0.01, ***padj < 0.001 (Benjamini–Hochberg). One 10x capture per condition; ",
           "P values are gene-set permutation statistics and do not reflect biological-replicate variability. †Pericytes: 24–76 cells per condition; low confidence.")),
    list(id = "Figure 2", title = "Injury-induced Hallmark pathway changes in WT versus ecEXT1 mice, per cell type.",
         body = paste0("Dumbbell plots of the top Hallmark gene sets (ranked by maximum |NES|; padj < 0.05 in at least one genotype; up to 14 per panel) ",
           "for each cell type (A–E). Blue, WT TBI day 3 vs WT sham; red, ecEXT1 TBI day 3 vs ecEXT1 sham; grey segments connect the two genotypes. ",
           "Filled symbols, padj < 0.05; open symbols, not significant. Panels with fewer than eight significant gene sets are padded with the ",
           "strongest non-significant sets (open symbols) so that the absence of significant enrichment is visible.")),
    list(id = "Figure 3", title = "Genotype-dependent modulation of the injury response.",
         body = paste0("Top Hallmark gene sets (up to 8 positive and 8 negative) enriched in the Δ ranking (ecEXT1 injury log2FC minus WT injury log2FC) ",
           "for each cell type (A–E). Red, injury-induced changes relatively enhanced in ecEXT1; blue, relatively attenuated in ecEXT1 (i.e., stronger in WT). ",
           "Solid bars, padj < 0.05; transparent bars, not significant. Asterisks as in Figure 1.")),
    list(id = "Figure 4", title = "Reactome pathway alterations per cell type.",
         body = paste0("Dot plots of the top Reactome gene sets (up to 6 up- and 6 down-regulated per genotype at padj < 0.05, capped at 16 per panel; ",
           "panels with fewer than eight significant sets are padded with the strongest non-significant sets) for each cell type (A–E), ",
           "shown for the WT injury, ecEXT1 injury and Δ contrasts. Dot colour, NES; dot size, −log10 padj (capped at 6); ",
           "black outline, padj < 0.05; grey outline, not significant.")),
    list(id = "Figure 5", title = paste0("Leading-edge genes of core shared Hallmark pathways (", paste(core_labels, collapse = "; "), ")."),
         body = paste0("Pseudobulk log2 fold change (TBI day 3 vs sham) of the leading-edge genes (top 22 by recurrence across cell types and genotypes) ",
           "for each of the four Hallmark gene sets most consistently altered across cell types (A–D). Columns: WT and ecEXT1 within each cell type. ",
           "Black outline marks membership of the fgsea leading edge in that cell type/genotype. Grey, gene did not pass expression filters in that cell type.")),
    list(id = "Figure 6", title = "GSEA enrichment plots for the most consistently altered Hallmark pathway in each cell type.",
         body = paste0("Running enrichment score across the TBI day 3 vs sham log2FC-ranked gene list for WT (blue) and ecEXT1 (red) mice (A–E). ",
           "Tick marks below the curves show gene-set member positions. NES and padj are given in each panel.")),
    list(id = "Figure 7", title = paste0("Single-cell Hallmark pathway scores across conditions (", paste(uc_labels, collapse = "; "), ")."),
         body = paste0("UCell per-cell scores for the six Hallmark gene sets most consistently altered across cell types, shown by cell type (columns) and condition (colours). ",
           "Violins show the score distribution; boxes show median and interquartile range. This single-cell view is independent of pseudobulk ",
           "aggregation and of subtype composition shifts. No cell-level P values are shown because cells within one capture are not independent replicates; ",
           "effect sizes (Cohen’s d) are given in Supplementary Table S5.")),
    list(id = "Figure S1", title = "Concordance between pseudobulk GSEA and single-cell UCell effect sizes.",
         body = paste0("For every Hallmark gene set, cell type and genotype, the pseudobulk NES is plotted against the UCell effect size (Cohen’s d, TBI day 3 vs sham). ",
           "Filled symbols, padj < 0.05 (GSEA). ρ, Spearman correlation. High concordance indicates that pathway calls are not artefacts of pseudobulk aggregation.")),
    list(id = "Figure S2", title = "KEGG pathway alterations per cell type.",
         body = "As in Figure 4, using KEGG (legacy) gene sets."),
    list(id = "Figure S3", title = "Subtype-resolved Hallmark landscape for vascular and microglial lineages.",
         body = paste0("As in Figure 1, using the previously computed endothelial-subtype, mural and microglial-state pseudobulk rankings ",
           "(FINAL_Analysis/Robust_Pathway_Analysis). Because broad cell-type pseudobulk can be influenced by shifts in subtype composition ",
           "after injury, this panel shows which Figure 1 signals persist within individual subtypes."))
  )

  METHODS <- list(
    list(heading = "Cell-type-resolved pathway analysis", paragraphs = c(
      paste0("Pathway analysis was performed on the frozen, annotated single-cell object (36,682 quality-controlled cells; SoupX ambient-RNA correction, ",
             "scDblFinder doublet removal). Five neurovascular-unit populations were analysed: endothelial cells, pericytes, astrocytes, microglia and ",
             "(inhibitory) neurons. For each population and experimental condition (WT sham, WT TBI day 3, ecEXT1 sham, ecEXT1 TBI day 3), raw UMI counts ",
             "were summed across cells to form pseudobulk profiles, normalized to counts per million (CPM), and log2 fold changes were computed as ",
             "log2((CPM_TBI + 0.5)/(CPM_sham + 0.5)) within each genotype. A genotype-dependent injury-response score (Δ) was defined per gene as the ecEXT1 ",
             "log2FC minus the WT log2FC. Before ranking, mitochondrial, ribosomal, haemoglobin and predicted (Gm) genes were removed and genes were required ",
             "to have ≥ 50 total pseudobulk counts (≥ 100 for Δ) and mean CPM ≥ 2 in the contrasted conditions."),
      paste0("Gene-set enrichment analysis was performed with fgsea (multilevel algorithm; minSize 10, maxSize 500, eps 0; 10,000 simple permutations for ",
             "Hallmark and 2,000 for Reactome and KEGG) using MSigDB (v2025.1) Hallmark, Reactome and KEGG (legacy) collections mapped to mouse orthologs ",
             "with msigdbr. Gene sets for which fgsea could not estimate a P value at the default permutation number (unbalanced gene-level statistics) ",
             "were re-evaluated with 100,000 permutations. P values were adjusted by the Benjamini–Hochberg method within each collection, cell type and contrast."),
      paste0("As an orthogonal, aggregation-independent check, per-cell Hallmark gene-set activity was scored with UCell (maxRank 1,500) on raw counts of the ",
             "same cells, and the injury effect within each genotype was summarized as Cohen’s d (TBI day 3 vs sham). Cell-level hypothesis tests were not ",
             "performed because cells from a single capture are not independent biological replicates."))),
    list(heading = "Statistical considerations", paragraphs = c(
      paste0("Because each condition was profiled in a single 10x capture, all pathway statistics describe the within-dataset gene-ranking structure and ",
             "should be regarded as descriptive and hypothesis-generating; replicate-level inference will require additional biological replicates. Pericytes ",
             "(24–76 cells per condition) fell below the 50-cell threshold applied to other populations and were analysed with a relaxed 20-cell threshold; ",
             "these results are flagged and interpreted with caution. Broad cell-type pseudobulk profiles can be influenced by injury-associated shifts in ",
             "subtype composition; subtype-resolved (Figure S3) and single-cell (Figure 7, Figure S1) views are therefore provided as composition-robust checks."))),
    list(heading = "Software", paragraphs = c(
      paste0("R ", R.version$major, ".", R.version$minor, "; Seurat ", packageVersion("Seurat"), "; fgsea ", packageVersion("fgsea"),
             "; msigdbr ", packageVersion("msigdbr"), "; UCell ", packageVersion("UCell"), "; ComplexHeatmap ", packageVersion("ComplexHeatmap"),
             "; ggplot2 ", packageVersion("ggplot2"), "; openxlsx ", packageVersion("openxlsx"), ".")))
  )

  # ---- Markdown ----
  legends_md <- c("# Figure legends — pathway alterations in five neurovascular-unit cell types after TBI", "",
                  "Cell numbers per condition (included cells only):",
                  paste0("| ", paste(colnames(cell_tab), collapse = " | "), " |"),
                  paste0("|", paste(rep("---", ncol(cell_tab)), collapse = "|"), "|"),
                  apply(cell_tab, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")),
                  "", "†Pericytes: fewer than 50 cells in three of four conditions; results are low-confidence and shown for completeness.", "")
  for (L in LEGENDS) legends_md <- c(legends_md, paste0("## ", L$id, ". ", L$title), L$body, "")
  writeLines(legends_md, file.path(OUT_DIR, "FIGURE_LEGENDS.md"))

  methods_md <- c("# Methods — cell-type-resolved pathway analysis", "")
  for (M in METHODS) methods_md <- c(methods_md, paste0("## ", M$heading), "", unlist(lapply(M$paragraphs, function(p) c(p, ""))))
  writeLines(methods_md, file.path(OUT_DIR, "METHODS.md"))

  # ---- Word document (officer) ----
  if (requireNamespace("officer", quietly = TRUE)) {
    library(officer)
    fnt <- "Arial"
    t_body  <- fp_text(font.family = fnt, font.size = 11)
    t_bold  <- fp_text(font.family = fnt, font.size = 11, bold = TRUE)
    t_ital  <- fp_text(font.family = fnt, font.size = 11, italic = TRUE)
    t_title <- fp_text(font.family = fnt, font.size = 15, bold = TRUE)
    t_sub   <- fp_text(font.family = fnt, font.size = 11, color = "#555555")
    t_h1    <- fp_text(font.family = fnt, font.size = 13, bold = TRUE)
    t_h2    <- fp_text(font.family = fnt, font.size = 11.5, bold = TRUE)
    t_small <- fp_text(font.family = fnt, font.size = 9, color = "#555555")
    p_body  <- fp_par(line_spacing = 1.15, padding.bottom = 8, text.align = "justify")
    p_head  <- fp_par(padding.top = 10, padding.bottom = 4, keep_with_next = TRUE)
    p_title <- fp_par(padding.bottom = 2)

    doc <- read_docx()
    doc <- body_add_fpar(doc, fpar(ftext("Cell-type-resolved pathway alterations after traumatic brain injury in WT and ecEXT1 mice", t_title), fp_p = p_title))
    doc <- body_add_fpar(doc, fpar(ftext("Figure legends and Methods — single-cell RNA-seq pathway analysis of endothelial cells, pericytes, astrocytes, microglia and neurons", t_sub), fp_p = p_title))
    doc <- body_add_fpar(doc, fpar(ftext(paste0("Generated ", format(Sys.Date(), "%d %B %Y"), " by TBI_PATHWAY_ALTERATIONS_5_CELLTYPES_PUBLICATION_ONE_CLICK.R"), t_small), fp_p = fp_par(padding.bottom = 14)))

    doc <- body_add_fpar(doc, fpar(ftext("Methods", t_h1), fp_p = p_head))
    for (M in METHODS) {
      doc <- body_add_fpar(doc, fpar(ftext(M$heading, t_h2), fp_p = p_head))
      for (p in M$paragraphs) doc <- body_add_fpar(doc, fpar(ftext(p, t_body), fp_p = p_body))
    }

    doc <- body_add_fpar(doc, fpar(ftext("", t_body), fp_p = fp_par(padding.bottom = 6)))
    doc <- body_add_fpar(doc, fpar(ftext("Figure legends", t_h1), fp_p = p_head))
    doc <- body_add_fpar(doc, fpar(ftext("Cell numbers per condition (quality-controlled cells included in the analysis).", t_ital), fp_p = fp_par(padding.bottom = 4)))
    if (requireNamespace("flextable", quietly = TRUE)) {
      ft <- flextable::flextable(cell_tab)
      ft <- flextable::font(ft, fontname = fnt, part = "all")
      ft <- flextable::fontsize(ft, size = 10, part = "all")
      ft <- flextable::bold(ft, part = "header")
      ft <- flextable::align(ft, j = 2:ncol(cell_tab), align = "right", part = "all")
      ft <- flextable::border_remove(ft)
      ft <- flextable::hline_top(ft, part = "header", border = officer::fp_border(width = 1))
      ft <- flextable::hline_bottom(ft, part = "header", border = officer::fp_border(width = 0.5))
      ft <- flextable::hline_bottom(ft, part = "body", border = officer::fp_border(width = 1))
      ft <- flextable::padding(ft, padding.top = 2, padding.bottom = 2, part = "all")
      ft <- flextable::autofit(ft)
      doc <- flextable::body_add_flextable(doc, ft, align = "left")
    } else {
      doc <- body_add_table(doc, cell_tab, style = "table_template", header = TRUE, alignment = "l")
    }
    doc <- body_add_fpar(doc, fpar(ftext("†Pericytes: fewer than 50 cells in three of four conditions; results are low-confidence and shown for completeness.", t_small),
                                   fp_p = fp_par(padding.top = 4, padding.bottom = 10)))

    add_legend <- function(doc, L) body_add_fpar(doc, fpar(ftext(paste0(L$id, ". ", L$title), t_bold), ftext(paste0(" ", L$body), t_body), fp_p = p_body))
    doc <- body_add_fpar(doc, fpar(ftext("Main figures", t_h2), fp_p = p_head))
    for (L in LEGENDS[!grepl("^Figure S", sapply(LEGENDS, `[[`, "id"))]) doc <- add_legend(doc, L)
    doc <- body_add_fpar(doc, fpar(ftext("Supplementary figures", t_h2), fp_p = p_head))
    for (L in LEGENDS[grepl("^Figure S", sapply(LEGENDS, `[[`, "id"))]) doc <- add_legend(doc, L)

    doc <- body_add_fpar(doc, fpar(ftext("Supplementary tables", t_h2), fp_p = p_head))
    supp_tabs <- c(
      "Table S1. Cell numbers, median and total UMI per cell type and condition.",
      "Table S2. fgsea results for MSigDB Hallmark gene sets (all cell types and contrasts), including leading-edge genes.",
      "Table S3. fgsea results for Reactome gene sets.",
      "Table S4. fgsea results for KEGG (legacy) gene sets.",
      "Table S5. UCell per-cell Hallmark score effect sizes (Cohen’s d, TBI day 3 vs sham) per genotype and cell type.",
      "Table S6. UCell per-cell Hallmark score summaries (mean, s.d., median, n) per cell type and condition.")
    for (tx in supp_tabs) doc <- body_add_fpar(doc, fpar(ftext(tx, t_body), fp_p = fp_par(padding.bottom = 3)))
    doc <- body_add_fpar(doc, fpar(ftext("All tables are provided in Supplementary_Tables_Pathway_Alterations_5CellTypes.xlsx.", t_small), fp_p = fp_par(padding.top = 4)))

    print(doc, target = file.path(OUT_DIR, "Figure_Legends_and_Methods_Pathway_Alterations_5CellTypes.docx"))
    message("  saved: Figure_Legends_and_Methods_Pathway_Alterations_5CellTypes.docx")
  } else {
    message("officer not installed: Word document skipped (install.packages('officer')).")
  }

  readme <- c(
    "Pathway alterations in five neurovascular-unit cell types after TBI",
    "Endothelial cells | Pericytes | Astrocytes | Microglia | Neurons",
    "",
    "Script: TBI_PATHWAY_ALTERATIONS_5_CELLTYPES_PUBLICATION_ONE_CLICK.R",
    paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M")),
    "",
    "FOLDERS",
    "  01_Pseudobulk/   per-cell-type pseudobulk CPM/log2FC tables (ALL_GENES) and robust ranked lists",
    "  02_GSEA_Tables/  fgsea results per cell type x contrast x library; ALL_GSEA_RESULTS_5CellTypes.csv is the master table",
    "  03_Figures/      publication figures: PDF (vector, Helvetica) + PNG (600 dpi)",
    "  04_UCell/        per-cell UCell Hallmark scores (rds), per-condition summaries, injury effect sizes",
    "  Supplementary_Tables_Pathway_Alterations_5CellTypes.xlsx   all tables in one workbook",
    "  FIGURE_LEGENDS.md / METHODS.md   draft manuscript text (Markdown)",
    "  Figure_Legends_and_Methods_Pathway_Alterations_5CellTypes.docx   the same text as a Word document",
    "",
    "FIGURES",
    "  Figure1  Hallmark NES landscape heat map (5 cell types x 3 contrasts)",
    "  Figure2  Injury response WT vs ecEXT1 per cell type (Hallmark dumbbell)",
    "  Figure3  Genotype-dependent injury response (Delta) per cell type",
    "  Figure4  Reactome dot plots per cell type",
    "  Figure5  Leading-edge genes of core shared Hallmark pathways",
    "  Figure6  GSEA enrichment curves, top pathway per cell type",
    "  Figure7  Single-cell UCell scores by condition",
    "  FigureS1 Concordance pseudobulk GSEA vs UCell",
    "  FigureS2 KEGG dot plots per cell type",
    "  FigureS3 Subtype-level Hallmark heat map (vascular / microglial lineages)",
    "",
    "CONTRASTS",
    "  WT     = WT TBI D3 vs WT sham",
    "  ecEXT1 = ecEXT1 TBI D3 vs ecEXT1 sham",
    "  Delta  = ecEXT1 injury log2FC - WT injury log2FC (positive = relatively enhanced in ecEXT1)",
    "",
    "IMPORTANT STATISTICAL LIMITATION",
    "  One 10x capture per condition. fgsea P values are gene-set permutation statistics on a single",
    "  pseudobulk ranking; they do NOT represent biological-replicate uncertainty. UCell effect sizes are",
    "  descriptive. Treat every result as hypothesis-generating.",
    "",
    "  Pericytes: 24-76 cells per condition (< 50 in three conditions). Analysed with a relaxed >= 20-cell",
    "  threshold and marked with a dagger in all figures. Low confidence.",
    "",
    "  Broad cell-type pseudobulk can be influenced by subtype composition shifts after injury; see",
    "  Figure S3 (subtype-resolved) and Figure 7 / S1 (single-cell UCell) for composition-robust views."
  )
  writeLines(readme, file.path(OUT_DIR, "README.txt"))

  message("\n============================================================")
  message("PATHWAY ALTERATION ANALYSIS COMPLETE")
  message("Output: ", OUT_DIR)
  message("============================================================\n")
  invisible(RES)
}

# ============================================================
# RUN AUTOMATICALLY WHEN SOURCED
# ============================================================
FORCE_RECOMPUTE <- if (exists("FORCE_RECOMPUTE")) FORCE_RECOMPUTE else FALSE
PATHWAY_5CT_RESULTS <- run_pathway_alterations_5ct(FORCE_RECOMPUTE = FORCE_RECOMPUTE)
