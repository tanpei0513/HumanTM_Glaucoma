suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

source("08_clean_descendant_functions.R")

# ---- 1. Analysis and figure settings ----

GO_CSV  <- "HumanTM/GO_result.csv"
FIG_DIR <- "HumanTM/figures"

P_CUTOFF     <- 0.05
COUNT_CUTOFF <- 0
CLEAN_PATHWAY <- TRUE
MIN_DESC      <- 1

P_LIMITS <- c(1, 5)         # Fixed -log10(P) range for point size
TOP_N_ALL      <- 5         # Top pathways per ontology and regulation direction
TOP_N_SELECTED <- 50        # Rank first, then filter by cell-type keywords

# The original selected plots for these four cell types use smaller final sizes.
COMPACT_CELLTYPES <- c("TM-BeamA", "TM-BeamB", "TM-Fib", "TM-Myo")

# ---- 2. Cell-type-specific pathway keywords ----

CELLTYPE_KEYWORDS <- list(
  "TM-JCT" = c(
    # Ion homeostasis and cellular stress
    "chloride ion",
    "monoatomic anion",
    "copper ion",
    "oxygen homeostasis",
    # "metal ion",
    "selenium ion",
    "zinc ion",
    "detoxification",

    # Receptor and ion channel activity
    "neurotransmitter-gated ion channel",
    "glutamate receptor",
    "glutamate-gated receptor",
    "ligand-gated monoatomic ion channel",
    "tumor necrosis factor receptor",

    # Signaling and immune regulation
    "MAP kinase",
    "gamma-delta T cell",
    "fibroblast growth factor receptor",

    # Extracellular matrix and remodeling
    "extracellular matrix",
    "fibronectin",
    "metalloendopeptidase inhibitor",

    # Protein regulation and apoptosis
    "protein folding",
    "ubiquitin ligase",
    "cysteine-type endopeptidase regulator",

    # Cytoskeletal organization
    "outer dynein arm"
  ),
  "TM-Myo" = c(
    # Contractility and cytoskeletal organization
    "structural constituent of muscle",
    "filamin binding",
    "catenin complex",
    "Z disc",
    "muscle tissue development",

    # Cell migration and mechanosensation
    "substrate-dependent cell migration",
    "non-motile cilium",
    "hypotonic response",

    # Ion channels and contractility regulation
    "nitric-oxide synthase",
    "calcium-activated potassium channel",
    "cellular response to endothelin",
    "zinc ion",
    # "voltage-gated",

    # Cellular stress and survival
    "oxygen-glucose deprivation",
    #"osmotic stress",
    "glutathione peroxidase",
    "primary lysosome",

    # ECM remodeling and signaling
    "metalloendopeptidase inhibitor",
    "activin receptor",
    "mitogen-activated protein kinase"
  ),
  "TM-Fib" = c(
    # ECM and structural organization
    "collagen trimer",
    "basement membrane",
    "extracellular matrix",

    # Growth factor and intracellular signaling
    "cAMP",
    "platelet-derived growth factor",
    "adenylate cyclase",
    "MAP kinase kinase",
    "calcium-activated cation channel",
    # "nuclear glucocorticoid receptor",

    "copper ion",

    # ECM remodeling
    # "metalloendopeptidase inhibitor",

    # Protein folding and quality control
    "misfolded protein",
    "protein folding chaperone",
    "protein-disulfide reductase",
    "disulfide oxidoreductase",
    "aggresome",

    # Metabolic regulation
    # "glycolytic process",
    "polyamine biosynthetic process"
  ),
  "TM-CS" = c(
    "phagocytosis",
    "fibro",
    "apoptosis",

    # Down-regulated: Growth factor signaling
    "SMAD protein signal transduction",
   # "transforming growth factor beta",
   # "platelet-derived growth factor receptor",

    # Down-regulated: Cell adhesion and contractility
    "cell-cell adhesion mediated by cadherin",
    "cardiac myofibril assembly",
   # "prostaglandin E",
    "dynein complex",

    # Up-regulated: Mitochondrial energy metabolism
    "mitochondrial electron transport",
    "cytochrome-c oxidase",
   # "respiratory chain complex IV",
   # "proton-transporting ATP synthase",

    # Up-regulated: Protein synthesis and regulation
    "cytoplasmic translation",
    "ubiquitin ligase inhibitor",

    # Up-regulated: Cytoskeleton and calcium regulation
    "actin filament severing",
    "actin filament depolymerization",
    "calcium ion export",
    "cell death"
  ),
  "TM-BeamB" = c(
    # Down-reg: DNA damage and repair
    "mismatch repair complex",
    "DNA damage sensor activity",

    # Down-reg: Cell adhesion and cytoskeleton
    "integrin complex",
    "catenin complex",
    "costamere",

    # Down-reg: Growth factor and stress signaling
    "insulin-like growth factor receptor",
    "JUN kinase",
    "manganese ion",
    "copper",

    # Up-reg: Protein folding and quality control
    "misfolded protein",
    "protein folding chaperone",
    "aggresome",

    # Up-reg: Autophagy and vesicular trafficking
    "amphisome membrane",
    "plasma membrane to endosome transport",
    "multivesicular body",
    #"ESCRT III complex",

    # Up-reg: ECM remodeling and metabolism
    "metalloendopeptidase inhibitor",
    "peptidyl-proline dioxygenase"
    #"UDP-N-acetylglucosamine biosynthetic"
  ),

  "TM-BeamA" = c(
    "interleukin-15-mediated",
    "cellular response to interleukin-15",

    # Down-reg: Cell adhesion and ECM organization
    # "integrin complex",
    #"catenin complex",
    "protein complex involved in cell adhesion",
    "extracellular matrix",

    # Down-reg: DNA damage and repair
    "mismatch repair complex",
    "oxidized DNA binding",

    # Down-reg: Contractility and ion homeostasis
    "myosin heavy chain binding",
    "chloride ion homeostasis",
    # "monoatomic anion homeostasis",

    # Up-reg: Inflammation
    "tumor necrosis factor-mediated signaling",

    # Up-reg: ER stress and protein quality control
    "regulation of IRE1-mediated unfolded protein response",
    "protein refolding",
    "misfolded protein",
    "ATP-dependent protein folding chaperone",
    "endoplasmic reticulum chaperone",

    # Up-reg: ECM remodeling
    "metalloendopeptidase inhibitor",
    "peptidyl-proline dioxygenase",

    # Up-reg: Autophagy and vesicular trafficking
    "amphisome membrane"
    #"ESCRT III complex"
  ),

  "TM-Uveal" = c(

    "neutrophil activation",
    # "NK T cell activation",
    "wound healing involved in inflammatory response",

    # Down-reg: Glutamate receptor and synaptic signaling
    "glutamate receptor clustering",
    "ribbon synapse",
    "asymmetric, glutamatergic",
    "glutamate receptor activity",

    # Down-reg: Cell adhesion and mechanosensation
    "integrin activation",
    "cilium",
    "collagen trimer",
    "dystroglycan binding",

    # Down-reg: Signaling and lipid regulation
    "MAP kinase",
    # "cholesterol storage",
    # "clathrin heavy chain",

    # Down-reg: Ion transport and vesicular trafficking
    "ligand-gated monoatomic ion channel",
    "clathrin heavy chain",
    "sodium",

    # Up-reg: Cellular communication and signaling
    "gap junction assembly",
    "nitric oxide-cGMP",

    # Up-reg: Metal ion homeostasis and oxidative stress
    "iron import",
    "mercury ion",
    "copper",
    "NADPH oxidase",

    # Up-reg: ECM organization and remodeling
    "synapse-associated extracellular matrix",
    "specialized extracellular matrix",
    "metalloendopeptidase inhibitor",

    # Up-reg: Amino acid transport
   # "L-aspartate transmembrane transport",
    "L-glutamate transmembrane transporter",

    "apoptosis"
  )
)

# ---- 3. Pathway selection and GO descendant cleanup ----

get_top_go <- function(
    go_all, name, n = TOP_N_ALL, keywords = NULL,
    pvalue_cutoff = P_CUTOFF, count_cutoff = COUNT_CUTOFF, wrap_width = 25,
    clean_pathway = CLEAN_PATHWAY, min_desc = MIN_DESC
) {
  top_go <- go_all %>%
    filter(pvalue < pvalue_cutoff, celltype == name, Count > count_cutoff) %>%
    group_by(Ontology, reg) %>%
    slice_max(FoldEnrichment, n = n, with_ties = FALSE) %>%
    ungroup()

  # Preserve the original selection order: rank first, then filter keywords.
  if (!is.null(keywords)) {
    top_go <- filter_go(top_go, keywords)
  }

  # Remove redundant descendant terms before wrapping pathway labels.
  # As in the shared GSEA helper, cleanup is within a cell type across directions.
  if (clean_pathway) {
    top_go <- clean_descendants_by_celltype(top_go, min_desc = min_desc)
  }

  if (nrow(top_go) == 0L) return(NULL)

  top_go %>%
    mutate(
      Description = stringr::str_wrap(Description, wrap_width),
      Ontology = factor(Ontology, levels = c("BP", "MF", "CC"))
    ) %>%
    arrange(desc(Ontology), FoldEnrichment) %>%
    mutate(Description = factor(Description, levels = unique(Description)))
}

# ---- 4. Plot and export GO lollipops ----

plot_go_lollipop <- function(go_df, name, p_col = "pvalue", y_col = "FoldEnrichment",
                             p_limits = P_LIMITS) {

  ggplot(go_df, aes(x = Description, y = .data[[y_col]], color = Ontology)) +
    geom_segment(aes(xend = Description, y = 0, yend = .data[[y_col]]), linewidth = 0.8) +
    geom_point(aes(size = pmin(-log10(.data[[p_col]]), p_limits[2]))) +
    scale_radius(limits = p_limits, range = c(4, 14)) +
    coord_flip() +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    facet_wrap(
      ~ reg, scales = "free",
      labeller = labeller(reg = c(upreg   = paste0(name, " Up-reg"),
                                  downreg = paste0(name, " Down-reg")))
    ) +
    labs(x = NULL, y = y_col, size = "-log10(P)", color = "Ontology") +
    theme_bw(base_size = 16) +
    theme(
      axis.text.x      = element_text(size = 16, color = "black"),
      axis.text.y      = element_text(size = 18, color = "black"),
      panel.grid       = element_blank(),
      strip.background = element_rect(fill = "white", color = "black"),
      strip.text       = element_text(size = 16, color = "black")
    )
}

save_plot_dual <- function(p, name, w = 8, h = 8, dpi = 200, dir = FIG_DIR) {
  base <- file.path(dir, name)
  dir.create(dirname(base), recursive = TRUE, showWarnings = FALSE)
  ggsave(paste0(base, ".png"), p, width = w, height = h, dpi = dpi)
  ggsave(paste0(base, ".pdf"), p, width = w, height = h, device = "pdf")
}

# ---- 5. Load GO enrichment results ----

go_result_all <- read.csv(GO_CSV)

required_cols <- c(
  "celltype", "Ontology", "reg", "Description", "pvalue", "Count", "FoldEnrichment"
)
if (CLEAN_PATHWAY) required_cols <- c(required_cols, "ID")

missing_cols <- setdiff(required_cols, names(go_result_all))
if (length(missing_cols) > 0L) {
  stop("GO results are missing required columns: ", paste(missing_cols, collapse = ", "))
}

# ---- 6. Generate top-pathway figures for all cell types ----

for (name in unique(go_result_all$celltype)) {
  top_go <- get_top_go(
    go_result_all, name,
    n = TOP_N_ALL,
    wrap_width = 45
  )
  if (is.null(top_go)) next

  p <- plot_go_lollipop(top_go, name)
  save_plot_dual(
    p,
    file.path("pathway_top", paste0("go_top5_", gsub("/", "", name, fixed = TRUE))),
    w = 17, h = 8
  )
}

# ---- 7. Generate keyword-selected figures ----

for (name in names(CELLTYPE_KEYWORDS)) {
  top_go <- get_top_go(
    go_result_all, name,
    n = TOP_N_SELECTED,
    keywords = CELLTYPE_KEYWORDS[[name]],
    wrap_width = 30
  )
  if (is.null(top_go)) next

  p <- plot_go_lollipop(top_go, name)
  compact <- name %in% COMPACT_CELLTYPES

  save_plot_dual(
    p,
    file.path("pathway_top", paste0("go_top_", gsub("/", "", name, fixed = TRUE))),
    w = if (compact) 14 else 15,
    h = if (compact) 8 else 9
  )
}
