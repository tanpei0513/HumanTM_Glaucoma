suppressPackageStartupMessages(library(tidyverse))

source("08_clean_descendant_functions.R")

# ---- 1. Paths and settings ----

GSEA_QS2 <- "HumanTM/GSEA_result.qs2"
FIG_DIR  <- "HumanTM/figures/GSEA"

P_CUTOFF <- 0.01
CLEAN_PATHWAY <- TRUE
MIN_DESC <- 1
TOP_N <- 10  # Maximum pathways per cell type before GO cleanup

COL_WIDTH        <- 12  # Inches per occupied facet column
ROW_HEIGHT       <- 7   # Inches per row for main figures
LARGE_ROW_HEIGHT <- 10  # Inches per row for large figures

all_order <- c(
  "TM-BeamA", "TM-BeamB", "TM-CS", "TM-JCT", "TM-Fib", "TM-Myo", "TM-Uveal",
  "CM", "Pericyte", "Melanocyte", "Schmy", "SchNmy",
  "scEndo", "vEndo", "Mast cell", "Macrophage", "T/NK cell"
)

tm_order <- c(
  "TM-BeamA", "TM-BeamB", "TM-CS", "TM-JCT",
  "TM-Myo", "TM-Fib", "TM-Uveal"
)

all_celltype_sets <- "NotDefinedYet"

keywords <- list(
  "Endoplasmic Reticulum" = c(
    "endoplasmic reticulum stress", "ERAD", "ER to Golgi",
    "ER overload response", "ER to cytosol", "unfolded protein response"
  ),
  "Autophagy & Mitophagy" = c(
    "autophagy", "autophagosome", "mitophagy", "mitochondria"
  ),
  "Inflammatory Signals" = "inflammatory response",
  "Interleukin Related" = "interleukin",
  "Cell Death Related" = c("cell death", "apoptosis", "ferroptosis"),
  "Calcium Related" = c("calcineurin", "calcium channel", "calcium ion"),
  "MAPK Related" = c("p38", "ERK1 and ERK2", "JUN kinase"),
  "Metal Ion" = paste(
    c(
      "copper", "iron", "zinc", "selenium", "magnesium", "sodium",
      "potassium", "manganese", "mercury", "lead", "cadmium"
    ),
    "ion"
  ),
  "Outflow Tract" = "outflow tract",
  "Muscle Contraction" = c("contractile", "muscle contraction"),
  "Wound Healing" = "wound healing",
  "Oxidation" = c("oxidative stress", "reactive oxygen species"),
  "Complement" = "complement",
  "Fibroblast" = "fibroblast",
  "TGF Beta" = "transforming growth factor beta",
  "Cilium" = "cilium"
)

extra_keywords <- list(
  "SMAD" = "SMAD",
  "Shear Stress" = "shear stress",
  "Phagocytosis" = "phagocytosis",
  "Cell Trailing Edge" = "cell trailing edge",
  "Actin Cytoskeleton" = "actin cytoskeleton"
)

# ---- 2. Read and flatten GSEA results ----

go_df <- extract_gsea_df(qs2::qs_read(GSEA_QS2), include_reg = FALSE) %>%
  mutate(reg = if_else(NES > 0, "upreg", "downreg"))

# ---- 3. Plot and export pathway lollipops ----

plot_pathway_lollipop <- function(
    go_df, name, kw,
    p_cutoff = P_CUTOFF,
    inclusive = TRUE,
    large = TRUE,
    wrap = 30,
    col_width = COL_WIDTH,
    row_height = if (large) LARGE_ROW_HEIGHT else ROW_HEIGHT,
    clean_pathway = CLEAN_PATHWAY
) {
  all_cells <- name %in% all_celltype_sets
  go_sel <- filter_go(go_df, kw) %>%
    filter(if (inclusive) pvalue <= p_cutoff else pvalue < p_cutoff) %>%
    arrange(pvalue, desc(abs(NES)), Description) %>%
    distinct(celltype, Description, .keep_all = TRUE) %>%
    group_by(celltype) %>%
    slice_head(n = TOP_N) %>%
    ungroup() %>%
    arrange(Description)

  if (!all_cells) {
    go_sel <- go_sel %>%
      filter(!str_detect(celltype, "all"), str_detect(celltype, "TM"))
  }

  if (clean_pathway && nrow(go_sel) > 0) {
    go_sel <- clean_descendants_by_celltype(go_sel, MIN_DESC)
  }

  if (nrow(go_sel) == 0) {
    message("Skip: ", name)
    return(invisible(NULL))
  }

  go_sel <- arrange(go_sel, Description)

  cell_levels <- if (all_cells) union(all_order, go_sel$celltype) else tm_order
  go_sel$celltype <- factor(go_sel$celltype, levels = cell_levels)

  p <- ggplot(go_sel, aes(x = abs(NES), y = Description, colour = reg)) +
    geom_segment(
      aes(x = 0, xend = abs(NES), yend = Description),
      linewidth = 1.2
    ) +
    geom_point(size = 10) +
    scale_colour_manual(values = c(upreg = "#d63635", downreg = "#00569d")) +
    scale_x_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.2))
    ) +
    scale_y_discrete(labels = \(x) str_wrap(x, width = wrap)) +
    facet_wrap(
      ~celltype,
      ncol = 3,
      scales = "free",
      labeller = labeller(celltype = \(x) paste0(x, ", ", name))
    ) +
    labs(x = NULL, y = NULL, title = name) +
    theme_bw(base_size = 20) +
    theme(
      plot.title = element_text(hjust = 0.5, size = if (large) 50 else 40),
      axis.text.y = element_text(colour = "black", size = if (large) 35 else 30),
      axis.text.x = element_text(size = 20),
      strip.background = element_rect(fill = "white"),
      strip.text = element_text(size = if (large) 35 else 30),
      panel.grid = element_blank(),
      legend.position = "none"
    )

  n_cells <- n_distinct(go_sel$celltype)
  n_cols <- min(n_cells, 3)
  n_rows <- ceiling(n_cells / n_cols)

  out_dir <- file.path(FIG_DIR, "pathway_reg_lolli")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  filename <- str_replace_all(name, "[^A-Za-z0-9]+", "_")

  walk(c("png", "pdf"), \(ext) {
    ggsave(
      filename = file.path(out_dir, paste0(filename, ".", ext)),
      plot = p,
      width = n_cols * col_width,
      height = n_rows * row_height,
      units = "in",
      dpi = 300
    )
  })
}

# ---- 4. Generate figures ----
# Main figures use nominal P <= 0.01; autophagy uses its final export size.
iwalk(keywords, \(kw, name) {
  is_autophagy <- name == "Autophagy & Mitophagy"
  plot_pathway_lollipop(
    go_df, name, kw,
    col_width = if (is_autophagy) 14.33 else 14,
    row_height = if (is_autophagy) 11 else 9,
    large = TRUE
  )
})

# Additional figures use nominal P <= 0.05.
iwalk(extra_keywords, \(kw, name) {
  plot_pathway_lollipop(
    go_df, name, kw,
    p_cutoff = 0.05,
    col_width = 14,
    row_height = 7
  )
})
