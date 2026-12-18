suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(ggplot2)
})

source("08_clean_descendant_functions.R")

# ---- 1. Analysis and figure settings ----

FIG_DIR  <- "HumanTM/figures/GSEA"
GSEA_QS2 <- "HumanTM/GSEA_result.qs2"
DE_QS2   <- "HumanTM/DE_result.qs2"

GENE_COL  <- "core_enrichment_symbol"   # gene SYMBOLS, "A/B/C" format
P_CUTOFF  <- 0.01   # GSEA pathway p-value
CLEAN_PATHWAY <- FALSE  # TRUE removes redundant GO descendants before gene selection.
MIN_DESC <- 1
DE_PADJ   <- 0.05   # gene must pass in >= 1 plotted cell type
DE_LFC    <- 0.75
fc_limits <- c(-2, 2)

MIN_CT      <- 1      # gene must pass DE in >= this many cell types (1 = no extra filter)
CS_ONLY_LFC <- 0.75      # genes significant ONLY in TM-CS must exceed this |log2FC|
TOP_N       <- NULL   # max genes kept per block, ranked by max |log2FC| (NULL = no limit)

tm_order <- c("TM-BeamA", "TM-BeamB", "TM-CS", "TM-JCT", "TM-Myo", "TM-Fib", "TM-Uveal")

keywords <- list(
  "Endoplasmic Reticulum" = c("endoplasmic reticulum stress", "ERAD", "ER to Golgi",
                              "ER overload response", "ER to cytosol", "unfolded protein response"),
  "Autophagy & Mitophagy" = c("autophagy", "autophagosome", "mitophagy", "mitochondria"),
  "Inflammatory Signals"  = "inflammatory response",
  "Interleukin Related"   = "interleukin",
  "Calcium Related"       = c("calcineurin", "calcium channel", "calcium ion"),
  "MAPK Related"          = c("p38", "ERK1 and ERK2", "JUN kinase"),
  "Metal Ion"             = paste(c("copper", "iron", "zinc", "selenium", "magnesium", "sodium",
                                    "potassium", "manganese", "mercury", "lead", "cadmium"), "ion"),
  "Muscle Contraction"    = c("contractile", "muscle contraction"),
  "Cell Death Related"    = c("cell death"),
  "Oxidation"             = c("oxidative stress", "reactive oxygen species"),

  "Shear Stress"          = "fluid shear stress",
  "Outflow Tract"         = "outflow tract",
  "Wound Healing"         = "wound healing",

  "Phagocytosis"          = "phagocytosis",
  "Complement"            = "complement",
  "Fibroblast"            = "fibroblast",
  "TGF Beta"              = "transforming growth factor beta",
  "SMAD"                  = "SMAD",
  "Cilium"                = "cilium",
  "Cell Trailing Edge"    = "cell trailing edge",
  "Actin Cytoskeleton"    = "actin cytoskeleton"
)

# Strip colors by block label (labels are wrapped at spaces when drawn)
strip_cols <- c(
  "Metal Ion"              = "#F8C8DC",
  "Interleukin"            = "#B07CC6",
  "Anti-Inflam."           = "#F4846E",
  "Inflam."                = "#F4846E",
  "Pro-Inflam."            = "#F4846E",
  "Calcium"                = "#6BAED6",
  "Autophagy & Mitophagy"  = "#FFF176",
  "MAPK"                   = "#FDB45C",
  "ER"                     = "#7FD1C0",
  "Oxidative Stress"       = "#ABC0DD",
  "TGF Beta"               = "#C5A0C9",
  "Shear Stress"           = "#A0CBE8",
  "Wound Healing"          = "#E9AAA2",
  "Cilium"                 = "#ABC0DD",
  "Muscle Contraction"     = "#E6E6E6",
  "Fibroblast"             = "#C7B1A3",
  "SMAD"                   = "#C3B7D9",
  "Outflow Tract"          = "#F2CF8D",
  "Cell Death Related"     = "#D8A7B1",
  "Phagocytosis"           = "#8CD17D"
)

shared_strip_cols <- list(
  "#C5A0C9" = c("TGF Beta", "Cell Death Related", "Wound Healing"),
  "#ABC0DD" = c("Cilium", "Muscle Contraction", "Fibroblast","Outflow Tract"),
  "#F2CF8D" = c("Shear Stress", "Phagocytosis",  "SMAD", "Actin Cytoskeleton", "Cell Trailing Edge")
)

for (fill in names(shared_strip_cols)) {
  strip_cols[shared_strip_cols[[fill]]] <- fill
}

figure_configs <- list(
  Combined_MetalIon_Interleukin_Inflam = list(
    sets = c(
      "Metal Ion"            = "Metal Ion",
      "Interleukin Related"  = "Interleukin",
      "Inflammatory Signals" = "Inflammatory Signals"
    ),
    order = c("Metal Ion", "Interleukin", "Anti-Inflam.", "Inflam.", "Pro-Inflam.")
  ),

  Combined_Calcium_Autophagy = list(
    sets = c(
      "Calcium Related"       = "Calcium",
      "Autophagy & Mitophagy" = "Autophagy & Mitophagy"
    ),
    order = c("Calcium", "Autophagy & Mitophagy")
  ),

  Combined_MAPK_ER_Oxidative = list(
    sets = c(
      "MAPK Related"          = "MAPK",
      "Endoplasmic Reticulum" = "ER",
      "Oxidation"             = "Oxidative Stress"
    ),
    order = c("MAPK", "ER", "Oxidative Stress")
  ),

  Combined_Cilium_Muscle_Fibroblast_SMAD = list(
    sets = c(
      "Cilium"             = "Cilium",
      "Muscle Contraction" = "Muscle Contraction",
      "Fibroblast"         = "Fibroblast",
      "Outflow Tract"      = "Outflow Tract"
    ),
    order = c("Cilium", "Muscle Contraction", "Fibroblast", "Outflow Tract")
  ),

  Combined_TGFB_Shear_Wound = list(
    sets = c(
      "TGF Beta"      = "TGF Beta",
      "Cell Death Related" = "Cell Death Related",
      "Wound Healing" = "Wound Healing"
    ),
    order = c("Cell Death Related","TGF Beta", "Wound Healing")
  )

  # Combined_Outflow_CellDeath_Phagocytosis = list(
  #   sets = c(
  #     "Shear Stress"      = "Shear Stress",
  #     "Cell Trailing Edge" = "Cell Trailing Edge",
  #     "Actin Cytoskeleton" = "Actin Cytoskeleton",
  #     "Phagocytosis"       = "Phagocytosis",
  #     "SMAD"               = "SMAD"
  #   ),
  #   order = c("Shear Stress","SMAD", "Phagocytosis",  "Actin Cytoskeleton", "Cell Trailing Edge")
  # )

)


# ---- 2. Data extraction and filtering helpers ----

wl <- \(x) gsub(" ", "\n", x)   # wrap strip labels at spaces

save_plot_dual <- function(p, name, w = 8, h = 8, dpi = 200, dir = FIG_DIR, bg = NULL) {
  base <- file.path(dir, name)
  dir.create(dirname(base), recursive = TRUE, showWarnings = FALSE)
  ggsave(paste0(base, ".png"), p, width = w, height = h, dpi = dpi, bg = bg)
  ggsave(paste0(base, ".pdf"), p, width = w, height = h, dpi = dpi, device = "pdf", bg = bg)
}

select_go <- function(go_df, kw, tm_only = TRUE) {
  out <- filter_go(go_df, kw) %>%
    filter(pvalue <= P_CUTOFF)
  if (tm_only) {
    out <- filter(out, !str_detect(celltype, "all"), str_detect(celltype, "TM"))
  }
  if (CLEAN_PATHWAY) {
    out <- clean_descendants_by_celltype(out, MIN_DESC)
  }
  out %>%
    distinct(Description, celltype, .keep_all = TRUE) %>%
    arrange(Description)
}

go_genes <- function(go_sel, gene_col = GENE_COL) {
  go_sel %>%
    separate_rows(all_of(gene_col), sep = "/") %>%
    pull(all_of(gene_col)) %>%
    discard(\(x) is.na(x) || x == "" || grepl("-", x, fixed = TRUE)) %>%
    unique() %>%
    sort()
}

de_pass_genes <- function(de_df, celltypes, padj = DE_PADJ, lfc = DE_LFC,
                          min_ct = MIN_CT, cs_only_lfc = CS_ONLY_LFC) {
  de_df %>%
    filter(celltype %in% celltypes, padj < !!padj, abs(log2FoldChange) > lfc) %>%
    group_by(gene) %>%
    summarise(
      n_ct    = n_distinct(celltype),
      cs_only = all(celltype == "TM-CS"),
      max_lfc = max(abs(log2FoldChange)),
      .groups = "drop"
    ) %>%
    filter(n_ct >= min_ct, !cs_only | max_lfc > cs_only_lfc) %>%
    pull(gene)
}

tile_height <- function(n_genes) min(max(n_genes * 0.3, 3), 18)

# ---- 3. Load GSEA and DE results ----

gsea_df <- extract_gsea_df(qs2::qs_read(GSEA_QS2), include_reg = FALSE)
if (!GENE_COL %in% names(gsea_df)) {
  stop("GENE_COL '", GENE_COL, "' not in GSEA results. Available: ",
       str_c(names(gsea_df), collapse = ", "))
}

de_res_df <- do.call(rbind, qs2::qs_read(DE_QS2))
de_res_df <- de_res_df[complete.cases(de_res_df), ]

# Compute the shared DE filter once for all pathway groups.
pass_genes <- de_pass_genes(de_res_df, tm_order)

# ---- 4. Assign genes to pathway groups ----

# Plain keyword category
make_groups_simple <- function(key, label) {
  genes <- go_genes(select_go(gsea_df, keywords[[key]], tm_only = TRUE))
  genes <- intersect(genes, pass_genes)
  if (length(genes) == 0) {
    message("Skip: ", key, " (no genes pass DE cutoff)")
    return(NULL)
  }
  data.frame(gene = genes, group = label)
}

# Inflammatory split (one group per gene)
make_groups_inflam <- function() {
  go_sel <- select_go(gsea_df, keywords[["Inflammatory Signals"]])
  if (nrow(go_sel) == 0) return(NULL)
  go_sel %>%
    separate_rows(all_of(GENE_COL), sep = "/") %>%
    rename(gene = all_of(GENE_COL)) %>%
    filter(!is.na(gene), gene != "") %>%
    mutate(group = case_when(
      str_detect(Description, regex("negative", TRUE))            ~ "Anti-Inflam.",
      str_detect(Description, regex("positive|pyroptotic", TRUE)) ~ "Pro-Inflam.",
      TRUE                                                        ~ "Inflam."
    )) %>%
    group_by(gene) %>%
    summarise(group = case_when(
      any(group == "Pro-Inflam.")  ~ "Pro-Inflam.",
      any(group == "Anti-Inflam.") ~ "Anti-Inflam.",
      TRUE                         ~ "Inflam."
    ), .groups = "drop") %>%
    filter(gene %in% pass_genes)
}

build_gene_groups <- function(sets, order) {
  groups <- imap_dfr(sets, \(label, key) {
    if (key == "Inflammatory Signals") make_groups_inflam() else make_groups_simple(key, label)
  })
  if (nrow(groups) == 0) {
    return(data.frame(gene = character(), group = factor(character(), levels = order)))
  }

  groups %>%
    distinct(gene, group) %>%
    mutate(group = factor(group, levels = order)) %>%
    filter(!is.na(group)) %>%
    arrange(group, gene)
}

# ---- 5. Plot pathway-specific log2 fold changes ----

plot_multi_group_tile <- function(
    de_df, gene_groups, celltype_order, fc_limits = c(-2, 2),
    base_size = 11, strip_cols = NULL
) {
  gene_levels <- rev(sort(unique(gene_groups$gene)))   # alphabetical, top = A

  df <- gene_groups %>%
    tidyr::crossing(celltype = celltype_order) %>%
    left_join(
      de_df %>% select(gene, celltype, log2FoldChange, padj),
      by = c("gene", "celltype")
    ) %>%
    mutate(
      log2fc   = replace_na(log2FoldChange, 0),
      padj     = replace_na(padj, 1),
      gene     = factor(gene, levels = gene_levels),
      celltype = factor(celltype, levels = celltype_order),
      p_label  = case_when(
        padj < 0.001 ~ "* * *",
        padj < 0.01  ~ "* *",
        padj < 0.05  ~ "*",
        TRUE         ~ ""
      )
    )
  vlag_colors <- c(
    "#2369BD", "#5B84BD", "#87A0C4",
    "#AFBCD1", "#D9DCE5", "#FAF5F4",
    "#ECD3D2", "#DBABA8", "#CC8582",
    "#BB5E5D", "#A9373B"
  )
  p <- ggplot(df, aes(x = celltype, y = gene)) +
    geom_tile(aes(fill = log2fc), color = "black", linewidth = 0.5) +
    geom_text(data = filter(df, p_label != ""), aes(label = p_label),
              size = 3, color = "black", fontface = "bold") +
    scale_fill_gradientn(
      colours = vlag_colors,
      limits = fc_limits,
      oob = scales::squish,
      name = "Log2(FC)"
    ) +
    labs(x = NULL, y = NULL) +
    theme_void(base_size = base_size) +
    theme(
      axis.text.x     = element_text(angle = 45, hjust = 1, vjust = 1, color = "black"),
      axis.text.y     = element_text(color = "black"),
      legend.position = "bottom",
      panel.spacing.y = unit(0.25, "lines"),
      strip.text.y    = element_text(size = 10, face = "bold", color = "black")
    )

  # colored strips need ggh4x; fall back to white strips if not installed
  if (!is.null(strip_cols) && requireNamespace("ggh4x", quietly = TRUE)) {
    p <- p + ggh4x::facet_grid2(
      group ~ ., scales = "free_y", space = "free_y",
      labeller = labeller(group = wl),
      strip = ggh4x::strip_themed(
        background_y = lapply(
          strip_cols[levels(droplevels(df$group))],
          \(col) element_rect(fill = col, color = "black", linewidth = 1.5)
        )
      )
    )
  } else {
    p <- p + facet_grid(group ~ ., scales = "free_y", space = "free_y",
                        labeller = labeller(group = wl)) +
      theme(strip.background = element_rect(fill = "white", color = "black", linewidth = 1.5))
  }
  p
}

# ---- 6. Export selected figures ----

iwalk(figure_configs, \(cfg, fig_name) {
  gg <- build_gene_groups(cfg$sets, cfg$order)

  if (!is.null(TOP_N) && nrow(gg) > 0) {
    score_tbl <- de_res_df %>%
      filter(celltype %in% tm_order, padj < DE_PADJ) %>%
      group_by(gene) %>%
      summarise(score = max(abs(log2FoldChange)), .groups = "drop")

    gg <- gg %>%
      left_join(score_tbl, by = "gene") %>%
      group_by(group) %>%
      slice_max(score, n = TOP_N, with_ties = FALSE) %>%
      ungroup() %>%
      select(-score) %>%
      arrange(group, gene)
  }

  if (nrow(gg) == 0) {
    message(fig_name, ": no genes pass cutoffs, skipped")
    return(invisible(NULL))
  }
  p <- plot_multi_group_tile(de_res_df, gg, tm_order, base_size = 14,
                             fc_limits = fc_limits, strip_cols = strip_cols)
  save_plot_dual(p, name = file.path("pathway_lfc_gsea", fig_name),
                 w = 6, h = tile_height(nrow(gg)) + 1.5)
  message(fig_name, ": ", nrow(gg), " gene rows")
})
