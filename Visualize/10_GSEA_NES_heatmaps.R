suppressPackageStartupMessages({
  library(tidyverse)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

source("08_clean_descendant_functions.R")

# ---- 1. Analysis and figure settings ----
FIG_DIR  <- "HumanTM/figures/GSEA"
GSEA_QS2 <- "HumanTM/GSEA_result.qs2"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

SCORE <- "nes"           # "logp" = signed -log10(P); "nes" = NES
CLEAN_PATHWAY <- TRUE   # Remove redundant descendant GO terms within each cell type.
MIN_DESC <- 1

cell_order <- c(
  "TM-BeamA", "TM-BeamB", "TM-CS", "TM-JCT", "TM-Fib", "TM-Myo", "TM-Uveal",
  "CM", "Pericyte", "Melanocyte", "Schmy", "SchNmy",
  "scEndo", "vEndo", "Mast cell", "Macrophage", "T/NK cell"
)

keywords_main <- list(
  "Endoplasmic Reticulum" = c("endoplasmic reticulum stress", "ERAD", "ER to Golgi",
                              "ER overload response", "ER to cytosol", "unfolded protein response"),
  "Autophagy & Mitophagy" = c("autophagy", "autophagosome", "mitophagy", "mitochondria"),
  "Inflammatory Signals"  = "inflammatory response",
  "Interleukin Related"   = "interleukin",
  "Cell Death Related"    = c("cell death", "apoptosis", "ferroptosis"),
  "Calcium Related"       = c("calcineurin", "calcium channel", "calcium ion"),
  "MAPK Related"          = c("p38", "ERK1 and ERK2", "JUN kinase"),
  "Metal Ion"             = c("copper ion", "iron ion", "zinc ion", "selenium ion", "magnesium ion",
                              "sodium ion", "potassium ion", "manganese ion", "mercury ion",
                              "lead ion", "cadmium ion")
)

group_colors <- c(
  "Endoplasmic Reticulum" = "#8dd3c7",
  "Inflammatory Signals"  = "#fb8072",
  "Calcium Related"       = "#80b1d3",
  "Interleukin Related"   = "#bc80bd",
  "Cell Death Related"    = "#b3de69",
  "Autophagy & Mitophagy" = "#ffed6f",
  "MAPK Related"          = "#fdb462",
  "Metal Ion"             = "#fccde5"
)

# ---- 2. Build pathway score matrices ----
clip_matrix <- function(mat, low, high) pmax(pmin(mat, high), low)

prepare_go_df <- function(go_df, score = c("logp", "nes")) {
  score <- match.arg(score)
  lv <- cell_order[cell_order %in% unique(go_df$celltype)]
  go_df %>%
    mutate(direction          = ifelse(NES > 0, 1, -1),
           significance_score = if (score == "nes") NES else -log10(pvalue) * direction,
           celltype           = factor(celltype, levels = lv)) %>%
    filter(!is.na(celltype)) %>%
    arrange(celltype)
}

go_to_matrix <- function(go_df, clean_pathway = TRUE, min_desc = 1, clip = c(-5, 5)) {
  if (clean_pathway) go_df <- clean_descendants_by_celltype(go_df, min_desc)
  go_df %>%
    group_by(celltype, Description) %>%
    summarize(score = mean(significance_score), .groups = "drop") %>%
    pivot_wider(names_from = Description, values_from = score, values_fill = 0) %>%
    column_to_rownames("celltype") %>%
    as.matrix() %>%
    clip_matrix(clip[1], clip[2]) %>%
    t()
}

assign_group <- function(term, keyword_map) {
  for (group in names(keyword_map)) {
    if (any(str_detect(term, regex(keyword_map[[group]], ignore_case = TRUE)))) return(group)
  }
  "Other"
}

wrap_labels <- function(x, width = 60) {
  vapply(x, function(y) paste(strwrap(y, width = width), collapse = "\n"),
         character(1), USE.NAMES = FALSE)
}

# ---- 3. Heatmap and export helpers ----
build_annotation <- function(groups, group_colors) {
  HeatmapAnnotation(
    Pathways = groups,
    col = list(Pathways = group_colors),
    which = "row",
    show_annotation_name = FALSE,
    border = TRUE,
    gp = gpar(col = "black", lwd = 0.5)
  )
}

plot_go_heatmap <- function(
    mat, row_ann,
    breaks = c(
      -3, -2, -1.67, -1.33, -1,
      0,
      1, 1.33, 1.67, 2, 3
    ),
    colors = c(
      "#2369BD", "#5B84BD", "#87A0C4",
      "#AFBCD1", "#D9DCE5", "#FAF5F4",
      "#ECD3D2", "#DBABA8", "#CC8582",
      "#BB5E5D", "#A9373B"
    ),
    legend_name = "NES"
) {
  Heatmap(
    mat,
    name = legend_name,
    col = colorRamp2(breaks, colors),
    cluster_rows = FALSE, cluster_columns = FALSE,
    show_row_names = TRUE, show_column_names = TRUE,
    row_names_side = "left", column_names_rot = 45,
    row_names_gp = gpar(fontsize = 10, lineheight = 0.5),
    column_names_gp = gpar(fontsize = 12),
    right_annotation = row_ann,
    heatmap_legend_param = list(
      at = c(min(breaks), 0, max(breaks)),
      labels = c("Down-reg", "No Sig.", "Up-reg")
    ),
    rect_gp = gpar(col = "black", lwd = 0.5)
  )
}

make_keyword_heatmap <- function(go_df, keywords, p_cutoff = 0.05, wrap_width = 60,
                                 score = c("logp", "nes"),
                                 clean_pathway = CLEAN_PATHWAY, min_desc = MIN_DESC) {
  score <- match.arg(score)
  clip  <- if (score == "nes") c(-3, 3) else c(-5, 5)

  go_sel <- go_df %>%
    filter(pvalue < p_cutoff) %>%
    prepare_go_df(score = score)

  if (nrow(go_sel) == 0) return(NULL)

  mat <- go_to_matrix(
    go_sel, clean_pathway = clean_pathway, min_desc = min_desc, clip = clip
  )
  if (nrow(mat) == 0 || ncol(mat) == 0) return(NULL)

  groups <- unname(vapply(rownames(mat), assign_group, character(1), keyword_map = keywords))
  rownames(mat) <- wrap_labels(rownames(mat), wrap_width)

  plot_go_heatmap(
    mat, build_annotation(groups, group_colors),
    legend_name = if (score == "nes") "NES" else "Significancy"
  )
}

save_heatmap_dual <- function(ht, name, w, h, right_pad, title, res = 200) {
  draw_it <- function() {
    draw(ht,
         padding = unit(c(5, right_pad, 5, 5), "mm"),
         column_title = title,
         column_title_gp = gpar(fontsize = 16))
  }
  png(file.path(FIG_DIR, paste0(name, ".png")), width = w, height = h, units = "in", res = res)
  draw_it(); invisible(dev.off())
  pdf(file.path(FIG_DIR, paste0(name, ".pdf")), width = w, height = h)
  draw_it(); invisible(dev.off())
}

# ---- 4. Load data and generate figures ----
gsea_df <- extract_gsea_df(qs2::qs_read(GSEA_QS2))

gsea_df %>%
  dplyr::select(-any_of(c("core_enrichment", "core_enrichment_symbol", "leading_edge")))

gsea_tm <- filter_go(gsea_df, keywords_main, celltype_pattern = "TM", ontology = NULL)
gsea_all <- filter_go(gsea_df, keywords_main, ontology = NULL)

jobs <- list(
  # TM celltypes only
  list(data = gsea_tm, p = 0.05, name = "gsea_heatmap_tm",
       w = 9,  h = 12, wrap = 65, pad = 40, res = 300,
       title = "GSEA, Glaucoma(Up-reg) v.s. Normal"),
  list(data = gsea_tm, p = 0.01, name = "gsea_heatmap_tm_001",
       w = 10,  h = 12, wrap = 90, pad = 70, res = 300,
       title = "GSEA, Glaucoma(Up-reg) v.s. Normal"),
  # all celltypes
  list(data = gsea_all, p = 0.05, name = "gsea_heatmap_allcelltype",
       w = 13, h = 16, wrap = 75, pad = 60, res = 200,
       title = "GSEA, Glaucoma(Up-reg) v.s. Normal (All)"),
  list(data = gsea_all, p = 0.01, name = "gsea_heatmap_allcelltype_p001",
       w = 12, h = 11, wrap = 75, pad = 60, res = 200,
       title = "GSEA, Glaucoma(Up-reg) v.s. Normal (All)")
)

for (j in jobs) {
  ht <- make_keyword_heatmap(j$data, keywords_main, p_cutoff = j$p, wrap_width = j$wrap,
                             score = SCORE, clean_pathway = CLEAN_PATHWAY)
  if (is.null(ht)) {
    message("Skip: ", j$name, " (no matching pathways)")
    next
  }

  save_heatmap_dual(ht, j$name, w = j$w, h = j$h, right_pad = j$pad,
                    title = j$title, res = j$res)
}
