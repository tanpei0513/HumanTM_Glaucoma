library(Seurat)
library(SingleCellExperiment)
library(miloR)
library(dplyr)
library(ggplot2)
library(ggrastr)

options(future.globals.maxSize = 100 * 1024^3)

FIG_DIR <- "HumanTM/figures/milo"
MILO_DIR <- "HumanTM/milo"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(MILO_DIR, recursive = TRUE, showWarnings = FALSE)

# 1. Load data and convert to Milo
seu <- qs2::qs_read("HumanTM/soupx_anno.qs2")
sce <- as.SingleCellExperiment(seu)

# Keep embeddings in the same cell order as sce
reducedDim(sce, "HARMONY") <- Embeddings(seu, "harmony")[
  colnames(sce), , drop = FALSE
]

if ("umap" %in% Reductions(seu)) {
  reducedDim(sce, "UMAP") <- Embeddings(seu, "umap")[
    colnames(sce), , drop = FALSE
  ]
}

milo_obj <- Milo(sce)

# 2. Build graph and neighbourhoods
milo_obj <- buildGraph(
  milo_obj, k = 30, d = 30, reduced.dim = "HARMONY"
)

milo_obj <- makeNhoods(
  milo_obj,
  prop = 0.1,
  k = 30,
  d = 30,
  refined = TRUE,
  reduced_dims = "HARMONY"
)

plotNhoodSizeHist(milo_obj)

# 3. Count cells in each neighbourhood by sample
cell_meta <- as.data.frame(colData(milo_obj))

stopifnot(
  nrow(cell_meta) == ncol(milo_obj),
  "SampleID" %in% colnames(cell_meta),
  !anyNA(cell_meta$SampleID)
)

milo_obj <- countCells(
  milo_obj,
  samples = "SampleID",
  meta.data = cell_meta
)

print(dim(nhoodCounts(milo_obj)))
print(colnames(nhoodCounts(milo_obj)))

# 4. Build one row per sample for the statistical model
milo_design <- cell_meta %>%
  transmute(
    sample = as.character(SampleID),
    condition = substr(sample, 1, 3),
    batch = ifelse(
      sample %in% c(
        "GTM1", "GTM2", "GTM3", "GTM4",
        "NTM1", "NTM2", "NTM3", "NTM4"
      ),
      "1", "2"
    )
  ) %>%
  distinct() %>%
  as.data.frame()

milo_design$condition <- factor(
  milo_design$condition,
  levels = c("NTM", "GTM")
)
milo_design$batch <- factor(milo_design$batch)
rownames(milo_design) <- milo_design$sample

# Match design rows to neighbourhood-count columns
sample_order <- colnames(nhoodCounts(milo_obj))

stopifnot(
  length(sample_order) > 0,
  all(sample_order %in% rownames(milo_design))
)

milo_design <- milo_design[sample_order, , drop = FALSE]

stopifnot(identical(
  rownames(milo_design),
  colnames(nhoodCounts(milo_obj))
))

print(milo_design)

# 5. Calculate distances in the same embedding used for the graph
milo_obj <- calcNhoodDistance(
  milo_obj, d = 30, reduced.dim = "HARMONY"
)

# 6. Test differential abundance
da_results <- testNhoods(
  milo_obj,
  design = ~ batch + condition,
  design.df = milo_design,
  fdr.weighting = "graph-overlap"
)

# 7. Annotate neighbourhoods by cell type
stopifnot("celltype_final" %in% colnames(colData(milo_obj)))

da_res <- annotateNhoods(
  milo_obj,
  da_results,
  coldata_col = "celltype_final"
)

milo_obj <- buildNhoodGraph(milo_obj)

# 8. Prepare neighbourhood annotations and plots

cell_order <- c(
  "TM-BeamA", "TM-BeamB", "TM-CS", "TM-JCT", "TM-Fib",  "TM-Myo","TM-Uveal",
  "CM", "Pericyte", "Melanocyte", "Schmy", "SchNmy",
  "scEndo", "vEndo", "Mast cell", "Macrophage", "T/NK cell"
)

da_res_plot <- da_res %>%
  mutate(
    celltype = ifelse(
      celltype_final_fraction < 0.8,
      "Mixed",
      as.character(celltype_final)
    ),
    DA = case_when(
      PValue < 0.05 & logFC > 0 ~ "GTM enriched",
      PValue < 0.05 & logFC < 0 ~ "NTM enriched",
      TRUE ~ "NS"
    )
  ) %>%
  mutate(celltype = factor(celltype, levels = rev(cell_order))) %>%
  arrange(celltype, SpatialFDR)

print(head(da_res_plot))
print(table(da_res_plot$DA))

# Volcano plot (nominal P values)
ggplot(da_res_plot, aes(logFC, -log10(PValue))) +
  geom_point(aes(color = DA), alpha = 0.6) +
  theme_bw() +
  labs(x = "log2 fold change (GTM vs NTM)",
       y = "-log10(P value)")

# Beeswarm plot grouped by the original neighbourhood cell-type label
p <- plotDAbeeswarm(da_res_plot, group.by = "celltype_final") +
  ggplot2::scale_colour_gradient2(
    low = "#4DBBD5",
    mid = "grey80",
    high = "#E64B35",
    midpoint = 0,
    name = "logFC"
  ) +
  xlab('') +
  ggplot2::geom_hline(
    yintercept = 0,
    colour = "black",
    linetype = "dashed",
    linewidth = 0.8
  ) +
  ggplot2::theme(
    panel.grid.major = ggplot2::element_line(
      colour = "grey60", linetype = "dashed",linewidth = 0.4
    ),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(
      colour = "black"
    ),
    text = element_text(colour = "black"),
    axis.text = element_text(colour = "black"),
    axis.title = element_text(colour = "black")
  )
p

ggsave(
  file.path(FIG_DIR, "milo_beewarm.png"),
  plot = p,
  width = 6, height = 8,
  units = "in", dpi = 300
)

ggsave(
  file.path(FIG_DIR, "milo_beewarm.pdf"),
  plot = p,
  width = 6, height = 8,
  units = "in"
)

# Neighbourhood graph (SpatialFDR threshold = 0.1)
p <- plotNhoodGraphDA(
  milo_obj,
  da_res,
  alpha = 0.1,
  size_range = c(2, 7),
  node_stroke = 0.2
) +
  scale_fill_gradient2(
    low = "#4DBBD5",
    mid = "white",
    high = "#E64B35",
    midpoint = 0,
    limits = c(-3, 3),
    oob = scales::squish,
    name = "logFC"
  ) +
  coord_equal()
# Rasterize the graph layers for the PDF export.
p_raster <- p
for (i in seq_along(p_raster$layers)) {
  p_raster$layers[[i]] <- ggrastr::rasterise(
    p_raster$layers[[i]], dpi = 300
  )
}

ggsave(
  file.path(FIG_DIR, "milo_map.png"),
  plot = p,
  width = 6, height = 6,
  units = "in", dpi = 300
)

ggsave(
  file.path(FIG_DIR, "milo_map.pdf"),
  plot = p_raster,
  width = 6, height = 8,
  units = "in"
)

# 9. Save differential abundance results and Milo object
qs2::qs_save(da_results, file.path(MILO_DIR, "milo_da_results.qs2"))
qs2::qs_save(da_res, file.path(MILO_DIR, "milo_da_res.qs2"))
qs2::qs_save(milo_obj, file.path(MILO_DIR, "milo_obj.qs2"))
