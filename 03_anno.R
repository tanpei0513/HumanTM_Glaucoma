library(Seurat)
library(scCustomize)
library(COSG)
library(ggplot2)

source(file.path(Sys.getenv("HUMANTM_CODE_DIR", "."), "00_pp_functions.R"))

# 1. Broad annotation using known markers and COSG
data_norm <- qs2::qs_read('HumanTM/soupx_norm.qs2')

features <- c(
  "BMP5", "RARRES1", # Beam-A
  "TMEFF2", # Beam-B
  "COL4A4", # CS
  "ANGPTL7", "RSPO4","CEMIP", # JCT
  "TAGLN", "ACTA2", "RGS5", # Myo, Fib
  "APOD", "IGFBP5", # Uveal
  "CHRM3", "MYH11", # CM
  "PDGFRB", "TRPC4", "NOTCH3", # Pericyte
  "DCT", "MLANA", "TYRP1", "TYR", # Melanocyte
  "MPZ",
  "SCN7A", # SchNmy
  "SMAD1", "FLT4", # scEndo
  "VWF", "FLT1", "SEC14L1", # vEndo
  "KIT", "CPA3",
  "CD163", # Macrophage
  "IL7R", "ITK"
)

Idents(data_norm) <- "SCT_snn_res.0.85"
# Preserve the sparse SCT data representation in the parent object.
data_norm[["SCT"]]@data <- as(data_norm[["SCT"]]@data, "dgCMatrix")

top_list <- get_cosg_top_markers(data_norm, n_genes_user = 50, n_top = 50)

scCustomize::DimPlot_scCustom(
  data_norm,
  reduction = "umap",
  cells.highlight = WhichCells(data_norm, expression = seurat_clusters == "24"),
  label = T,
  raster = T,
  label.size = 6
)

VlnPlot_scCustom(
  data_norm,
  features = c(
    "TAGLN", "ACTA2", "RGS5" # Myo, Fib
  ),
  group.by = 'SCT_snn_res.0.85'
)

cl = '26'
top_list[[cl]]
features[features %in% top_list[[cl]]]

cluster_map <- c(
  "0"  = "SchNmy",
  "1"  = "CM",
  "2"  = "TM-Myo",
  "3"  = "TM-BeamA",
  "4"  = "CM",
  "5"  = "TM-Fib",
  "6"  = "TM-JCT",
  "7"  = "Melanocyte",
  "8"  = "TM-BeamB",
  "9"  = "CM", 
  "10" = "SchNmy",
  "11" = "TM-BeamA",
  "12" = "TM-Uveal",
  "13" = "CM", 
  "14" = "Macrophage",
  "15" = "TM-Myo",
  "16" = "Macrophage",
  "17" = "CM",
  "18" = "Schmy",
  "19" = "vEndo",
  "20" = "Melanocyte",
  "21" = "TM-JCT",
  "22" = "Pericyte",
  "23" = "CM",
  "24" = "TM-JCT",
  "25" = "scEndo",
  "26" = "TM-BeamA",
  "27" = "T/NK cell",
  "28" = "TM-BeamA",
  "29" = "TM-CS",
  "30" = "Mast cell",
  "31" = "CM",
  "32" = "SchNmy",
  "33" = "CM",
  "34" = "TM-BeamA",
  "35" = "TM-JCT",
  "36" = "TM-JCT"
)

data_norm$celltype_final <- plyr::mapvalues(
  data_norm$SCT_snn_res.0.85,
  from = names(cluster_map),
  to   = cluster_map
)

DimPlot_scCustom(
  data_norm,
  group.by = 'celltype_final',
  label = TRUE
)

qs2::qs_save(data_norm, 'HumanTM/soupx_anno.qs2')
