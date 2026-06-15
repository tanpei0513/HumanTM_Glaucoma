## --- 0. Libraries -------------------------------------------------------------
library(Seurat)
library(harmony)
library(COSG)
library(Matrix)
library(scCustomize)
library(ggplot2)

## --- 1. Load data -------------------------------------------------------------
data_norm <- qs::qread("./data/data_norm.qs")
# data_filt <- qs::qread("./data/data_filt.qs")
# data_all  <- qs::qread("./data/data_raw.qs")


## --- 2. Get markers from COSG ----
marker_cosg <- COSG::cosg(
  data_norm,
  groups = "all",
  assay  = "SCT",
  slot   = "data",
  mu     = 1,
  n_genes_user = 1000
)

data_filt$seurat_cluster <- data_norm$SCT_snn_res.0.6
Idents(data_filt) <- 'seurat_cluster'
marker_cosg<-cosg(
  data_filt,
  groups='all',
  assay='RNA',
  slot='counts',
  mu=1,
  n_genes_user=1000)


## --- 3. UMAP--------------------------------------------


## 3. Known Marker list 
features <- c(
  "BMP5", "RARRES1",
  "TMEFF2",
  "COL4A4",
  "ANGPTL7", "RSPO4",
  "TAGLN", "ACTA2", "RGS5",
  "APOD", "IGFBP5",
  "CHRM3", "MYH11",
  "PDGFRB", "TRPC4",
  "DCT", "MLANA", "TYRP1",
  "MPZ",
  "SCN7A",
  "SMAD1",
  "VWF", "FLT1", "SEC14L1",
  "KIT", "CPA3",
  "CD163",
  "IL7R", "ITK"
)

## --- 4. COSG markers identification -------------------
Idents(data_norm) <- "SCT_snn_res.0.85"
data_norm[["SCT"]]@data <- as(data_norm[["SCT"]]@data, "dgCMatrix")

marker_cosg <- cosg(
  data_norm,
  groups = "all",
  assay  = "SCT",
  slot   = "data",
  mu     = 5,
  n_genes_user = 50
)

top_list<-c()
for (group in colnames(marker_cosg$names)) {
  # all genes for this group (in ranked order from COSG)
  genes_group <- marker_cosg$names[, group]
  genes_group <- genes_group[!is.na(genes_group)]  # drop NAs just in case
  
  # 1) remove non-coding genes (MT*, LINC*, MIR*)
  keep <- !grepl("^(MT|LINC|MIR|ENSG)", genes_group, ignore.case = TRUE)
  genes_group_filt <- genes_group[keep]
  
  # 2) take top 10
  top_i <- head(genes_group_filt, 10)
  
  top_list <- c(top_list, top_i)
}

DotPlot(data_norm, 
        assay = 'SCT',
        scale=TRUE,
        features =  unique(top_list)) + RotatedAxis()

## --- 5. Cluster annotation map  -----------------------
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

Idents(data_norm) <- "SCT_snn_res.0.85"
Stacked_VlnPlot(data_norm, "CHRM3")

data_norm$celltype <- plyr::mapvalues(
  data_norm$SCT_snn_res.0.85,
  from = names(cluster_map),
  to   = cluster_map
)

Idents(data_norm) <- "celltype"
Stacked_VlnPlot(data_norm, "ACTA2")

## UMAP: before/after annotation 
DimPlot_scCustom(data_norm, group.by = "SCT_snn_res.0.85", label = TRUE)
DimPlot_scCustom(data_norm, group.by = "celltype", label = TRUE)

## --- 6. Save annotated data ------------------------------------------------
data_norm$condition <- substr(data_norm$sample, 1, 3)
data_norm$condition <- factor(data_norm$condition, levels = c("NTM", "GTM"))

cell_order <- c(
  "TM-BeamA", "TM-BeamB", "TM-CS", "TM-JCT", "TM-Fib",  "TM-Myo","TM-Uveal", 
  "CM", "Pericyte", "Melanocyte", "Schmy", "SchNmy",
  "scEndo", "vEndo", "Mast cell", "Macrophage", "T/NK cell"
)
data_norm$celltype <- factor(data_norm$celltype, levels = cell_order)

write.csv(data_norm@meta.data, "./data/meta_anno.csv")
qs::qsave(data_norm, "./data/data_anno_umap.qs")

data_filt <- qs::qread("./data/data_filt.qs")
data_filt@meta.data <- data_norm@meta.data
qs::qsave(data_filt, "./data/data_anno_full.qs")

## --- 7. TM subset ------------------------------------------------
data_norm <- qs::qread("./data/data_norm.qs")
data_tm <- subset(data_norm, subset = grepl("TM", data_norm$celltype))
table(data_tm$celltype)
 
data_tm_norm <- data_tm %>%
  # RunPCA(npcs = 30, verbose = FALSE) %>%
  RunHarmony(group.by.vars = "sample", assay.use = "SCT") %>%
  RunUMAP(reduction = "harmony", dims = 1:30) %>%
  RunTSNE(reduction = "harmony", dims = 1:30, perplexity = 15)

DimPlot_scCustom(
  data_tm_norm,
  reduction = "umap",
  group.by = "celltype",
  alpha = 0.5,
  pt.size = 2,
  raster = TRUE
)

qs::qsave(data_tm_norm, "./data/data_TM_umap.qs")

