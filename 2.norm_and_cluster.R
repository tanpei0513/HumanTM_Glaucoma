## --- 1. Library ----
library(future)
plan("multicore", workers = 12)
options(future.rng.onMisuse = "ignore",
        future.globals.maxSize = 100 * 1024^3)

library(Seurat)
library(sctransform)
library(glmGamPoi)
library(harmony)

library(openxlsx)
library(ggplot2)
library(ggforce)
library(tidyr)
library(dplyr)
library(plyr)

## --- 2. Functions ----

### Read AnnData and convert to Seurat
fun1_read_h5ad <- function(h5ad_file) {
  message("Reading h5ad file: ", h5ad_file)
  library(reticulate)
  anndata <- import("anndata")
  
  adata <- anndata$read_h5ad(h5ad_file)
  counts <- as.sparse(adata$X)
  rownames(counts) <- adata$obs_names
  colnames(counts) <- adata$var_names
  counts <- t(counts)
  meta <- adata$obs
  
  seurat_obj <- CreateSeuratObject(
    counts = counts,
    meta.data = meta
  )
  return(seurat_obj)
}


### Filter cells by QC metrics
fun2_filter <- function(seurat_data) {
  message("Filtering low-quality cells...")
  
  # Calculate QC metrics if not already present
  if (!"percent.mt" %in% colnames(seurat_data@meta.data)) {
    seurat_data <- PercentageFeatureSet(seurat_data, pattern = "^MT-", col.name = "percent.mt")
  }
  if (!"log10GenesPerUMI" %in% colnames(seurat_data@meta.data)) {
    seurat_data$log10GenesPerUMI <- log10(seurat_data$nFeature_RNA) / log10(seurat_data$nCount_RNA)
  }
  
  # Ensure required columns exist
  required <- c("nFeature_RNA", "nCount_RNA", "percent.mt", "log10GenesPerUMI", "doublet_scores")
  missing  <- setdiff(required, colnames(seurat_data@meta.data))
  if (length(missing)) {
    stop("Missing meta columns: ", paste(missing, collapse = ", "))
  }
  
  # Apply filtering thresholds
  seurat_filt <- subset(
    seurat_data,
    subset = (
      nFeature_RNA > 200 &
        nFeature_RNA <= 4000 &
        nCount_RNA >= 500 &
        percent.mt < 10 &
        log10GenesPerUMI > 0.85 &
        doublet_scores < 0.25
    )
  )
  
  message("Remaining cells: ", ncol(seurat_filt))
  return(seurat_filt)
}


### Normalize and integrate using Harmony
fun3_harmony_integrate <- function(
    seurat_objects,
    harmony = TRUE,
    high_variable = 5000,
    npcs = 30,
    res = 0.3) {
  
  message("Running SCTransform + Harmony integration...")
  
  # Merge multiple Seurat objects
  if (length(seurat_objects) > 1) {
    seurat_data <- merge(seurat_objects[[1]], y = seurat_objects[-1])
  } else {
    seurat_data <- seurat_objects
  }
  
  # SCTransform normalization
  if (!"percent.mt" %in% colnames(seurat_data@meta.data)) {
    stop("Missing 'percent.mt' column in metadata.")
  }
  seurat_data <- seurat_data %>%
    SCTransform(vst.flavor = "v2", vars.to.regress = "percent.mt", verbose = FALSE) %>%
    RunPCA(npcs = npcs, verbose = FALSE)
  
  # Harmony-based integration
  if (harmony) {
    if (!"batch" %in% colnames(seurat_data@meta.data)) {
      stop("Missing 'batch' column in metadata.")
    }
    
    # Use top variable genes (optional)
    if (!is.null(high_variable) && high_variable > 0) {
      seurat_data <- FindVariableFeatures(seurat_data, selection.method = "vst", nfeatures = high_variable)
      seurat_data <- subset(seurat_data, features = VariableFeatures(seurat_data))
    }
    
    # Run Harmony and downstream analysis
    seurat_data <- seurat_data %>%
      RunHarmony(group.by.vars = "batch", assay.use = "SCT") %>%
      RunUMAP(reduction = "harmony", dims = 1:npcs) %>%
      RunTSNE(reduction = "harmony", dims = 1:npcs, perplexity = 15) %>%
      FindNeighbors(reduction = "harmony", dims = 1:npcs) %>%
      FindClusters(resolution = res) %>%
      PrepSCTFindMarkers()
  }
  
  message("Integration complete.")
  return(seurat_data)
}


## --- 3. Main and Data Save-----

### Step 1: Read data
data_raw <- fun1_read_h5ad("./data/data_raw.h5ad")
qs::qsave(data_raw, './data/data_raw.qs')

### Step 2: Filter
data_filt <- fun2_filter(data_raw)
qs::qsave(data_filt, './data/data_filt.qs')

### Step 3: Normalize and integrate
data_norm <- fun3_harmony_integrate(data_filt, high_variable = 5000)
data_norm <- FindClusters(data_norm, resolution = 0.85)
qs::qsave(data_norm, './data/data_norm.qs')
