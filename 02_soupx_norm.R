options(future.globals.maxSize = 100 * 1024^3)

library(Seurat)
library(tidyr)
library(dplyr)
library(plyr)

source(file.path(Sys.getenv("HUMANTM_CODE_DIR", "."), "00_pp_functions.R"))

# 1. Ambient RNA correction per Cell Ranger sample
count_path <- "HumanTM/cellranger"
out_path <- "HumanTM/soupx"

raw_file_list <- paste0(list.files(count_path, full.names = T), "/raw_feature_bc_matrix")
filter_file_list <- paste0(list.files(count_path, full.names = T), "/filtered_feature_bc_matrix")
sample_names <- sapply(strsplit(raw_file_list, "/"), `[`, 12)
sample_names

soupx_results <- lapply(seq_along(raw_file_list), function(i) {
  fun1_soupx_correct(
    raw_path    = raw_file_list[i],
    filter_path = filter_file_list[i],
    sample_name = sample_names[i],
    out_dir = out_path
  )
})

# 2. Merge corrected matrices and attach doublet metadata
soupx_root <- out_path
sample_ids <- list.dirs(soupx_root, recursive = FALSE, full.names = FALSE)

soupx_list <- lapply(sample_ids, function(sample_id) {

  data_dir <- file.path(soupx_root, sample_id)
  message("Reading: ", data_dir)

  counts <- Read10X(data.dir = data_dir)
  obj <- CreateSeuratObject(
    counts = counts,
    project = sample_id
  )

  obj$SampleID <- sample_id
  obj
})

names(soupx_list) <- sample_ids

soupx_merged <- merge(
  soupx_list[[1]],
  y = soupx_list[-1],
  add.cell.ids = sample_ids
)

soupx_merged <- JoinLayers(soupx_merged)

scr_meta <- read.csv('HumanTM/scr_meta_cellranger.csv', row.names = 1)
barcode <- sub("-[0-9]+$", "", rownames(scr_meta))
rownames(scr_meta) <- paste0(scr_meta$sample, "_", barcode)
head(rownames(scr_meta))
table(rownames(scr_meta) %in% colnames(soupx_merged))

length(rownames(scr_meta))
length(colnames(soupx_merged))

scr_meta_sub <- scr_meta[, c("doublet_scores", "predicted_doublets")]
seurat_obj <- AddMetaData(soupx_merged, metadata = scr_meta_sub)
seurat_obj$batch <- ifelse(
  seurat_obj$SampleID %in% c(
    "GTM1", "GTM2", "GTM3", "GTM4",
    "NTM1", "NTM2", "NTM3", "NTM4"
  ), 1, 2)

qs2::qs_save(seurat_obj, 'HumanTM/soupx_raw.qs2')

# 3. Quality control, normalization and integration
library(future)
options(future.rng.onMisuse = "ignore",
        future.globals.maxSize = 100 * 1024^3)

library(Seurat)
library(sctransform)
library(glmGamPoi)
library(harmony)
library(scCustomize)

source(file.path(Sys.getenv("HUMANTM_CODE_DIR", "."), "00_preprocessing_functions.R"))

data_raw <- qs2::qs_read("HumanTM/soupx_raw.qs2")

data_filt <- fun2_filter(data_raw)

remove(data_raw)
gc()

data_norm <- fun3_harmony_integrate(data_filt, high_variable = 5000, res = 0.85, groupbyvar = "SampleID")

# qs2::qs_save(data_norm, "HumanTM/soupx_norm.qs2")


# 4. Attach donor metadata
sample_meta <- data.frame(
  SampleID = c(
    "NTM1", "NTM3", "NTM4", "NTM5", "NTM6", "NTM7", "NTM8",
    "GTM1", "GTM2", "GTM3", "GTM4", "GTM5", "GTM6", "GTM7"
  ),

  Age = c(
    79, 67, 63, 77, 88, 67, 85,
    79, 74, 80, 82, 80, 95, 72
  ),

  Gender = c(
    "Male", "Male", "Female", "Male", "Male", "Female", "Female",
    "Male", "Female", "Male", "Male", "Male", "Female", "Male"
  ),

  Ancestry = rep("European descent", 14),

  Batch = c(
    1, 1, 1, 2, 2, 2, 2,
    1, 1, 1, 1, 2, 2, 2
  )
)

sample_meta

idx <- match(
  data_norm2$SampleID,
  sample_meta$SampleID
)

data_norm$age      <- sample_meta$Age[idx]
data_norm$gender   <- sample_meta$Gender[idx]
data_norm$ancestry <- sample_meta$Ancestry[idx]
data_norm$batch    <- sample_meta$Batch[idx]

data_norm$sample <- data_norm$SampleID
data_norm$condition <- substr(data_norm$sample, 1, 3)

qs2::qs_save(data_norm, 'HumanTM/soupx_norm.qs2')