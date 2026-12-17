options(future.globals.maxSize = 100 * 1024^3)

library(Seurat)
library(tidyr)
library(dplyr)
library(plyr)

library(sctransform)
library(glmGamPoi)
library(harmony)

# Estimate and remove ambient RNA; save corrected counts and a contamination summary.
fun1_soupx_correct <- function(
    raw_path,
    filter_path,
    sample_name,
    out_dir,
    cluster_res = 0.3
) {

  message("\n==============================")
  message("Processing sample: ", sample_name)
  message("==============================")

  raw_count <- Seurat::Read10X(raw_path)
  filter_count <- Seurat::Read10X(filter_path)

  message("  Raw droplets: ", ncol(raw_count))
  message("  Filtered cells: ", ncol(filter_count))

  message("  Running quick Seurat clustering...")

  obj <- CreateSeuratObject(counts = filter_count) %>%
    NormalizeData(verbose = FALSE) %>%
    FindVariableFeatures(verbose = FALSE) %>%
    ScaleData(verbose = FALSE) %>%
    RunPCA(verbose = FALSE) %>%
    FindNeighbors(verbose = FALSE) %>%
    FindClusters(
      algorithm = 2,
      resolution = cluster_res,
      verbose = FALSE
    )

  message("  Running SoupX...")

  sc <- SoupX::SoupChannel(
    raw_count,
    filter_count
  )

  sc <- SoupX::setClusters(
    sc,
    setNames(
      obj$seurat_clusters,
      colnames(obj)
    )
  )

  sc <- SoupX::autoEstCont(
    sc,
    doPlot = FALSE,
    forceAccept = TRUE
  )

  rho <- mean(
    sc$metaData$rho,
    na.rm = TRUE
  )

  message(
    "  Estimated rho: ",
    round(rho, 4),
    " (",
    round(rho * 100, 2),
    "%)"
  )

  out <- SoupX::adjustCounts(
    sc,
    roundToInt = TRUE
  )

  total_counts_before <- sum(filter_count)
  total_counts_after  <- sum(out)

  counts_removed <-
    total_counts_before -
    total_counts_after

  fraction_removed <-
    counts_removed /
    total_counts_before

  percent_removed <-
    fraction_removed * 100

  before_cell <- Matrix::colSums(filter_count)
  after_cell  <- Matrix::colSums(out)

  cell_fraction_removed <-
    (before_cell - after_cell) /
    before_cell

  out_path <- file.path(
    out_dir,
    sample_name
  )

  dir.create(
    out_path,
    recursive = TRUE,
    showWarnings = FALSE
  )

  DropletUtils::write10xCounts(
    path = out_path,
    x = methods::as(
      out,
      "dgCMatrix"
    ),
    barcodes = colnames(out),
    overwrite = TRUE,
    type = "sparse",
    version = "3"
  )

  rho_summary <- data.frame(
    sample = sample_name,

    n_cells = ncol(filter_count),
    n_genes = nrow(filter_count),

    rho = rho,
    rho_percent = rho * 100,

    total_counts_before = total_counts_before,
    total_counts_after = total_counts_after,
    counts_removed = counts_removed,

    fraction_removed = fraction_removed,
    percent_removed = percent_removed,

    mean_cell_fraction_removed =
      mean(
        cell_fraction_removed,
        na.rm = TRUE
      ),

    median_cell_fraction_removed =
      median(
        cell_fraction_removed,
        na.rm = TRUE
      ),

    min_cell_fraction_removed =
      min(
        cell_fraction_removed,
        na.rm = TRUE
      ),

    max_cell_fraction_removed =
      max(
        cell_fraction_removed,
        na.rm = TRUE
      )
  )

  write.csv(
    rho_summary,
    file.path(
      out_path,
      "soupx_summary.csv"
    ),
    row.names = FALSE
  )

  message(
    "  Counts removed: ",
    format(counts_removed, big.mark = ","),
    " / ",
    format(total_counts_before, big.mark = ","),
    " (",
    round(percent_removed, 2),
    "%)"
  )

  message("  Done: ", sample_name)

  return(
    invisible(
      list(
        out_path = out_path,
        rho_summary = rho_summary
      )
    )
  )
}

# Calculate QC metrics and filter nuclei using the original thresholds.
fun2_filter <- function(seurat_data) {
  message("Filtering low-quality cells...")

  # Ensure required columns exist
  required <- c("nFeature_RNA", "nCount_RNA", "doublet_scores", "predicted_doublets")
  missing  <- setdiff(required, colnames(seurat_data@meta.data))
  if (length(missing)) {
    stop("Missing meta columns: ", paste(missing, collapse = ", "))
  }

  # Calculate QC metrics if not already present
  if (!"percent.mt" %in% colnames(seurat_data@meta.data)) {
    seurat_data <- PercentageFeatureSet(seurat_data, pattern = "^MT-", col.name = "percent.mt")
  }
  if (!"log10GenesPerUMI" %in% colnames(seurat_data@meta.data)) {
    seurat_data$log10GenesPerUMI <- log10(seurat_data$nFeature_RNA) / log10(seurat_data$nCount_RNA)
  }

  # Apply filtering thresholds
  seurat_filt <- subset(
    seurat_data,
    subset = (
      nFeature_RNA >= 400 &
        nFeature_RNA <= 5000 &
        nCount_RNA >= 800 &
        percent.mt <= 5 &
        log10GenesPerUMI >= 0.85 &
        predicted_doublets == 'False' &
        doublet_scores < 0.25
    )
  )

  message("Remaining cells: ", ncol(seurat_filt))
  return(seurat_filt)
}

# SCTransform normalization, PCA, Harmony integration and clustering.
fun3_harmony_integrate <- function(
    seurat_objects,
    harmony = TRUE,
    high_variable = 3000,
    groupbyvar = "sample",
    npcs = 30,
    res = 0.3) {

  message("Running SCTransform + Harmony integration...")

  message(Sys.time(), " | Step: Merging Seurat objects...")
  t0 <- Sys.time()
  if (length(seurat_objects) > 1) {
    seurat_data <- merge(seurat_objects[[1]], y = seurat_objects[-1])
  } else {
    seurat_data <- seurat_objects
  }
  message("  -> Merge done. Elapsed: ", round(difftime(Sys.time(), t0, units = "secs"), 1), " sec")

  if (!"percent.mt" %in% colnames(seurat_data@meta.data)) {
    stop("Missing 'percent.mt' column in metadata.")
  }

  message(Sys.time(), " | Step: SCTransform...")
  t0 <- Sys.time()
  seurat_data <- seurat_data %>%
    SCTransform(
      vst.flavor = "v2",
      method = "glmGamPoi",
      vars.to.regress = "percent.mt",
      verbose = FALSE,
      return.only.var.genes = TRUE,
      variable.features.n = high_variable
    )
  message("  -> SCTransform done. Elapsed: ", round(difftime(Sys.time(), t0, units = "secs"), 1), " sec")
  message("  -> VariableFeatures set by SCT: ", length(VariableFeatures(seurat_data)))

  message(Sys.time(), " | Step: RunPCA...")
  t0 <- Sys.time()
  seurat_data <- seurat_data %>%
    RunPCA(npcs = npcs, verbose = FALSE)
  message("  -> RunPCA done. Elapsed: ", round(difftime(Sys.time(), t0, units = "secs"), 1), " sec")
  message("  -> Reductions present: ", paste(names(seurat_data@reductions), collapse = ", "))

  # Harmony-based integration
  if (harmony) {
    if (!groupbyvar %in% colnames(seurat_data@meta.data)) {
      stop("Missing '", groupbyvar, "' column in metadata.")
    }
    if (!"pca" %in% names(seurat_data@reductions)) {
      stop("PCA reduction not found — RunPCA must complete before RunHarmony.")
    }
    message(Sys.time(), " | Step: RunHarmony (group by: ", groupbyvar, ")...")
    t0 <- Sys.time()
    seurat_data <- seurat_data %>%
      RunHarmony(
        group.by.vars = groupbyvar,
        reduction.use = "pca"
      )
    message("  -> RunHarmony done. Elapsed: ",
            round(difftime(Sys.time(), t0, units = "secs"), 1), " sec")

    # scale.data no longer needed once Harmony embeddings + projected loadings exist
    message(Sys.time(), " | Step: DietSeurat (dropping scale.data)...")
    t0 <- Sys.time()
    seurat_data <- DietSeurat(
      seurat_data,
      scale.data = FALSE,
      assays = c("SCT", "RNA"),
      dimreducs = Reductions(seurat_data)  # keep pca + harmony
    )
    message("  -> DietSeurat done. Elapsed: ", round(difftime(Sys.time(), t0, units = "secs"), 1), " sec")

    message(Sys.time(), " | Step: RunUMAP...")
    t0 <- Sys.time()
    seurat_data <- seurat_data %>%
      RunUMAP(
        reduction = "harmony",
        dims = 1:npcs,
        seed.use = 214
      )
    message("  -> RunUMAP done. Elapsed: ", round(difftime(Sys.time(), t0, units = "secs"), 1), " sec")

    message(Sys.time(), " | Step: FindNeighbors...")
    t0 <- Sys.time()
    seurat_data <- seurat_data %>%
      FindNeighbors(reduction = "harmony")
    message("  -> FindNeighbors done. Elapsed: ", round(difftime(Sys.time(), t0, units = "secs"), 1), " sec")

    message(Sys.time(), " | Step: FindClusters...")
    t0 <- Sys.time()
    seurat_data <- seurat_data %>%
      FindClusters(resolution = res, random.seed = 21)
    message("  -> FindClusters done. Elapsed: ", round(difftime(Sys.time(), t0, units = "secs"), 1), " sec")

  } else {
    # No Harmony requested — safe to diet here since nothing downstream needs scale.data
    message(Sys.time(), " | Step: DietSeurat (dropping scale.data)...")
    t0 <- Sys.time()
    seurat_data <- DietSeurat(
      seurat_data,
      scale.data = FALSE,
      assays = c("SCT", "RNA"),
      dimreducs = Reductions(seurat_data)
    )
    message("  -> DietSeurat done. Elapsed: ", round(difftime(Sys.time(), t0, units = "secs"), 1), " sec")
  }

  message("Integration complete.")
  return(seurat_data)
}

# Transfer subset annotations to the parent object by barcode.
assign_celltype <- function(
    data_all,
    data_sub,
    all_col = "celltype2",
    sub_col = "celltype2",
    fallback_col = "celltype1"
) {

  # Extract metadata
  meta_all <- data_all@meta.data
  meta_sub <- data_sub@meta.data

  # Initialize celltype2 using celltype1
  meta_all[[all_col]] <- as.character(meta_all[[fallback_col]])

  # Find matching cells
  matched_cells <- intersect(
    rownames(meta_all),
    rownames(meta_sub)
  )

  # Transfer annotations from subset
  meta_all[matched_cells, all_col] <- as.character(
    meta_sub[matched_cells, sub_col]
  )

  message("Total cells: ", nrow(meta_all))
  message("Matched cells: ", length(matched_cells))
  message("Unmatched cells: ", nrow(meta_all) - length(matched_cells))

  return(meta_all)
}

# Rank cluster markers with COSG and exclude selected gene prefixes.
get_cosg_top_markers <- function(
    obj,
    assay           = "SCT",
    slot            = "data",
    groups          = "all",
    mu              = 5,
    n_genes_user    = 100,   # pull extra so filtering still leaves n_top
    n_top           = 50,
    exclude_pattern = "^(MT|LINC|MIR|ENSG)"
) {

  library(COSG)

  # COSG needs a dgCMatrix
  obj[[assay]]@data <- as(obj[[assay]]@data, "dgCMatrix")

  marker_cosg <- COSG::cosg(
    obj,
    groups       = groups,
    assay        = assay,
    slot         = slot,
    mu           = mu,
    n_genes_user = n_genes_user
  )

  top_list <- lapply(colnames(marker_cosg$names), function(g) {
    genes <- marker_cosg$names[, g]
    genes <- genes[!is.na(genes)]
    if (!is.null(exclude_pattern)) {
      genes <- genes[!grepl(exclude_pattern, genes, ignore.case = TRUE)]
    }
    head(genes, n_top)
  })
  names(top_list) <- colnames(marker_cosg$names)

  top_list
}
