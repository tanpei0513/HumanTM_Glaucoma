library(Seurat)
library(dplyr)
library(DESeq2)
library(sva)
library(ggplot2)
library(EnhancedVolcano)
library(clusterProfiler)
library(org.Hs.eg.db)
library(org.Mm.eg.db)

# Aggregate counts by donor and cell type; ComBat-seq followed by DESeq2.
pseudo_bulk_deseq_pipeline <- function(
    seurat_obj,
    sample_col = "sample_id",
    celltype_col = "celltype",
    condition_col = "Condition",
    age_col = "age",
    gender_col = "gender",
    batch_col = "batch",
    min_cells = 25,
    control_cond = "control",
    treat_cond = "treat",
    return_list = TRUE
) {

  seurat_obj <- subset(
    seurat_obj,
    subset = !!as.name(condition_col) %in% c(control_cond, treat_cond)
  )

  meta <- seurat_obj@meta.data
  counts <- GetAssayData(seurat_obj, layer = "counts")

  meta <- meta %>%
    mutate(
      cell_id = colnames(seurat_obj),
      comb_id = paste0(!!sym(sample_col), "__", !!sym(celltype_col))
    )

  unique_combos <- meta %>%
    group_by(
      comb_id,
      !!sym(sample_col),
      !!sym(celltype_col),
      !!sym(condition_col),
      !!sym(batch_col),
      !!sym(age_col),
      !!sym(gender_col)
    ) %>%
    summarise(cells = list(cell_id), .groups = "drop") %>%
    mutate(cell_count = lengths(cells)) %>%
    filter(cell_count >= min_cells)

  if (nrow(unique_combos) == 0)
    stop("No pseudo-bulk groups with sufficient cell count.")

  bulk_mat_list <- lapply(seq_len(nrow(unique_combos)), function(i) {
    cell_ids <- unique_combos$cells[[i]]
    col_sum <- Matrix::rowSums(counts[, cell_ids, drop = FALSE])
    names(col_sum) <- NULL
    return(col_sum)
  })

  bulk_counts <- do.call(cbind, bulk_mat_list)
  colnames(bulk_counts) <- unique_combos$comb_id
  rownames(bulk_counts) <- rownames(counts)

  sample_info <- unique_combos %>%
    dplyr::select(
      comb_id,
      !!sym(sample_col),
      !!sym(celltype_col),
      !!sym(condition_col),
      !!sym(batch_col),
      !!sym(age_col),
      !!sym(gender_col)
    ) %>%
    as.data.frame()
  rownames(sample_info) <- sample_info$comb_id

  # Center and scale age for the DE model.
  sample_info[[age_col]] <- as.numeric(sample_info[[age_col]])
  sample_info$age_c <- scale(sample_info[[age_col]], center = TRUE, scale = TRUE)

  sample_info[[gender_col]] <- as.factor(sample_info[[gender_col]])
  sample_info[[condition_col]] <- relevel(as.factor(sample_info[[condition_col]]), ref = control_cond)
  sample_info[[batch_col]] <- as.factor(sample_info[[batch_col]])

  result_list <- list()

  for (ct in unique(sample_info[[celltype_col]])) {
    message("Processing cell type: ", ct)

    idx <- which(sample_info[[celltype_col]] == ct)
    sub_meta   <- sample_info[idx, ]
    sub_counts <- bulk_counts[, idx, drop = FALSE]

    keep_genes <- rowSums(sub_counts) >= 10
    sub_counts <- sub_counts[keep_genes, ]

    cond_counts <- table(sub_meta[[condition_col]])
    if (!all(c(control_cond, treat_cond) %in% names(cond_counts)) ||
        any(cond_counts[c(control_cond, treat_cond)] <= 1)) {
      message("Skipping ", ct, ": insufficient samples per condition.")
      next
    }

    sub_counts_comb <- ComBat_seq(
      sub_counts,
      batch = as.factor(sub_meta[[batch_col]]),
      group = as.factor(sub_meta[[condition_col]]),
      full_mod=TRUE
    )

    full_design <- as.formula(
      paste0(
        "~ age_c + ", gender_col, " + ", condition_col
        )
    )

    dds <- DESeqDataSetFromMatrix(
      countData = sub_counts_comb,
      colData = sub_meta,
      design = full_design
    )
    dds <- DESeq(dds)
    res <- results(dds, contrast = c(condition_col, treat_cond, control_cond))

    res_df <- as.data.frame(res)
    res_df$gene <- rownames(res_df)
    res_df$celltype <- ct

    result_list[[ct]] <- res_df
  }

  if (length(result_list) == 0) {
    warning("No valid DE results produced.")
    return(NULL)
  }

  if (return_list) result_list else do.call(rbind, result_list)
}

# Map result column names to the selected DE method.
get_p_lfc_term <- function(method) {
  switch(
    method,
    "FDR" = list(
      fc_term = "log2FC",
      p_term = "FDR",
      padj_term = "FDR"
    ),
    "scvi" = list(
      fc_term = "lfc_median",
      p_term = "proba_not_de",
      padj_term = "proba_not_de"
    ),
    "deseq2" = list(
      fc_term = "log2FoldChange",
      p_term = "pvalue",
      padj_term = "padj"
    ),
    "Findmarker" = list(
      fc_term = "avg_log2FC",
      p_term = "p_val",
      padj_term = "p_val_adj"
    ),
    stop("Unknown method")
  )
}

# GO over-representation analysis for up- and downregulated genes.
get_GO_result <- function(
    de_data,
    lfc = 0.5,
    p_val = 0.05,
    use_adj = TRUE,
    method = "deseq2",
    species = "human") {

  terms <- get_p_lfc_term(method)
  fc_term <- terms$fc_term
  p_term  <- terms$p_term
  padj_term <- terms$padj_term

  if (use_adj) {
    de_up   <- de_data[de_data[[fc_term]] >  lfc & de_data[[padj_term]] < p_val, ]
    de_down <- de_data[de_data[[fc_term]] < -lfc & de_data[[padj_term]] < p_val, ]
  } else {
    de_up   <- de_data[de_data[[fc_term]] >  lfc & de_data[[p_term]] < p_val, ]
    de_down <- de_data[de_data[[fc_term]] < -lfc & de_data[[p_term]] < p_val, ]
  }

  OrgDb <- if (species == "human") org.Hs.eg.db else org.Mm.eg.db

  run_go <- function(df) {
    if (nrow(df) == 0) return(NULL)

    entrez_ids <- bitr(
      rownames(df),
      fromType = "SYMBOL",
      toType = "ENTREZID",
      OrgDb = OrgDb
    )

    list(
      bp = enrichGO(entrez_ids$ENTREZID, OrgDb=OrgDb, ont="BP", readable = TRUE),
      mf = enrichGO(entrez_ids$ENTREZID, OrgDb=OrgDb, ont="MF", readable = TRUE),
      cc = enrichGO(entrez_ids$ENTREZID, OrgDb=OrgDb, ont="CC", readable = TRUE)
    )
  }

  list(
    upreg   = run_go(de_up),
    downreg = run_go(de_down)
  )
}

# Rank genes by DESeq2 statistic and run GSEA for all GO ontologies.
get_GSEA_result <- function(
  de_data,
  p_val = 0.05,
  method = "deseq2",
  species = "human"
) {

  terms <- get_p_lfc_term(method)
  fc_term   <- terms$fc_term
  p_term    <- terms$p_term
  padj_term <- terms$padj_term

  ## choose p column
  p_col <- p_term

  ## remove NA
  de_data <- de_data[
    !is.na(de_data[[fc_term]]) &
    !is.na(de_data[[p_col]]),
  ]

  ## gene ranking metric
  gene_rank <- de_data[['stat']]
  names(gene_rank) <- rownames(de_data)

  ## sort decreasing
  gene_rank <- sort(gene_rank, decreasing = TRUE)

  ## OrgDb
  OrgDb <- if (species == "human") {
    org.Hs.eg.db
  } else {
    org.Mm.eg.db
  }

  ## SYMBOL -> ENTREZ
  gene_df <- bitr(
    names(gene_rank),
    fromType = "SYMBOL",
    toType   = "ENTREZID",
    OrgDb    = OrgDb
  )

  gene_rank_entrez <- gene_rank[gene_df$SYMBOL]
  names(gene_rank_entrez) <- gene_df$ENTREZID

  ## remove duplicated ENTREZ IDs
  gene_rank_entrez <- gene_rank_entrez[
    !duplicated(names(gene_rank_entrez))
  ]

  run_gsea <- function(ont) {

    gsea <- gseGO(
      geneList     = gene_rank_entrez,
      OrgDb        = OrgDb,
      ont          = ont,
      keyType      = "ENTREZID",
      minGSSize    = 5,
      maxGSSize    = 300,
      pvalueCutoff = 1,
      verbose      = FALSE,
      BPPARAM      = BiocParallel::SerialParam()
    )

    if (is.null(gsea) || nrow(gsea@result) == 0) {
      return(gsea)
    }

    ## map core_enrichment -> SYMBOL
    id2sym <- bitr(
      unique(unlist(strsplit(
        gsea@result$core_enrichment,
        "/"
      ))),
      fromType = "ENTREZID",
      toType   = "SYMBOL",
      OrgDb    = OrgDb
    )

    id2sym <- setNames(
      id2sym$SYMBOL,
      id2sym$ENTREZID
    )

    gsea@result$core_enrichment_symbol <- vapply(
      gsea@result$core_enrichment,
      function(x) {

        ids <- strsplit(x, "/")[[1]]

        paste(
          na.omit(id2sym[ids]),
          collapse = "/"
        )
      },
      character(1)
    )

    gsea
  }

  ## Run three GO ontologies
  gsea_bp <- run_gsea("BP")
  gsea_mf <- run_gsea("MF")
  gsea_cc <- run_gsea("CC")

  ## split by NES direction
  split_dir <- function(gsea_res) {

    if (
      is.null(gsea_res) ||
      nrow(gsea_res@result) == 0
    ) {
      return(list(
        up = NULL,
        down = NULL
      ))
    }

    list(
      up   = gsea_res[gsea_res@result$NES > 0, ],
      down = gsea_res[gsea_res@result$NES < 0, ]
    )
  }

  bp_split <- split_dir(gsea_bp)
  mf_split <- split_dir(gsea_mf)
  cc_split <- split_dir(gsea_cc)

  list(
    upreg = list(
      bp = bp_split$up,
      mf = mf_split$up,
      cc = cc_split$up
    ),
    downreg = list(
      bp = bp_split$down,
      mf = mf_split$down,
      cc = cc_split$down
    )
  )
}

# Build volcano plots using the original thresholds and label settings.
make_volcano_plot <- function(
    de_data,
    de_name,
    p_max = NULL, p_min = 0,
    lfc = 0.5,
    p_val = 0.05,
    use_adj = TRUE,
    pt_alpha = 1,
    method = "deseq2",
    subtitle = 'Glaucoma(up-reg.) vs Normal',
    highlight_genes = NULL
) {

  terms <- get_p_lfc_term(method)
  fc_term <- terms$fc_term
  p_term <- terms$p_term
  padj_term <- terms$padj_term

  if (use_adj) {
    de_sig <- de_data[
      abs(de_data[[fc_term]]) >= lfc &
        de_data[[padj_term]] <= p_val, ]
  } else {
    de_sig <- de_data[
      abs(de_data[[fc_term]]) >= lfc &
        de_data[[p_term]] <= p_val, ]
  }

  de_sig_gene <- de_sig[!grepl("^ENSG|^MT|^LINC|^MIR", rownames(de_sig)), ]

  if (nrow(de_sig_gene) >= 10){
    de_sig_gene <- de_sig_gene[
      order(de_sig_gene[[fc_term]]),
    ][c(1:10, (nrow(de_sig_gene) - 9):nrow(de_sig_gene)), ]
  }

  if (is.null(p_max)) {
    p_raw <- if (use_adj) de_sig[[padj_term]] else de_sig[[p_term]]
    max_p <- ceiling(-log10(min(p_raw)))
    if (is.infinite(max_p)) max_p <- 2
  } else {
    max_p <- p_max
  }

  keyvals <- ifelse(
    de_data[[fc_term]] < -lfc &
      (if (use_adj) de_data[[padj_term]] < p_val else de_data[[p_term]] < p_val),
    "#377eb8",
    ifelse(
      de_data[[fc_term]] > lfc &
        (if (use_adj) de_data[[padj_term]] < p_val else de_data[[p_term]] < p_val),
      "#e41a1c",
      "grey"
    )
  )
  keyvals[is.na(keyvals)] <- "grey"
  names(keyvals)[keyvals == "#e41a1c"] <- "Upregulated"
  names(keyvals)[keyvals == "#377eb8"] <- "Downregulated"
  names(keyvals)[keyvals == "grey"] <- "Non-Significant"

  label_genes <- union(rownames(de_sig_gene), highlight_genes)

  if (!is.null(highlight_genes)) {
    label_order <- rownames(de_data)[rownames(de_data) %in% label_genes]
    lab_col_vec <- ifelse(label_order %in% highlight_genes, "#984EA3", "black")
    lab_size_vec <- ifelse(label_order %in% highlight_genes, 7, 5)
    lab_face_vec <- ifelse(label_order %in% highlight_genes, "bold", "plain")
  } else {
    lab_col_vec <- "black"
    lab_size_vec <- 5
    lab_face_vec <- "plain"
  }

  p <- EnhancedVolcano(
    de_data,
    lab = rownames(de_data),
    x = fc_term,
    y = if (use_adj) padj_term else p_term,
    title = paste0(de_name, ", DEG num: ", nrow(de_sig)),
    subtitle = paste0(subtitle,", p_adj < ", p_val, ", |logFC| >", lfc),
    caption = NULL,
    selectLab = label_genes,
    pCutoff = p_val,
    FCcutoff = lfc,
    ylim = c(p_min, max_p),
    gridlines.major = FALSE,
    gridlines.minor = FALSE,
    pointSize = 3,
    max.overlaps = 50,
    drawConnectors = TRUE,
    widthConnectors = 0.5,
    labCol = lab_col_vec,
    labFace = lab_face_vec,
    labSize = lab_size_vec,
    colAlpha = pt_alpha,
    colCustom = keyvals,
    raster = TRUE
  )

  return(p)
}

# Flatten GO enrichment objects for CSV export.
extract_go_to_df <- function(go_result) {

  process_each_celltype <- function(cell_name) {
    go_res <- go_result[[cell_name]]
    go_dfs <- list()

    # helper extractor for 6 categories (fast)
    process_go <- function(reg, ont) {
      obj <- go_res[[reg]][[ont]]
      if (is.null(obj)) return(NULL)
      obj@result %>%
        mutate(
          Ontology = toupper(ont),
          reg = reg,
          celltype = cell_name
        )
    }

    # collect GO results
    for (reg in c("upreg", "downreg")) {
      for (ont in c("bp", "mf", "cc")) {
        df <- process_go(reg, ont)
        if (!is.null(df)) go_dfs[[paste(reg, ont, sep="_")]] <- df
      }
    }

    if (length(go_dfs) == 0) return(NULL)

    # combine all GO rows
    all_go_df <- bind_rows(go_dfs)

    #   OrgDb <- if (species == "human") org.Hs.eg.db else org.Mm.eg.db
    #     OrgDb,

    return(all_go_df)
  }

  bind_rows(lapply(names(go_result), process_each_celltype))
}

# Export figures as PNG and PDF.
save_plot_dual <- function(p, name, w = 8, h = 8, dpi = 200) {
  ggsave(file.path(FIG_DIR, paste0(name, ".png")), p, width = w, height = h, dpi = dpi)
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), p, width = w, height = h, dpi = dpi, device="pdf")
}
