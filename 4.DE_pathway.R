###########################   LOAD LIBRARIES   ########################

library(Seurat)
library(dplyr)
library(DESeq2)
library(sva)
library(scran)
library(ggplot2)
library(EnhancedVolcano)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(stringr)
library(ggpubr)


#########################   MAIN DE FUNCTION   #####################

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
  counts <- GetAssayData(seurat_obj, slot = "counts")
  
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
  
  # center age
  sample_info[[age_col]] <- as.numeric(sample_info[[age_col]])
  sample_info$age_c <- scale(sample_info[[age_col]], center = TRUE, scale = FALSE)
  sample_info$age_grp <- c(
    GTM1="young", GTM2="old",   GTM3="young", GTM4="young",
    GTM5="young", GTM6="old",   GTM7="young",
    NTM1="young", NTM3="old",   NTM4="old",   NTM5="old",
    NTM6="old",   NTM7="young", NTM8="old"
  )[sample_info[[sample_col]]]
  # sample_info$age_grp <- cut(
  #   sample_info[[age_col]],
  #   breaks = quantile(sample_info[[age_col]],
  #                     probs = c(0, 0.5, 1),
  #                     na.rm = TRUE),
  #   include.lowest = TRUE,
  #   labels = c("young", "old")
  # )
  # sample_info$age_grp <- cut(
  #   sample_info[[age_col]],
  #   breaks = quantile(
  #     sample_info[[age_col]],
  #     probs = c(0, 1/3, 2/3, 1),
  #     na.rm = TRUE
  #   ),
  #   include.lowest = TRUE,
  #   labels = c("young", "middle", "old")
  # )
  
  sample_info$age_grp <- as.factor(sample_info$age_grp)
  
  sample_info[[age_col]] <- as.numeric(sample_info[[age_col]])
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
        "~ ", gender_col, " + ", condition_col
        # "~ age_c + ", gender_col, " + ", batch_col, " + ", condition_col
        )
    )
    
    dds <- DESeqDataSetFromMatrix(
      countData = sub_counts_comb,
      colData = sub_meta,
      design = full_design
    )
    # dds <- computeSumFactors(dds)
    # dds <- DESeq(dds, test = "LRT", reduced = reduced_design)
    # res <- results(dds)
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


###########################   HELPER FUNCTIONS   ######################

get_p_lfc_term <- function(method) {
  switch(
    method,
    "scvi"    = list(
      fc_term="lfc_median", 
      p_term="proba_not_de", 
      padj_term="proba_not_de"
    ),
    "deseq2"  = list(
      fc_term="log2FoldChange",
      p_term="pvalue", 
      padj_term="padj"
    ),
    "Findmarker" = list(
      fc_term="avg_log2FC",
      p_term="p_val", 
      padj_term="p_val_adj"
    ),
    stop("Unknown method")
  )
}

###########################   MAIN GO FUNCTION   ##########################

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
    
    return(all_go_df)
  }
  
  bind_rows(lapply(names(go_result), process_each_celltype))
}


#########################   RUN DE  #####################

obj <- qs::qread('./data/data_all.qs')

de_res <- pseudo_bulk_deseq_pipeline(
  obj,
  sample_col="sample",
  celltype_col="celltype_new",
  condition_col="condition",
  batch_col="batch",
  min_cells=25,
  control_cond="NTM",
  treat_cond="GTM"
)


de_res <- lapply(de_res, function(x){
  x$padj[is.na(x$padj)] <- 1
  x$pvalue[is.na(x$pvalue)] <- 1
  x
})

saveRDS(de_res, './DE_result.rds', compress='gzip')

de_res <- readRDS('./DE_result.rds')

de_res_df <- do.call(rbind, de_res)
de_res_df$reg <- ifelse(de_res_df$log2FoldChange > 0, "up", "down")

de_res_sig <- de_res_df
de_res_sig <- de_res_sig[de_res_sig$padj < 0.05 & abs(de_res_sig$log2FoldChange) > 1, , drop = FALSE]

write.csv(de_res_sig, './DE_sig_result.csv', row.names = FALSE)

###########################   RUN GO   ###########################

gsea_result_all <- lapply(de_res, function(x){
  get_GSEA_result(
    de_data = x,
    method = 'deseq2',
    species = "human"
  )
})

go_result_all <- lapply(de_res, function(x){
  get_GO_result(
    de_data = x,
    lfc = 1,
    p_val = 0.05,
    use_adj = TRUE,
    method = 'deseq2',
    species = "human"
  )
})

saveRDS(go_result_all, './GO_result.rds', compress = 'gzip')
saveRDS(gsea_result_all, './GSEA_result.rds', compress = 'gzip')

go_result_all <- readRDS('./GO_result.rds')
go_df <- extract_go_to_df(go_result_all)
go_sig_df <- go_df[go_df$pvalue < 0.05, ]
write.csv(go_sig_df, './GO_result.csv', row.names = FALSE)
