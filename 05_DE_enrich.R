source(file.path(Sys.getenv("HUMANTM_CODE_DIR", "."), "04_DE_enrich_functions.R"))

# 1. Donor-level differential expression
obj <- qs2::qs_read('HumanTM/soupx_anno.qs2')
de_res <- pseudo_bulk_deseq_pipeline(
  obj,
  sample_col="sample",
  celltype_col="celltype_final",
  condition_col="condition",
  batch_col="batch",
  min_cells=25,
  control_cond="NTM",
  treat_cond="GTM"
)

de_res <- lapply(de_res, function(df) df[complete.cases(df), , drop = FALSE])
qs2::qs_save(de_res, 'HumanTM/DE_result.qs2')

# Export DE results
de_res_df <- do.call(rbind, de_res)
num_cols <- sapply(de_res_df, is.numeric)
de_res_df[num_cols] <- lapply(de_res_df[num_cols], signif, 5)
write.csv(de_res_df, 'HumanTM/DE_result.csv', row.names = FALSE)

# 2. GO and GSEA (original input path; verify it matches the DE output)
de_res <- qs2::qs_read('HumanTM/DE_result.qs2')
gsea_result_all <- lapply(de_res, function(x){
  get_GSEA_result(
    de_data = x,
    method = 'deseq2',
    species = "human",
    p_val = 0.05
  )
})

go_result_all <- lapply(de_res, function(x){
  get_GO_result(
    de_data = x,
    lfc = 0.75,
    p_val = 0.05,
    use_adj = TRUE,
    method = 'deseq2',
    species = "human"
  )
})

qs2::qs_save(go_result_all, 'HumanTM/GO_result.qs2')
qs2::qs_save(gsea_result_all, 'HumanTM/GSEA_result.qs2')

# Export GO results 
go_df <- extract_go_to_df(go_result_all)
go_df2 <- go_df[go_df$pvalue < 0.05,]
write.csv(go_df, "HumanTM/GO_result.csv")
write.csv(go_df2, 'HumanTM/GO_result_sig.csv')

# Export GSEA results 
gsea_df <- extract_go_to_df(gsea_result_all)
gsea_df2 <- gsea_df[gsea_df$pvalue < 0.05,]
write.csv(gsea_df, "HumanTM/GSEA_result.csv")
write.csv(gsea_df2, 'HumanTM/GSEA_result_sig.csv')
