# Shared helpers for GSEA pathway extraction, filtering, and GO descendant cleanup.
# Source this file before running the GSEA plotting scripts.

# ---- 1. GO descendant lookup ----

# Cache all BP, MF, and CC offspring (including indirect descendants).
# GO.db is accessed only when descendant cleaning is requested.
get_go_offspring <- local({
  all_offspring <- NULL

  function(id) {
    if (is.null(all_offspring)) {
      maps <- list(GO.db::GOBPOFFSPRING, GO.db::GOMFOFFSPRING, GO.db::GOCCOFFSPRING)
      all_offspring <<- do.call(c, lapply(maps, as.list))
    }

    offspring <- all_offspring[[id]]
    if (is.null(offspring)) return(character(0))
    setdiff(offspring[!is.na(offspring)], id)
  }
})

# ---- 2. Remove redundant GO descendants within each cell type ----

# A parent triggers removal if at least min_desc of its descendants are
# present in the same cell type's selected set of GO terms.
# Both enrichment directions are considered together, as in the original scripts.
clean_descendants_by_celltype <- function(go_df, min_desc = 1) {
  if (nrow(go_df) == 0L) return(go_df)

  ids <- unique(go_df$ID)
  desc_cache <- stats::setNames(lapply(ids, get_go_offspring), ids)

  clean_one <- function(df_ct) {
    ids <- unique(df_ct$ID)
    drop <- lapply(ids, function(id) {
      matches <- intersect(desc_cache[[id]], ids)
      if (length(matches) >= min_desc) matches
    })
    drop <- unique(unlist(drop))

    dplyr::filter(df_ct, !ID %in% drop)
  }

  purrr::map_dfr(split(go_df, go_df$celltype), clean_one)
}

# ---- 3. Flatten nested GSEA results ----

# Accept data frames or GSEA objects with a result slot.
# include_reg keeps the original upreg/downreg list label when requested.
extract_gsea_df <- function(go_result, include_reg = TRUE) {
  get_tbl <- function(obj) {
    if (is.null(obj)) return(NULL)
    if (is.data.frame(obj)) obj else obj@result
  }

  purrr::map_dfr(names(go_result), function(ct) {
    purrr::map_dfr(c("upreg", "downreg"), function(reg) {
      purrr::map_dfr(c("bp", "mf", "cc"), function(ont) {
        tbl <- get_tbl(go_result[[ct]][[reg]][[ont]])
        if (is.null(tbl) || nrow(tbl) == 0L) return(NULL)

        tbl <- as.data.frame(tbl)
        tbl$Ontology <- toupper(ont)
        if (include_reg) tbl$reg <- reg
        tbl$celltype <- ct
        tbl
      })
    })
  })
}

# ---- 4. Filter GO terms by keywords, cell types, and ontology ----

filter_go <- function(go_df, keywords, celltype_pattern = NULL, ontology = NULL) {
  pattern <- stringr::str_c(unlist(keywords), collapse = "|")
  out <- dplyr::filter(
    go_df, stringr::str_detect(Description, stringr::regex(pattern, ignore_case = TRUE))
  )

  if (!is.null(celltype_pattern)) {
    out <- dplyr::filter(out, stringr::str_detect(celltype, celltype_pattern))
  }
  if (!is.null(ontology)) {
    out <- dplyr::filter(out, stringr::str_detect(Ontology, ontology))
  }

  out
}
