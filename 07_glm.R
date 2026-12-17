library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(glmmTMB)

# Analysis and output settings
FIG_DIR <- "HumanTM/figures"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

use_adjusted_p <- TRUE  # FALSE = raw p-values
sig_col      <- if (use_adjusted_p) "p_adj" else "p_value"
label_prefix <- if (use_adjusted_p) "FDR" else "p"

cell_order <- c(
  "TM-BeamA", "TM-BeamB", "TM-CS", "TM-JCT", "TM-Fib", "TM-Myo", "TM-Uveal",
  "CM", "Pericyte", "Melanocyte", "Schmy", "SchNmy",
  "scEndo", "vEndo", "Mast cell", "Macrophage", "T/NK cell"
)

# ---- 1. Sample x cell-type counts ----
meta <- qs2::qs_read("HumanTM/soupx_anno.qs2")@meta.data %>%
  transmute(sample, condition, celltype = celltype_final, batch, age, gender) %>%
  filter(!is.na(sample), !is.na(condition), !is.na(celltype))

sample_info <- distinct(meta, sample, condition, age, gender, batch)
if (anyDuplicated(sample_info$sample)) {
  stop("Some samples have inconsistent donor metadata (condition, age, gender or batch).")
}

count_df <- meta %>%
  count(sample, celltype, name = "cell_count") %>%
  complete(sample, celltype, fill = list(cell_count = 0)) %>%
  group_by(sample) %>%
  mutate(total_cells = sum(cell_count),
         other_cells = total_cells - cell_count,
         proportion  = cell_count / total_cells) %>%
  ungroup() %>%
  left_join(sample_info, by = "sample") %>%
  mutate(condition = factor(condition, levels = c("NTM", "GTM")),  # NTM = reference
         celltype  = factor(celltype, levels = cell_order))

# ---- 2. Beta-binomial fit per cell type ----
fit_one <- function(df, check_convergence = FALSE) {
  # Preserve the original complete-case preparation for the convergence check.
  if (check_convergence) {
    df <- df %>%
      filter(!is.na(age), !is.na(gender)) %>%
      mutate(gender = factor(gender))
  }

  if (n_distinct(df$condition) < 2 ||
      n_distinct(df$cell_count) < 2) return(tibble())

  fit <- glmmTMB(
    cbind(cell_count, other_cells) ~ condition + age + gender,
    family = betabinomial(link = "logit"),
    data = df
  )

  co <- summary(fit)$coefficients$cond["conditionGTM", ]
  result <- tibble(
    beta = co[[1]],
    SE = co[[2]],
    odds_ratio = exp(co[[1]]),
    p_value = co[[4]]
  )

  if (check_convergence) {
    result$converged <- fit$fit$convergence == 0 & isTRUE(fit$sdr$pdHess)
  }

  result
}

mean_abundance <- count_df %>%
  group_by(celltype, condition) %>%
  summarise(mean_proportion = mean(proportion), .groups = "drop") %>%
  pivot_wider(names_from = condition, values_from = mean_proportion, names_prefix = "mean_")

# ---- 3. FDR and descriptive statistics ----
run_da <- function(check_convergence = FALSE) {
  count_df %>%
    group_by(celltype) %>%
    group_modify(~ fit_one(.x, check_convergence = check_convergence)) %>%
    ungroup() %>%
    mutate(p_adj = p.adjust(p_value, method = "BH"),
           direction = if_else(beta > 0, "Higher in GTM", "Lower in GTM")) %>%
    left_join(mean_abundance, by = "celltype") %>%
    mutate(proportion_FC = mean_GTM / mean_NTM) %>%
    arrange(p_adj)
}

da_results <- run_da()

print(da_results)
print(filter(da_results, .data[[sig_col]] < 0.05))

# ---- 4. Donor-level abundance boxplots ----
plot_abundance <- function(style = c("fdr", "stars"), text_size) {
  style <- match.arg(style)
  p <- da_results[[sig_col]]
  label <- if (style == "fdr") {
    ifelse(p < 1e-4, paste0(label_prefix, " < 0.0001"),
           paste0(label_prefix, " = ", formatC(p, format = "f", digits = 3)))
  } else {
    cut(p, c(-Inf, 1e-4, 1e-3, 1e-2, 0.05, Inf), labels = c("****", "***", "**", "*", "ns"))
  }

  labels_df <- da_results %>%
    mutate(label = label) %>%
    left_join(count_df %>% group_by(celltype) %>%
                summarise(y_position = max(proportion) * 1.15), by = "celltype")

  ggplot(count_df, aes(condition, proportion, color = condition)) +
    geom_boxplot(width = 0.65, linewidth = 0.8, outliers = FALSE, fill = "white") +
    geom_jitter(width = 0.12, size = 1.5) +
    geom_text(data = labels_df, aes(x = 1.5, y = y_position, label = label),
              inherit.aes = FALSE, size = text_size) +
    facet_wrap(~celltype, scales = "free_y", ncol = 6) +
    scale_color_manual(values = c("NTM" = "#41d6d0", "GTM" = "#ff7a7a")) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    labs(x = NULL, y = "Cell Proportion") +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "none",
      strip.text = element_text(size = 11),
      strip.background = element_rect(fill = "white", color = "black"),
      axis.text = element_text(color = "black"),
      panel.grid = element_blank()
    )
}

p <- plot_abundance("fdr", 3.5)
print(p)

for (ext in c("png", "pdf")) {
  ggsave(file.path(FIG_DIR, paste0("glm_boxplot.", ext)),
         p, width = 12, height = 5, dpi = 300)
}

# ---- 5. Model convergence diagnostics ----
# Refit with explicit complete-case filtering, as in the original diagnostic.
da_results <- run_da(check_convergence = TRUE)

print(da_results %>%
  select(celltype, converged, p_value, p_adj))
