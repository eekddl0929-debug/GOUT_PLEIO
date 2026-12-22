# Figures S1B and S2C. Leave-one-out odds ratios and BH significance.
# Run from the repository root.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(dplyr)
})

stopifnot(capabilities("cairo"))
plot_dir <- "06_figures/results"
data_dir <- file.path(plot_dir, "plot_data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
font_family <- "Arial"

facet_levels <- c("CKD", "CAD", "VHD", "HF", "CA")
gwas_dir <- c("Gout GWAS 1" = "02_mr/results/GOUT_with_UA", "Gout GWAS 2" = "02_mr/results/GOUT_no_UA")
for (g in 1:2) {
  stem <- if (g == 1) "FigS1B" else "FigS2C"
  HEATMAP_LIMITS <- NULL
  loo <- as_tibble(fread(file.path(gwas_dir[[g]], "2.steiger/result/leave_one_out_all.csv"))) %>%
    transmute(outcome_code = Outcome, SNP, b = LOO_beta, se = LOO_se, p = LOO_pval)
  loo_df <- loo %>%
    mutate(
      is_all = grepl("^All", SNP, ignore.case = TRUE),
      SNP_label = if_else(is_all, "All SNPs", SNP),
      outcome_plot = factor(outcome_code, levels = facet_levels),
      OR = exp(b),
      OR_LCI = exp(b - 1.96 * se),
      OR_UCI = exp(b + 1.96 * se),
      p_raw = p
    ) %>%
    filter(
      !is_all,                           # remove All SNPs
      !is.na(outcome_plot),
      is.finite(OR), is.finite(se),
      is.finite(p_raw), se > 0
    )
  # BH across the plotted leave-one-out tests within this GWAS.
  loo_df <- loo_df %>%
    mutate(FDR = p.adjust(p_raw, method = "BH"))
  loo_df <- loo_df %>%
    mutate(
      FDR_significant = FDR < 0.05,
      cell_label = if_else(FDR_significant, "*", "")
    )

  snp_levels <- sort(unique(loo_df$SNP_label))
  loo_df$SNP_plot <- factor(loo_df$SNP_label, levels = snp_levels)

  grid_df <- expand.grid(
    outcome_plot = factor(facet_levels, levels = facet_levels),
    SNP_plot = factor(snp_levels, levels = snp_levels),
    stringsAsFactors = FALSE
  )

  plot_df <- merge(
    grid_df,
    loo_df %>%
      transmute(
        outcome_plot,
        SNP_plot,
        OR,
        p_raw,
        FDR,
        FDR_significant,
        cell_label
      ),
    by = c("outcome_plot", "SNP_plot"),
    all.x = TRUE,
    sort = FALSE
  )

  plot_df$outcome_plot <- factor(plot_df$outcome_plot, levels = facet_levels)
  plot_df$SNP_plot <- factor(plot_df$SNP_plot, levels = snp_levels)

  if (is.null(HEATMAP_LIMITS)) {
    finite_or <- plot_df$OR[is.finite(plot_df$OR)]
    max_dev <- max(abs(finite_or - 1), na.rm = TRUE)
    max_dev <- max(max_dev, 0.03)
    upper <- 1 + max_dev
    lower <- 1 - max_dev
    HEATMAP_LIMITS <- c(lower, upper)
  }
  p <- ggplot(
    plot_df,
    aes(x = outcome_plot, y = SNP_plot, fill = OR)
  ) +

    geom_tile(
      color = "white",
      linewidth = 0.35,
      na.rm = FALSE
    ) +

    geom_text(
      aes(label = cell_label),
      family = font_family,
      fontface = "bold",
      size = 5.5,
      color = "black",
      na.rm = TRUE
    ) +

    scale_fill_gradient2(
      low = "#2C7FB8",
      mid = "#F2F2F2",
      high = "#C23B33",
      midpoint = 1.00,
      limits = HEATMAP_LIMITS,
      name = "OR",
      na.value = "grey95"
    ) +

    labs(
      x = NULL,
      y = "Omitted SNP"
    ) +

    guides(
      fill = guide_colorbar(
        direction = "horizontal",
        title.position = "left",
        title.hjust = 0.5,
        barwidth = grid::unit(6.4, "cm"),
        barheight = grid::unit(0.35, "cm")
      )
    ) +

    theme_minimal(
      base_size = 12,
      base_family = font_family
    ) +

    theme(
      text = element_text(
        color = "black",
        family = font_family
      ),
      axis.text.x = element_text(
        angle = 0,
        hjust = 0.5,
        vjust = 0.5,
        size = 13,
        color = "black"
      ),

      axis.text.y = element_text(
        size = 12,
        color = "black"
      ),

      axis.title.x = element_blank(),

      axis.title.y = element_text(
        size = 13,
        color = "black"
      ),

      panel.grid = element_blank(),

      legend.position = "bottom",
      legend.direction = "horizontal",

      legend.title = element_text(
        size = 12,
        face = "plain"
      ),

      legend.text = element_text(
        size = 11
      ),

      plot.margin = margin(15, 20, 15, 15)
    )
  ggsave(file.path(plot_dir, paste0(stem, ".pdf")), plot = p,
         device = grDevices::cairo_pdf, family = font_family,
         width = 4.25, height = if (g == 1) 10 else 11.8, units = "in", bg = "white")
  fwrite(as.data.table(plot_df), file.path(data_dir, paste0(stem, ".csv")), na = "")
}
