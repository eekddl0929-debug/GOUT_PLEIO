# Figures 1D and S2A. Forward MR, using the reported FDR values.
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

forest_x_limits <- c(0.88, 1.12)
forest_x_breaks <- c(0.90, 1.00, 1.10)

validate_xaxis <- function(limits, breaks, label) {
  if (length(limits) != 2 || any(!is.finite(limits)) ||
      any(limits <= 0) || limits[1] >= limits[2])
    stop(label, ": x-axis limits must be two increasing positive numbers")
  if (!length(breaks) || any(!is.finite(breaks)) || any(breaks <= 0) ||
      any(breaks < limits[1] | breaks > limits[2]))
    stop(label, ": breaks must be positive and within limits")
}
validate_xaxis(forest_x_limits, forest_x_breaks, "Forest")
facet_levels <- c("CKD", "CAD", "VHD", "HF", "CA")
method_order <- c("IVW", "Weighted median", "MR-Egger", "MR-RAPS", "MR-PRESSO (Corrected)")
include_presso <- TRUE
raw <- fread("02_mr/results/forward_mr_results.csv")
raw <- raw[Method != "MR-PRESSO (Raw)"]
raw[, method_plot := fcase(
  Method == "Inverse-variance weighted", "IVW",
  Method == "MR-PRESSO (Outlier-corrected)", "MR-PRESSO (Corrected)",
  rep(TRUE, .N), Method)]
raw[, `:=`(OR_LCI = OR_lower, OR_UCI = OR_upper, FDR_BH = FDR)]
stopifnot(all(raw$method_plot %in% method_order))

for (g in 1:2) {
  stem <- if (g == 1) "Fig1D" else "FigS2A"
  plot_mr <- raw[Exposure == paste("Gout GWAS", g)]
  plot_mr[, outcome_code := Outcome]
  forest_df <- plot_mr %>%
    mutate(outcome_plot = factor(outcome_code, levels = facet_levels),
           method_plot = factor(method_plot, levels = rev(method_order)),
           significance = if_else(!is.na(FDR_BH) & FDR_BH < 0.05, "Significant", "Non-significant"),
           star = case_when(FDR_BH < 0.001 ~ "***", FDR_BH < 0.01 ~ "**",
                            FDR_BH < 0.05 ~ "*", TRUE ~ ""))
  if (include_presso && !any(as.character(forest_df$method_plot) == "MR-PRESSO (Corrected)"))
    stop("MR-PRESSO was read but disappeared before plotting: inspect method_order / factor levels")
  forest_outside <- sum(forest_df$OR_LCI < forest_x_limits[1] |
                          forest_df$OR_UCI > forest_x_limits[2], na.rm = TRUE)
  if (forest_outside > 0) message("Forest: ", forest_outside,
                                  " confidence interval(s) extend beyond fixed x-axis (clipped visually)")
  p <- ggplot(forest_df, aes(x = OR, y = method_plot)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "gray45") +
    geom_segment(aes(x = OR_LCI, xend = OR_UCI, yend = method_plot, color = significance), linewidth = 0.7) +
    geom_point(aes(color = significance), shape = 15, size = 2.6) +
    geom_text(aes(x = OR_LCI / 1.02, label = star), color = "red3", hjust = 1,
              fontface = "bold", size = 3.5, show.legend = FALSE) +
    facet_wrap(~ outcome_plot, nrow = if (g == 1) 2 else 5, scales = "fixed", drop = TRUE) +
    scale_color_manual(values = c("Non-significant" = "gray60", "Significant" = "#42B7CC")) +
    scale_x_log10(breaks = forest_x_breaks, labels = function(x) sprintf("%.2f", x)) +
    coord_cartesian(xlim = forest_x_limits) +
    labs(x = "Odds ratio of outcome (95% CI)", y = NULL, color = "FDR < 0.05") +
    theme_bw(base_size = 13, base_family = font_family) + theme(
      text = element_text(color = "black"),
      strip.background = element_rect(fill = "white"), strip.text = element_text(color = "black", size = 13),
      axis.text.x = element_text(color = "black", size = 10), axis.text.y = element_text(size = 11, color = "black"),
      panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
      legend.position = if (g == 1) "none" else "bottom") +
    guides(color = guide_legend(ncol = 1, title.position = "left"))
  ggsave(file.path(plot_dir, paste0(stem, ".pdf")), plot = p,
         device = grDevices::cairo_pdf, family = font_family,
         width = if (g == 1) 7.6 else 4.4, height = if (g == 1) 4.0 else 11, units = "in", bg = "white")
  fwrite(as.data.table(forest_df), file.path(data_dir, paste0(stem, ".csv")), na = "")
}
