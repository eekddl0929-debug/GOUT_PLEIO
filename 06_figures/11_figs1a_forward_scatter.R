# Figures S1A and S2B. Forward IVW estimates and standardized residuals.
# Run from the repository root.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

stopifnot(capabilities("cairo"))
plot_dir <- "06_figures/results"
data_dir <- file.path(plot_dir, "plot_data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
font_family <- "Arial"

z_cut <- 3
lab_out <- "|z| \u2265 3"
lab_in  <- "|z| < 3"
trait_order <- c("CKD", "CAD", "VHD", "HF", "CA")
gwas_dir <- c("Gout GWAS 1" = "02_mr/results/GOUT_with_UA", "Gout GWAS 2" = "02_mr/results/GOUT_no_UA")
per_gwas <- function(f) rbindlist(lapply(names(gwas_dir), function(g) f(gwas_dir[[g]])[, Exposure := g]))
raw <- per_gwas(function(folder) rbindlist(lapply(trait_order, function(tr) {
  d <- fread(file.path(folder, "2.steiger", paste0(if (tr == "VHD") "HVD" else tr, "_steiger_all_snps.csv")))
  d[, .(Outcome = tr, SNP, Beta_exposure = beta.exposure, SE_exposure = se.exposure,
        Beta_outcome = beta.outcome, SE_outcome = se.outcome, Included_in_MR = steiger_dir)]
})))
mr <- fread("02_mr/results/forward_mr_results.csv")
diagnostics <- per_gwas(function(folder) fread(file.path(folder, "2.steiger/result/Qj_all.csv"))[
  , .(Outcome, SNP, Z_residual = z_residual)])
raw <- raw[Included_in_MR == TRUE]
keys <- c("Exposure", "Outcome", "SNP")
stopifnot(!anyDuplicated(raw, by = keys), !anyDuplicated(diagnostics, by = keys))
raw <- merge(raw, diagnostics[, .(Exposure, Outcome, SNP, Z_residual)],
             by = keys, all.x = TRUE)
stopifnot(!anyNA(raw$Z_residual))
raw <- merge(raw, mr[Method == "Inverse-variance weighted",
                     .(Exposure, Outcome, ivw_slope = Beta, N_SNPs)],
             by = c("Exposure", "Outcome"), all.x = TRUE)
stopifnot(all(raw[, .N == unique(N_SNPs), by = .(Exposure, Outcome)]$V1))
raw[, `:=`(beta_x = abs(Beta_exposure),
           beta_y = fifelse(Beta_exposure < 0, -Beta_outcome, Beta_outcome),
           se_x = SE_exposure, se_y = SE_outcome,
           outlier_label = factor(fifelse(abs(Z_residual) >= z_cut, lab_out, lab_in),
                                  levels = c(lab_in, lab_out)))]
raw[, outcome_plot := factor(Outcome, levels = trait_order)]

for (g in 1:2) {
  stem <- if (g == 1) "FigS1A" else "FigS2B"
  scatter_df <- raw[Exposure == paste("Gout GWAS", g)]
  line_df <- unique(scatter_df[, .(outcome_plot, slope = ivw_slope)])
  scatter_x_limits <- c(0, if (g == 1) 0.8 else 0.9)
  scatter_x_breaks <- if (g == 1) c(0, .4, .8) else c(0, .25, .50, .75)
  scatter_x_digits <- if (g == 1) 1 else 2
  p <- ggplot(scatter_df, aes(x = beta_x, y = beta_y)) +
    geom_hline(
      yintercept = 0,
      linetype = "dotted",
      color = "gray70"
    ) +
    geom_errorbar(
      aes(ymin = beta_y - se_y, ymax = beta_y + se_y),
      width = 0,
      alpha = 0.2
    ) +
    geom_errorbar(
      aes(xmin = beta_x - se_x, xmax = beta_x + se_x),
      width = 0, orientation = "y",
      alpha = 0.2
    ) +
    geom_point(
      aes(color = outlier_label),
      size = 1.9,
      alpha = 0.9
    ) +
    geom_abline(
      data = line_df,
      aes(slope = slope, intercept = 0),
      linewidth = 0.85,
      color = "#2B6CB0"
    ) +
    facet_wrap(
      ~ outcome_plot,
      nrow = if (g == 1) 1 else 2,
      scales = "free_y"
    ) +

  scale_x_continuous(
    breaks = scatter_x_breaks,
    labels = function(x) {
      sprintf(paste0("%.", scatter_x_digits, "f"), x)
    }
  ) +
    coord_cartesian(
      xlim = scatter_x_limits
    ) +
    scale_color_manual(values = setNames(c("gray35", "red3"), c(lab_in, lab_out)),
                       drop = FALSE) +
    labs(
      x = "SNP effect on gout (log OR)",
      y = "SNP effect on outcome (log OR)",
      color = "Standardized residual"
    ) +
    theme_bw(
      base_size = 11,
      base_family = font_family
    ) +
    theme(
      text = element_text(
        color = "black",
        family = font_family
      ),
      axis.title.x = element_text(color = "black", size = 14),
      axis.title.y = element_text(color = "black", size = 14),
      axis.text.x = element_text(color = "black", size = 14),
      axis.text.y = element_text(color = "black", size = 14),
      strip.text = element_text(color = "black", size = 14),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      legend.title = element_text(size = 14, color = "black"),
      legend.text = element_text(size = 13, color = "black")
    )
  if (g == 2) p <- p + theme(legend.position = "inside",
    legend.position.inside = c(.845, .22), legend.direction = "horizontal",
    legend.title.position = "top", legend.background = element_rect(fill = "white"))
  ggsave(file.path(plot_dir, paste0(stem, ".pdf")), plot = p,
         device = grDevices::cairo_pdf, family = font_family,
         width = if (g == 1) 13 else 10, height = if (g == 1) 4.2 else 7, units = "in", bg = "white")
  fwrite(as.data.table(scatter_df), file.path(data_dir, paste0(stem, ".csv")), na = "")
}
