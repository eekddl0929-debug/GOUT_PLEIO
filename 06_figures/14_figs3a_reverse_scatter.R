# Figures S3A and S3C. Reverse IVW estimates and standardized residuals.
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
scatter_width <- 12
scatter_height <- 3
common_theme <- function(size = 11) {
  theme_bw(base_size = size, base_family = font_family) +
    theme(text = element_text(family = font_family, color = "black"),
          strip.background = element_rect(fill = "white"),
          strip.text = element_text(face = "bold", color = "black"),
          axis.text = element_text(color = "black"),
          panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
          legend.position = "right", plot.margin = margin(8, 12, 8, 12))
}
save_pdf <- function(p, stem, width, height) {
  pdf_file <- file.path(plot_dir, paste0(stem, ".pdf"))
  ggplot2::ggsave(filename = pdf_file, plot = p,
                  device = grDevices::cairo_pdf,
                  width = width, height = height, units = "in",
                  bg = "white", limitsize = FALSE)
  message("Saved: ", pdf_file)
}
scatter_colors <- setNames(c("gray35", "red3"), c(lab_in, lab_out))
plot_scatter <- function(d, v) {
  if (!nrow(d)) return(invisible(NULL))
  fit <- unique(d[is.finite(ivw_slope), .(trait_f, ivw_slope)])
  p <- ggplot(d, aes(x = beta_x, y = beta_y)) +
    geom_hline(yintercept = 0, linetype = "dotted", color = "gray70") +
    geom_segment(aes(x = beta_x, xend = beta_x, y = beta_y - se_y,
                     yend = beta_y + se_y), color = "gray60", alpha = 0.25) +
    geom_segment(aes(x = beta_x - se_x, xend = beta_x + se_x,
                     y = beta_y, yend = beta_y), color = "gray60", alpha = 0.25) +
    geom_point(aes(color = outlier_label), size = 1.9, alpha = 0.9) +
    geom_abline(data = fit, aes(slope = ivw_slope, intercept = 0),
                linewidth = 0.85, color = "#2B6CB0") +
    facet_wrap(~trait_f, nrow = 1, scales = "free", drop = TRUE) +
    scale_color_manual(values = scatter_colors, drop = FALSE) +
    labs(x = "SNP effect on disease exposure (log OR)",
         y = "SNP effect on gout (log OR)", color = "Standardized IVW residual") +
    common_theme(11)
  save_pdf(p, v,
           width = scatter_width, height = scatter_height)
}
raw <- fread("02_mr/results/reverse_IV_selection/Reverse_IV_selection_Steiger.csv")
mr <- fread("02_mr/results/reverse_mr_results.csv")
diagnostics <- fread("02_mr/results/2.reverse_steiger/Reverse_Steiger_Qj.csv")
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
raw[, trait_f := factor(Exposure, levels = trait_order)]
for (g in 1:2) {
  stem <- if (g == 1) "FigS3A" else "FigS3C"
  d <- raw[Outcome == paste("Gout GWAS", g)]
  plot_scatter(d, stem)
  fwrite(d, file.path(data_dir, paste0(stem, ".csv")), na = "")
}
