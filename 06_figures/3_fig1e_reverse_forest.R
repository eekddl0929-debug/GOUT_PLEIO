# Figures 1E and S3B. Reverse MR, using the reported FDR values.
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

trait_order <- c("CKD", "CAD", "VHD", "HF", "CA")

method_order <- c(
  "IVW",
  "Weighted median",
  "MR-Egger",
  "MR-RAPS",
  "MR-PRESSO (Corrected)"
)
forest_x_limits <- c(0.6, 2.0)
forest_x_breaks <- c(0.6, 1.0, 1.4, 1.8)
FONT_BASE <- 13
FONT_STRIP <- 13
FONT_X_TICK <- 10
FONT_Y_TICK <- 11
FONT_STAR <- 3.5
common_theme <- function(size = FONT_BASE) {

  theme_bw(
    base_size = size,
    base_family = font_family
  ) +
    theme(
      text = element_text(
        family = font_family,
        color = "black"
      ),

      strip.background = element_rect(
        fill = "white"
      ),

      strip.text = element_text(
        face = "bold",
        color = "black",
        size = FONT_STRIP
      ),

      axis.text.x = element_text(
        color = "black",
        size = FONT_X_TICK
      ),

      axis.text.y = element_text(
        color = "black",
        size = FONT_Y_TICK
      ),

      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),

      legend.position = "bottom",
      legend.direction = "horizontal",

      plot.margin = margin(8, 12, 8, 12)
    )
}
raw <- fread("02_mr/results/reverse_mr_results.csv")
raw <- raw[Method != "MR-PRESSO (Raw)"]
raw[, method_plot := fcase(
  Method == "Inverse-variance weighted", "IVW",
  Method == "MR-PRESSO (Outlier-corrected)", "MR-PRESSO (Corrected)",
  rep(TRUE, .N), Method)]
raw[, `:=`(OR_LCI = OR_lower, OR_UCI = OR_upper, FDR_BH = FDR)]
stopifnot(all(raw$method_plot %in% method_order))

for (g in 1:2) {
  stem <- if (g == 1) "Fig1E" else "FigS3B"
  v <- paste("Gout GWAS", g)
  d <- raw[Outcome == v]
    d[, `:=`(
      significance = fifelse(
        is.na(FDR_BH),
        "FDR unavailable",
        fifelse(
          FDR_BH < 0.05,
          "Significant",
          "Non-significant"
        )
      ),

      star = fifelse(
        is.na(FDR_BH),
        "",
        fifelse(
          FDR_BH < 0.001,
          "***",
          fifelse(
            FDR_BH < 0.01,
            "**",
            fifelse(
              FDR_BH < 0.05,
              "*",
              ""
            )
          )
        )
      ),

      trait_f = factor(
        Exposure,
        levels = trait_order
      ),

      method_f = factor(
        method_plot,
        levels = rev(method_order)
      )
    )]
    p <- ggplot(
      d,
      aes(
        x = OR,
        y = method_f
      )
    ) +

      geom_vline(
        xintercept = 1,
        color = "gray45",
        linetype = "dashed"
      ) +

      geom_segment(
        aes(
          x = OR_LCI,
          xend = OR_UCI,
          yend = method_f,
          color = significance
        ),
        show.legend = TRUE, linewidth = 0.7
      ) +

      geom_point(
        aes(color = significance),
        show.legend = TRUE, shape = 15,
        size = 2.6
      ) +

      geom_text(
        data = d[nzchar(star)],
        aes(
          x = OR_LCI / 1.025,
          label = star
        ),
        color = "red3",
        hjust = 1,
        size = FONT_STAR,
        fontface = "bold",
        family = font_family,
        show.legend = FALSE
      ) +

      facet_wrap(
        ~ trait_f,
        nrow = if (g == 1) 2 else 1,
        scales = if (is.null(forest_x_limits)) {
          "free_x"
        } else {
          "fixed"
        },
        drop = TRUE
      ) +

      scale_color_manual(
      limits = if (g == 1) c("Non-significant", "Forward", "Significant") else
        c("Non-significant", "Significant"),
      labels = if (g == 1) c("Non-significant", "", "Significant") else
        c("Non-significant", "Significant"),
        values = c(
          "Forward" = "#42B7CC",
        "Significant" = "#7053A8",
          "Non-significant" = "gray60",
          "FDR unavailable" = "gray25"
        )
      ) +

      scale_x_continuous(
        breaks = if (is.null(forest_x_breaks)) {
          waiver()
        } else {
          forest_x_breaks
        },
        labels = function(x) sprintf("%.2f", x)
      ) +

      labs(
        x = "Odds ratio of gout (95% CI)",
        y = NULL,
        color = "FDR < 0.05"
      ) +

      common_theme(FONT_BASE)

    if (!is.null(forest_x_limits)) {

      outside <- sum(
        d$OR_LCI < forest_x_limits[1] |
          d$OR_UCI > forest_x_limits[2]
      )

      if (outside) {
        message(
          v, ": ", outside,
          " CI(s) extend beyond fixed x-axis; visually clipped."
        )
      }

      p <- p + coord_cartesian(
        xlim = forest_x_limits
      )
    }
  if (g == 1) p <- p + theme(strip.text = element_text(face = "plain"))
  if (g == 2) p <- p + theme(legend.position = "right", legend.direction = "vertical")
  ggsave(file.path(plot_dir, paste0(stem, ".pdf")), plot = p,
         device = grDevices::cairo_pdf, family = font_family,
         width = if (g == 1) 7.6 else 12, height = if (g == 1) 4.5 else 3.1, units = "in", bg = "white")
  fwrite(as.data.table(d), file.path(data_dir, paste0(stem, ".csv")), na = "")
}
