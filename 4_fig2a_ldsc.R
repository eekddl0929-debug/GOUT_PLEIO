# Figures 2A and S4A. LDSC genetic correlations.
# Run from the repository root.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

stopifnot(capabilities("cairo"))
plot_dir <- "06_figures/results"
data_dir <- file.path(plot_dir, "plot_data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

outcomes <- c("CKD", "CAD")
gout_groups <- c(GWAS1 = "GOUT_with_UA", GWAS2 = "GOUT_no_UA")

FONT_FAMILY <- "Arial"
PLOT_WIDTH <- 6.5
PLOT_HEIGHT <- 5.5
rg_df <- fread("03_pleio/results/ldsc/ldsc_all_to_all_rg_summary.txt")
rg_df <- rg_df[, .(TRAIT1 = sub("_processed$", "", TRAIT1), TRAIT2 = sub("_processed$", "", TRAIT2), RG, SE, P)]
rg_df <- rg_df[TRAIT1 != TRAIT2 & is.finite(RG)]
rg_df[, `:=`(
  Trait_A = pmin(TRAIT1, TRAIT2),
  Trait_B = pmax(TRAIT1, TRAIT2)
)]

dup_check <- rg_df[, .(
  RG_range = max(RG) - min(RG),
  P_range = if (all(!is.na(P))) max(P) - min(P) else NA_real_
), by = .(Trait_A, Trait_B)]
if (any(dup_check$RG_range > 1e-6 |
        (!is.na(dup_check$P_range) & dup_check$P_range > 1e-6))) {
  stop("Conflicting LDSC results for duplicated trait pairs.")
}
pair_df <- unique(
  rg_df[, .(Trait_A, Trait_B, RG, SE, P)],
  by = c("Trait_A", "Trait_B")
)

if (any(pair_df$RG < 0, na.rm = TRUE)) {
  fill_scale <- scale_fill_gradient2(
    low = "#3B6FB6", mid = "#FFFFFF", high = "#C62828",
    midpoint = 0, limits = c(-1, 1), oob = scales::squish,
    na.value = "grey95", name = expression(r[g])
  )
} else {
  fill_scale <- scale_fill_gradient(
    low = "#FFFFFF", high = "#C62828",
    limits = c(0, 1), oob = scales::squish,
    na.value = "grey95", name = expression(r[g])
  )
}

plot_ldsc_heatmap <- function(gout_trait) {
  traits <- c(gout_trait, outcomes)
  n <- length(traits)

  grid <- CJ(x_idx = seq_len(n), y_idx = seq_len(n))[x_idx <= y_idx]
  grid[, `:=`(X_internal = traits[x_idx], Y_internal = traits[y_idx])]
  grid[, `:=`(
    Trait_A = pmin(X_internal, Y_internal),
    Trait_B = pmax(X_internal, Y_internal)
  )]

  plot_df <- merge(grid, pair_df,
                   by = c("Trait_A", "Trait_B"), all.x = TRUE, sort = FALSE)
  plot_df[X_internal == Y_internal, `:=`(RG = 1, SE = NA_real_, P = NA_real_)]

  plot_df[, Star := fcase(
    X_internal == Y_internal | is.na(P), "",
    P < 0.001, "***",
    P < 0.01, "**",
    P < 0.05, "*",
    default = ""
  )]
  plot_df[, Label := ""]
  plot_df[!is.na(RG), Label := sprintf("%.3f", RG)]
  plot_df[Star != "", Label := paste0(Label, "\n", Star)]

  display_traits <- c("Gout", outcomes)
  plot_df[, X := factor(ifelse(X_internal == gout_trait, "Gout", X_internal),
                        levels = display_traits)]
  plot_df[, Y := factor(ifelse(Y_internal == gout_trait, "Gout", Y_internal),
                        levels = rev(display_traits))]

  p <- ggplot(plot_df, aes(x = X, y = Y, fill = RG)) +
    geom_tile(color = "white", linewidth = 0.8, width = 0.98, height = 0.98) +
    geom_text(aes(label = Label), family = FONT_FAMILY,
              size = 7, lineheight = 0.85) +
    fill_scale +
    scale_x_discrete(drop = FALSE) +
    scale_y_discrete(drop = FALSE) +
    coord_fixed() +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_family = FONT_FAMILY) +
    theme(
      text = element_text(family = FONT_FAMILY, color = "black"),
      panel.grid = element_blank(),
      axis.text.x = element_text(size = 16, color = "black",
                                 angle = 0, hjust = 0.5, vjust = 1),
      axis.text.y = element_text(size = 16, color = "black"),
      axis.ticks = element_blank(),
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5,
                                margin = margin(b = 12)),
      plot.caption = element_text(size = 9, hjust = 0),
      legend.title = element_text(size = 12),
      legend.text = element_text(size = 10),
      plot.margin = margin(15, 15, 15, 15)
    )
  list(plot = p, data = plot_df)
}

for (suffix in names(gout_groups)) {
  gout_trait <- unname(gout_groups[[suffix]])
  result <- plot_ldsc_heatmap(gout_trait)
  stem <- if (suffix == "GWAS1") "Fig2A" else "FigS4A"
  stopifnot(!anyNA(result$data$RG))
  pdf_file <- file.path(plot_dir, paste0(stem, ".pdf"))
  csv_file <- file.path(data_dir, paste0(stem, "_data.csv"))

  ggsave(filename = pdf_file, plot = result$plot,
         device = grDevices::cairo_pdf, family = FONT_FAMILY,
         width = PLOT_WIDTH, height = PLOT_HEIGHT,
         units = "in", bg = "white")

  fwrite(result$data[, .(
    GWAS = suffix,
    Trait_X = as.character(X), Trait_Y = as.character(Y),
    Trait_X_internal = X_internal, Trait_Y_internal = Y_internal,
    RG, SE, P, Star, Label
  )], csv_file, na = "")
  message("Saved: ", pdf_file, " | ", csv_file)
}
message("LDSC Gout/CKD/CAD heatmaps completed (Arial/Cairo).")
