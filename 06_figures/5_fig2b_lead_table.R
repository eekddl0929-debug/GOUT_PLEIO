# Figures 2B and S4B. Nominal support in both traits by lead SNP class.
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

FONT_FAMILY <- "Arial"

group_levels <- c(
  "E-dominant",
  "O-dominant",
  "PLEIO-only",
  "E-O-shared"
)
outcome_levels <- c("CKD", "CAD")

P_OVERLAP <- 0.05
RIGHT_START <- 5.5

RIGHT_PANEL_WIDTH <- 2.6

RIGHT_BAR_MARGIN <- 0.25

RIGHT_BAR_WIDTH <- RIGHT_PANEL_WIDTH -
  2 * RIGHT_BAR_MARGIN

RIGHT_MIDDLE <- RIGHT_START + RIGHT_PANEL_WIDTH

RIGHT_END <- RIGHT_MIDDLE + RIGHT_PANEL_WIDTH
FS_MAIN_HEADER <- 4
FS_RIGHT_MAIN_HEADER <- 3.5

FS_SUBHEADER <- 3.5
FS_BAR_LABEL <- 4

FS_AXIS <- 10
FS_LEGEND <- 10

COLOR_PINK <- "#E6B2C0"
COLOR_PINK_BORDER <- "#946A78"

COLOR_PURPLE <- "#50318C"
COLOR_GRAY <- "#D3D3D3"

COLOR_HEADER_LEFT <- "#F1EEF5"
COLOR_HEADER_RIGHT <- "#EEE9F6"

COLOR_BORDER <- "#888888"
raw <- fread("03_pleio/results/pleio/lead_snp/final/PLEIO_Lead_LeadSNPs.csv")

for (g in 1:2) {
  stem <- if (g == 1) "Fig2B" else "FigS4B"
  gwas_levels <- if (g == 1) "with_UA" else "no_UA"
  lead_dt <- raw[Gout_GWAS == paste("Gout GWAS", g)]
  stopifnot(!anyDuplicated(lead_dt, by = c("Outcome", "SNP")))
  bar_dt <- lead_dt[, .(N_Total = .N,
    N_BothSig = sum(P_Gout < P_OVERLAP & P_Outcome < P_OVERLAP)),
    by = .(Filter_Group = Classification, Outcome)]
  bar_dt[, Gout_definition := gwas_levels]
  stopifnot(nrow(bar_dt) == 8L, !anyNA(bar_dt$N_BothSig))
  bar_dt[, Proportion := fifelse(
    N_Total > 0,
    N_BothSig / N_Total,
    0
  )]

  bar_dt[, Label := fifelse(
    N_Total > 0,
    sprintf(
      "%d/%d (%.0f%%)",
      as.integer(N_BothSig),
      as.integer(N_Total),
      Proportion * 100
    ),
    "0/0 (NA)"
  )]
  bar_dt[, `:=`(
    GWAS = factor(
      Gout_definition,
      levels = gwas_levels
    ),
    y = match(
      Filter_Group,
      rev(group_levels)
    )
  )]

  bar_dt[, bar_xmin := fifelse(
    Outcome == "CKD",
    RIGHT_START + RIGHT_BAR_MARGIN,
    RIGHT_MIDDLE + RIGHT_BAR_MARGIN
  )]

  bar_dt[, bar_xmax :=
           bar_xmin + RIGHT_BAR_WIDTH
  ]

  bar_dt[, overlap_xmax :=
           bar_xmin + RIGHT_BAR_WIDTH * Proportion
  ]

  cells <- CJ(
    GWAS = gwas_levels,
    Filter_Group = group_levels,
    x = 1:5,
    sorted = FALSE
  )

  cells[, `:=`(
    GWAS = factor(
      GWAS,
      levels = gwas_levels
    ),
    y = match(
      Filter_Group,
      rev(group_levels)
    )
  )]

  sig <- cells[
    (x == 1 &
       Filter_Group %in% c(
         "E-dominant",
         "E-O-shared"
       )) |
      (x %in% c(2, 3) &
         Filter_Group %in% c(
           "O-dominant",
           "E-O-shared"
         )) |
      (x %in% c(4, 5))
  ]

  right_cells <- CJ(
    GWAS = gwas_levels,
    Filter_Group = group_levels,
    Outcome = outcome_levels,
    sorted = FALSE
  )

  right_cells[, `:=`(
    GWAS = factor(
      GWAS,
      levels = gwas_levels
    ),

    y = match(
      Filter_Group,
      rev(group_levels)
    ),

    xmin = fifelse(
      Outcome == "CKD",
      RIGHT_START,
      RIGHT_MIDDLE
    ),

    xmax = fifelse(
      Outcome == "CKD",
      RIGHT_MIDDLE,
      RIGHT_END
    )
  )]

  header_left <- data.table(
    xmin = c(0.5, 1.5, 3.5),
    xmax = c(1.5, 3.5, 5.5),
    x = c(1, 2.5, 4.5),
    label = c(
      if (g == 1) "Gout" else "Exposure",
      if (g == 1) "Paired disease" else "Outcome",
      "PLEIO"
    )
  )

  subheader_left <- data.table(
    x = 1:5,
    label = c(
      "Gout",
      "CKD",
      "CAD",
      "Gout-CKD",
      "Gout-CAD"
    )
  )

  header_right <- data.table(
    xmin = RIGHT_START,
    xmax = RIGHT_END,
    x = (RIGHT_START + RIGHT_END) / 2,

    label = paste0(
      "Lead SNPs with signal in both traits ",
      "(P < 0.05)"
    )
  )

  subheader_right <- data.table(
    xmin = c(
      RIGHT_START,
      RIGHT_MIDDLE
    ),

    xmax = c(
      RIGHT_MIDDLE,
      RIGHT_END
    ),

    x = c(
      (RIGHT_START + RIGHT_MIDDLE) / 2,
      (RIGHT_MIDDLE + RIGHT_END) / 2
    ),

    label = c(
      "Gout-CKD",
      "Gout-CAD"
    )
  )

  p <- ggplot() +

  geom_rect(
    data = cells,
    aes(
      xmin = x - 0.5,
      xmax = x + 0.5,
      ymin = y - 0.5,
      ymax = y + 0.5
    ),
    fill = "white",
    color = COLOR_BORDER,
    linewidth = 0.3
  ) +

  geom_rect(
    data = sig,
    aes(
      xmin = x - 0.26,
      xmax = x + 0.26,
      ymin = y - 0.26,
      ymax = y + 0.26
    ),
    fill = COLOR_PINK,
    color = COLOR_PINK_BORDER,
    linewidth = 0.3
  ) +

  geom_rect(
    data = right_cells,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = y - 0.5,
      ymax = y + 0.5
    ),
    fill = "white",
    color = COLOR_BORDER,
    linewidth = 0.3
  ) +

  geom_rect(
    data = bar_dt,
    aes(
      xmin = bar_xmin,
      xmax = bar_xmax,
      ymin = y + 0.03,
      ymax = y + 0.34,
      fill = "Not both significant"
    )
  ) +

  geom_rect(
    data = bar_dt,
    aes(
      xmin = bar_xmin,
      xmax = overlap_xmax,
      ymin = y + 0.03,
      ymax = y + 0.34,
      fill = "Both traits P < 0.05"
    )
  ) +

  geom_text(
    data = bar_dt,
    aes(
      x = bar_xmin,
      y = y - 0.23,
      label = Label
    ),
    hjust = 0,
    size = FS_BAR_LABEL,
    color = "black",
    family = FONT_FAMILY
  ) +

  geom_rect(
    data = subheader_left,
    aes(
      xmin = x - 0.5,
      xmax = x + 0.5
    ),
    ymin = 4.5,
    ymax = 4.94,
    fill = "white",
    color = COLOR_BORDER,
    linewidth = 0.3
  ) +

    geom_text(
      data = subheader_left,
      aes(
        x = x,
        label = label
      ),
      y = 4.72,
      size = FS_SUBHEADER,
      family = FONT_FAMILY
    ) +

  geom_rect(
    data = header_left,
    aes(
      xmin = xmin,
      xmax = xmax
    ),
    ymin = 4.94,
    ymax = 5.34,
    fill = COLOR_HEADER_LEFT,
    color = COLOR_BORDER,
    linewidth = 0.3
  ) +

    geom_text(
      data = header_left,
      aes(
        x = x,
        label = label
      ),
      y = 5.14,
      size = FS_MAIN_HEADER,
      fontface = "bold",
      family = FONT_FAMILY
    ) +

  geom_rect(
    data = header_right,
    aes(
      xmin = xmin,
      xmax = xmax
    ),
    ymin = 4.94,
    ymax = 5.34,
    fill = COLOR_HEADER_RIGHT,
    color = COLOR_BORDER,
    linewidth = 0.3
  ) +

    geom_text(
      data = header_right,
      aes(
        x = x,
        label = label
      ),
      y = 5.14,
      size = FS_RIGHT_MAIN_HEADER,
      fontface = "bold",
      family = FONT_FAMILY
    ) +

  geom_rect(
    data = subheader_right,
    aes(
      xmin = xmin,
      xmax = xmax
    ),
    ymin = 4.5,
    ymax = 4.94,
    fill = "white",
    color = COLOR_BORDER,
    linewidth = 0.3
  ) +

    geom_text(
      data = subheader_right,
      aes(
        x = x,
        label = label
      ),
      y = 4.72,
      size = FS_SUBHEADER,
      family = FONT_FAMILY
    ) +

  scale_fill_manual(
      labels = if (g == 1) c("Both traits P < 0.05\n(Cross-trait)", "Not both significant\n(Single-trait)") else c("Both traits P < 0.05", "Not both significant"),
    values = c(
      "Both traits P < 0.05" = COLOR_PURPLE,
      "Not both significant" = COLOR_GRAY
    ),
    breaks = c(
      "Both traits P < 0.05",
      "Not both significant"
    )
  ) +

  scale_x_continuous(
    limits = c(0.5, RIGHT_END),
    breaks = NULL,
    expand = expansion(mult = 0)
  ) +

  scale_y_continuous(
    limits = c(0.5, 5.38),
    breaks = 4:1,
    labels = group_levels,
    expand = expansion(mult = 0)
  ) +
    labs(
      x = NULL,
      y = NULL,
      fill = NULL
    ) +

    theme_minimal(
      base_size = 11,
      base_family = FONT_FAMILY
    ) +

    theme(
      panel.grid = element_blank(),

      axis.text.x = element_blank(),

      axis.text.y = element_text(
        size = FS_AXIS,
        color = "black"
      ),

      axis.ticks = element_blank(),

      strip.placement = "outside",

      strip.text.y.left = element_text(
        angle = 0,
        size = FS_AXIS,
        color = "black"
      ),

      legend.position = if (g == 1) "right" else "bottom",

      legend.text = element_text(
        size = FS_LEGEND,
        color = "black"
      ),

      panel.spacing = unit(
        0.5,
        "lines"
      ),

      plot.margin = margin(
        8, 8, 8, 8
      )
    )
  ggsave(file.path(plot_dir, paste0(stem, ".pdf")), plot = p,
         device = grDevices::cairo_pdf, family = font_family,
         width = if (g == 1) 11.5 else 10, height = if (g == 1) 3.3 else 3.8, units = "in", bg = "white")
  fwrite(as.data.table(bar_dt), file.path(data_dir, paste0(stem, ".csv")), na = "")
}
