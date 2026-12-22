# Figure 2E. Selected KEGG terms for Gout GWAS 1.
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

FS_FACET <- 15

FS_AXIS_TITLE_Y <- 14
FS_AXIS_TEXT_Y <- 13
FS_AXIS_TEXT_X <- 12.5

FS_LEGEND <- 12

FS_N <- 12

FS_BASE <- 12

TERM_LEVELS <- c(
  "Cholesterol metabolism",
  "Insulin resistance"
)

TERM_LABELS <- c(
  "Cholesterol\nmetabolism",
  "Insulin\nresistance"
)

PAIR_LEVELS <- c(
  "Gout-CKD",
  "Gout-CAD"
)

PAIR_LABELS <- c(
  "Gout-CKD" = "gout-CKD",
  "Gout-CAD" = "gout-CAD"
)

GENE_SET_LEVELS <- c(
  "Single-trait",
  "Cross-trait"
)

LEGEND_SINGLE <- "Single-trait"
LEGEND_CROSS <- "Cross-trait"

N_PREFIX <- "n="
N_LABEL_OFFSET_Y <- 0.085

N_LABEL_MIN_Y <- 0.07

N_LABEL_X_NUDGE <- 0

N_LABEL_VJUST <- 0

N_LABEL_COLOR <- "black"

BAR_WIDTH <- 0.24

BAR_OFFSET <- 0.17

BAR_BORDER_COLOR <- "#A0A0A0"
BAR_BORDER_WIDTH <- 0.25

COLOR_SINGLE <- "#C9C9C9"
COLOR_CROSS <- "#513391"

P_THRESHOLD <- 0.05

THRESHOLD_Y <- -log10(P_THRESHOLD)

THRESHOLD_COLOR <- "#888888"
THRESHOLD_LINEWIDTH <- 0.6
THRESHOLD_LINETYPE <- "dashed"

Y_MIN <- 0

Y_MAX_MINIMUM <- 8

Y_BREAK_INTERVAL <- 2

PANEL_SPACING_CM <- 0.8

MARGIN_TOP <- 12
MARGIN_RIGHT <- 12
MARGIN_BOTTOM <- 10
MARGIN_LEFT <- 12
FONT_FAMILY <- font_family
d <- fread("05_enrichment/results/cross_trait/KEGG_cross_vs_single.csv")
d <- d[Gout_GWAS == "Gout GWAS 1" & Term %in% toupper(TERM_LEVELS)]
d[, Term := TERM_LEVELS[match(Term, toupper(TERM_LEVELS))]]
d[, Pair := paste0("Gout-", Outcome)]
d[, n_genes := as.integer(sub("/.*", "", Overlap))]
# In Figure 2E the CKD single-trait cholesterol bar is empty (n=0).
# Enrichr returns no adjusted P for this combination. Keep it missing.
d <- merge(CJ(Pair = PAIR_LEVELS, Term = TERM_LEVELS, Gene_set = GENE_SET_LEVELS),
           d, by = c("Pair", "Term", "Gene_set"), all.x = TRUE)
d[is.na(Gout_GWAS), `:=`(Gout_GWAS = "Gout GWAS 1", Outcome = sub("Gout-", "", Pair))]
d[Pair == "Gout-CKD" & Gene_set == "Single-trait" & Term == TERM_LEVELS[1] &
    is.na(n_genes), n_genes := 0L]
stopifnot(nrow(d) == 8L, !anyNA(d$n_genes), all(d[n_genes > 0, Adjusted_P] > 0))
d[, neg_log10_adjP_plot := fifelse(n_genes == 0, 0, -log10(Adjusted_P))]
d[, x_base := match(Term, TERM_LEVELS)]

d[, x := x_base + fifelse(
  Gene_set == "Single-trait",
  -BAR_OFFSET,
  BAR_OFFSET
)]

d[, `:=`(
  Pair = factor(Pair, levels = PAIR_LEVELS),
  Term = factor(Term, levels = TERM_LEVELS),
  Gene_set = factor(
    Gene_set,
    levels = GENE_SET_LEVELS
  )
)]

d[, N_label := paste0(
  N_PREFIX,
  as.integer(n_genes)
)]

d[, n_x := x + N_LABEL_X_NUDGE]

d[, n_y := pmax(
  neg_log10_adjP_plot + N_LABEL_OFFSET_Y,
  N_LABEL_MIN_Y
)]
Y_MAX <- Y_MAX_MINIMUM
Y_BREAKS <- seq(Y_MIN, Y_MAX, by = Y_BREAK_INTERVAL)
p <- ggplot() +

geom_hline(
  yintercept = THRESHOLD_Y,
  linetype = THRESHOLD_LINETYPE,
  color = THRESHOLD_COLOR,
  linewidth = THRESHOLD_LINEWIDTH
) +

geom_rect(
  data = d,
  aes(
    xmin = x - BAR_WIDTH / 2,
    xmax = x + BAR_WIDTH / 2,
    ymin = 0,
    ymax = neg_log10_adjP_plot,
    fill = Gene_set
  ),
  color = BAR_BORDER_COLOR,
  linewidth = BAR_BORDER_WIDTH
) +

geom_text(
  data = d,
  aes(
    x = n_x,
    y = n_y,
    label = N_label
  ),
  size = FS_N / ggplot2::.pt,
  family = FONT_FAMILY,
  color = N_LABEL_COLOR,
  vjust = N_LABEL_VJUST
) +

facet_wrap(
  ~ Pair,
  nrow = 1,
  drop = FALSE,
  labeller = as_labeller(PAIR_LABELS)
) +

scale_fill_manual(
  name = NULL,
  values = c(
    "Single-trait" = COLOR_SINGLE,
    "Cross-trait" = COLOR_CROSS
  ),
  breaks = GENE_SET_LEVELS,
  labels = c(
    LEGEND_SINGLE,
    LEGEND_CROSS
  ),
  drop = FALSE
) +

  scale_x_continuous(
    breaks = seq_along(TERM_LEVELS),
    labels = TERM_LABELS,
    expand = expansion(add = 0.52)
  ) +

  scale_y_continuous(
    breaks = Y_BREAKS,
    labels = function(x) sprintf("%.0f", x),
    expand = expansion(mult = 0)
  ) +

  coord_cartesian(
    ylim = c(Y_MIN, Y_MAX),
    clip = "off"
  ) +

  labs(
    x = NULL,
    y = expression(-log[10]("FDR P"))
  ) +

  guides(
    fill = guide_legend(
      ncol = 2,
      byrow = TRUE
    )
  ) +

  theme_bw(
    base_size = FS_BASE,
    base_family = FONT_FAMILY
  ) +

  theme(
    strip.background = element_blank(),

    strip.text = element_text(
      size = FS_FACET,
      color = "black"
    ),

    axis.title.y = element_text(
      size = FS_AXIS_TITLE_Y,
      color = "black"
    ),

    axis.text.x = element_text(
      size = FS_AXIS_TEXT_X,
      color = "black",
      lineheight = 0.9,
      hjust = 0.5,
      vjust = 1
    ),

    axis.text.y = element_text(
      size = FS_AXIS_TEXT_Y,
      color = "black"
    ),

    axis.line = element_line(
      color = "#777777",
      linewidth = 0.4
    ),

    axis.ticks = element_line(
      color = "#777777"
    ),

    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),

    panel.spacing = grid::unit(
      PANEL_SPACING_CM,
      "cm"
    ),

    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",

    legend.text = element_text(
      size = FS_LEGEND,
      color = "black"
    ),

    legend.key.width = grid::unit(0.55, "cm"),
    legend.key.height = grid::unit(0.45, "cm"),

    legend.spacing.y = grid::unit(0.2, "cm"),

    legend.box.spacing = grid::unit(0.4, "cm"),

    legend.key = element_blank(),
    plot.margin = margin(
      MARGIN_TOP,
      MARGIN_RIGHT,
      MARGIN_BOTTOM,
      MARGIN_LEFT
    )
  )
stem <- "Fig2E"
ggsave(file.path(plot_dir, paste0(stem, ".pdf")), plot = p,
       device = grDevices::cairo_pdf, family = font_family,
       width = 6, height = 4.95, units = "in", bg = "white")
fwrite(as.data.table(d), file.path(data_dir, paste0(stem, ".csv")), na = "")
