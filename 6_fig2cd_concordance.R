# Figures 2C, 2D, S4C and S4D. Directional concordance of lead SNPs.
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

top_n <- 10L
plot_width <- 7
plot_height <- 5.2
direction_colors <- c(
  "Concordant (+/+)" = "#C62828",
  "Concordant (-/-)" = "#397BB3",
  "Discordant" = "#969696"
)
raw <- fread("03_pleio/results/pleio/lead_snp/final/PLEIO_Lead_LeadSNPs.csv")
dat <- raw[, .(SNP, LabelGene = Gene, Beta_Gout = Beta_gout,
               Beta_Outcome = Beta_outcome, pleio_p = P_PLEIO,
               Direction = Effect_direction, Concordant,
               Pair = paste(Gout_GWAS, Outcome), GWAS = Gout_GWAS, Outcome)]
dat[SNP == "rs1556516", LabelGene := "9p21 (CDKN2B-AS1)"]
required_cols <- c("SNP", "LabelGene", "Beta_Gout", "Beta_Outcome", "pleio_p",
                   "Direction", "Concordant", "Pair", "GWAS", "Outcome")
missing_cols <- setdiff(required_cols, names(dat))
if (length(missing_cols)) stop("Missing columns: ", paste(missing_cols, collapse = ", "))

as_bool <- function(z) tolower(trimws(as.character(z))) %in% c("true", "t", "1", "yes")
dat[, `:=`(
  SNP = trimws(as.character(SNP)),
  LabelGene = trimws(as.character(LabelGene)),
  Beta_Gout = suppressWarnings(as.numeric(Beta_Gout)),
  Beta_Outcome = suppressWarnings(as.numeric(Beta_Outcome)),
  pleio_p = suppressWarnings(as.numeric(pleio_p)),
  Direction = trimws(as.character(Direction)),
  Concordant = as_bool(Concordant),
  Pair = trimws(as.character(Pair)),
  GWAS = trimws(as.character(GWAS)),
  Outcome = trimws(as.character(Outcome))
)]
dat <- dat[!is.na(SNP) & nzchar(SNP) & !is.na(Pair) & nzchar(Pair) &
             is.finite(Beta_Gout) & is.finite(Beta_Outcome)]
if (!nrow(dat)) stop("No valid SNP effects in input")

unexpected_directions <- setdiff(unique(dat$Direction), names(direction_colors))
if (length(unexpected_directions)) {
  warning("Unrecognized directions (will not be colored): ",
          paste(unexpected_directions, collapse = ", "))
}

summary_data <- dat[, .(
  Total = .N,
  Positive = sum(Direction == "Concordant (+/+)", na.rm = TRUE),
  Negative = sum(Direction == "Concordant (-/-)", na.rm = TRUE),
  Discordant_n = sum(Direction == "Discordant", na.rm = TRUE),
  Concordant_n = sum(Concordant, na.rm = TRUE)
), by = .(Pair, GWAS, Outcome)]
summary_data[, `:=`(
  Concordance_pct = 100 * Concordant_n / Total,
  Concordance_label = sprintf("Concordance: %.1f%%\n(%d/%d)",
                              100 * Concordant_n / Total, Concordant_n, Total)
)]
fwrite(summary_data, file.path(data_dir, "PLEIO_Concordance_Summary.csv"), na = "")

save_plot_cairo <- function(p, prefix) {
  ggsave(filename = paste0(prefix, ".pdf"), plot = p,
         device = grDevices::cairo_pdf, family = font_family,
         width = plot_width, height = plot_height, units = "in", bg = "white")
}

for (pair_i in unique(dat$Pair)) {
  sub <- copy(dat[Pair == pair_i])
  if (!nrow(sub)) next
  stat <- summary_data[Pair == pair_i]
  if (nrow(stat) != 1L) {
    stop("Pair '" , pair_i, "' maps to multiple GWAS/outcome combinations; " ,
         "please create a unique Pair key before plotting")
  }

  sub[, Direction := factor(Direction, levels = names(direction_colors))]
  label_data <- copy(sub[is.finite(pleio_p)])
  setorder(label_data, pleio_p, SNP)
  label_data <- head(label_data, top_n)
  label_data[, Label := fifelse(
    is.na(LabelGene) | !nzchar(LabelGene), SNP,
    paste0(SNP, "\n", LabelGene)
  )]

  sub[, Is_top_label := SNP %in% label_data$SNP]
  sub[, Plot_label := ""]
  if (nrow(label_data)) {
    label_lookup <- label_data[, .(SNP, Label)]
    sub[label_lookup, Plot_label := i.Label, on = "SNP"]
  }

  main <- stat$GWAS == "Gout GWAS 1"
  ckd <- stat$Outcome == "CKD"
  stem <- paste0(if (main) "Fig2" else "FigS4", if (ckd) "C" else "D")
  # Text anchors follow the final layouts. Point coordinates always come from the lead SNP table.
  if (ckd) {
    anchors <- data.table(
      anchor_id = c("ABCG2", "SLC2A9", "UMOD", "GCKR", "PRKAG2", "SLC17A1",
              "SLC22A11", "PDILT", "DCDC1", "MLXIPL"),
      lx = if (main) c(.001,.001,-.043,.015,.035,-.002,.001,.030,-.027,-.016)
           else c(.014,-.011,-.042,.012,.035,-.009,.010,.025,-.031,-.012),
      ly = if (main) c(.116,-.149,-.034,-.064,.046,-.095,.007,-.018,.009,-.057)
           else c(.175,-.163,.014,-.090,.049,-.089,-.036,-.012,-.044,.021))
  } else {
    anchors <- data.table(
      anchor_id = c("ABCG2","SLC2A9","9p21 (CDKN2B-AS1)","rs10455872","rs140570886",
              "PHACTR1","GCKR","SLC17A1","PSRC1","SLC22A11"),
      lx = if (main) c(-.004,.004,.039,.043,.023,.011,-.012,.007,.025,-.019)
           else c(.009,-.009,.036,.031,.022,.014,-.012,.007,.014,-.013),
      ly = if (main) c(.117,-.149,.033,-.031,.068,.044,-.084,-.084,-.028,-.048)
           else c(.176,-.161,.038,-.028,.076,.043,-.089,-.089,-.027,-.039))
  }
  label_data[, anchor_id := fifelse(LabelGene == "LPA", SNP, LabelGene)]
  label_data <- merge(label_data, anchors, by = "anchor_id", all.x = TRUE)
  stopifnot(nrow(label_data) == top_n, !anyNA(label_data$lx))
  x_max <- if (main) .055 else .05
  p <- ggplot(sub, aes(x = Beta_Outcome, y = Beta_Gout)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray55", linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray55", linewidth = 0.4) +
    geom_point(aes(color = Direction), size = 3.4, alpha = 0.85) +
    geom_segment(data = label_data, aes(xend = lx, yend = ly),
                 linewidth = 0.23, color = "grey60") +
    geom_text(data = label_data, aes(x = lx, y = ly, label = Label),
              family = font_family, size = 3.4, lineheight = 0.92) +
    annotate("text", x = -Inf, y = Inf, label = stat$Concordance_label[1],
             hjust = -0.05, vjust = 1.15, size = 5.2,
             family = font_family, color = "black") +
    scale_color_manual(values = direction_colors,
                       breaks = names(direction_colors),
                       name = "Effect direction", drop = FALSE) +
    geom_blank(data = data.frame(Beta_Outcome = 0, Beta_Gout = 0)) +
    scale_x_continuous(breaks = seq(-x_max, x_max, length.out = 5),
                       labels = scales::label_number(accuracy = if (main) .0001 else .001)) +
    scale_y_continuous(breaks = seq(-.2,.2,.1)) +
    coord_cartesian(xlim = c(-x_max, x_max), ylim = c(-.2,.2), expand = FALSE) +
    labs(x = paste0(stat$Outcome, "-associated standardized effect size (\u03b2)"),
         y = "Gout-associated standardized effect size (\u03b2)") +
    guides(color = guide_legend(nrow = 1,
                                override.aes = list(size = 3.5, alpha = 1))) +
    theme_bw(base_size = 14, base_family = font_family) +
    theme(plot.title = element_text(size = 14, hjust = 0.5),
          axis.title = element_text(size = 14, color = "black"),
          axis.text = element_text(size = 14, color = "black"),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(color = "gray92", linewidth = 0.3),
          legend.position = if (main && ckd) "bottom" else "none", legend.title = element_text(size = 11),
          legend.text = element_text(size = 10),
          plot.margin = margin(10, 24, 10, 10))
  if (main && !ckd) p <- p + theme(plot.margin = margin(10, 24, 56, 10))
  save_plot_cairo(p, file.path(plot_dir, stem))
  fwrite(sub, file.path(data_dir, paste0(stem, ".csv")), na = "")
}
