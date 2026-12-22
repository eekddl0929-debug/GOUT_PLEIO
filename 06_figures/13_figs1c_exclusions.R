# Figures S1C and S2D. Forward MR after instrument exclusions.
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

manual_x_limits <- c(0.95, 1.20)
manual_x_breaks <- c(1.00, 1.10, 1.20)

validate_xaxis <- function(limits, breaks, label) {
  if (length(limits) != 2 || any(!is.finite(limits)) ||
      any(limits <= 0) || limits[1] >= limits[2])
    stop(label, ": x-axis limits must be two increasing positive numbers")
  if (!length(breaks) || any(!is.finite(breaks)) || any(breaks <= 0) ||
      any(breaks < limits[1] | breaks > limits[2]))
    stop(label, ": breaks must be positive and within limits")
}
validate_xaxis(manual_x_limits, manual_x_breaks, "Manual exclusion")
facet_levels <- c("CKD", "CAD")
gwas_dir <- c("Gout GWAS 1" = "02_mr/results/GOUT_with_UA", "Gout GWAS 2" = "02_mr/results/GOUT_no_UA")
raw <- bind_rows(lapply(names(gwas_dir), function(g)
  as_tibble(fread(file.path(gwas_dir[[g]], "3.mr/steiger_manual_exclusion/Manual_exclusion_MR.csv"))) %>%
    mutate(Exposure = g)))
# Collapse the two descriptions only after confirming matching SNP lists and estimates.
check <- raw %>% filter(startsWith(scenario, "MR-PRESSO") | startsWith(scenario, "Heterogeneity")) %>%
  group_by(Exposure, outcome, method) %>%
  summarise(rows = n(), sets = n_distinct(excluded_snps),
            delta = max(diff(range(OR)), diff(range(OR_LCI)), diff(range(OR_UCI)),
                        diff(range(pval))), .groups = "drop")
stopifnot(nrow(check) == 8, all(check$rows == 2 & check$sets == 1 & check$delta < 1e-10))
for (g in 1:2) {
  stem <- if (g == 1) "FigS1C" else "FigS2D"
  manual <- raw %>%
    filter(Exposure == paste("Gout GWAS", g), !startsWith(scenario, "Heterogeneity")) %>%
    transmute(scenario, outcome_code = outcome, n_excluded, method_plot = method,
              OR_plot = OR, OR_LCI_plot = OR_LCI, OR_UCI_plot = OR_UCI, P = pval)
  stopifnot(nrow(manual) == 28L)
  scenario_levels <- unique(manual$scenario)
  manual <- manual %>% mutate(
    scenario_plot = factor(scenario, levels = rev(scenario_levels)),
    outcome_plot = factor(outcome_code, levels = facet_levels),
    significance = if_else(P < .05, "P < 0.05", "P >= 0.05"),
    Color_Group = if_else(significance == "P >= 0.05",
                          "Non-significant", paste0("Significant (", method_plot, ")"))
  )

  nsnp_by_row <- manual %>%
    filter(outcome_code %in% c("CKD", "CAD")) %>%
    transmute(scenario, outcome_code,
              nsnp_value = suppressWarnings(as.numeric(n_excluded)))
  if (any(!is.finite(nsnp_by_row$nsnp_value) | nsnp_by_row$nsnp_value < 0 |
          nsnp_by_row$nsnp_value != floor(nsnp_by_row$nsnp_value))) {
    stop("Invalid exclusion count.")
  }

  nsnp_by_outcome <- nsnp_by_row %>%
    group_by(scenario, outcome_code) %>%
    summarise(
      count_text = paste(sort(unique(as.integer(nsnp_value))), collapse = ","),
      n_distinct_nsnp = n_distinct(nsnp_value),
      .groups = "drop"
    )
  if (any(nsnp_by_outcome$n_distinct_nsnp > 1L)) {
    warning("Method-specific nsnp values differ within a scenario/outcome. ",
            "Distinct values will be comma-separated within that outcome.")
  }

  get_nsnp <- function(scenario, outcome) {
    k <- which(nsnp_by_outcome$scenario == scenario &
                 nsnp_by_outcome$outcome_code == outcome)
    if (!length(k)) return(NA_character_)
    nsnp_by_outcome$count_text[k[[1L]]]
  }
  format_scenario_label <- function(x) {
    vapply(as.character(x), function(scenario) {
      label <- scenario

      if (identical(scenario, "All instruments")) return(label)

      if (identical(scenario, "MR-PRESSO outlier SNP excluded")) {
        label <- "MR-PRESSO outlier (|z| \u2265 3)\nexcluded"
      }
      label <- sub("^Core transporters \\+ ", "Core transporters\n+ ", label)

      ck <- get_nsnp(scenario, "CKD")
      ca <- get_nsnp(scenario, "CAD")
      count <- if (!is.na(ck) && !is.na(ca)) {
        if (identical(ck, ca)) ck else paste0(ck, "/", ca)
      } else if (!is.na(ck)) {
        paste0("CKD: ", ck)
      } else if (!is.na(ca)) {
        paste0("CAD: ", ca)
      } else NA_character_

      if (is.na(count)) return(label)

      count_on_next_line <- grepl(
        "^(Heterogeneity|Core transporters|Extended transporters)",
        scenario, ignore.case = TRUE
      ) && !grepl("^Core transporters \\+ ", scenario, ignore.case = TRUE)
      if (count_on_next_line) {
        paste0(label, "\n(", count, ")")
      } else {
        paste0(label, " (", count, ")")
      }
    }, character(1), USE.NAMES = FALSE)
  }
  dodge <- position_dodge(width = 0.65, orientation = "y")
  color_values <- c(
    "Significant (IVW)" = "#2B6CB0",
    "Significant (MR-RAPS)" = "#C96A2D",
    "Non-significant" = "gray65"
  )
  manual_outside <- sum(manual$OR_LCI_plot < manual_x_limits[1] |
                          manual$OR_UCI_plot > manual_x_limits[2], na.rm = TRUE)
  if (manual_outside > 0) message("Manual exclusion: ", manual_outside,
                                  " confidence interval(s) extend beyond fixed x-axis (clipped visually)")
  p_manual <- ggplot(manual, aes(x = OR_plot, y = scenario_plot,
                                 color = Color_Group, group = method_plot)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
    geom_errorbar(aes(xmin = OR_LCI_plot, xmax = OR_UCI_plot),
                   position = dodge, orientation = "y", width = 0.15, linewidth = 0.65) +
    geom_point(position = dodge, size = 2.4) +
    facet_grid(. ~ outcome_plot, scales = "fixed", space = "fixed", drop = TRUE) +
    scale_color_manual(values = color_values, drop = TRUE) +
    scale_y_discrete(labels = format_scenario_label) +
    scale_x_log10(breaks = manual_x_breaks, labels = function(x) sprintf("%.2f", x)) +
    coord_cartesian(xlim = manual_x_limits) +
    labs(x = "Odds ratio of outcome (95% CI)", y = NULL,
         color = "Significance") +
    theme_bw(base_size = 11, base_family = font_family) +
    theme(text = element_text(color = "black"),
          strip.text = element_text(color = "black", size = 14),
          axis.title.x = element_text(color = "black", size = 14),
          axis.title.y = element_text(color = "black"),
          axis.text.x = element_text(color = "black", size = 13),
          axis.text.y = element_text(color = "black", size = 14),
          panel.grid.minor = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.spacing.x = grid::unit(0.35, "cm"),
          legend.position = "bottom",
          legend.title = element_text(size = 12, color = "black"),
          legend.text = element_text(size = 12, color = "black"))
  ggsave(file.path(plot_dir, paste0(stem, ".pdf")), plot = p_manual,
         device = grDevices::cairo_pdf, family = font_family,
         width = 9.65, height = 5.4, units = "in", bg = "white")
  fwrite(as.data.table(manual), file.path(data_dir, paste0(stem, ".csv")), na = "")
}
