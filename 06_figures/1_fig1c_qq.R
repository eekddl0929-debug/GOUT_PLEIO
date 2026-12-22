# Figure 1C. Gout GWAS 1 includes asymptomatic hyperuricemia in controls.
# Run from the repository root with the complete SAIGE summary files.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
gwas_dir <- "01_gwas/results"
output_dir <- "06_figures/results"
cache_dir <- "06_figures/work/qq"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

datasets <- c("GOUT_with_UA", "GOUT_no_UA")
font_family <- "Arial"
use_cache <- TRUE
force_rebuild <- FALSE
cache_format_version <- 1L

sample_info <- data.table(
  Dataset   = c("GOUT_no_UA", "GOUT_with_UA"),
  N_case    = c(11245L, 11245L),
  N_control = c(327987L, 391603L)
)

qq_width  <- 6
qq_height <- 6
png_dpi   <- 300

if (!isTRUE(capabilities("cairo"))) {
  stop("Cairo is unavailable: check capabilities('cairo').")
}
calculate_lambda1000 <- function(lambda_gc, ncase, ncontrol) {
  if (!is.finite(lambda_gc) || !is.finite(ncase) || !is.finite(ncontrol) ||
      ncase <= 0 || ncontrol <= 0) {
    stop("Invalid lambda or case/control sample sizes")
  }
  1 + 500 * (lambda_gc - 1) * (1 / ncase + 1 / ncontrol)
}

cache_is_fresh <- function(cache_file, source_file) {
  if (!use_cache || force_rebuild || !file.exists(cache_file)) return(FALSE)
  if (!file.exists(source_file)) return(TRUE)  # allow cache-only replotting
  cache_time  <- file.info(cache_file)$mtime
  source_time <- file.info(source_file)$mtime
  is.finite(as.numeric(cache_time)) && is.finite(as.numeric(source_time)) &&
    cache_time >= source_time
}

prepare_qq_data <- function(ds, gwas_file) {
  message("Reading GWAS: ", gwas_file)
  raw <- fread(gwas_file,
               select = c("CHR", "POS", "MarkerID", "p.value"),
               showProgress = FALSE)
  required <- c("CHR", "POS", "MarkerID", "p.value")
  if (!all(required %in% names(raw))) {
    stop("Missing GWAS column(s): ", paste(setdiff(required, names(raw)), collapse = ", "))
  }
  setnames(raw, c("MarkerID", "p.value"), c("SNP", "P"))
  raw[, `:=`(
    SNP = trimws(as.character(SNP)),
    CHR = suppressWarnings(as.integer(gsub("[^0-9]", "", as.character(CHR)))),
    POS = suppressWarnings(as.numeric(POS)),
    P   = suppressWarnings(as.numeric(P))
  )]

  n_zero_p <- raw[is.finite(P) & P == 0, .N]
  if (n_zero_p > 0L) {
    warning(ds, ": ", n_zero_p,
            " P-values are zero (numerical underflow); excluded from the plot.")
  }

  pvals <- raw[
    !is.na(SNP) & nzchar(SNP) & CHR %in% 1:22 &
      is.finite(POS) & POS > 0 & is.finite(P) & P > 0 & P <= 1,
    P
  ]
  rm(raw)
  if (!length(pvals)) stop("No valid SNP P-values: ", ds)

  chi_sq <- qchisq(pvals, df = 1, lower.tail = FALSE)
  lambda_gc <- median(chi_sq[is.finite(chi_sq)]) / qchisq(0.5, df = 1)
  rm(chi_sq)
  if (!is.finite(lambda_gc)) stop("lambda_GC calculation failed: ", ds)

  p_sorted <- sort(pvals)
  qq_df <- data.table(
    expected = -log10(ppoints(length(p_sorted))),
    observed = -log10(p_sorted)
  )

  list(
    format_version = cache_format_version,
    dataset = ds,
    qq = qq_df,
    lambda_gc = lambda_gc,
    n_gwas_snps = length(pvals),
    n_zero_p_excluded = n_zero_p
  )
}

summary_list <- list()

# Align the two plot regions on one PDF page and share both axis titles.
plots <- vector("list", length(datasets))
for (ds in datasets) {
  message("\n========== ", ds, " ==========")
  gwas_file <- file.path(gwas_dir, paste0(ds, ".txt"))
  qq_cache_file <- file.path(cache_dir, paste0(ds, "_QQ_plot_data.rds"))

  cached <- NULL
  for (cache_file in qq_cache_file) {
    if (!cache_is_fresh(cache_file, gwas_file)) next
    candidate <- tryCatch(readRDS(cache_file), error = function(e) NULL)
    if (is.list(candidate) && is.data.frame(candidate$qq) &&
        all(c("expected", "observed") %in% names(candidate$qq)) &&
        is.numeric(candidate$lambda_gc) && length(candidate$lambda_gc) == 1L &&
        is.finite(candidate$lambda_gc) &&
        identical(candidate$format_version, cache_format_version)) {
      cached <- list(
        format_version = cache_format_version,
        dataset = ds,
        qq = candidate$qq,
        lambda_gc = candidate$lambda_gc,
        n_gwas_snps = candidate$n_gwas_snps,
        n_zero_p_excluded = candidate$n_zero_p_excluded
      )
      message("Using cached QQ data: ", cache_file)
      break
    }
  }

  if (is.null(cached)) {
    if (!file.exists(gwas_file)) {
      stop("No GWAS file or usable cache: ", gwas_file)
    }
    cached <- prepare_qq_data(ds, gwas_file)
    saveRDS(cached, qq_cache_file, compress = FALSE)
    message("Saved QQ cache: ", qq_cache_file)
  }

  count <- sample_info[Dataset == ds]
  if (nrow(count) != 1L) stop("Missing/duplicate sample_info entry: ", ds)
  lambda_gc <- cached$lambda_gc
  lambda_1000 <- calculate_lambda1000(
    lambda_gc, count$N_case, count$N_control
  )
  message(sprintf("%s: lambda_GC=%.4f, lambda_1000=%.4f",
                  ds, lambda_gc, lambda_1000))
  points <- geom_point(color = "#2B6CB0", size = 1.2, alpha = 0.6)
  if (requireNamespace("ggrastr", quietly = TRUE))
    points <- ggrastr::rasterise(points, dpi = png_dpi)
  g <- match(ds, datasets)
  p_qq <- ggplot(cached$qq, aes(x = expected, y = observed)) +
    points +
    geom_abline(intercept = 0, slope = 1, color = "red",
                linetype = "dashed", linewidth = 0.8) +
    annotate("text", x = -Inf, y = Inf,
             label = sprintf("lambda[GC] == %.4f", lambda_gc), parse = TRUE,
             hjust = -0.07, vjust = 1.45, size = 7.0,
             fontface = "bold", family = font_family) +
    annotate("text", x = -Inf, y = Inf,
             label = sprintf("lambda[1000] == %.4f", lambda_1000), parse = TRUE,
             hjust = -0.07, vjust = 3.0, size = 7.0,
             fontface = "bold", family = font_family) +
    labs(x = NULL, y = NULL,
         title = paste("Gout GWAS", g)) +
    theme_bw(base_size = 12, base_family = font_family) +
    theme(
      text = element_text(family = font_family, color = "black"),
      axis.text.x = element_text(color = "black", size = 20),
      axis.text.y = element_text(size = 20, color = "black"),
      plot.title = element_text(hjust = 0.5, size = 18),
      axis.title = element_text(size = 23),
      panel.grid.minor = element_blank()
    )

  plots[[g]] <- p_qq

  summary_list[[ds]] <- data.table(
    Dataset = ds,
    N_case = count$N_case,
    N_control = count$N_control,
    N_valid_SNP = cached$n_gwas_snps,
    N_P_zero_excluded = cached$n_zero_p_excluded,
    Lambda_GC = lambda_gc,
    Lambda_1000 = lambda_1000
  )
  rm(p_qq, cached)
  gc(verbose = FALSE)
}

if (length(summary_list) == 2L) {
  grDevices::cairo_pdf(file.path(output_dir, "Fig1C.pdf"),
                       width = 2 * qq_width + .55, height = qq_height + .55, family = font_family)
  tryCatch({
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(
      2, 3, widths = grid::unit(c(.55, qq_width, qq_width), "inches"),
      heights = grid::unit(c(qq_height, .55), "inches"))))
    for (j in 1:2) print(plots[[j]], vp = grid::viewport(layout.pos.row = 1, layout.pos.col = j+1))
    grid::grid.text(expression("Observed " * -log[10](italic(P))), rot = 90,
                    gp = grid::gpar(fontsize = 20, fontfamily = font_family),
                    vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
    grid::grid.text(expression("Expected " * -log[10](italic(P))),
                    gp = grid::gpar(fontsize = 20, fontfamily = font_family),
                    vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 2:3))
    grid::popViewport()
  }, finally = grDevices::dev.off())
  fwrite(rbindlist(summary_list, use.names = TRUE, fill = TRUE),
         file.path(output_dir, "GOUT_GWAS_Lambda_summary.csv"))
  message("Completed QQ plots and lambda summary: ", output_dir)
} else {
  warning("Nothing plotted: check input GWAS files or caches.")
}
