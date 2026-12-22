# Figures 3A, S6, S7A and S7B. Colocalization and instrument overlap.
# Run from the repository root.
suppressPackageStartupMessages({
  library(data.table)
  library(grid)
})

stopifnot(capabilities("cairo"))
plot_dir <- "06_figures/results"
data_dir <- file.path(plot_dir, "plot_data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
font_family <- "Arial"

PLOT_DIR <- plot_dir
FIG_CUTOFF <- 0.80
PREVIEW_PLOT <- FALSE
SAVE_PLOT <- TRUE
SAVE_FORMATS <- c("pdf")
PNG_DPI <- 400

H3_COLOR <- "#2C6B6B"
H4_COLOR <- "#EECB89"
EXACT_BORDER <- "#111827"
REGION_BORDER <- "#6242A8"
H4_TEXT_COLOR <- "#111827"
IV_BORDER_LWD <- 2.4
FONT_FAMILY <- "Arial"

PREVIEW_SCALE <- 1
PREVIEW_X0 <- 0
PREVIEW_Y0 <- 0
map_x <- function(x) PREVIEW_X0 + x * PREVIEW_SCALE
map_y <- function(y) PREVIEW_Y0 + y * PREVIEW_SCALE

TILE_W <- 0.52
TILE_H <- 0.52
TILE_GAP <- 0.055
ROW_STEP <- 0.57
INNER_W <- 0.455
INNER_H <- 0.425
BOX_NUMBER_SIZE <- 11
GENE_LABEL_GAP <- 0.08

gwas_name <- c(with_UA = "Gout GWAS 1", no_UA = "Gout GWAS 2")
read_loci <- function(kb) fread(sprintf("04_coloc/results/%dkb/coloc/main/coloc_locus_results.csv", kb))[
  , .(Gout_GWAS = unname(gwas_name[Gout_definition]), Outcome, kb = kb, Rep_Lead, Locus_ID, H3 = PP.H3, H4 = PP.H4)]
d <- rbindlist(lapply(c(500L, 250L), read_loci))[H3 >= FIG_CUTOFF | H4 >= FIG_CUTOFF]
# Instrument overlap of the 500 kb windows, matched by the window center within gout GWAS and disease.
# The 250 kb panels show the same annotations.
iv <- rbindlist(lapply(names(gwas_name), function(def)
  fread(file.path("04_coloc/results/500kb/iv_mapping", def, "Coloc_Window_IV_Summary.csv"))))
iv <- iv[, .(Gout_GWAS = unname(gwas_name[Gout_definition]), Outcome, Rep_Lead, Locus_label,
             Forward_relation = Forward_IV_status_label,
             Reverse_relation = fifelse(Reverse_IV_status_label == "Exact SNP", "Exact SNP", "None"))]
n_loci <- nrow(d)
d <- merge(d, iv, by = c("Gout_GWAS", "Outcome", "Rep_Lead"), all.x = TRUE)
stopifnot(nrow(d) == n_loci, !anyNA(d$Locus_label))
d[, Label := fifelse(Locus_label %in% c("CFL1","OVOL1"), "CFL1/OVOL1", Locus_label)]
d[, lost_at_250 := kb == 500 & H3 >= FIG_CUTOFF & !any(kb == 250 & H3 >= FIG_CUTOFF),
  by = .(Gout_GWAS, Outcome, Label)]
# The figure uses a single reverse exact-match outline at PRKAG2 in GWAS 2.
d[, Forward_outline := fifelse(Reverse_relation == "Exact SNP", "None", Forward_relation)]
d[, show_border := H4 >= FIG_CUTOFF | (kb == 500 & Gout_GWAS == "Gout GWAS 1")]

rect_in <- function(x, y, w, h, fill = "white", border = NA,
                    lwd = 1, lty = 1) {
  grid::grid.rect(x = map_x(x), y = map_y(y),
                  width = w * PREVIEW_SCALE, height = h * PREVIEW_SCALE,
                  default.units = "inches",
                  gp = grid::gpar(fill = fill, col = border, lwd = lwd * PREVIEW_SCALE,
                                  lty = lty))
}

text_in <- function(label, x, y, size = 9, just = "center", color = "black") {
  grid::grid.text(label, x = map_x(x), y = map_y(y),
                  default.units = "inches", just = just,
                  gp = grid::gpar(fontfamily = FONT_FAMILY,
                                  fontsize = size * PREVIEW_SCALE,
                                  col = color, fontface = "plain"))
}

add_h4_iv_border <- function(d, i, x_h4, y) {
  if (!d$show_border[i]) return(invisible(NULL))
  f <- d$Forward_outline[i]
  r <- d$Reverse_relation[i]
  is_match <- function(v) !is.na(v) && v %in% c("Exact SNP", "Region overlap")
  f_ok <- is_match(f)
  r_ok <- is_match(r)
  if (!f_ok && !r_ok) return(invisible(NULL))

  outline_color <- function(relation) {
    if (identical(relation, "Exact SNP")) EXACT_BORDER else REGION_BORDER
  }

  outer_w <- INNER_W - 0.025
  outer_h <- INNER_H - 0.025
  inner_w <- INNER_W - 0.125
  inner_h <- INNER_H - 0.125

  if (f_ok) {
    rect_in(x_h4, y, outer_w, outer_h,
            fill = NA, border = outline_color(f),
            lwd = IV_BORDER_LWD, lty = 1)
  }
  if (r_ok) {
    rect_in(x_h4, y,
            if (f_ok) inner_w else outer_w,
            if (f_ok) inner_h else outer_h,
            fill = NA, border = outline_color(r),
            lwd = IV_BORDER_LWD, lty = 2)
  }
  invisible(NULL)
}

draw_pair_panel <- function(z, x1, bottom_y, label_side,
                            panel_title = NULL, show_bottom_titles = TRUE) {
  n <- nrow(z)
  if (!n) return(invisible(NULL))
  x2 <- x1 + TILE_W + TILE_GAP
  cx <- (x1 + x2) / 2
  if (!label_side %in% c("left", "right")) stop("Invalid label_side")
  label_x <- if (label_side == "left") {
    x1 - TILE_W / 2 - GENE_LABEL_GAP
  } else {
    x2 + TILE_W / 2 + GENE_LABEL_GAP
  }

  if (!is.null(panel_title)) {
    header_y <- bottom_y + n * ROW_STEP - 0.03
    rect_in(cx, header_y, 2*TILE_W + TILE_GAP + 0.08, 0.36,
            fill = "#E9E9E9", border = "#999999", lwd = 0.85)
    text_in(panel_title, cx, header_y, size = 10)
  }

  for (i in seq_len(n)) {
    y <- bottom_y + (n-i) * ROW_STEP
    rect_in(x1, y, TILE_W, TILE_H, fill = "white", border = "#AAAAAA", lwd = 0.65)
    rect_in(x2, y, TILE_W, TILE_H, fill = "white", border = "#AAAAAA", lwd = 0.65)
    if (is.finite(z$H3[i]) && z$H3[i] >= FIG_CUTOFF) {
      rect_in(x1, y, INNER_W, INNER_H, fill = H3_COLOR)
    }
    if (is.finite(z$H4[i]) && z$H4[i] >= FIG_CUTOFF) {
      rect_in(x2, y, INNER_W, INNER_H, fill = H4_COLOR)
    }
    add_h4_iv_border(z, i, if (z$H4[i] >= FIG_CUTOFF) x2 else x1, y)
    tcol_h3 <- if (is.finite(z$H3[i]) && z$H3[i] >= FIG_CUTOFF) "white" else "#494949"
    tcol_h4 <- if (is.finite(z$H4[i]) && z$H4[i] >= FIG_CUTOFF) H4_TEXT_COLOR else "#494949"
    text_in(if (is.finite(z$H3[i])) sprintf("%.2f", z$H3[i]) else "NA",
            x1, y, size = BOX_NUMBER_SIZE, color = tcol_h3)
    text_in(if (is.finite(z$H4[i])) sprintf("%.2f", z$H4[i]) else "NA",
            x2, y, size = BOX_NUMBER_SIZE, color = tcol_h4)
    text_in(z$Label[i], label_x, y, size = 9,
            just = if (label_side == "left") "right" else "left")
  }
  if (show_bottom_titles) {
    text_in("PP.H3", x1, bottom_y - 0.43, size = 9)
    text_in("PP.H4", x2, bottom_y - 0.43, size = 9)
  }
  invisible(NULL)
}

draw_legend <- function(x, y) {
  rect_in(x + 0.09, y, 0.18, 0.11, fill = H3_COLOR)
  text_in(paste0("PP.H3 \u2265 ", FIG_CUTOFF), x + 0.26, y, size = 8.5, just = "left")
  rect_in(x + 0.09, y - 0.28, 0.18, 0.11, fill = H4_COLOR)
  text_in(paste0("PP.H4 \u2265 ", FIG_CUTOFF), x + 0.26, y - 0.28,
          size = 8.5, just = "left")

  outline_key <- function(y0, col, lty, label) {
    rect_in(x + 0.13, y0, 0.22, 0.17,
            fill = H4_COLOR, border = col,
            lwd = IV_BORDER_LWD, lty = lty)
    text_in(label, x + 0.34, y0, size = 7.5, just = "left")
  }
  if (stem == "Fig3A") {
    x <- x + 1.25
    outline_key(y, EXACT_BORDER, 1, "Forward MR instrument = lead SNP")
    outline_key(y - .26, EXACT_BORDER, 2, "Reverse MR instrument = lead SNP")
    outline_key(y - .52, REGION_BORDER, 1, "Forward MR instrument = region overlap")
  } else {
    outline_key(y - .58, EXACT_BORDER, 1, "Forward: Exact SNP")
    outline_key(y - .83, EXACT_BORDER, 2, "Reverse: Exact SNP")
    outline_key(y - 1.08, REGION_BORDER, 1, "Forward: Region overlap SNP")
  }
}
preview_grid <- function(width, height, draw_fun) {
  grid::grid.newpage()
  device_in <- grDevices::dev.size("in")
  if (any(!is.finite(device_in)) || any(device_in <= 0)) {
    stop("Open a graphics device (e.g., RStudio Plots) for preview")
  }
  PREVIEW_SCALE <<- 0.94 * min(device_in[1] / width, device_in[2] / height)
  PREVIEW_X0 <<- (device_in[1] - width * PREVIEW_SCALE) / 2
  PREVIEW_Y0 <<- (device_in[2] - height * PREVIEW_SCALE) / 2
  draw_fun(height)
  invisible(TRUE)
}

save_grid_file <- function(path, width, height, draw_fun) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "pdf") {
    grDevices::cairo_pdf(filename = path, width = width, height = height,
                         family = FONT_FAMILY, bg = "white")
  } else if (ext == "png") {
    if (isTRUE(capabilities("cairo"))) {
      grDevices::png(filename = path, width = width, height = height,
                     units = "in", res = PNG_DPI, type = "cairo", bg = "white")
    } else {
      grDevices::png(filename = path, width = width, height = height,
                     units = "in", res = PNG_DPI, bg = "white")
    }
  } else {
    stop("Unsupported format: ", ext)
  }
  old_transform <- c(PREVIEW_SCALE, PREVIEW_X0, PREVIEW_Y0)
  PREVIEW_SCALE <<- 1
  PREVIEW_X0 <<- 0
  PREVIEW_Y0 <<- 0
  tryCatch({
    grid::grid.newpage()
    draw_fun(height)
  }, finally = {
    grDevices::dev.off()
    PREVIEW_SCALE <<- old_transform[[1L]]
    PREVIEW_X0 <<- old_transform[[2L]]
    PREVIEW_Y0 <<- old_transform[[3L]]
  })
  message("Saved figure: ", path)
  invisible(TRUE)
}

render_grid <- function(width, height, draw_fun, stem) {
  if (PREVIEW_PLOT) {
    preview_grid(width, height, draw_fun)
    message("Preview shown in RStudio Plots: ", stem)
  }
  if (SAVE_PLOT) {
    dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)
    for (ext in unique(SAVE_FORMATS)) {
      save_grid_file(file.path(PLOT_DIR, paste0(stem, ".", ext)),
                     width, height, draw_fun)
    }
  }
  invisible(TRUE)
}

render_combined <- function(def, z_ckd, z_cad) {
  if (is.null(z_ckd) && is.null(z_cad)) return(invisible(FALSE))
  nc <- if (is.null(z_ckd)) 0L else nrow(z_ckd)
  na <- if (is.null(z_cad)) 0L else nrow(z_cad)
  height <- ROW_STEP * max(nc, na) + switch(def, Fig3A = 2.08, FigS7A = 2.77, 1.15)
  width <- 5.45
  bottom <- 0.71
  stem <- def
  render_grid(width, height, function(page_height) {
    if (def != "FigS7B")
      draw_legend(if (def == "Fig3A") 0.90 else 1.03, page_height - 0.23)
    if (!is.null(z_ckd)) {
      draw_pair_panel(z_ckd, x1 = 1.81, bottom_y = bottom,
                      label_side = "left", panel_title = "CKD")
    }
    if (!is.null(z_cad)) {
      draw_pair_panel(z_cad, x1 = 3.29, bottom_y = bottom,
                      label_side = "right", panel_title = "CAD")
    }
  }, stem)
  invisible(TRUE)
}

for (window in c(500, 250)) for (g in 1:2) {
  stem <- if (window == 500) c("Fig3A", "FigS6")[g] else c("FigS7A", "FigS7B")[g]
  z <- copy(d[kb == window & Gout_GWAS == paste("Gout GWAS", g)])
  # Match the row sequence in each panel. Posterior probabilities are never hard-coded.
  ckd_order <- if (g == 1) {
    c("SOS2","CYP1A2","CFL1/OVOL1","PRKAG2","ABCG2/PPM1K","THBS3","TMEM171")
  } else {
    c("SOS2","CYP1A2","PRKAG2","CFL1/OVOL1",
      if (window == 500) c("ABCG2/PPM1K","DCDC1") else c("DCDC1","ABCG2/PPM1K"),
      "SLC22A2","THBS3","TMEM171")
  }
  cad_order <- if (g == 1) {
    c("SOS2","ADH5","SLC16A9","CFL1/OVOL1","ARHGEF26","NFAT5","ZDHHC18",
      "PRKAG2","ZNF318/VEGFA","INHBC")
  } else {
    c("SOS2","ADH1B","SH2B3","SLC16A9","CFL1/OVOL1","NFAT5","ARHGEF26","ZDHHC18",
      "ZNF318/VEGFA","PRKAG2","PDE4C","INHBC")
  }
  z[Outcome == "CKD", row_id := match(Label, ckd_order)]
  z[Outcome == "CAD", row_id := match(Label, cad_order)]
  stopifnot(!anyNA(z$row_id), !anyDuplicated(z, by = c("Outcome","row_id")))
  setorder(z, row_id)
  z[lost_at_250 == TRUE, Label := paste0(Label, "\u2020")]
  render_combined(stem, z[Outcome == "CKD"], z[Outcome == "CAD"])
  fwrite(z, file.path(data_dir, paste0(stem, ".csv")), na = "")
}
