# ============================================================================
# PLEIO Manhattan plots: 4 pairs, Classification colours, pair-specific Y breaks
# LEAD SOURCE (always re-read): lead_snp/PLEIO_Lead_LeadSNPs.csv
#   Pair, SNP, CHR, BP, Gene, Biotype, Distance_bp, Classification, P_PLEIO
# BACKGROUND SOURCE: original GOUT GWAS coordinates + raw PLEIO pleio_p
#   Existing *_background.rds caches are permitted only when inputs are unchanged.
#   Old *_lead.rds caches are NEVER read (prevents outdated classifications).
# Keeps original SNP/Gene top-10 labels, cap, y-axis breaks, colours and dimensions.
# Required packages: data.table, ggplot2, ggrepel
# ============================================================================
library(data.table)
library(ggplot2)
library(ggrepel)

# Arial + Cairo required: render directly to files (no print(p) on R device).
if (!isTRUE(capabilities("cairo"))) {
  stop("This R build does not support Cairo: capabilities('cairo') is FALSE.")
}
font_family <- "Arial"
fontconfig_cmd <- Sys.which("fc-match")
if (!nzchar(fontconfig_cmd)) {
  stop("fc-match not found. Arial must be available to Fontconfig for Cairo rendering.")
}
font_matches <- suppressWarnings(system2(
  fontconfig_cmd, c("-f", shQuote("%{family}"), shQuote(font_family)),
  stdout = TRUE, stderr = FALSE
))
if (!length(font_matches) || !any(grepl("^Arial([,[:space:]]|$)", font_matches, ignore.case=TRUE))) {
  stop("Fontconfig does not resolve Arial. Run: fc-match -f '%{family}' Arial")
}
message("Verified font: ", font_matches[1])

# 1. Settings ---------------------------------------------------------------
pleio_dir <- Sys.getenv("PLEIO_DIR","03_pleio/results/pleio")
gout_gwas_dir <- Sys.getenv("GOUT_DIR","01_gwas/results")
lead_csv <- Sys.getenv("LEAD_CSV",file.path(pleio_dir,"lead_snp/final/PLEIO_Lead_LeadSNPs.csv"))
output_dir <- Sys.getenv("S5_OUT","06_figures/results/S5")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
cache_dir <- file.path(output_dir, "data")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
# Background P-values/coordinates may be reused if their raw sources have not changed.
# CSV leads are ALWAYS reloaded irrespective of this switch; old lead caches ignored.
use_cached_background <- identical(Sys.getenv("S5_CACHE","0"),"1")
force_rebuild_background <- FALSE
# Label names are DISPLAY ONLY; pair identity uses Gout_definition / Pair.
EXPOSURE_LABELS <- c(no_UA = "GOUT GWAS 2", with_UA = "GOUT GWAS 1")
if (!file.exists(lead_csv)) stop("Missing lead-SNP classification CSV: ", lead_csv)
figure_width <- 15
figure_height <- 7.2
png_dpi <- as.integer(Sys.getenv("S5_DPI","300"))
stopifnot(png_dpi >= 72L)

top_n <- 10
p_threshold <- 5e-8
axis_gap <- 5
cap_y <- 300                 # Max plotted -log10(P)
y_raw_max <- 310             # Extra space above the capped data
y_step_size <- 20

# A-D order and break points cross-checked against supple_5.pdf.
pair_config <- data.table(
  Panel = LETTERS[1:4], Gout = rep(c("with_UA","no_UA"),each=2),
  Outcome = rep(c("CKD","CAD"),2),
  cut1_low = c(80,85,80,90), cut1_high = c(145,150,150,150),
  cut2_low = c(160,220,180,230), cut2_high = c(250,290,290,290)
)
if (!requireNamespace("png",quietly=TRUE)) stop("Install png for S5 assembly.")
panel_files <- character(4)

# Colour applies ONLY to lead SNPs; background remains alternating grey.
filter_colors <- c(
  "E-Dominant"  = "#E5A03D",    # Gout-dominant
  "O-Dominant"  = "#2B6CB0",    # Outcome-dominant
  "PLEIO-only"  = "#8C62BD",
  "E-O-shared"  = "#C62828"
)

# 2. Shared genome reference (GRCh37/hg19) ---------------------------------
chr_ref <- data.table(
  CHR = 1:22,
  chr_len = c(
    249250621, 243199373, 198022430, 191154276,
    180915260, 171115067, 159138663, 146364022,
    141213431, 135534747, 135006516, 133851895,
    115169878, 107349540, 102531392, 90354753,
    81195210, 78077248, 59128983, 63025520,
    48129895, 51304566
  )
)
chr_ref[, offset := c(0, head(cumsum(chr_len), -1))]
chr_axis <- chr_ref[, .(CHR, mid = offset + chr_len / 2)]
genome_end <- sum(chr_ref$chr_len)
x_pad <- genome_end * 0.01
x_left <- -x_pad
x_right <- genome_end + x_pad

# 3. Helpers ----------------------------------------------------------------
# Normalize the labels supplied in CSV (e.g. E-dominant -> E-Dominant).
normalize_group <- function(x) {
  z <- tolower(gsub("[^[:alnum:]]", "", trimws(as.character(x))))
  dictionary <- c(
    edominant = "E-Dominant", goutdominant = "E-Dominant",
    odominant = "O-Dominant", outcomedominant = "O-Dominant",
    pleioonly = "PLEIO-only", eoshared = "E-O-shared",
    bothshared = "E-O-shared"
  )
  unname(dictionary[z])
}

# READ ONCE: these are the authoritative LEAD rows, not the pair-specific .txt.
lead_all <- fread(lead_csv, showProgress = FALSE,
                  colClasses = list(character = c("Pair", "SNP", "Gene", "Classification")))
setnames(lead_all, trimws(names(lead_all)))
required_csv <- c("Pair", "SNP", "CHR", "BP", "Gene", "Classification", "P_PLEIO")
missing_csv <- setdiff(required_csv, names(lead_all))
if (length(missing_csv)) {
  stop("Lead CSV is missing columns: ", paste(missing_csv, collapse = ", "),
       " | file: ", lead_csv)
}
for (cn in c("Biotype", "Distance_bp", "Nearest_any_Gene",
             "Gout_definition", "Outcome", "P_Gout", "P_Outcome")) {
  if (!cn %in% names(lead_all)) lead_all[, (cn) := NA]
}
lead_all[, `:=`(
  Pair = trimws(as.character(Pair)),
  SNP = trimws(as.character(SNP)),
  CHR = suppressWarnings(as.integer(sub("^chr", "", as.character(CHR), ignore.case = TRUE))),
  BP = suppressWarnings(as.numeric(BP)),
  Gene = trimws(as.character(Gene)),
  Biotype = trimws(as.character(Biotype)),
  Distance_bp = suppressWarnings(as.numeric(Distance_bp)),
  Nearest_any_Gene = trimws(as.character(Nearest_any_Gene)),
  P_PLEIO = suppressWarnings(as.numeric(P_PLEIO)),
  P_Gout = suppressWarnings(as.numeric(P_Gout)),
  P_Outcome = suppressWarnings(as.numeric(P_Outcome)),
  Classification = trimws(as.character(Classification))
)]
lead_all[, Filter_Group := normalize_group(Classification)]

# Pair is the source of truth for version/trait. Gout_GWAS in some CSV exports
# may still carry the opposite historic GWAS1/GWAS2 display convention.
if ("Gout_GWAS" %in% names(lead_all)) {
  expected_gwas <- ifelse(grepl("^GOUT_with_UA_", lead_all$Pair), "GOUT GWAS 1",
                          ifelse(grepl("^GOUT_no_UA_", lead_all$Pair), "GOUT GWAS 2", NA_character_))
  observed_gwas <- toupper(trimws(as.character(lead_all$Gout_GWAS)))
  mismatch_gwas <- !is.na(expected_gwas) & !is.na(observed_gwas) &
    observed_gwas != expected_gwas
  if (any(mismatch_gwas)) warning(
    "The CSV's Gout_GWAS display labels disagree with the requested convention in ",
    sum(mismatch_gwas), " rows. Pair (not Gout_GWAS) will be used for mapping."
  )
}

# Verify optional metadata against the Pair key (without using display labels).
expected_def <- sub("^GOUT_(no_UA|with_UA)_(CKD|CAD)$", "\\1", lead_all$Pair)
expected_outcome <- sub("^GOUT_(no_UA|with_UA)_(CKD|CAD)$", "\\2", lead_all$Pair)
valid_pair <- grepl("^GOUT_(no_UA|with_UA)_(CKD|CAD)$", lead_all$Pair)
if (any(!valid_pair)) stop("Unexpected Pair value(s): ",
                           paste(unique(lead_all$Pair[!valid_pair]), collapse = "; "))
check_def <- !is.na(lead_all$Gout_definition) & nzchar(trimws(as.character(lead_all$Gout_definition))) &
  lead_all$Gout_definition != expected_def
check_outcome <- !is.na(lead_all$Outcome) & nzchar(trimws(as.character(lead_all$Outcome))) &
  lead_all$Outcome != expected_outcome
if (any(check_def | check_outcome)) {
  stop("Gout_definition/Outcome conflicts with Pair in ", sum(check_def | check_outcome),
       " CSV rows; inspect the source before plotting")
}

bad_rows <- lead_all[
  is.na(SNP) | !nzchar(SNP) | !CHR %in% 1:22 | !is.finite(BP) |
    BP < 1 | BP != round(BP) | !is.finite(P_PLEIO) |
    P_PLEIO < 0 | P_PLEIO > 1 | is.na(Filter_Group)
]
if (nrow(bad_rows)) {
  path <- file.path(cache_dir, "PLEIO_CSV_Invalid_Lead_Rows.csv")
  fwrite(bad_rows, path, na = "NA")
  stop(nrow(bad_rows), " invalid lead CSV rows. Audit: ", path)
}

# SNPs are expected to be unique within Pair. Multiple gene annotations are
# allowed ONLY if CHR/BP/P-value/Classification agree; select one gene by
# protein-coding annotation and shortest annotated distance.
lead_duplicates <- lead_all[, .(
  N = .N, N_CHR = uniqueN(CHR), N_BP = uniqueN(BP),
  N_P = uniqueN(P_PLEIO), N_Group = uniqueN(Filter_Group)
), by = .(Pair, SNP)][N > 1L]
if (nrow(lead_duplicates)) {
  fwrite(lead_duplicates,
         file.path(cache_dir, "PLEIO_CSV_Duplicate_Lead_Audit.csv"), na = "NA")
  inconsistent <- lead_duplicates[N_CHR != 1L | N_BP != 1L | N_P != 1L | N_Group != 1L]
  if (nrow(inconsistent)) stop("Conflicting duplicate Pair+SNP rows in CSV; see audit")
  warning(nrow(lead_duplicates),
          " Pair+SNP identifiers have multiple equivalent gene annotations; selecting one")
}
lead_all[, `:=`(
  valid_gene = !is.na(Gene) & nzchar(Gene) & toupper(Gene) != "NA",
  coding = !is.na(Biotype) & tolower(Biotype) == "protein_coding",
  distance_sort = fifelse(is.finite(Distance_bp), abs(Distance_bp), Inf)
)]
setorder(lead_all, Pair, SNP, -valid_gene, -coding, distance_sort)
lead_all <- unique(lead_all, by = c("Pair", "SNP"))
lead_all[, LabelGene := fifelse(
  valid_gene, Gene,
  fifelse(!is.na(Nearest_any_Gene) & nzchar(Nearest_any_Gene) &
            toupper(Nearest_any_Gene) != "NA", Nearest_any_Gene, "NA")
)]

lead_all[SNP=="rs1556516",LabelGene:="9p21 (CDKN2B-AS1)"]
expected_pairs <- paste0("GOUT_", pair_config$Gout, "_", pair_config$Outcome)
missing_pairs <- setdiff(expected_pairs, unique(lead_all$Pair))
if (length(missing_pairs)) stop("Lead CSV has no records for: ",
                                paste(missing_pairs, collapse = ", "))

# CSV records have the authoritative lead P_PLEIO and Classification.
read_leads_for_pair <- function(pair) {
  z <- copy(lead_all[Pair == pair, .(
    SNP, CHR, BP, LabelGene, Filter_Group,
    pleio_p = P_PLEIO, P_Gout, P_Outcome
  )])
  if (!nrow(z)) stop("No lead SNPs for ", pair, " in ", lead_csv)
  if (any(z$pleio_p >= p_threshold)) warning(pair, ": ",
                                             sum(z$pleio_p >= p_threshold), " CSV lead SNPs have P_PLEIO >= ", p_threshold,
                                             "; retaining CSV lead records without silently filtering")
  z
}

# Compress two selected Y intervals. Values inside each are placed at its
# midpoint; this changes DISPLAY coordinates, never P-values or rankings.
make_axis <- function(cut1, cut2, gap = axis_gap, cap = cap_y, upper = y_raw_max) {
  if (!all(is.finite(c(cut1, cut2))) ||
      !(0 <= cut1[1] && cut1[1] < cut1[2] &&
        cut1[2] < cut2[1] && cut2[1] < cut2[2] &&
        cut2[2] < cap && cap < upper && gap > 0)) {
    stop("Invalid cuts: require 0 <= cut1.low < cut1.high < cut2.low < cut2.high < 300 < 310")
  }
  transform_y <- function(y) {
    original <- as.numeric(y)
    res <- original
    shift <- 0
    for (cut in list(cut1, cut2)) {
      lo <- cut[1]; hi <- cut[2]
      inside <- !is.na(original) & original > lo & original < hi
      above <- !is.na(original) & original >= hi
      res[inside] <- lo - shift + gap / 2
      res[above] <- res[above] - (hi - lo) + gap
      shift <- shift + (hi - lo) - gap
    }
    res
  }
  ticks <- sort(unique(c(seq(0, cap, by = y_step_size), cut1, cut2, cap)))
  ticks <- ticks[!(ticks > cut1[1] & ticks < cut1[2]) &
                   !(ticks > cut2[1] & ticks < cut2[2])]
  intervals <- data.table(
    from = c(0, cut1[2], cut2[2]),
    to = c(cut1[1], cut2[1], upper)
  )
  intervals[, `:=`(y = transform_y(from), yend = transform_y(to))]
  sides <- rbindlist(lapply(c(x_left, x_right), function(xx) {
    intervals[, .(x = xx, xend = xx, y, yend)]
  }))
  horizontals <- data.table(
    x = c(x_left, x_left), xend = c(x_right, x_right),
    y = c(0, transform_y(upper)), yend = c(0, transform_y(upper))
  )
  marks <- CJ(x = c(x_left, x_right), cut_number = 1:2)
  marks[, y := c(mean(transform_y(cut1)), mean(transform_y(cut2)))[cut_number]]
  list(
    fun = transform_y, breaks = transform_y(ticks), labels = ticks,
    ymax = transform_y(upper), sides = sides,
    horizontals = horizontals, marks = marks
  )
}

# 4. Plot four pairs --------------------------------------------------------
# The PREVIOUS lead-SNP cache is never used; Classification always comes from CSV.
# Only the gray background (original GOUT coordinate + PLEIO p) can be cached.
gout_base <- NULL
loaded_gout_type <- NA_character_
plot_audit <- list()

for (i in seq_len(nrow(pair_config))) {
  settings <- pair_config[i]
  gout_type <- settings$Gout[[1]]
  tr <- settings$Outcome[[1]]
  pair <- paste0("GOUT_", gout_type, "_", tr)
  cut1 <- c(settings$cut1_low, settings$cut1_high)
  cut2 <- c(settings$cut2_low, settings$cut2_high)
  axis <- make_axis(cut1, cut2)
  message("\nProcessing ", pair,
          " | cut1 = ", paste(cut1, collapse = "-"),
          " | cut2 = ", paste(cut2, collapse = "-"))
  
  # ALWAYS load lead SNPs directly from the master CSV, even if old _lead.rds
  # files exist under Manhattan/data.
  lead <- read_leads_for_pair(pair)
  message("Authoritative lead source: ", lead_csv,
          " | Pair=", pair, " | Lead rows=", nrow(lead))
  
  gout_file <- file.path(gout_gwas_dir, paste0("GOUT_", gout_type, ".txt"))
  pleio_file <- file.path(pleio_dir, pair, paste0(pair, ".txt.gz"))
  background_cache <- file.path(cache_dir, paste0(pair, "_background.rds"))
  if (!file.exists(gout_file)) stop("Missing GOUT GWAS: ", gout_file)
  if (!file.exists(pleio_file)) stop("Missing raw PLEIO results: ", pleio_file)
  
  cache_available <- FALSE
  if (use_cached_background && !force_rebuild_background &&
      file.exists(background_cache)) {
    current_inputs <- file.info(c(gout_file, pleio_file))$mtime
    cache_date <- file.info(background_cache)$mtime
    if (all(!is.na(current_inputs)) && !is.na(cache_date) &&
        all(cache_date >= current_inputs)) {
      tmp <- tryCatch(as.data.table(readRDS(background_cache)),
                      error = function(e) NULL)
      if (!is.null(tmp) && all(c("SNP", "CHR", "BP", "pleio_p") %in% names(tmp))) {
        background <- tmp[, .(SNP, CHR, BP, pleio_p)]
        cache_available <- TRUE
      }
    }
  }
  
  if (!cache_available) {
    # Read the large GOUT file once per definition when a rebuild is necessary.
    if (is.null(gout_base) || is.na(loaded_gout_type) ||
        loaded_gout_type != gout_type) {
      message("Loading GOUT GWAS coordinates: ", gout_file)
      gout_base <- fread(gout_file, select = c("MarkerID", "CHR", "POS"),
                         showProgress = TRUE)
      setnames(gout_base, c("MarkerID", "POS"), c("SNP", "BP"))
      gout_base[, `:=`(
        SNP = trimws(as.character(SNP)),
        CHR = suppressWarnings(as.integer(sub("^chr", "", as.character(CHR),
                                              ignore.case = TRUE))),
        BP = suppressWarnings(as.numeric(BP))
      )]
      gout_base <- unique(gout_base[!is.na(SNP) & nzchar(SNP) &
                                      CHR %in% 1:22 & is.finite(BP)], by = "SNP")
      loaded_gout_type <- gout_type
    }
    
    message("Loading raw PLEIO background P-values: ", pleio_file)
    pleio <- fread(pleio_file, select = c("SNP", "pleio_p"), showProgress = TRUE)
    pleio[, `:=`(SNP = trimws(as.character(SNP)),
                 pleio_p = suppressWarnings(as.numeric(pleio_p)))]
    pleio <- unique(pleio[!is.na(SNP) & nzchar(SNP) &
                            is.finite(pleio_p) & pleio_p >= 0 & pleio_p <= 1],
                    by = "SNP")
    
    background <- merge(gout_base, pleio, by = "SNP", sort = FALSE)
    rm(pleio)
    if (!nrow(background)) stop("No background SNPs: ", pair)
    background <- background[, .(SNP, CHR, BP, pleio_p)]
    saveRDS(background, background_cache, compress = TRUE)
    message("Background saved: ", background_cache)
  } else {
    message("Reusing RAW background cache: ", background_cache,
            " (lead SNPs still read directly from the new CSV)")
  }
  
  # QC: match by SNP only for an audit, but do not overwrite CSV lead positions
  # or CSV P_PLEIO, even when raw data differ across versions.
  m <- match(lead$SNP, background$SNP)
  coordinate_conflict <- !is.na(m) &
    (lead$CHR != background$CHR[m] | lead$BP != background$BP[m])
  if (any(coordinate_conflict)) warning(pair, ": ", sum(coordinate_conflict),
                                        " CSV leads disagree in CHR/BP with raw background")
  if (anyNA(m)) warning(pair, ": ", sum(is.na(m)),
                        " lead SNPs absent from matched GOUT+PLEIO background")
  bg_p <- background$pleio_p[m]
  p_discrepancy <- !is.na(m) & is.finite(bg_p) &
    abs(log10(pmax(lead$pleio_p, 1e-300)) -
          log10(pmax(bg_p, 1e-300))) > 0.1
  if (any(p_discrepancy)) warning(pair, ": ", sum(p_discrepancy),
                                  " lead P_PLEIO differs from raw PLEIO (>0.1 log10 units); CSV used")
  
  lead_qc <- copy(lead)
  lead_qc[, `:=`(
    Pair = pair, Gout_definition = gout_type, Outcome = tr,
    GWAS_label = unname(EXPOSURE_LABELS[[gout_type]]),
    Found_in_background = !is.na(m),
    Coordinate_conflict = coordinate_conflict,
    PLEIO_P_background = bg_p,
    PLEIO_P_discrepancy = p_discrepancy
  )]
  setcolorder(lead_qc, c("Pair", "Gout_definition", "GWAS_label", "Outcome",
                         "SNP", "CHR", "BP", "LabelGene", "Filter_Group"))
  fwrite(lead_qc, file.path(cache_dir, paste0(pair, "_Lead_CSV_Mapping_Audit.csv")),
         na = "NA")
  if(anyNA(m) || any(coordinate_conflict) || any(p_discrepancy)) stop("Inspect lead QC before plotting ",pair)
  plot_audit[[pair]] <- data.table(
    Pair = pair, Gout_definition = gout_type,
    GWAS_label = unname(EXPOSURE_LABELS[[gout_type]]),
    Outcome = tr, N_background = nrow(background), N_lead_CSV = nrow(lead),
    N_E_dominant = sum(lead$Filter_Group == "E-Dominant"),
    N_O_dominant = sum(lead$Filter_Group == "O-Dominant"),
    N_PLEIO_only = sum(lead$Filter_Group == "PLEIO-only"),
    N_E_O_shared = sum(lead$Filter_Group == "E-O-shared"),
    N_lead_not_in_background = sum(is.na(m)),
    N_coordinate_conflicts = sum(coordinate_conflict),
    N_PLEIO_p_discrepancies = sum(p_discrepancy),
    Lead_source = lead_csv,
    Background_source = if (cache_available) background_cache else pleio_file
  )
  
  # Recompute plotting positions for current cap and Y-axis breaks.
  background <- merge(background, chr_ref, by = "CHR", all.x = TRUE, sort = FALSE)
  background <- background[is.finite(BP) & BP >= 1 & BP <= chr_len]
  if (!nrow(background)) stop("No valid background SNPs: ", pair)
  background[, `:=`(index = BP + offset,
                    log_p = pmin(-log10(pmax(pleio_p, 1e-300)), cap_y))]
  background[, log_p_trans := axis$fun(log_p)]
  
  lead <- merge(lead, chr_ref, by = "CHR", all.x = TRUE, sort = FALSE)
  lead <- lead[is.finite(BP) & BP >= 1 & BP <= chr_len]
  if (!nrow(lead)) stop("No valid lead SNPs: ", pair)
  lead[, `:=`(index = BP + offset,
              log_p = pmin(-log10(pmax(pleio_p, 1e-300)), cap_y))]
  lead[, log_p_trans := axis$fun(log_p)]
  lead[, Filter_Group := factor(Filter_Group, levels = names(filter_colors))]
  setorder(lead, pleio_p, SNP)
  labels <- head(copy(lead), top_n)
  labels[, Label := paste0(SNP, "\n", LabelGene)]
  
  message("Background SNPs: ", nrow(background),
          " | Matched lead SNPs: ", nrow(lead),
          " | Top annotated SNPs: ", nrow(labels))
  print(lead[, .N, by = Filter_Group][order(Filter_Group)])
  
  p <- ggplot() +
    geom_point(data = background[CHR %% 2 == 1],
               aes(x = index, y = log_p_trans),
               color = "#E0E0E0", size = 0.55, alpha = 0.55) +
    geom_point(data = background[CHR %% 2 == 0],
               aes(x = index, y = log_p_trans),
               color = "#A9A9A9", size = 0.55, alpha = 0.55) +
    geom_hline(yintercept = axis$fun(-log10(p_threshold)),
               linetype = "dashed", color = "#333333", linewidth = 0.45) +
    geom_point(data = lead,
               aes(x = index, y = log_p_trans, color = Filter_Group),
               size = 2.1, alpha = 0.95) +
    geom_text_repel(data = labels,
                    aes(x = index, y = log_p_trans, label = Label),
                    family = font_family, color = "black", size = 6.0, lineheight = 0.9,
                    box.padding = 0.5, point.padding = 0.3,
                    min.segment.length = 0, segment.color = "gray45",
                    segment.size = 0.3, max.overlaps = Inf,
                    max.time = 5, max.iter = 50000, seed = 1234) +
    geom_segment(data = axis$sides,
                 aes(x = x, xend = xend, y = y, yend = yend),
                 inherit.aes = FALSE, linewidth = 0.45, color = "black") +
    geom_segment(data = axis$horizontals,
                 aes(x = x, xend = xend, y = y, yend = yend),
                 inherit.aes = FALSE, linewidth = 0.45, color = "black") +
    geom_text(data = axis$marks, aes(x = x, y = y), label = "||",
              angle = 45, size = 3.5, fontface = "bold", family = font_family,
              color = "black", inherit.aes = FALSE) +
    scale_x_continuous(breaks = chr_axis$mid, labels = chr_axis$CHR,
                       expand = expansion(mult = c(0, 0))) +
    scale_y_continuous(breaks = axis$breaks, labels = axis$labels,
                       expand = expansion(mult = c(0, 0))) +
    scale_color_manual(values = filter_colors,
                       breaks = names(filter_colors), drop = TRUE,
                       name = "Lead SNP category") +
    coord_cartesian(xlim = c(x_left, x_right), ylim = c(0, axis$ymax),
                    expand = FALSE, clip = "off") +
    labs(x = "Chromosome", y = expression(-log[10](italic(P)[PLEIO])),
         title = paste0(sub("GOUT","Gout",EXPOSURE_LABELS[[gout_type]])," - ",tr),tag=settings$Panel[[1]]) +
    theme_bw(base_size = 11, base_family = font_family) +
    theme(
      text = element_text(color = "black"),
      plot.title = element_text(size = 17, hjust = 0.5),
      axis.title = element_text(size = 17),
      axis.text.x = element_text(size = 15, color = "black"),
      axis.text.y = element_text(size = 15, color = "black"),
      panel.border = element_blank(), axis.line = element_blank(),
      panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
      legend.position = "none", plot.tag=element_text(size=22,face="bold"), legend.title = element_text(size = 15),
      legend.text = element_text(size = 13),
      plot.margin = margin(8, 15, 8, 8)
    )
  
  if (i<=2) p <- p + theme(axis.text.x=element_blank(),axis.title.x=element_blank(),axis.ticks.x=element_blank())
  prefix <- file.path(output_dir, paste0("S5",settings$Panel[[1]],"_",pair))
  panel_files[i] <- paste0(prefix,".png")
  # Cairo PDF resolves and embeds the user-installed Arial via Fontconfig.
  ggplot2::ggsave(
    filename = paste0(prefix, ".pdf"), plot = p,
    device = grDevices::cairo_pdf, family = font_family,
    width = figure_width, height = figure_height,
    units = "in", bg = "white", limitsize = FALSE
  )
  # Cairo PNG; explicit Arial on all text elements above.
  ggplot2::ggsave(
    filename = paste0(prefix, ".png"), plot = p,
    device = "png", type = "cairo",
    width = figure_width, height = figure_height,
    units = "in", dpi = png_dpi, bg = "white", limitsize = FALSE
  )
  message("Saved (Arial/Cairo): ", prefix, " (.pdf, .png)")
  rm(background, lead, p)
  gc(verbose = FALSE)
}

summary_file <- file.path(output_dir, "PLEIO_Manhattan_Lead_CSV_Group_Counts_Audit.csv")
fwrite(rbindlist(plot_audit, use.names = TRUE, fill = TRUE), summary_file, na = "NA")
message("\nAll four Classification-based Manhattan plots completed.")
message("Lead source: ", lead_csv)
message("Pair-level counts/QC: ", summary_file)
# Compose from the four PNGs to reduce peak memory use.
assemble_s5 <- function() {
  grDevices::cairo_pdf(file.path(output_dir,"Supplementary_Figure_5.pdf"),
                       width=22,height=10,family=font_family,bg="white")
  on.exit(grDevices::dev.off(),add=TRUE)
  grid::grid.newpage()
  for(i in 1:4) {
    pic <- png::readPNG(panel_files[i],native=TRUE)
    grid::grid.raster(pic, x=c(.215,.645)[1+(i-1)%%2],y=if(i<=2) .745 else .255,
                      width=.43,height=.454,interpolate=TRUE)
    rm(pic)
  }
  grid::grid.text("Lead SNP category",x=.867,y=.595,just="left",
                  gp=grid::gpar(fontfamily=font_family,fontsize=14))
  for (i in 1:4) {
    y <- .595-.034*i
    grid::grid.points(x=.878,y=y,default.units="npc",pch=16,size=grid::unit(2.1,"mm"),
                      gp=grid::gpar(col=unname(filter_colors[i])))
    grid::grid.text(c("E-dominant","O-dominant","PLEIO-only","E-O-shared")[i],
                    x=.89,y=y,just="left",gp=grid::gpar(fontfamily=font_family,fontsize=13))
  }
}
assemble_s5()
