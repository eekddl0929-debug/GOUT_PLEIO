# 3_iv_mapping.R
# Map MR instruments to each exact GRCh37 colocalization window.
# Forward IVs: harmonized gout instruments (Used_in_MR). Reverse IVs: disease instruments used in MR (Included_in_MR).
# GWAS 1 = with_UA and GWAS 2 = no_UA.
# Compare positional overlap and exact PLEIO rsID matches separately.
# One row per Pair + Window_ID. Locus_ID is metadata only.
# The mapping uses existing results and does not re-estimate MR or colocalization.

suppressPackageStartupMessages(library(data.table))

# 0. Paths/settings ------------------------------------------------------------
KB <- Sys.getenv("COLOC_KB", unset = "500")
stopifnot(KB %in% c("500", "250"))
run_name <- paste0(KB, "kb")
RUN_DIR <- file.path("04_coloc/results", run_name)
COLOC_RES_DIR <- file.path(RUN_DIR, "coloc")
COLOC_MAIN <- file.path(COLOC_RES_DIR, "main")
OUT_DIR <- file.path(RUN_DIR, "iv_mapping")
LEAD_FILE <- "03_pleio/results/pleio/lead_snp/final/PLEIO_Lead_LeadSNPs.csv"
FWD_IV_FILE <- function(def) file.path("02_mr/results", paste0("GOUT_", def), "iv_annotation", "forward_iv_annotation.tsv")
REV_IV_FILE <- "02_mr/results/reverse_IV_selection/Reverse_IV_selection_Steiger.csv"

REQUIRE_COMPLETE_COORDS <- TRUE        # stop if a used IV has no Chr/Pos

DEFS <- c("no_UA", "with_UA")
OUTCOMES <- c("CKD", "CAD")
H4_CUTOFF <- 0.8
# IV coordinates and COLOC window coordinates MUST use the same genome build (GRCh37).
GENOME_BUILD_NOTE <- "Verify that IV CHR/BP and COLOC window coordinates use the same genome build"

# Safety: never write into the COLOC results folder.
.res_n <- normalizePath(COLOC_RES_DIR, mustWork = FALSE)
.out_n <- normalizePath(OUT_DIR, mustWork = FALSE)
if (startsWith(paste0(.out_n, "/"), paste0(.res_n, "/"))) {
  stop("OUT_DIR must not be inside the (read-only) COLOC results folder: ", OUT_DIR)
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# 1. Generic helpers -----------------------------------------------------------
read_file <- function(path, required = character()) {
  if (!file.exists(path)) stop("Missing required file: ", path)
  d <- fread(path, showProgress = FALSE)
  missing <- setdiff(required, names(d))
  if (length(missing)) stop("Missing columns in ", path, ": ", paste(missing, collapse = ", "),
                            "\nPresent: ", paste(names(d), collapse = ", "))
  d
}
select_name <- function(d, choices, essential = FALSE) {
  idx <- match(tolower(choices), tolower(names(d)))
  idx <- idx[!is.na(idx)]
  if (length(idx)) return(names(d)[idx[1L]])
  if (essential) stop("Required column missing; tried: ", paste(choices, collapse = ", "),
                      "; available: ", paste(names(d), collapse = ", "))
  NULL
}
as_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
norm_chr <- function(x) {
  z <- toupper(trimws(as.character(x)))
  z <- sub("^CHR", "", z)
  z[!z %in% as.character(1:22)] <- NA_character_
  z
}
norm_outcome <- function(x) {
  z <- toupper(trimws(as.character(x)))
  z[z == "HVD"] <- "VHD"
  z
}
parse_bool <- function(x) tolower(trimws(as.character(x))) %in% c("true", "t", "yes", "1")
clean_snp <- function(x) {
  z <- trimws(as.character(x))
  z[is.na(z) | z == "" | toupper(z) %in% c("NA", "NULL", ".")] <- NA_character_
  z
}
join_unique <- function(x) {
  z <- unique(clean_snp(x))
  z <- sort(z[!is.na(z)])
  if (!length(z)) NA_character_ else paste(z, collapse = ";")
}
cut_list <- function(x) {
  if (!length(x) || is.na(x) || !nzchar(trimws(x))) return(character())
  z <- trimws(unlist(strsplit(as.character(x), "[;,|[:space:]]+")))
  unique(z[nzchar(z) & !is.na(z)])
}
empty_links <- function() data.table(
  Pair = character(), Gout_definition = character(), Outcome = character(),
  Locus_ID = character(), Window_ID = character(), Direction = character(),
  IV_SNP = character(), IV_CHR = character(), IV_BP = numeric(),
  IV_coordinate_source = character(), Within_Window = logical(),
  Exact_PLEIO_Lead = logical(), Exact_PLEIO_Lead_In_Window = logical(),
  Exact_Window_Coloc_Top = logical(), Exact_Locus_Coloc_Top = logical(),
  Exact_Rep_Lead = logical(), Exact_Window_Lead_List = logical(),
  Region_Position_Assessable = logical(), Match_Type = character(),
  Window_PP_H3 = numeric(), Window_PP_H4 = numeric())

# --- MR instruments ---------------------------------------------------------------
# One row per instrument: gout_def, trait (reverse only), SNP, CHR, BP, Used, Direction
load_forward <- function() rbindlist(lapply(DEFS, function(def) {
  d <- read_file(FWD_IV_FILE(def), c("SNP", "CHR", "BP", "Used_in_MR"))
  d[, .(gout_def = def, trait = NA_character_, SNP = clean_snp(SNP), CHR = norm_chr(CHR), BP = as_num(BP),
        Used = parse_bool(Used_in_MR), Direction = "Forward")]
}))
load_reverse <- function() {
  d <- read_file(REV_IV_FILE, c("Exposure", "Outcome", "SNP", "Chr", "Pos", "Included_in_MR"))
  d <- d[Exposure %chin% OUTCOMES]
  if (!all(d$Outcome %chin% c("Gout GWAS 1", "Gout GWAS 2"))) stop("Unknown gout GWAS in ", REV_IV_FILE)
  d[, .(gout_def = fifelse(Outcome == "Gout GWAS 1", "with_UA", "no_UA"), trait = Exposure, SNP = clean_snp(SNP),
        CHR = norm_chr(Chr), BP = as_num(Pos), Used = parse_bool(Included_in_MR), Direction = "Reverse")]
}

# 2. COLOC windows ONLY (read-only) ---------------------------------------------
# No coloc_locus_results.csv is used in this no-merge version.
W <- read_file(
  file.path(COLOC_MAIN, "coloc_window_results.csv"),
  c(
    "Pair", "Gout_definition", "Outcome", "Window_ID", "Locus_ID",
    "CHR", "start", "end", "Rep_Lead", "Lead_SNPs",
    "PP.H3", "PP.H4", "top_SNP"
  )
)

valid_pairs <- as.vector(
  outer(
    DEFS,
    OUTCOMES,
    function(g, o) paste0("GOUT_", g, "_", o)
  )
)

W <- W[
  Pair %chin% valid_pairs &
    Outcome %chin% OUTCOMES
]

if (!nrow(W)) {
  stop("No CKD/CAD COLOC windows found in ", COLOC_MAIN)
}

if (!"Locus_label" %in% names(W)) W[, Locus_label := NA_character_]
if (!"Genes_in_window" %in% names(W)) W[, Genes_in_window := NA_character_]
if (!"Leads_in_window" %in% names(W)) W[, Leads_in_window := NA_character_]

W[, `:=`(
  Pair = as.character(Pair),
  Gout_definition = as.character(Gout_definition),
  Outcome = norm_outcome(Outcome),
  Window_ID = as.character(Window_ID),
  Locus_ID = as.character(Locus_ID),
  CHR = norm_chr(CHR),
  start = as_num(start),
  end = as_num(end),
  Rep_Lead = clean_snp(Rep_Lead),
  top_SNP = clean_snp(top_SNP),
  `PP.H3` = as_num(`PP.H3`),
  `PP.H4` = as_num(`PP.H4`)
)]

if (anyDuplicated(W, by = c("Pair", "Window_ID"))) {
  stop("Duplicate (Pair, Window_ID) in COLOC window results")
}

if (
  anyNA(W$CHR) ||
  any(!is.finite(W$start) | !is.finite(W$end) | W$start > W$end)
) {
  stop("Invalid COLOC window coordinates; check chromosome and genome build")
}

# Locus_ID is retained only as metadata. It is never used as an aggregation key.
W[, Strong_H4 := is.finite(`PP.H4`) & `PP.H4` >= H4_CUTOFF]

# 3. Lead annotations / MR IV inputs ------------------------------------------
read_leads <- function(path, pair) {
  d <- read_file(path, c("Pair", "SNP", "CHR", "BP", "Gene", "Gene_ID"))
  d <- d[d$Pair == pair]
  if (!nrow(d)) stop("No PLEIO lead SNPs for ", pair, " in ", path)
  x <- data.table(Pair = pair, SNP = clean_snp(d$SNP), PLEIO_CHR = norm_chr(d$CHR), PLEIO_BP = as_num(d$BP),
                  Gene = as.character(d$Gene), Gene_ID = as.character(d$Gene_ID))
  x <- x[!is.na(SNP)]
  co <- unique(x[!is.na(PLEIO_CHR) & is.finite(PLEIO_BP), .(SNP, PLEIO_CHR, PLEIO_BP)])
  if (anyDuplicated(co$SNP)) stop("Conflicting PLEIO lead coordinates: ", path)
  x <- x[, .(Genes = join_unique(Gene), Gene_IDs = join_unique(Gene_ID)), by = .(Pair, SNP)]
  x <- merge(x, co, by = "SNP", all.x = TRUE, sort = FALSE)
  x[, Pair := pair]
  setcolorder(x, c("Pair", "SNP", "PLEIO_CHR", "PLEIO_BP", "Genes", "Gene_IDs"))
  x
}

# d must contain columns SNP, CHR, BP.
standardize_iv <- function(d, direction, source_file, pair, coord_label) {
  sc <- select_name(d, c("SNP", "rsID", "MarkerID", "SNP_ID", "variant_id"), TRUE)
  cc <- select_name(d, c("chr.exposure", "CHR.exposure", "CHR", "CHROM", "#CHROM", "chr", "chromosome",
                         "chr.outcome", "CHR.outcome", "chr_exposure"))
  pc <- select_name(d, c("pos.exposure", "BP.exposure", "POS.exposure", "position.exposure",
                         "BP", "POS", "POSITION", "base_pair_location", "pos.outcome", "pos_exposure"))
  if (!nrow(d)) return(data.table(
    Pair = character(), Gout_definition = character(), Outcome = character(),
    Direction = character(), IV_SNP = character(), IV_CHR = character(),
    IV_BP = numeric(), IV_Source_File = character(), IV_coordinate_source = character()
  ))
  def <- sub("^GOUT_(no_UA|with_UA)_(CKD|CAD)$", "\\1", pair)
  outcome <- sub("^GOUT_(no_UA|with_UA)_(CKD|CAD)$", "\\2", pair)
  x <- data.table(Pair = pair, Gout_definition = def, Outcome = outcome,
                  Direction = direction,
                  IV_SNP = clean_snp(d[[sc]]),
                  IV_CHR = if (is.null(cc)) rep(NA_character_, nrow(d)) else norm_chr(d[[cc]]),
                  IV_BP = if (is.null(pc)) rep(NA_real_, nrow(d)) else as_num(d[[pc]]),
                  IV_Source_File = basename(source_file))
  x <- x[!is.na(IV_SNP)]
  x[!is.finite(IV_BP) | IV_BP <= 0, IV_BP := NA_real_]
  # Prevent false region matches if one SNP has conflicting genomic positions.
  coord <- unique(x[!is.na(IV_CHR) & is.finite(IV_BP), .(IV_SNP, IV_CHR, IV_BP)])
  conflicts <- coord[, .N, by = IV_SNP][N > 1L, IV_SNP]
  if (length(conflicts)) {
    warning(pair, " ", direction, ": ", length(conflicts), " SNPs have conflicting IV positions; suppressed")
    x[IV_SNP %chin% conflicts, `:=`(IV_CHR = NA_character_, IV_BP = NA_real_)]
  }
  x[, pos_valid := !is.na(IV_CHR) & is.finite(IV_BP)]
  setorder(x, IV_SNP, -pos_valid)
  x <- unique(x, by = "IV_SNP")
  x[, pos_valid := NULL]
  x[, IV_coordinate_source := fifelse(!is.na(IV_CHR) & is.finite(IV_BP), coord_label, "missing")]
  x
}

# 4. IV tables (Used_in_MR == TRUE only) -------------------------------------------
FWD_ALL <- load_forward()
REV_ALL <- load_reverse()

# Table-level audit (before the Used_in_MR filter) and the list of rows that are NOT mapped
iv_table_summary <- rbindlist(list(FWD_ALL, REV_ALL), use.names = TRUE, fill = TRUE)[
  , .(N_Table_Rows = .N, N_Used_in_MR = sum(Used), N_Not_Used_in_MR = sum(!Used),
      N_Unique_SNP_Used = uniqueN(SNP[Used])),
  by = .(Direction, Gout_definition = gout_def, Outcome = trait)]
setorder(iv_table_summary, Direction, Gout_definition, Outcome)
fwrite(iv_table_summary, file.path(OUT_DIR, "IV_Table_Summary.csv"), na = "")

not_used <- rbindlist(list(FWD_ALL, REV_ALL), use.names = TRUE, fill = TRUE)[Used == FALSE,
                                                                             .(Direction, Gout_definition = gout_def, Outcome = trait, IV_SNP = SNP, IV_CHR = CHR, IV_BP = BP)]
fwrite(not_used, file.path(OUT_DIR, "IV_Not_Used_in_MR.csv"), na = "")
message("\nIV rows NOT used (Used_in_MR == FALSE) and not mapped: ", nrow(not_used),
        " -> IV_Not_Used_in_MR.csv")

# 5. Mapping -------------------------------------------------------------------
map_lead_to_windows <- function(leads, windows) {
  out <- list()
  for (i in seq_len(nrow(windows))) {
    w <- windows[i]
    member_ids <- unique(c(cut_list(w$Lead_SNPs), cut_list(w$Leads_in_window), w$Rep_Lead))
    mem <- !is.na(leads$SNP) & leads$SNP %chin% member_ids
    pos <- !is.na(leads$PLEIO_CHR) & is.finite(leads$PLEIO_BP) &
      leads$PLEIO_CHR == w$CHR & leads$PLEIO_BP >= w$start & leads$PLEIO_BP <= w$end
    idx <- which(mem | pos)
    if (!length(idx)) next
    z <- copy(leads[idx])
    z[, `:=`(Window_ID = w$Window_ID, Locus_ID = w$Locus_ID,
             Window_CHR = w$CHR, Window_Start = w$start, Window_End = w$end,
             Lead_Membership_Match = mem[idx], PLEIO_Position_Inside_Window = pos[idx],
             Window_PP_H3 = w[["PP.H3"]], Window_PP_H4 = w[["PP.H4"]],
             Window_Coloc_Top_SNP = w$top_SNP)]
    out[[length(out) + 1L]] <- z
  }
  if (!length(out)) return(data.table())
  unique(rbindlist(out, fill = TRUE), by = c("Pair", "SNP", "Window_ID"))
}

map_iv_to_windows <- function(ivs, leads, leadwin, windows) {
  if (!nrow(ivs)) return(empty_links())

  out <- list()
  all_leads <- unique(leads$SNP)

  for (i in seq_len(nrow(windows))) {
    w <- windows[i]

    member_ids <- unique(c(
      cut_list(w$Lead_SNPs),
      cut_list(w$Leads_in_window),
      w$Rep_Lead
    ))

    annotated_here <- if (nrow(leadwin)) {
      unique(
        leadwin[
          Pair == w$Pair &
            Window_ID == w$Window_ID,
          SNP
        ]
      )
    } else {
      character()
    }

    validpos <- !is.na(ivs$IV_CHR) & is.finite(ivs$IV_BP)

    pos <- (
      validpos &
        ivs$IV_CHR == w$CHR &
        ivs$IV_BP >= w$start &
        ivs$IV_BP <= w$end
    )

    eq_lead <- ivs$IV_SNP %chin% annotated_here
    eq_top <- !is.na(w$top_SNP) & ivs$IV_SNP == w$top_SNP
    eq_rep <- !is.na(w$Rep_Lead) & ivs$IV_SNP == w$Rep_Lead
    eq_members <- ivs$IV_SNP %chin% member_ids

    # No locus-level top SNP is used.
    eq_ltop <- rep(FALSE, nrow(ivs))

    take <- which(
      pos |
        eq_lead |
        eq_top |
        eq_rep |
        eq_members
    )

    if (!length(take)) next

    z <- copy(ivs[take])

    z[, `:=`(
      Locus_ID = w$Locus_ID,   # metadata only
      Window_ID = w$Window_ID,
      Within_Window = pos[take],
      Exact_PLEIO_Lead = IV_SNP %chin% all_leads,
      Exact_PLEIO_Lead_In_Window = eq_lead[take],
      Exact_Window_Coloc_Top = eq_top[take],
      Exact_Locus_Coloc_Top = eq_ltop[take],  # always FALSE in no-merge mode
      Exact_Rep_Lead = eq_rep[take],
      Exact_Window_Lead_List = eq_members[take],
      Region_Position_Assessable = validpos[take],
      Window_PP_H3 = w[["PP.H3"]],
      Window_PP_H4 = w[["PP.H4"]],
      Match_Type = fifelse(
        pos[take],
        "Within_window_position",
        "Exact_rsID_only_not_positional"
      )
    )]

    out[[length(out) + 1L]] <- z
  }

  if (!length(out)) return(empty_links())

  unique(
    rbindlist(out, fill = TRUE),
    by = c("Pair", "Window_ID", "Direction", "IV_SNP")
  )
}

create_window_summary <- function(windows, ivs, links, leadwin) {
  if (!"Locus_label" %in% names(windows)) windows[, Locus_label := NA_character_]
  if (!"Genes_in_window" %in% names(windows)) windows[, Genes_in_window := NA_character_]

  # Exactly one row per original COLOC window.
  ans <- copy(
    windows[, .(
      Pair,
      Gout_definition,
      Outcome,
      Window_ID,
      Locus_ID,                 # metadata only
      Locus_label,
      Genes_in_window,
      CHR,
      Window_Start = start,
      Window_End = end,
      Rep_Lead,
      Lead_SNPs,
      Window_Top_SNP = top_SNP,
      Window_PP_H3 = `PP.H3`,
      Window_PP_H4 = `PP.H4`,
      Strong_H4
    )]
  )

  if (anyDuplicated(ans, by = c("Pair", "Window_ID"))) {
    stop("create_window_summary: duplicate Pair + Window_ID")
  }

  # PLEIO leads within each exact window.
  if (nrow(leadwin)) {
    lead_a <- leadwin[, .(
      N_PLEIO_Lead_In_Window = uniqueN(SNP[!is.na(SNP)]),
      PLEIO_Leads = join_unique(SNP),
      PLEIO_Genes = if ("Genes" %in% names(leadwin)) join_unique(Genes) else NA_character_,
      PLEIO_Gene_IDs = if ("Gene_IDs" %in% names(leadwin)) join_unique(Gene_IDs) else NA_character_
    ), by = .(Pair, Window_ID)]

    ans <- merge(
      ans,
      lead_a,
      by = c("Pair", "Window_ID"),
      all.x = TRUE,
      sort = FALSE
    )
  } else {
    ans[, `:=`(
      N_PLEIO_Lead_In_Window = 0L,
      PLEIO_Leads = NA_character_,
      PLEIO_Genes = NA_character_,
      PLEIO_Gene_IDs = NA_character_
    )]
  }

  ans[
    is.na(N_PLEIO_Lead_In_Window),
    N_PLEIO_Lead_In_Window := 0L
  ]

  # Forward / Reverse IV summaries within each exact window.
  for (direction in c("Forward", "Reverse")) {
    x <- ivs[Direction == direction]

    tab_region <- links[
      Direction == direction &
        Within_Window == TRUE,
      .(
        N_Observed = uniqueN(IV_SNP[!is.na(IV_SNP)]),
        IVs_Observed = join_unique(IV_SNP)
      ),
      by = .(Pair, Window_ID)
    ]

    tab_lead <- links[
      Direction == direction &
        Exact_PLEIO_Lead_In_Window == TRUE,
      .(
        N_Exact_Lead = uniqueN(IV_SNP[!is.na(IV_SNP)]),
        IVs_Exact_Lead = join_unique(IV_SNP)
      ),
      by = .(Pair, Window_ID)
    ]

    tab_win <- links[
      Direction == direction &
        (
          Exact_Window_Coloc_Top |
            Exact_Rep_Lead |
            Exact_Window_Lead_List
        ),
      .(
        N_Exact_Window = uniqueN(IV_SNP[!is.na(IV_SNP)]),
        IVs_Exact_Window = join_unique(IV_SNP)
      ),
      by = .(Pair, Window_ID)
    ]

    setnames(
      tab_region,
      c("N_Observed", "IVs_Observed"),
      paste0(direction, c("_Region_Count_Observed", "_Region_IVs"))
    )

    setnames(
      tab_lead,
      c("N_Exact_Lead", "IVs_Exact_Lead"),
      paste0(direction, c("_Exact_PLEIO_Lead_Count", "_Exact_PLEIO_Lead_IVs"))
    )

    setnames(
      tab_win,
      c("N_Exact_Window", "IVs_Exact_Window"),
      paste0(direction, c("_Exact_Window_Count", "_Exact_Window_IVs"))
    )

    ans <- merge(ans, tab_region, by = c("Pair", "Window_ID"), all.x = TRUE, sort = FALSE)
    ans <- merge(ans, tab_lead, by = c("Pair", "Window_ID"), all.x = TRUE, sort = FALSE)
    ans <- merge(ans, tab_win, by = c("Pair", "Window_ID"), all.x = TRUE, sort = FALSE)

    region_n <- paste0(direction, "_Region_Count_Observed")
    exact_lead_n <- paste0(direction, "_Exact_PLEIO_Lead_Count")
    exact_window_n <- paste0(direction, "_Exact_Window_Count")

    ans[is.na(get(region_n)), (region_n) := 0L]
    ans[is.na(get(exact_lead_n)), (exact_lead_n) := 0L]
    ans[is.na(get(exact_window_n)), (exact_window_n) := 0L]

    # Completeness remains pair-level: can all selected MR IVs be position-assessed?
    complete <- (
      !nrow(x) ||
        all(!is.na(x$IV_CHR) & is.finite(x$IV_BP))
    )

    ans[, (paste0(direction, "_Region_Count_Complete")) := complete]

    ans[, (paste0(direction, "_Region_Count_Full")) :=
          if (complete) get(region_n) else NA_integer_]

    ans[, (paste0(direction, "_IVs_Missing_Coordinates")) :=
          sum(is.na(x$IV_CHR) | !is.finite(x$IV_BP))]

    # Figure/table status label (Exact SNP / Region overlap / None / Not assessed).
    # "Not assessed" only appears when some IV of this direction has no usable coordinate.
    ans[, (paste0(direction, "_IV_status_label")) :=
          fifelse(get(exact_lead_n) > 0L, "Exact SNP",
                  fifelse(get(region_n) > 0L, "Region overlap",
                          fifelse(complete, "None", "Not assessed")))]
  }

  if (nrow(ans) != nrow(windows)) {
    stop("create_window_summary changed the number of COLOC windows")
  }

  if (anyDuplicated(ans, by = c("Pair", "Window_ID"))) {
    stop("create_window_summary produced duplicate Pair + Window_ID")
  }

  setorder(ans, Outcome, CHR, Window_Start, Window_ID)
  ans
}

create_lead_summary <- function(leads, leadwin, window_summary, links, ivs) {
  ans <- copy(leads)

  ans[, `:=`(
    Forward_Exact_Lead = SNP %chin% ivs[Direction == "Forward", IV_SNP],
    Reverse_Exact_Lead = SNP %chin% ivs[Direction == "Reverse", IV_SNP]
  )]

  # Lead-centric audit only. COLOC windows themselves are never collapsed.
  result <- lapply(seq_len(nrow(ans)), function(i) {
    r <- ans[i]

    w <- if (nrow(leadwin)) {
      leadwin[
        Pair == r$Pair &
          SNP == r$SNP
      ]
    } else {
      data.table()
    }

    matched_ids <- if (nrow(w)) unique(w$Window_ID) else character()

    ws <- if (length(matched_ids)) {
      window_summary[
        Pair == r$Pair &
          Window_ID %chin% matched_ids
      ]
    } else {
      data.table()
    }

    linked <- if (length(matched_ids)) {
      links[
        Pair == r$Pair &
          Window_ID %chin% matched_ids
      ]
    } else {
      empty_links()
    }

    b <- data.table(
      N_Matched_Windows = length(matched_ids),
      Coloc_Window_IDs = join_unique(matched_ids),
      Coloc_Locus_IDs_Metadata = if (nrow(ws)) join_unique(ws$Locus_ID) else NA_character_,
      Coloc_Window_Labels = if (nrow(ws)) join_unique(ws$Locus_label) else NA_character_,
      Window_PP_H4_Values = if (nrow(ws)) {
        paste(
          paste0(
            ws$Window_ID,
            "=",
            format(ws$Window_PP_H4, digits = 6, scientific = FALSE, trim = TRUE)
          ),
          collapse = ";"
        )
      } else {
        NA_character_
      },
      Any_Strong_H4_Window = if (nrow(ws)) any(ws$Strong_H4) else FALSE,
      Lead_Membership_Match = nrow(w) > 0L && any(w$Lead_Membership_Match),
      Lead_Position_Inside_Any_Window = nrow(w) > 0L && any(w$PLEIO_Position_Inside_Window)
    )

    for (direction in c("Forward", "Reverse")) {
      x <- ivs[Direction == direction]
      z <- linked[
        Direction == direction &
          Within_Window == TRUE
      ]

      b[, (paste0(direction, "_Region_IVs")) := join_unique(z$IV_SNP)]

      b[, (paste0(direction, "_N_Region_IVs_Observed")) :=
          uniqueN(z$IV_SNP[!is.na(z$IV_SNP)])]

      complete <- (
        !nrow(x) ||
          all(!is.na(x$IV_CHR) & is.finite(x$IV_BP))
      )

      b[, (paste0(direction, "_N_Region_IVs_Full")) :=
          if (length(matched_ids) && complete) {
            uniqueN(z$IV_SNP[!is.na(z$IV_SNP)])
          } else {
            NA_integer_
          }]

      b[, (paste0(direction, "_Region_Count_Complete")) := complete]
    }

    cbind(r, b)
  })

  if (!length(result)) return(ans)

  rbindlist(
    result,
    fill = TRUE
  )
}

# 6. Run each version and each outcome -----------------------------------------
build_check <- function(iv, lead) {
  if (!nrow(iv)) return(0L)
  chk <- merge(
    iv[, .(IV_SNP, IV_CHR, IV_BP)],
    lead[, .(IV_SNP = SNP, PLEIO_CHR, PLEIO_BP)],
    by = "IV_SNP"
  )
  chk[
    !is.na(PLEIO_BP) &
      !is.na(IV_CHR) &
      is.finite(IV_BP) &
      (IV_CHR != PLEIO_CHR | IV_BP != PLEIO_BP),
    .N
  ]
}

for (def in DEFS) {
  version_out <- file.path(OUT_DIR, def)
  dir.create(version_out, recursive = TRUE, showWarnings = FALSE)

  all_leads <- list()
  all_leadwin <- list()
  all_links <- list()
  all_windows <- list()
  all_qc <- list()
  all_summary <- list()
  all_ivs <- list()

  for (out in OUTCOMES) {
    pair <- paste0("GOUT_", def, "_", out)
    message("\n================== ", pair, " ==================")

    windows <- copy(W[Pair == pair])

    if (!nrow(windows)) {
      stop("No COLOC windows for: ", pair)
    }

    # -------------------------------------------------------------------------
    # MR IVs: Used_in_MR == TRUE only. The forward
    # set of a gout definition is used for both CKD and CAD.
    # -------------------------------------------------------------------------
    fwd <- standardize_iv(
      FWD_ALL[gout_def == def & Used == TRUE, .(SNP, CHR, BP)],
      "Forward",
      FWD_IV_FILE(def),
      pair,
      "forward_iv_annotation"
    )

    rev <- standardize_iv(
      REV_ALL[gout_def == def & trait == out & Used == TRUE, .(SNP, CHR, BP)],
      "Reverse",
      REV_IV_FILE,
      pair,
      "Reverse_IV_selection_Steiger"
    )

    # -------------------------------------------------------------------------
    # PLEIO lead annotation
    # -------------------------------------------------------------------------
    lead <- read_leads(
      LEAD_FILE,
      pair
    )

    ivs <- rbindlist(
      list(
        fwd,
        rev
      ),
      use.names = TRUE,
      fill = TRUE
    )

    # -------------------------------------------------------------------------
    # Coordinate completeness + genome-build sanity check (both directions)
    # -------------------------------------------------------------------------
    miss_iv <- ivs[is.na(IV_CHR) | !is.finite(IV_BP)]
    if (nrow(miss_iv)) {
      msg <- paste0(pair, ": ", nrow(miss_iv), " used IVs lack Chr/Pos: ",
                    paste(head(paste0(miss_iv$Direction, ":", miss_iv$IV_SNP), 10), collapse = ","))
      if (REQUIRE_COMPLETE_COORDS) stop(msg) else warning(msg)
    }

    n_build_bad_fwd <- build_check(fwd, lead)
    n_build_bad_rev <- build_check(rev, lead)
    if (n_build_bad_fwd || n_build_bad_rev) {
      warning(
        pair, ": IVs differing from the PLEIO lead annotation position (forward ", n_build_bad_fwd,
        ", reverse ", n_build_bad_rev, "); possible genome-build mismatch"
      )
    }

    # -------------------------------------------------------------------------
    # STRICT WINDOW-LEVEL mapping
    # -------------------------------------------------------------------------
    leadwin <- map_lead_to_windows(
      lead,
      windows
    )

    links <- map_iv_to_windows(
      ivs,
      lead,
      leadwin,
      windows
    )

    # -------------------------------------------------------------------------
    # QC for position disagreements
    # -------------------------------------------------------------------------
    discrepant_leads <- if (nrow(leadwin)) {
      leadwin[
        Lead_Membership_Match == TRUE &
          !is.na(PLEIO_CHR) &
          is.finite(PLEIO_BP) &
          PLEIO_Position_Inside_Window == FALSE,
        .N
      ]
    } else {
      0L
    }

    if (discrepant_leads) {
      warning(
        pair,
        ": ",
        discrepant_leads,
        " annotated lead/window membership(s) have conflicting genomic positions; check genome build"
      )
    }

    discrepant_ivs <- links[
      Region_Position_Assessable == TRUE &
        Within_Window == FALSE &
        (
          Exact_Window_Lead_List |
            Exact_Window_Coloc_Top |
            Exact_Rep_Lead
        ),
      .N
    ]

    if (discrepant_ivs) {
      warning(
        pair,
        ": ",
        discrepant_ivs,
        " exact IV/window rsID matches have positions outside their window; check genome build"
      )
    }

    # -------------------------------------------------------------------------
    # One summary row PER Window_ID.
    # No Locus_ID aggregation is performed.
    # -------------------------------------------------------------------------
    window_summary <- create_window_summary(
      windows,
      ivs,
      links,
      leadwin
    )

    lead_table <- create_lead_summary(
      lead,
      leadwin,
      window_summary,
      links,
      ivs
    )

    # -------------------------------------------------------------------------
    # Pair-level audit
    # -------------------------------------------------------------------------
    audit <- data.table(
      Pair = pair,
      Gout_definition = def,
      Outcome = out,

      N_PLEIO_Leads =
        nrow(lead),

      N_COLOC_Windows =
        nrow(windows),

      N_Strong_H4_Windows =
        sum(
          windows$Strong_H4,
          na.rm = TRUE
        ),

      N_Leads_Matched_Any_Window =
        uniqueN(leadwin$SNP),

      N_Fwd_Table_SNPs =
        FWD_ALL[gout_def == def, uniqueN(SNP)],

      N_Fwd_IV_Used_in_MR =
        nrow(fwd),

      N_Rev_Table_SNPs =
        REV_ALL[gout_def == def & trait == out, uniqueN(SNP)],

      N_Rev_IV_Used_in_MR =
        nrow(rev),

      N_Fwd_Without_Pos =
        sum(
          is.na(fwd$IV_CHR) |
            !is.finite(fwd$IV_BP)
        ),

      N_Rev_Without_Pos =
        sum(
          is.na(rev$IV_CHR) |
            !is.finite(rev$IV_BP)
        ),

      N_Fwd_Build_Check_Mismatch =
        n_build_bad_fwd,

      N_Rev_Build_Check_Mismatch =
        n_build_bad_rev,

      N_Fwd_Within_Any_Window =
        uniqueN(
          links[
            Direction == "Forward" &
              Within_Window,
            IV_SNP
          ]
        ),

      N_Rev_Within_Any_Window =
        uniqueN(
          links[
            Direction == "Reverse" &
              Within_Window,
            IV_SNP
          ]
        ),

      N_Fwd_Exact_PLEIO_Lead =
        sum(
          lead$SNP %chin%
            fwd$IV_SNP
        ),

      N_Rev_Exact_PLEIO_Lead =
        sum(
          lead$SNP %chin%
            rev$IV_SNP
        ),

      N_Lead_Position_Discrepancies =
        discrepant_leads,

      N_IV_Position_Discrepancies =
        discrepant_ivs,

      Position_Genome_Build_Check =
        GENOME_BUILD_NOTE
    )

    # -------------------------------------------------------------------------
    # Pair-level summary, all metrics based on Window_ID
    # -------------------------------------------------------------------------
    summary <- data.table(
      Pair = pair,
      Gout_definition = def,
      Outcome = out,

      N_Lead_SNPs =
        nrow(lead),

      N_Lead_In_COLOC_Windows =
        uniqueN(
          leadwin$SNP
        ),

      N_Coloc_Windows =
        nrow(window_summary),

      N_Strong_H4_Windows =
        sum(
          window_summary$Strong_H4,
          na.rm = TRUE
        ),

      N_Forward_IV =
        nrow(fwd),

      N_Reverse_IV =
        nrow(rev),

      N_Forward_Exact_PLEIO_Lead =
        sum(
          lead_table$Forward_Exact_Lead
        ),

      N_Reverse_Exact_PLEIO_Lead =
        sum(
          lead_table$Reverse_Exact_Lead
        ),

      N_Windows_With_Forward_Positional_IV =
        sum(
          window_summary$Forward_Region_Count_Observed > 0
        ),

      N_Windows_With_Reverse_Positional_IV =
        sum(
          window_summary$Reverse_Region_Count_Observed > 0
        ),

      N_Windows_With_Both_Directions =
        sum(
          window_summary$Forward_Region_Count_Observed > 0 &
            window_summary$Reverse_Region_Count_Observed > 0
        ),

      N_Fwd_Missing_Position =
        audit$N_Fwd_Without_Pos,

      N_Rev_Missing_Position =
        audit$N_Rev_Without_Pos
    )

    all_leads[[pair]] <- lead_table
    all_leadwin[[pair]] <- leadwin
    all_links[[pair]] <- links
    all_windows[[pair]] <- window_summary
    all_qc[[pair]] <- audit
    all_summary[[pair]] <- summary
    all_ivs[[pair]] <- ivs

    print(summary)
  }

  save_dt <- function(x, name) {
    out <- rbindlist(
      x,
      use.names = TRUE,
      fill = TRUE
    )

    dest <- file.path(
      version_out,
      name
    )

    fwrite(
      out,
      dest,
      na = ""
    )

    message(
      "Saved: ",
      dest,
      " [",
      nrow(out),
      " rows]"
    )

    invisible(out)
  }

  # Lead-centric audit. Can list multiple matched Window_IDs for one lead,
  # but does NOT alter or collapse the window-level COLOC results.
  save_dt(
    all_leads,
    "PLEIO_Coloc_MRIV_Lead_Table.csv"
  )

  # One row per PLEIO lead x Window_ID match.
  save_dt(
    all_leadwin,
    "PLEIO_Lead_Window_Matches.csv"
  )

  # One row per Pair + Window_ID + Direction + IV_SNP match.
  save_dt(
    all_links,
    "MRIV_Coloc_Region_Matches.csv"
  )

  # PRIMARY no-merge summary:
  # exactly one row per Pair + Window_ID.
  save_dt(
    all_windows,
    "Coloc_Window_IV_Summary.csv"
  )

  # Every forward/reverse IV used (Used_in_MR == TRUE), with the source of its coordinates.
  save_dt(
    all_ivs,
    "MR_IV_Coordinates_Used.csv"
  )

  save_dt(
    all_qc,
    "IV_Input_Audit.csv"
  )

  save_dt(
    all_summary,
    "Overlap_Summary.csv"
  )

  # Explicitly do NOT create Coloc_Locus_IV_Summary.csv in this version.
}

writeLines(
  c(
    "COLOC IV mapping - STRICT WINDOW-LEVEL / NO LOCUS MERGE",
    "",
    "No GWAS, PLEIO, COLOC, clumping, Steiger, or MR re-estimation.",
    "Outcome pairs: no_UA / with_UA x CKD / CAD only.",
    "Current naming: with_UA = GWAS 1 (main), no_UA = GWAS 2 (sensitivity).",
    "",
    "Primary analysis unit:",
    "  Pair + Window_ID",
    "",
    "COLOC source (READ ONLY, never modified):",
    paste0("  ", file.path(COLOC_MAIN, "coloc_window_results.csv")),
    "",
    "NOT USED:",
    "  coloc_locus_results.csv",
    "  any Locus_ID aggregation / merging of windows or loci",
    "",
    "Primary summary output:",
    "  Coloc_Window_IV_Summary.csv  (includes Forward_/Reverse_IV_status_label)",
    "",
    "MR IVs with a TRUE selection flag",
    paste0("  Forward (Used_in_MR) ", FWD_IV_FILE("with_UA"), " and ", FWD_IV_FILE("no_UA")),
    paste0("  Reverse (Included_in_MR) ", REV_IV_FILE),
    "  The forward set of a gout GWAS is shared across CKD and CAD.",
    "  IV_Not_Used_in_MR.csv lists rows excluded by these flags.",
    "  IV_Table_Summary.csv: rows / used / not used per direction x gout definition x outcome.",
    "",
    "Matching within each exact Window_ID:",
    "  Position: IV Chr:Pos inside the window.",
    "  Exact rsID: PLEIO lead, window top SNP, Rep_Lead, window lead list.",
    "  Exact_Locus_Coloc_Top is retained for schema compatibility but always FALSE.",
    "",
    "Status label (per direction): Exact SNP = IV is a PLEIO lead SNP of the window;",
    "  Region overlap = IV lies inside the window but is not a lead; None = no overlap and all IV",
    "  coordinates available; Not assessed = some IV lacks coordinates (lower bound only).",
    "",
    "PLEIO source:",
    paste0("  ", LEAD_FILE),
    "",
    "Check genome-build consistency between IV coordinates, PLEIO annotation, and COLOC windows.",
    "Audit columns: N_Fwd_Without_Pos / N_Rev_Without_Pos (should be 0), N_*_Build_Check_Mismatch (should be 0)."
  ),
  file.path(
    OUT_DIR,
    "README_mapping_rules_NO_LOCUS_MERGE.txt"
  )
)

message(
  "\nDONE - WINDOW LEVEL / NO LOCUS MERGE: ",
  OUT_DIR
)
