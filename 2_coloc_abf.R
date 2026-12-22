# 2_coloc_abf.R
# Colocalization with coloc.abf for each window, then grouping of windows into loci
# (Methods, "Locus-level colocalization analysis"; Supplementary Methods 5).
# Run from the repository root after 04_coloc/1_prepare.py with the same COLOC_KB.
# A nonempty results directory is never overwritten.

# ==================== 0. Settings ====================
KB <- Sys.getenv("COLOC_KB", unset = "500")
stopifnot(KB %in% c("500", "250"))
run_name <- paste0(KB, "kb")
PREP_DIR <- file.path("04_coloc/work", run_name, "00_prep")
RES_DIR <- file.path("04_coloc/results", run_name, "coloc")

P1 <- 1e-4; P2 <- 1e-4
P12 <- 5e-6                                        # primary prior
P12_GRID <- c(1e-6, 5e-6, 1e-5, 2e-5, 5e-5)        # prior sensitivity
P12_STEP <- 1e-7                                   # resolution of the smallest p12 with PP.H4 >= H4_STRONG
H4_STRONG <- 0.8; H4_MOD <- 0.5; H3_DIFF <- 0.8
LOCUS_R2 <- 0.8                                    # windows of one pair are one locus if gout min-P SNPs are identical or r2 >= this
OUTCOMES <- c("CKD", "CAD")
PAIRS <- as.vector(outer(c("no_UA", "with_UA"), OUTCOMES, function(g, t) paste0("GOUT_", g, "_", t)))

# ==================== 1. Helpers ====================
rd <- function(f, need = character(), chr = character()) {
  if (!file.exists(f)) stop("Missing file: ", f)
  cc <- if (length(chr)) stats::setNames(rep("character", length(chr)), chr) else NA
  x <- utils::read.delim(f, sep = "\t", header = TRUE, stringsAsFactors = FALSE, quote = "",
                         comment.char = "", check.names = FALSE, na.strings = c("NA", ""), colClasses = cc)
  miss <- setdiff(need, names(x))
  if (length(miss)) stop("Missing columns in ", f, ": ", paste(miss, collapse = ", "),
                         " | found: ", paste(names(x), collapse = ", "))
  x
}
wr <- function(x, f) utils::write.csv(x, f, row.names = FALSE, na = "NA")
num <- function(x) suppressWarnings(as.numeric(x))

classify <- function(h3, h4) {
  if (h4 >= H4_STRONG) return("Shared (strong)")
  if (h4 >= H4_MOD) return("Shared (moderate)")
  if (h3 >= H3_DIFF) return("Distinct")
  "Inconclusive"
}

# Only the H4 term scales with p12, so posteriors at another p12 follow from those at the primary prior.
h4_at <- function(h4, p12) { a <- h4 * p12 / P12; a / (1 - h4 + a) }
min_p12_h4 <- function(h4) {
  g <- seq(min(P12_GRID), max(P12_GRID), by = P12_STEP)
  ok <- h4_at(h4, g) >= H4_STRONG
  if (any(ok)) g[which(ok)[1]] else NA_real_
}

# ==================== 2. coloc on one window ====================
run_window <- function(w, q, harm_dir) {
  h <- rd(file.path(harm_dir, paste0(w$Window_ID, ".tsv")),
          c("SNP", "CHR", "BP", "beta_g", "se_g", "p_g", "beta_o", "se_o", "p_o"),
          chr = c("SNP", "CHR", "EA", "OA"))
  if (nrow(h) != q$n_used) stop(w$Window_ID, ": harm file has ", nrow(h), " rows, window_qc says n_used=", q$n_used)
  if (anyDuplicated(h$SNP)) stop(w$Window_ID, ": duplicated SNP in harm file")
  if (any(!is.finite(h$beta_g)) || any(!is.finite(h$se_g)) || any(h$se_g <= 0) ||
      any(!is.finite(h$beta_o)) || any(!is.finite(h$se_o)) || any(h$se_o <= 0)) {
    stop(w$Window_ID, ": non-finite beta or non-positive SE")
  }
  d1 <- list(snp = h$SNP, beta = h$beta_g, varbeta = h$se_g^2, position = h$BP, type = "cc",
             N = q$gout_N, s = q$gout_s)
  d2 <- list(snp = h$SNP, beta = h$beta_o, varbeta = h$se_o^2, position = h$BP, type = "cc",
             N = q$outcome_N, s = q$outcome_s)
  coloc::check_dataset(d1, suffix = "Gout")
  coloc::check_dataset(d2, suffix = "Outcome")
  abf <- function(p12) {
    invisible(utils::capture.output(r <- suppressWarnings(
      coloc::coloc.abf(d1, d2, p1 = P1, p2 = P2, p12 = p12))))
    r
  }
  getpp <- function(r) vapply(0:4, function(k) as.numeric(r$summary[[sprintf("PP.H%d.abf", k)]]), numeric(1))
  main <- abf(P12)
  grid <- do.call(rbind, lapply(P12_GRID, function(p) {
    v <- getpp(if (isTRUE(all.equal(p, P12))) main else abf(p))
    data.frame(Window_ID = w$Window_ID, p1 = P1, p2 = P2, p12 = p,
               PP.H0 = v[1], PP.H1 = v[2], PP.H2 = v[3], PP.H3 = v[4], PP.H4 = v[5], stringsAsFactors = FALSE)
  }))
  rs <- as.data.frame(main$results, stringsAsFactors = FALSE)
  top <- which.max(rs$SNP.PP.H4)
  look <- function(snp) { i <- match(snp, h$SNP); if (is.na(i)) c(NA_real_, NA_real_) else c(h$p_g[i], h$p_o[i]) }
  rep_p <- look(w$Rep_Lead)
  list(pp = getpp(main), nsnps = as.numeric(main$summary[["nsnps"]]), grid = grid,
       top_SNP = as.character(rs$snp[top]), top_PP = rs$SNP.PP.H4[top], rep_gout_P = rep_p[1], rep_out_P = rep_p[2])
}

# ==================== 3. Inputs ====================
if (!requireNamespace("coloc", quietly = TRUE)) stop("Package 'coloc' is not installed")
if (dir.exists(RES_DIR) && length(list.files(RES_DIR, all.files = TRUE, no.. = TRUE)) > 0L)
  stop("Output folder is not empty, refusing to overwrite: ", RES_DIR)

W <- rd(file.path(PREP_DIR, "windows.tsv"),
        c("Pair", "Gout_definition", "Outcome", "Window_ID", "CHR", "start", "end", "Rep_Lead", "Rep_POS",
          "Lead_SNPs", "Genes_in_window", "Leads_in_window"),
        chr = c("Window_ID", "CHR", "Rep_Lead", "Lead_SNPs", "Lead_POS", "Genes", "Genes_in_window", "Leads_in_window"))
Q <- rd(file.path(PREP_DIR, "window_qc.tsv"),
        c("Window_ID", "status", "n_used", "n_palindromic", "n_palin_rescued", "gout_N", "gout_s", "outcome_N", "outcome_s"),
        chr = "Window_ID")
LD <- rd(file.path(PREP_DIR, "window_lead_ld.tsv"),
         c("Window_ID", "gout_lead", "gout_lead_POS", "gout_lead_P", "outcome_lead", "outcome_lead_POS",
           "outcome_lead_P", "dist_kb", "r2_1000G"),
         chr = c("Window_ID", "gout_lead", "outcome_lead", "r2_note"))
LK <- rd(file.path(PREP_DIR, "locus_links.tsv"),
         c("Pair", "Window_A", "Window_B", "same_lead", "r2_1000G"),
         chr = c("Window_A", "Window_B", "gout_lead_A", "gout_lead_B", "r2_note"))
if (!all(W$Pair %in% PAIRS)) stop("Unexpected pair in windows.tsv")
if (anyDuplicated(W$Window_ID)) stop("Duplicated Window_ID in windows.tsv")
if (!setequal(W$Window_ID, Q$Window_ID) || !setequal(W$Window_ID, LD$Window_ID))
  stop("windows.tsv, window_qc.tsv and window_lead_ld.tsv disagree on Window_ID")

# Windows with fewer than ten harmonized SNPs are excluded before locus grouping.
W <- W[!W$Window_ID %in% Q$Window_ID[Q$status == "skipped_<10_SNPs"], , drop = FALSE]
if (!nrow(W)) stop("No windows remain after SNP-count filtering")
Q <- Q[Q$Window_ID %in% W$Window_ID, , drop = FALSE]
if (any(Q$status != "ok")) stop("Window not ok in window_qc.tsv")
LK <- LK[LK$Window_A %in% W$Window_ID & LK$Window_B %in% W$Window_ID, , drop = FALSE]
LK$r2_1000G <- num(LK$r2_1000G)
LK$linked <- LK$same_lead == 1 | (!is.na(LK$r2_1000G) & LK$r2_1000G >= LOCUS_R2)
for (k in c("start", "end", "Rep_POS")) W[[k]] <- num(W[[k]])
for (k in c("n_used", "gout_N", "gout_s", "outcome_N", "outcome_s")) Q[[k]] <- num(Q[[k]])
for (k in c("gout_lead_POS", "gout_lead_P", "outcome_lead_POS", "outcome_lead_P", "dist_kb", "r2_1000G")) LD[[k]] <- num(LD[[k]])

# ==================== 4. Run every window ====================
rows <- list(); grids <- list()
pairs <- unique(W$Pair)
for (pair in pairs) {
  wp <- W[W$Pair == pair, , drop = FALSE]
  message("== ", pair, " | ", nrow(wp), " windows")
  for (i in seq_len(nrow(wp))) {
    w <- wp[i, , drop = FALSE]
    q <- Q[Q$Window_ID == w$Window_ID, , drop = FALSE]
    ld <- LD[LD$Window_ID == w$Window_ID, , drop = FALSE]
    r <- run_window(w, q, file.path(PREP_DIR, "harm"))
    pp <- r$pp
    rows[[length(rows) + 1L]] <- data.frame(
      Pair = pair, Gout_definition = w$Gout_definition, Outcome = w$Outcome, Window_ID = w$Window_ID,
      CHR = w$CHR, start = w$start, end = w$end, Genes_in_window = w$Genes_in_window,
      Rep_Lead = w$Rep_Lead, Rep_POS = w$Rep_POS, Lead_SNPs = w$Lead_SNPs, Leads_in_window = w$Leads_in_window,
      nsnps = r$nsnps, n_palindromic = q$n_palindromic, n_palin_rescued = q$n_palin_rescued,
      PP.H0 = pp[1], PP.H1 = pp[2], PP.H2 = pp[3], PP.H3 = pp[4], PP.H4 = pp[5],
      Coloc_result = classify(pp[4], pp[5]), top_SNP = r$top_SNP, top_SNP_PP.H4 = r$top_PP,
      gout_lead = ld$gout_lead, gout_lead_POS = ld$gout_lead_POS, gout_lead_P = ld$gout_lead_P,
      outcome_lead = ld$outcome_lead, outcome_lead_POS = ld$outcome_lead_POS, outcome_lead_P = ld$outcome_lead_P,
      gout_lead_outcome_dist_kb = ld$dist_kb, gout_lead_outcome_r2_1000G = ld$r2_1000G,
      Rep_Lead_gout_P = r$rep_gout_P, Rep_Lead_outcome_P = r$rep_out_P,
      Min_p12_H4_ge_0.8 = min_p12_h4(pp[5]),
      H3_gt_H4_all_p12 = all(r$grid$PP.H3 > r$grid$PP.H4), stringsAsFactors = FALSE)
    grids[[length(grids) + 1L]] <- r$grid
  }
}
RES <- do.call(rbind, rows)
RES <- RES[order(match(RES$Pair, pairs), num(RES$CHR), RES$start), , drop = FALSE]

# ==================== 5. Locus grouping ====================
# Same pair, gout min-P SNPs identical or r2 >= LOCUS_R2. The window with the highest PP.H4 represents the locus.
RES$Locus_ID <- NA_character_; RES$Locus_label <- NA_character_
RES$locus_start <- NA_real_; RES$locus_end <- NA_real_; RES$locus_lead_SNPs <- NA_character_
RES$is_rep_window <- FALSE; RES$n_windows_in_locus <- NA_integer_; RES$locus_member_windows <- NA_character_
for (pair in pairs) {
  ix <- which(RES$Pair == pair)
  ids <- RES$Window_ID[ix]
  parent <- seq_along(ids)
  find <- function(x) { while (parent[x] != x) x <- parent[x]; x }
  lk <- LK[LK$Pair == pair & LK$linked, , drop = FALSE]
  for (k in seq_len(nrow(lk))) {
    ra <- find(match(lk$Window_A[k], ids)); rb <- find(match(lk$Window_B[k], ids))
    if (ra != rb) parent[rb] <- ra
  }
  root <- vapply(seq_along(ids), find, integer(1))
  loci <- lapply(unique(root), function(rt) {
    m <- ix[root == rt]
    o <- order(-RES$PP.H4[m], -RES$PP.H3[m], ifelse(is.finite(RES$gout_lead_P[m]), RES$gout_lead_P[m], 1), RES$Window_ID[m])
    list(members = m, rep = m[o[1]])
  })
  reps <- vapply(loci, function(g) g$rep, integer(1))
  ord <- order(num(RES$CHR[reps]), RES$start[reps])
  for (n in seq_along(ord)) {
    g <- loci[[ord[n]]]
    mem <- g$members[order(RES$start[g$members])]
    RES$Locus_ID[mem] <- sprintf("%s_L%03d", pair, n)
    RES$Locus_label[mem] <- paste(unique(unlist(strsplit(RES$Genes_in_window[mem], "/", fixed = TRUE))), collapse = "/")
    RES$locus_start[mem] <- min(RES$start[mem]); RES$locus_end[mem] <- max(RES$end[mem])
    RES$locus_lead_SNPs[mem] <- paste(unique(unlist(strsplit(RES$Lead_SNPs[mem], ";", fixed = TRUE))), collapse = ";")
    RES$n_windows_in_locus[mem] <- length(mem)
    RES$locus_member_windows[mem] <- paste(RES$Window_ID[mem], collapse = ";")
    RES$is_rep_window[g$rep] <- TRUE
  }
  message(pair, ": ", length(ids), " windows -> ", length(loci), " loci")
}

# ==================== 6. Outputs ====================
OUT <- file.path(RES_DIR, "main")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
LOCI <- RES[RES$is_rep_window, , drop = FALSE]
wr(RES, file.path(OUT, "coloc_window_results.csv"))
wr(LOCI, file.path(OUT, "coloc_locus_results.csv"))
wr(do.call(rbind, grids), file.path(OUT, "coloc_prior_sensitivity_long.csv"))
print(table(LOCI$Pair, factor(LOCI$Coloc_result, c("Shared (strong)", "Shared (moderate)", "Distinct", "Inconclusive"))))
utils::capture.output(print(utils::sessionInfo()), file = file.path(RES_DIR, "sessionInfo.txt"))
message("DONE: ", RES_DIR)
