# ============================================================
# Reverse Steiger-pass MR-RAPS
# Same input and SNP selection as the reverse MR-PRESSO script:
#   Exposure = disease (CKD, CAD, VHD, HF, CA)  -> beta.exposure / se.exposure
#   Outcome  = GOUT                                   -> beta.outcome  / se.outcome
# Uses SNPs already selected in Reverse_Steiger_SNP_results.csv
# Does not re-run Steiger filtering or touch MR-PRESSO results.
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
})

root    <- "02_mr/results"
in_file <- file.path(root, "2.reverse_steiger", "Reverse_Steiger_SNP_results.csv")
out_dir <- file.path(root, "2.reverse_steiger", "MR_RAPS")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

versions <- c("no_UA", "with_UA")
traits   <- c("CKD", "CAD", "VHD", "HF", "CA")
min_snps <- 3L   # MR-RAPS runs with >= 3 SNPs; tau2 is unstable with very few SNPs

# MR-RAPS specifications. "Main" = TwoSampleMR::default_parameters()
# (over.dispersion = TRUE, loss.function = "huber", shrinkage = FALSE),
# i.e. the same setting as mr_raps in the forward TwoSampleMR analysis.
raps_specs <- data.table(
  Spec            = c("Main_huber_OD", "l2_OD", "tukey_OD"),
  over.dispersion = c(TRUE, TRUE, TRUE),
  loss.function   = c("huber", "l2", "tukey"),
  shrinkage       = c(FALSE, FALSE, FALSE)
)

if (!file.exists(in_file)) stop("Input file missing: ", in_file)
if (!requireNamespace("mr.raps", quietly = TRUE)) stop("Install mr.raps first")

raps_version <- as.character(utils::packageVersion("mr.raps"))
raps_formals <- names(formals(mr.raps::mr.raps))
raps_new_api <- "data" %in% raps_formals          # mr.raps >= 0.4: mr.raps(data, ...)
message("mr.raps ", raps_version, " | API: ", if (raps_new_api) "data.frame (>= 0.4)" else "vectors (0.2.x)")

# ---- input (identical handling to the MR-PRESSO script) ----
iv <- fread(in_file, showProgress = FALSE)
required <- c("gout_definition", "Exposure", "SNP", "Steiger_pass",
              "beta.exposure", "se.exposure", "beta.outcome", "se.outcome")
missing <- setdiff(required, names(iv))
if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))

parse_bool <- function(x) tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")
merge_rows <- function(lst) if (length(lst)) rbindlist(lst, use.names = TRUE, fill = TRUE) else data.table()

iv[, `:=`(
  gout_definition = trimws(as.character(gout_definition)),
  Exposure        = toupper(trimws(as.character(Exposure))),
  SNP             = trimws(as.character(SNP)),
  Steiger_pass    = parse_bool(Steiger_pass)
)]
iv[Exposure == "HVD", Exposure := "VHD"]
for (nm in c("beta.exposure", "se.exposure", "beta.outcome", "se.outcome")) {
  iv[, (nm) := suppressWarnings(as.numeric(get(nm)))]
}

# ---- one MR-RAPS fit; works with both mr.raps APIs ----
run_raps <- function(bx, by, sx, sy, od, loss, shrink) {
  if (raps_new_api) {
    d <- data.frame(beta.exposure = bx, beta.outcome = by, se.exposure = sx, se.outcome = sy)
    args <- list(data = d, diagnostics = FALSE, over.dispersion = od, loss.function = loss)
    if ("shrinkage" %in% raps_formals) args$shrinkage <- shrink
    do.call(mr.raps::mr.raps, args)
  } else {
    if (isTRUE(shrink)) stop("shrinkage = TRUE needs mr.raps >= 0.4")
    mr.raps::mr.raps(b_exp = bx, b_out = by, se_exp = sx, se_out = sy,
                     over.dispersion = od, loss.function = loss, diagnosis = FALSE)
  }
}
num1 <- function(x) if (is.null(x) || !length(x)) NA_real_ else as.numeric(x[1])

all_main <- list(); all_audit <- list()

for (v in versions) {
  for (disease in traits) {
    id   <- paste(v, disease, sep = "_")
    gwas <- if (v == "with_UA") "GOUT GWAS 1" else "GOUT GWAS 2"
    grp    <- copy(iv[gout_definition == v & Exposure == disease])
    passed <- grp[Steiger_pass == TRUE]
    valid  <- passed[
      !is.na(SNP) & nzchar(SNP) &
        is.finite(beta.exposure) & is.finite(beta.outcome) &
        is.finite(se.exposure) & is.finite(se.outcome) &
        se.exposure > 0 & se.outcome > 0
    ]

    audit <- data.table(
      Gout_definition = v, GWAS = gwas, Exposure = disease, Outcome = "GOUT",
      N_input = nrow(grp), N_steiger_pass = nrow(passed), N_valid = nrow(valid),
      N_specs_ok = 0L, Status = "", Error = ""
    )
    if (anyDuplicated(valid$SNP)) {
      audit[, `:=`(Status = "Skipped: duplicated SNP IDs", Error = "Duplicated SNP identifiers in valid input")]
      all_audit[[id]] <- audit
      next
    }
    if (nrow(valid) < min_snps) {
      audit[, Status := paste0("Skipped: fewer than ", min_snps, " valid Steiger-pass SNPs")]
      all_audit[[id]] <- audit
      next
    }
    message("MR-RAPS: ", id, " | SNPs=", nrow(valid))

    errs <- character()
    for (k in seq_len(nrow(raps_specs))) {
      sp <- raps_specs[k]
      warns <- character()
      fit <- withCallingHandlers(
        tryCatch(
          suppressMessages(run_raps(valid$beta.exposure, valid$beta.outcome,
                                    valid$se.exposure, valid$se.outcome,
                                    sp$over.dispersion, sp$loss.function, sp$shrinkage)),
          error = function(e) e),
        warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }
      )
      if (inherits(fit, "error")) {
        errs <- c(errs, paste0(sp$Spec, ": ", conditionMessage(fit)))
        next
      }
      b  <- num1(fit$beta.hat)
      se <- num1(fit$beta.se)
      all_main[[paste(id, sp$Spec)]] <- data.table(
        Gout_definition = v, GWAS = gwas, Exposure = disease, Outcome = "GOUT",
        Method = "MR-RAPS", Spec = sp$Spec, over_dispersion = sp$over.dispersion,
        loss_function = sp$loss.function, shrinkage = sp$shrinkage,
        nsnp = nrow(valid), b = b, se = se,
        P_value = 2 * stats::pnorm(-abs(b / se)),
        tau2 = num1(fit$tau2.hat), tau2_se = num1(fit$tau2.se),
        Warning = paste(unique(warns), collapse = " | ")
      )
      audit[, N_specs_ok := N_specs_ok + 1L]
    }
    audit[, `:=`(
      Status = if (N_specs_ok == nrow(raps_specs)) "OK" else if (N_specs_ok > 0L) "Partial" else "Error",
      Error  = paste(errs, collapse = " | ")
    )]
    all_audit[[id]] <- audit
  }
}

main_dt  <- merge_rows(all_main)
audit_dt <- merge_rows(all_audit)

if (nrow(main_dt)) {
  main_dt[, `:=`(OR = exp(b), OR_LCI = exp(b - 1.96 * se), OR_UCI = exp(b + 1.96 * se))]
  # BH FDR within gout definition and RAPS specification (same grouping logic as MR-PRESSO)
  main_dt[, FDR_BH := p.adjust(P_value, method = "BH"), by = .(Gout_definition, Spec)]
  setorder(main_dt, Gout_definition, Spec, Exposure)
}

fwrite(main_dt,  file.path(out_dir, "Reverse_Steiger_RAPS_Main_MR.csv"), na = "")
fwrite(audit_dt, file.path(out_dir, "Reverse_Steiger_RAPS_Audit.csv"),   na = "")
writeLines(c(
  paste("date:", format(Sys.time())),
  paste("input:", in_file),
  paste("mr.raps version:", raps_version, "| API:", if (raps_new_api) "data.frame" else "vectors"),
  paste("min_snps:", min_snps),
  "direction: Exposure = disease (beta.exposure), Outcome = GOUT (beta.outcome)",
  "SNPs: Steiger_pass == TRUE with finite beta and SE > 0 (as in MR-PRESSO script)",
  "specs:", capture.output(print(raps_specs)),
  "P value: two-sided normal, 2 * pnorm(-|b / se|)"
), file.path(out_dir, "Reverse_Steiger_RAPS_settings.txt"))

cat("\n--- MR-RAPS run summary ---\n")
print(audit_dt[, .(Gout_definition, Exposure, N_steiger_pass, N_valid, N_specs_ok, Status)])
if (nrow(main_dt)) print(main_dt[Spec == "Main_huber_OD", .(Gout_definition, Exposure, nsnp, b, se, P_value, OR, FDR_BH)])
cat("\nSaved in: ", out_dir, "\n", sep = "")
