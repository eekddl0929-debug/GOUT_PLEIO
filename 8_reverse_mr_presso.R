# ============================================================
# Reverse Steiger-pass MR-PRESSO
# Uses SNPs already selected in Reverse_Steiger_SNP_results.csv
# Does not re-run Steiger filtering or overwrite previous results.
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(MRPRESSO)
})

root <- "02_mr/results"
in_file <- file.path(root, "2.reverse_steiger", "Reverse_Steiger_SNP_results.csv")
out_dir <- file.path(root, "2.reverse_steiger", "MR_PRESSO")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

versions <- c("no_UA", "with_UA")
traits <- c("CKD", "CAD", "VHD", "HF", "CA")
nb_distribution <- 10000L
signif_threshold <- 0.05
min_snps <- 4L

if (!file.exists(in_file)) stop("Input file missing: ", in_file)
if (!requireNamespace("MRPRESSO", quietly = TRUE)) stop("Install MRPRESSO first")

iv <- fread(in_file, showProgress = FALSE)
required <- c("gout_definition", "Exposure", "SNP", "Steiger_pass",
              "beta.exposure", "se.exposure", "beta.outcome", "se.outcome")
missing <- setdiff(required, names(iv))
if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))

parse_bool <- function(x) tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")
parse_p <- function(x) {
  # Keep the printed censoring string as well as a numeric threshold value.
  x <- trimws(as.character(x))
  as.numeric(sub("^\\s*<\\s*", "", x))
}
get_one <- function(x, key) if (!is.null(x) && key %in% names(x)) x[[key]] else NA
merge_rows <- function(lst) if (length(lst)) rbindlist(lst, use.names = TRUE, fill = TRUE) else data.table()

iv[, `:=`(
  gout_definition = trimws(as.character(gout_definition)),
  Exposure = toupper(trimws(as.character(Exposure))),
  SNP = trimws(as.character(SNP)),
  Steiger_pass = parse_bool(Steiger_pass)
)]
iv[Exposure == "HVD", Exposure := "VHD"]

for (nm in c("beta.exposure", "se.exposure", "beta.outcome", "se.outcome")) {
  iv[, (nm) := suppressWarnings(as.numeric(get(nm)))]
}

all_main <- list(); all_global <- list(); all_outlier <- list()
all_distortion <- list(); all_audit <- list()

for (v in versions) {
  for (disease in traits) {
    id <- paste(v, disease, sep = "_")
    gwas <- if (v == "with_UA") "GOUT GWAS 1" else "GOUT GWAS 2"
    grp <- copy(iv[gout_definition == v & Exposure == disease])
    passed <- grp[Steiger_pass == TRUE]
    valid <- passed[
      !is.na(SNP) & nzchar(SNP) &
        is.finite(beta.exposure) & is.finite(beta.outcome) &
        is.finite(se.exposure) & is.finite(se.outcome) &
        se.exposure > 0 & se.outcome > 0
    ]

    audit <- data.table(
      Gout_definition = v, GWAS = gwas, Exposure = disease,
      Outcome = "GOUT", N_input = nrow(grp),
      N_steiger_pass = nrow(passed), N_valid = nrow(valid),
      N_outliers = NA_integer_, Status = "", Error = ""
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

    # MR-PRESSO requires NbDistribution > nSNP; to resolve individual-outlier
    # significance at 0.05, nSNP/NbDistribution should be <= 0.05.
    sim_n <- as.integer(max(nb_distribution, ceiling(nrow(valid) / signif_threshold) + 1L))
    dat <- data.frame(
      SNP = valid$SNP,
      bx = valid$beta.exposure,
      bxse = valid$se.exposure,
      by = valid$beta.outcome,
      byse = valid$se.outcome,
      stringsAsFactors = FALSE
    )
    rownames(dat) <- dat$SNP
    message("MR-PRESSO: ", id, " | SNPs=", nrow(dat), " | simulations=", sim_n)

    ans <- tryCatch(
      MRPRESSO::mr_presso(
        BetaOutcome = "by", BetaExposure = "bx",
        SdOutcome = "byse", SdExposure = "bxse",
        OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
        data = dat, NbDistribution = sim_n,
        SignifThreshold = signif_threshold,
        seed = 20261104L
      ),
      error = function(e) e
    )
    if (inherits(ans, "error")) {
      audit[, `:=`(Status = "Error", Error = conditionMessage(ans))]
      all_audit[[id]] <- audit
      warning("MR-PRESSO error for ", id, ": ", conditionMessage(ans))
      next
    }

    base <- list(Gout_definition = v, GWAS = gwas,
                 Exposure = disease, Outcome = "GOUT")
    pr <- ans[["MR-PRESSO results"]]
    gl <- pr[["Global Test"]]
    global_p_text <- as.character(get_one(gl, "Pvalue"))
    all_global[[id]] <- data.table(
      Gout_definition = v, GWAS = gwas, Exposure = disease, Outcome = "GOUT",
      nsnp = nrow(dat), NbDistribution = sim_n,
      RSSobs = as.numeric(get_one(gl, "RSSobs")),
      Global_P_display = global_p_text,
      Global_P_numeric_bound = parse_p(global_p_text)
    )

    ot <- pr[["Outlier Test"]]
    if (!is.null(ot) && nrow(ot)) {
      ot <- as.data.frame(ot)
      snp_from_rows <- rownames(ot)
      if (is.null(snp_from_rows) || !all(snp_from_rows %in% dat$SNP)) {
        # The package preserves data-frame row names; a positional fallback is
        # valid only when every SNP appears in original order.
        if (nrow(ot) != nrow(dat)) stop("Outlier results cannot be aligned to SNPs for ", id)
        snp_from_rows <- dat$SNP
      }
      ot_p_text <- as.character(ot[["Pvalue"]])
      out <- data.table(
        Gout_definition = v, GWAS = gwas, Exposure = disease, Outcome = "GOUT",
        SNP = snp_from_rows,
        RSSobs = as.numeric(ot[["RSSobs"]]),
        Outlier_P_display = ot_p_text,
        Outlier_P_numeric_bound = parse_p(ot_p_text),
        Is_outlier = parse_p(ot_p_text) <= signif_threshold
      )
      all_outlier[[id]] <- out
      audit[, N_outliers := sum(out$Is_outlier, na.rm = TRUE)]
    } else {
      audit[, N_outliers := 0L]
    }

    main <- as.data.table(ans[["Main MR results"]])
    if (nrow(main)) {
      z <- data.table(
        Gout_definition = v, GWAS = gwas, Exposure = disease, Outcome = "GOUT",
        Analysis = as.character(main[["MR Analysis"]]),
        nsnp_input = nrow(dat),
        nsnp_used = ifelse(as.character(main[["MR Analysis"]]) == "Outlier-corrected",
                           nrow(dat) - audit$N_outliers, nrow(dat)),
        b = as.numeric(main[["Causal Estimate"]]),
        se = as.numeric(main[["Sd"]]),
        P_value = as.numeric(main[["P-value"]])
      )
      z[, `:=`(OR = exp(b), OR_LCI = exp(b - 1.96*se), OR_UCI = exp(b + 1.96*se))]
      # Important: package writes an NA corrected result when no outlier is removed.
      all_main[[id]] <- z
    }

    dst <- pr[["Distortion Test"]]
    if (!is.null(dst)) {
      dp <- as.character(get_one(dst, "Pvalue"))
      all_distortion[[id]] <- data.table(
        Gout_definition = v, GWAS = gwas, Exposure = disease, Outcome = "GOUT",
        Outlier_indices = paste(get_one(dst, "Outliers Indices"), collapse = ";"),
        Distortion_coefficient_percent = as.numeric(get_one(dst, "Distortion Coefficient")),
        Distortion_P_display = dp,
        Distortion_P_numeric_bound = parse_p(dp)
      )
    }
    audit[, Status := "OK"]
    all_audit[[id]] <- audit
  }
}

main_dt <- merge_rows(all_main)
global_dt <- merge_rows(all_global)
outlier_dt <- merge_rows(all_outlier)
distortion_dt <- merge_rows(all_distortion)
audit_dt <- merge_rows(all_audit)

# BH FDR for the returned MR-PRESSO point estimates, within GWAS and type
# (Raw and corrected separately). Missing corrected estimates remain NA.
if (nrow(main_dt)) {
  main_dt[, FDR_BH := p.adjust(P_value, method = "BH"),
          by = .(Gout_definition, Analysis)]
}

outputs <- list(
  Main_MR = main_dt,
  Global_Test = global_dt,
  Outlier_Test = outlier_dt,
  Distortion_Test = distortion_dt,
  Audit = audit_dt
)

for (nm in names(outputs)) {
  fwrite(outputs[[nm]], file.path(out_dir, paste0("Reverse_Steiger_PRESSO_", nm, ".csv")), na = "")
}

cat("\n--- MR-PRESSO run summary ---\n")
print(audit_dt[, .(Gout_definition, Exposure, N_steiger_pass, N_valid, N_outliers, Status)])
cat("\nSaved in: ", out_dir, "\n", sep = "")
