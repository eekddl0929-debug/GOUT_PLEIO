# Reverse MR: SNP-wise Steiger filtering and downstream MR sensitivity
# Required: TwoSampleMR, data.table
# Read the harmonized rows from 02_mr/6_reverse_mr_iv_selection.R.
# Reuse its rsq.exposure and rsq.outcome and the recorded sample counts.

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
})

root <- "02_mr/results"
res_dir <- file.path(root, "reverse_IV_selection")
out_dir <- file.path(root, "2.reverse_steiger")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
versions <- c("no_UA", "with_UA")
traits <- c("CKD", "CAD", "VHD", "HF", "CA")
primary_threshold <- 5e-8
hf_threshold <- 5e-6       # HF only: relaxed IV selection threshold
# HF variants are drawn from the existing 5e-6 clumped/harmonized IV group.
# All other traits use the 5e-8 group. Retain an exposure-P check if present.
method_list <- c("mr_ivw_mre", "mr_weighted_median", "mr_egger_regression", "mr_raps")
set.seed(20261104)

# ============================================================
# Sample information
# Binary reverse MR: exposure = disease, outcome = gout
# Five cardiorenal exposures
# ============================================================
va_sample_sizes <- c(CKD = 432642, CAD = 417274, CA = 394665,
                     HF = 443760, VHD = 427039)
outcome_ncase <- c(CKD = 63705, CAD = 141465, CA = 147555,
                   HF = 4705, VHD = 32458)
outcome_prevalence <- c(CKD = 0.09, CAD = 0.05, CA = 0.03,
                        HF = 0.02, VHD = 0.025)
gout_total <- c(no_UA = 339232, with_UA = 402848)
gout_ncase <- c(no_UA = 11245, with_UA = 11245)
gout_ncontrol <- c(no_UA = 327987, with_UA = 391603)
gout_prevalence <- 0.03

if (!all(names(va_sample_sizes) %in% names(outcome_ncase)) ||
    !all(names(va_sample_sizes) %in% names(outcome_prevalence)))
  stop("Incomplete disease sample/prevalence metadata")
if (any(outcome_ncase <= 0) || any(outcome_ncase >= va_sample_sizes))
  stop("Disease case counts must be between zero and total N")
if (any(gout_ncase + gout_ncontrol != gout_total))
  stop("Gout case + control counts do not equal total N")
if (any(outcome_prevalence <= 0 | outcome_prevalence >= 1) ||
    gout_prevalence <= 0 || gout_prevalence >= 1)
  stop("Population prevalence assumptions must be in (0,1)")

meta <- CJ(gout_definition = versions, trait = names(va_sample_sizes), sorted = FALSE)
meta[, `:=`(
  ncase_trait = as.numeric(outcome_ncase[trait]),
  ncontrol_trait = as.numeric(va_sample_sizes[trait] - outcome_ncase[trait]),
  prevalence_trait = as.numeric(outcome_prevalence[trait]),
  ncase_gout = as.numeric(gout_ncase[gout_definition]),
  ncontrol_gout = as.numeric(gout_ncontrol[gout_definition]),
  prevalence_gout = as.numeric(gout_prevalence)
)]
fwrite(meta, file.path(out_dir, "Reverse_Steiger_Sample_Metadata.csv"))
message("Sample metadata loaded: ", nrow(meta))

# Precomputed R2 values are used; no EAF or allele frequency is inferred.
parse_bool <- function(x) tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes")

all_snp <- list(); all_mr <- list(); all_loo <- list(); all_audit <- list()
all_heterogeneity <- list(); all_pleiotropy <- list()
for (v in versions) {
  iv_file <- file.path(res_dir, "Reverse_IV_selection_Steiger.csv")
  if (!file.exists(iv_file)) stop("Missing reverse harmonized IV list: ", iv_file)
  # Map the step 6 output columns to the names used below.
  iv <- fread(iv_file, showProgress = FALSE)[
    Outcome == (if (v == "with_UA") "Gout GWAS 1" else "Gout GWAS 2"),
    .(outcome = Exposure, threshold = P_threshold, SNP, mr_keep,
      beta.exposure = Beta_exposure, se.exposure = SE_exposure, pval.exposure = P_exposure,
      beta.outcome = Beta_outcome, se.outcome = SE_outcome, pval.outcome = P_outcome,
      rsq.exposure = R2_exposure, rsq.outcome = R2_outcome,
      steiger_dir = Correct_direction, steiger_pval = Steiger_P)
  ]
  required_iv <- c("outcome", "threshold", "SNP", "beta.exposure", "se.exposure",
                   "beta.outcome", "se.outcome")
  if (length(setdiff(required_iv, names(iv))))
    stop("Missing IV columns in ", iv_file, ": ", paste(setdiff(required_iv, names(iv)), collapse=", "))
  iv[, `:=`(outcome = trimws(as.character(outcome)),
            threshold = trimws(as.character(threshold)),
            SNP = trimws(as.character(SNP)))]
  # Keep all relevant threshold groups; select them separately by trait below.
  # Convert threshold strings such as "5e-6 (relaxed)" to their leading number.
  iv[, threshold_num := suppressWarnings(as.numeric(
    sub("^([0-9.]+[eE][+-]?[0-9]+|[0-9.]+).*", "\\1", threshold)
  ))]
  if ("analysis_set" %in% names(iv)) {
    iv[, analysis_set := trimws(as.character(analysis_set))]
    iv <- iv[is.na(analysis_set) | analysis_set == "primary"]
  }
  iv <- iv[outcome %chin% traits]
  if ("mr_keep" %in% names(iv)) iv <- iv[parse_bool(mr_keep)]
  if ("remove" %in% names(iv)) iv <- iv[!parse_bool(remove)]
  if ("ambiguous" %in% names(iv)) iv <- iv[!parse_bool(ambiguous)]
  if (!nrow(iv)) stop("No relevant IVs in ", iv_file)

  # Trait-specific selection from the EXISTING clumped/harmonized groups.
  # HF uses the "5e-6 (relaxed)" group, without an extra 1e-6 filter.
  iv_subsets <- setNames(vector("list", length(traits)), traits)
  iv_sources <- setNames(rep(NA_character_, length(traits)), traits)
  for (tr in traits) {
    tr_iv <- iv[outcome == tr]
    cut <- if (tr == "HF") hf_threshold else primary_threshold
    selected <- tr_iv[is.finite(threshold_num) &
                        abs(log10(threshold_num / cut)) < 1e-9]
    n_group <- nrow(selected)
    if (n_group > 0L && "pval.exposure" %in% names(selected)) {
      selected[, pval.exposure := suppressWarnings(as.numeric(pval.exposure))]
      selected <- selected[is.finite(pval.exposure) & pval.exposure <= cut]
    }
    iv_subsets[[tr]] <- selected
    iv_sources[[tr]] <- if (n_group) {
      paste0("Existing clumped group P<=", format(cut, scientific=TRUE))
    } else {
      "Requested threshold group unavailable"
    }
    message(v, "/", tr, ": threshold=", format(cut, scientific=TRUE),
            "; group rows=", n_group, "; selected=", nrow(selected),
            "; source=", iv_sources[[tr]])
    if (tr == "HF" && !n_group) {
      warning(v, "/HF: no 5e-6 group in ", iv_file,
              "; available threshold labels: ",
              paste(unique(tr_iv$threshold), collapse=", "))
    }
  }

  required_r2 <- c("rsq.exposure", "rsq.outcome")
  missing_r2 <- setdiff(required_r2, names(iv))
  if (length(missing_r2)) stop(
    "Precomputed SNP R2 missing in ", iv_file, ": ",
    paste(missing_r2, collapse = ", "),
    ". Cannot recalculate liability-scale R2 without outcome EAF."
  )
  for (z in required_r2) iv[, (z) := suppressWarnings(as.numeric(get(z)))]
  message(v, ": using R2 from Reverse_IV_selection_Steiger.csv.")

  for (o in traits) {
    x <- copy(iv_subsets[[o]])
    selected_cut <- if (o == "HF") hf_threshold else primary_threshold
    m <- meta[gout_definition == v & trait == o]
    audit <- data.table(Gout_definition = v, Exposure = o,
                        Outcome = ifelse(v == "with_UA", "GOUT GWAS 1", "GOUT GWAS 2"),
                        N_input_IV = nrow(x), N_steiger_assessable = 0L,
                        N_steiger_pass = 0L,
                        IV_P_threshold = selected_cut, IV_source = iv_sources[[o]],
                        Status = "")
    if (nrow(m) != 1L) {
      audit[, Status := "Not analyzed: missing disease Ncase / population prevalence metadata"]
      all_audit[[paste(v,o)]] <- audit
      warning("Skipping ", v, " / ", o, ": no sample/prevalence metadata supplied")
      next
    }
    if (!nrow(x)) {
      audit[, Status := paste0("No eligible IV at P <= ", format(selected_cut, scientific=TRUE),
                               "; no Steiger/MR estimate") ]
      all_audit[[paste(v,o)]] <- audit
      next
    }
    if (anyDuplicated(x$SNP)) stop("Duplicate SNPs in ", v, "/", o, "; inspect Reverse_IV_selection_Steiger.csv")
    # Use the precomputed R2 columns from the supplied IV selection.

    # Save original Steiger annotations to enable side-by-side audit.
    if ("steiger_dir" %in% names(x)) {
      x[, steiger_dir_original := as.character(steiger_dir)]
    } else x[, steiger_dir_original := NA_character_]
    if ("steiger_pval" %in% names(x)) {
      x[, steiger_pval_original := suppressWarnings(as.numeric(steiger_pval))]
    } else x[, steiger_pval_original := NA_real_]

    for (z in c("beta.exposure", "se.exposure", "beta.outcome", "se.outcome",
                "rsq.exposure", "rsq.outcome")) {
      x[, (z) := suppressWarnings(as.numeric(get(z)))]
    }
    x[, `:=`(IV_P_threshold = selected_cut, IV_source = iv_sources[[o]],
             gout_definition = v,
             Exposure = o,
             Outcome = audit$Outcome,
             ncase.exposure = m$ncase_trait,
             ncontrol.exposure = m$ncontrol_trait,
             prevalence.exposure = m$prevalence_trait,
             ncase.outcome = m$ncase_gout,
             ncontrol.outcome = m$ncontrol_gout,
             prevalence.outcome = m$prevalence_gout,
             effective_n.exposure = 4*m$ncase_trait*m$ncontrol_trait /
               (m$ncase_trait+m$ncontrol_trait),
             effective_n.outcome = 4*m$ncase_gout*m$ncontrol_gout /
               (m$ncase_gout+m$ncontrol_gout),
             R2_source = "Reverse_IV_selection_Steiger.csv")]

    ok <- with(x,
               is.finite(rsq.exposure) & is.finite(rsq.outcome) &
                 rsq.exposure >= 0 & rsq.exposure < 1 &
                 rsq.outcome >= 0 & rsq.outcome < 1 &
                 is.finite(effective_n.exposure) & effective_n.exposure > 3 &
                 is.finite(effective_n.outcome) & effective_n.outcome > 3
    )
    x[, steiger_assessable := ok]
    valid <- which(ok)
    x[, `:=`(steiger_dir = NA, steiger_pval = NA_real_)]
    if (length(valid)) {
      st <- copy(x[valid])
      st[, `:=`(id.exposure = paste0(v, "_", o),
                id.outcome = paste0(v, "_GOUT"),
                exposure = o, outcome = "GOUT",
                units.exposure = "log odds", units.outcome = "log odds")]
      # TwoSampleMR uses existing rsq columns rather than estimating from EAF;
      # uses supplied effective_n values for Steiger significance test.
      st <- tryCatch(TwoSampleMR::steiger_filtering(as.data.frame(st)),
                     error = function(e) stop("Steiger test failed for ", v, "/", o,
                                              ": ", conditionMessage(e)))
      x[valid, `:=`(steiger_dir = as.logical(st$steiger_dir),
                    steiger_pval = as.numeric(st$steiger_pval))]
    }
    # Only assessed and rsq(exposure)>rsq(outcome) passes, not just p<0.05.
    x[, Steiger_pass := !is.na(steiger_dir) & steiger_dir]
    x[, Steiger_reason := fifelse(!steiger_assessable, "Missing/invalid precomputed R2 or effective N",
                                  fifelse(is.na(steiger_dir), "R2 / direction not assessable",
                                          fifelse(Steiger_pass, "Pass", "R2_exposure <= R2_outcome")))]
    audit[, `:=`(N_steiger_assessable = sum(!is.na(x$steiger_dir)),
                 N_steiger_pass = sum(x$Steiger_pass),
                 Status = ifelse(sum(x$Steiger_pass) == 0, "No Steiger-pass SNPs", "OK"))]
    all_audit[[paste(v,o)]] <- audit
    all_snp[[paste(v,o)]] <- copy(x)
    passed <- x[Steiger_pass == TRUE]
    if (!nrow(passed)) next
    # Re-estimate the MR using exactly Steiger-pass instruments (no re-clumping).
    dat <- as.data.frame(passed)
    dat$exposure <- o; dat$outcome <- "GOUT"
    dat$id.exposure <- paste0(v, "_", o); dat$id.outcome <- paste0(v, "_GOUT")
    dat$mr_keep <- TRUE
    methods_run <- method_list
    if (nrow(dat) < 3) methods_run <- "mr_ivw_mre"
    if (nrow(dat) == 1) methods_run <- character(0)
    if (length(methods_run)) {
      mrres <- tryCatch(TwoSampleMR::mr(dat, method_list = methods_run),
                        error = function(e) { warning("MR failed for ",v,"/",o,": ",conditionMessage(e)); NULL })
      if (!is.null(mrres) && nrow(mrres)) {
        z <- as.data.table(mrres)
        z[, `:=`(Gout_definition = v, Exposure = audit$Exposure,
                 Outcome = audit$Outcome, Analysis = "Steiger pass only",
                 IV_P_threshold = selected_cut, IV_source = iv_sources[[o]],
                 OR = exp(b), OR_LCI = exp(b - 1.96*se), OR_UCI = exp(b + 1.96*se))]
        all_mr[[paste(v,o)]] <- z
      }
    }
    if (nrow(dat) >= 3) {
      het <- tryCatch(TwoSampleMR::mr_heterogeneity(
        dat, method_list = c("mr_ivw_mre", "mr_egger_regression")),
        error = function(e) { warning("Heterogeneity failed ", v, "/", o, ": ", conditionMessage(e)); NULL })
      if (!is.null(het) && nrow(het)) {
        z <- as.data.table(het)
        z[, `:=`(Gout_definition = v, Exposure = audit$Exposure, Outcome = audit$Outcome,
                 IV_P_threshold = selected_cut)]
        all_heterogeneity[[paste(v,o)]] <- z
      }
      pleio <- tryCatch(TwoSampleMR::mr_pleiotropy_test(dat),
                        error = function(e) { warning("Egger intercept failed ",v,"/",o,": ", conditionMessage(e)); NULL })
      if (!is.null(pleio) && nrow(pleio)) {
        z <- as.data.table(pleio)
        z[, `:=`(Gout_definition = v, Exposure = audit$Exposure, Outcome = audit$Outcome,
                 IV_P_threshold = selected_cut)]
        all_pleiotropy[[paste(v,o)]] <- z
      }
    }
    if (nrow(dat) >= 4) {
      lo <- tryCatch(TwoSampleMR::mr_leaveoneout(dat, method = TwoSampleMR::mr_ivw_mre),
                     error = function(e) {warning("LOO failed ",v,"/",o,": ",conditionMessage(e)); NULL})
      if (!is.null(lo) && nrow(lo)) {
        z <- as.data.table(lo)
        z[, `:=`(Gout_definition = v, Exposure = audit$Exposure, Outcome = audit$Outcome,
                 IV_P_threshold = selected_cut)]
        all_loo[[paste(v,o)]] <- z
      }
    }
  }
}
combine <- function(x) if (length(x)) rbindlist(x, use.names = TRUE, fill = TRUE) else data.table()
snp_result <- combine(all_snp)
mr_result <- combine(all_mr)
loo_result <- combine(all_loo)
audit_result <- combine(all_audit)
het_result <- combine(all_heterogeneity)
pleio_result <- combine(all_pleiotropy)
if (!nrow(snp_result)) stop("No SNPs passed input selection; inspect IV data")

# BH FDR within gout definition and estimator across outcomes (consistent with the prior figure).
if (nrow(mr_result)) {
  mr_result[, FDR_BH := p.adjust(pval, method = "BH"), by = .(Gout_definition, method)]
  setorder(mr_result, Gout_definition, Exposure, method)
}
setorder(snp_result, gout_definition, Exposure, SNP)
setorder(audit_result, Gout_definition, Exposure)

fwrite(snp_result, file.path(out_dir,"Reverse_Steiger_SNP_results.csv"), na="")
if (nrow(mr_result)) fwrite(mr_result, file.path(out_dir,"Reverse_Steiger_MR_results.csv"), na="")
if (nrow(loo_result)) fwrite(loo_result, file.path(out_dir,"Reverse_Steiger_LOO_results.csv"), na="")
fwrite(audit_result, file.path(out_dir,"Reverse_Steiger_Audit.csv"), na="")
if (nrow(het_result)) fwrite(het_result, file.path(out_dir,"Reverse_Steiger_Heterogeneity.csv"), na="")
if (nrow(pleio_result)) fwrite(pleio_result, file.path(out_dir,"Reverse_Steiger_Egger_Intercept.csv"), na="")
