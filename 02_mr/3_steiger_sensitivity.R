# =========================================================================
# Sensitivity analyses of forward MR (Steiger-filtered instruments)
#  Cochran's Q / I², Egger intercept, Qj, MR-PRESSO, Leave-one-out
# =========================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(tidyverse)
  library(TwoSampleMR)
})
if (!requireNamespace("MRPRESSO", quietly = TRUE)) stop("Package MRPRESSO is required.")

# ---- 0. Settings ---------------------------------------------------------
study <- Sys.getenv("GOUT", "GOUT_with_UA")
gwas_label     <- if (study == "GOUT_with_UA") "GOUT GWAS 1" else "GOUT GWAS 2"
out_result     <- paste0("02_mr/results/", study, "/")
instrument_set <- "steiger_filtered"  # "steiger_filtered" or "all_harmonized"
outcome_ids    <- c("CKD", "CAD", "HF", "HVD", "CA")   # use c("CKD") for a test run
outcome_label  <- c(CKD = "CKD", CAD = "CAD", HF = "HF", HVD = "VHD", CA = "CA")

n_sim         <- 10000
presso_thr    <- 0.05
presso_seed   <- 20261017
z_cut         <- 3                    # threshold for heterogeneous variants: |z| >= 3 (Qj >= 9)

steiger_dir <- file.path(out_result, "2.steiger")
har_keep    <- file.path(out_result, "1.harmonize/use")
result_dir  <- if (instrument_set == "steiger_filtered") file.path(steiger_dir, "result") else
  file.path(out_result, "3.mr/result_all_instruments")
presso_dir  <- file.path(result_dir, "mr_presso_raw")
for (p in c(result_dir, presso_dir)) dir.create(p, showWarnings = FALSE, recursive = TRUE)

# ---- 1. Functions --------------------------------------------------------
load_dat <- function(id, lab) {
  f <- if (instrument_set == "steiger_filtered")
    file.path(steiger_dir, paste0(id, "_steiger_filtered_data.rds")) else
      file.path(har_keep, paste0(id, "_harmonized_mr_keep.rds"))
  if (!file.exists(f)) { message("File not found, skipped: ", f); return(NULL) }
  d <- as.data.frame(readRDS(f))
  d <- d[d$mr_keep %in% TRUE, ]
  if (nrow(d) < 4) { message(lab, ": fewer than 4 SNPs, skipped"); return(NULL) }
  d$outcome <- lab
  d
}
i2      <- function(Q, df) max(0, (Q - df) / Q) * 100
nz      <- function(x) if (is.null(x) || length(x) == 0) NA else x
get_col <- function(df, nm) df[[grep(paste0("^", nm, "$"), names(df), ignore.case = TRUE, value = TRUE)[1]]]

# ---- 2. Analysis of each outcome -----------------------------------------
het_list <- qj_list <- presso_sum_list <- presso_snp_list <- list()
loo_list <- list()

for (id in outcome_ids) {
  lab <- outcome_label[[id]]
  dat <- load_dat(id, lab)
  if (is.null(dat)) next
  n <- nrow(dat)
  cat("\n=====", gwas_label, "|", lab, "| SNPs:", n, "|", instrument_set, "=====\n")

  ## 2-1. Cochran's Q / I² / Egger intercept
  het   <- mr_heterogeneity(dat)    # default: IVW and MR-Egger
  q_ivw <- het[het$method == "Inverse variance weighted", ]
  q_egg <- het[het$method == "MR Egger", ]
  ple   <- mr_pleiotropy_test(dat)
  w_x   <- 1 / dat$se.exposure^2
  q_gx  <- sum(w_x * (dat$beta.exposure - sum(w_x * dat$beta.exposure) / sum(w_x))^2)

  het_list[[lab]] <- tibble(
    Exposure = gwas_label, Outcome = lab, nsnp = n,
    IVW_Q = q_ivw$Q, IVW_Q_df = q_ivw$Q_df, IVW_Q_pval = q_ivw$Q_pval,
    I2_IVW_pct = i2(q_ivw$Q, q_ivw$Q_df),
    Egger_Q = q_egg$Q, Egger_Q_df = q_egg$Q_df, Egger_Q_pval = q_egg$Q_pval,
    I2_Egger_pct = i2(q_egg$Q, q_egg$Q_df),
    Q_GX = q_gx, Q_GX_df = n - 1, I2_GX_pct = i2(q_gx, n - 1),
    Egger_intercept = ple$egger_intercept, Egger_intercept_se = ple$se,
    Egger_intercept_pval = ple$pval)

  ## 2-2. Qj (contribution of each SNP to heterogeneity) = squared standardized residual from the IVW line
  w     <- 1 / dat$se.outcome^2
  b_ivw <- sum(w * dat$beta.exposure * dat$beta.outcome) / sum(w * dat$beta.exposure^2)
  z     <- (dat$beta.outcome - b_ivw * dat$beta.exposure) / dat$se.outcome
  qj    <- z^2
  if (abs(sum(qj) - q_ivw$Q) > 1e-6) warning(lab, ": sum(Qj) != IVW Q, check the input")
  qj_list[[lab]] <- tibble(
    Exposure = gwas_label, Outcome = lab, SNP = dat$SNP,
    Qj = qj, Qj_contribution_pct = 100 * qj / sum(qj),
    z_residual = z, abs_z_ge3 = abs(z) >= z_cut)

  ## 2-3. MR-PRESSO (fixed seed)
  set.seed(presso_seed)
  pr <- tryCatch(
    MRPRESSO::mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
                        SdOutcome = "se.outcome", SdExposure = "se.exposure",
                        OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
                        data = dat, NbDistribution = n_sim, SignifThreshold = presso_thr),
    error = function(e) { message("MR-PRESSO failed (", lab, "): ", e$message); NULL })
  if (!is.null(pr)) {
    writeLines(capture.output(print(pr)),
               file.path(presso_dir, paste0("MR_PRESSO_raw_", lab, ".txt")))
    main <- as.data.frame(pr$`Main MR results`)
    pres <- pr$`MR-PRESSO results`
    est <- get_col(main, "Causal Estimate"); sdv <- get_col(main, "Sd"); pv <- get_col(main, "P-value")
    gt  <- pres$`Global Test`
    dt  <- pres$`Distortion Test`
    idx <- if (is.list(dt)) suppressWarnings(as.integer(dt$`Outliers Indices`)) else integer(0)
    idx <- idx[!is.na(idx) & idx >= 1 & idx <= n]

    presso_sum_list[[lab]] <- tibble(
      Exposure = gwas_label, Outcome = lab, nsnp = n,
      Global_RSSobs = suppressWarnings(as.numeric(nz(gt$RSSobs))),
      Global_test_P = as.character(nz(gt$Pvalue)),       # can be text such as "<1e-04"
      n_outliers = length(idx),
      Outlier_SNPs = if (length(idx) == 0) "None" else paste(dat$SNP[idx], collapse = ";"),
      Distortion_coefficient = if (is.list(dt)) suppressWarnings(as.numeric(nz(dt$`Distortion Coefficient`))) else NA,
      Distortion_test_P = if (is.list(dt)) as.character(nz(dt$Pvalue)) else NA,
      Raw_OR = exp(est[1]), Raw_OR_lower = exp(est[1] - 1.96 * sdv[1]),
      Raw_OR_upper = exp(est[1] + 1.96 * sdv[1]), Raw_P = pv[1],
      Corrected_nsnp = n - length(idx),
      Corrected_OR = exp(est[2]), Corrected_OR_lower = exp(est[2] - 1.96 * sdv[2]),
      Corrected_OR_upper = exp(est[2] + 1.96 * sdv[2]), Corrected_P = pv[2])

    snp_tab <- tibble(Exposure = gwas_label, Outcome = lab, SNP = dat$SNP,
                      PRESSO_outlier = seq_len(n) %in% idx)
    ot <- pres$`Outlier Test`
    if (is.data.frame(ot) && nrow(ot) == n)
      snp_tab <- snp_tab %>% mutate(Outlier_RSSobs = ot$RSSobs, Outlier_test_P = as.character(ot$Pvalue))
    presso_snp_list[[lab]] <- snp_tab
  }

  ## 2-4. Leave-one-out (IVW)
  loo   <- mr_leaveoneout(dat)
  b_all <- loo$b[loo$SNP == "All"]
  loo_list[[lab]] <- loo %>% filter(SNP != "All") %>%
    transmute(Exposure = gwas_label, Outcome = lab, SNP,
              LOO_beta = b, LOO_se = se, LOO_pval = p,
              LOO_delta_beta = b - b_all, All_beta = b_all)
}

# ---- 3. Save the tables --------------------------------------------------
het_all  <- bind_rows(het_list);        qj_all   <- bind_rows(qj_list)
# BH adjustment of LOO P values across all LOO tests of the five diseases within each gout GWAS (Supplementary Methods 2)
loo_all  <- bind_rows(loo_list) %>% mutate(LOO_FDR = p.adjust(LOO_pval, method = "BH"))
write.csv(het_all,  file.path(result_dir, "heterogeneity_Q_I2_all.csv"), row.names = FALSE)
write.csv(qj_all,   file.path(result_dir, "Qj_all.csv"),                 row.names = FALSE)
write.csv(loo_all,  file.path(result_dir, "leave_one_out_all.csv"),      row.names = FALSE)
if (length(presso_sum_list) > 0) {
  write.csv(bind_rows(presso_sum_list), file.path(result_dir, "mr_presso_summary.csv"),   row.names = FALSE)
  write.csv(bind_rows(presso_snp_list), file.path(result_dir, "mr_presso_snp_flags.csv"), row.names = FALSE)
}

cat("\nDone. Results:", result_dir, "\n")
