# =========================================================================
# 0. Settings and libraries
# =========================================================================
library(data.table)
library(tidyverse)
library(TwoSampleMR)
library(mr.raps)

# GOUT_with_UA = GWAS 1, GOUT_no_UA = GWAS 2
study <- Sys.getenv("GOUT", "GOUT_with_UA")
out_result  <- paste0("02_mr/results/", study, "/")
har_all     <- paste0(out_result, "1.harmonize/all")
har_keep    <- paste0(out_result, "1.harmonize/use")
mr_data_dir <- paste0(out_result, "3.mr/result")
steiger     <- paste0(out_result, "2.steiger/")

# Output directories
dir_paths <- c(har_all, har_keep, mr_data_dir, steiger)

# Create directories that do not exist
for (path in dir_paths) {
  if (!dir.exists(path)) {
    dir.create(path, showWarnings = FALSE, recursive = TRUE)
    cat("Created directory:", path, "\n")
  } else {
    cat("Directory exists:", path, "\n")
  }
}

va_sample_sizes <- list(
  CKD = 432642,
  CAD = 417274,
  CA = 394665,
  HF = 443760,
  HVD = 427039
)

n_exp <- if (study == "GOUT_with_UA") 402848 else 339232

# UKB gout case/control counts
gout_ncase    <- 11245
gout_ncontrol <- if (study == "GOUT_with_UA") 391603 else 327987

outcome_ncase <- c(
  CKD = 63705,
  CAD = 141465,
  CA  = 147555,
  HF  = 4705,
  HVD = 32458
)

# =========================================================================
# 1. Exposure: UK Biobank gout (SAIGE)
# =========================================================================
cat("-> [Exposure] Reading the gout GWAS...\n")

raw_exposure <- read_exposure_data(
  filename          = file.path("01_gwas/results", paste0(study, ".txt")),
  sep               = "\t",              # tab-delimited
  snp_col           = "MarkerID",        # rsids -> ID
  beta_col          = "BETA",            # log odds ratio
  se_col            = "SE",              # sebeta -> LOG(OR)_SE
  effect_allele_col = "Allele2",         # alt -> A1 (Effect Allele)
  other_allele_col  = "Allele1",         # ref -> OMITTED (Baseline/Other Allele)
  eaf_col           = "AF_Allele2",      # af -> A1_FREQ
  pval_col          = "p.value"          # pval -> P
)

raw_exposure$exposure <- "GOUT"

# Keep the clumped lead SNPs
clumped_list <- fread(file.path("01_gwas/results/lead_snp", paste0("lead_snp_", study, ".txt")),
                      header = TRUE, fill = TRUE, quote = "", sep = "auto")

exposure_gout_clumped <- subset(raw_exposure, SNP %in% clumped_list$SNP)
cat("-> Clumped exposure SNPs:", nrow(exposure_gout_clumped), "\n\n")

# ==============================================================================
# SECTION 2. Outcome data and harmonisation
# ==============================================================================
# List the .tsv files of the GRCh37 directory
hg19_dir <- "02_mr/data/mvp"
hg19_files <- list.files(path = hg19_dir, pattern = "\\.tsv$", full.names = TRUE)

# Build a named list: trait = file path
va_files <- list()
for (f in hg19_files) {
  bname <- basename(f) # e.g. hg19_CKD.tsv

  # Remove the hg19_ prefix and the .tsv suffix to obtain the trait name
  disease_key <- gsub("^hg19_", "", bname)
  disease_key <- gsub("\\.tsv$", "", disease_key) # e.g. CKD

  # Add to the list
  va_files[[disease_key]] <- f
}

# Keep the five outcomes
target_outcomes <- c("CKD", "CAD", "HF", "HVD", "CA")

target_outcomes <- target_outcomes[target_outcomes %in% names(va_files)]
va_files <- va_files[target_outcomes]

outcome_label_map <- c(
  CKD = "CKD",
  CAD = "CAD",
  HF = "HF",
  HVD = "VHD",
  CA = "CA"
)

cat("[Section 2] Reading and harmonising each outcome...\n")

for (disease in names(va_files)) {
  cat("\n=========================================\n")
  cat(" Harmonising:", disease, "\n")
  cat("=========================================\n")

  # 2-1. Column names of the current file
  current_file <- va_files[[disease]]
  file_headers <- names(data.table::fread(current_file, nrows = 0))

  # Name of the SE column
  chosen_se_col <- if ("se" %in% file_headers) {
    "se"
  } else if ("standard_error" %in% file_headers) {
    "standard_error"
  } else {
    cat(" Error: SE column ('se' or 'standard_error') not found.\n")
    next
  }

  # Read the outcome data
  outcome_dat <- read_outcome_data(
    filename          = current_file,
    sep               = "\t",
    snps              = exposure_gout_clumped$SNP,
    snp_col           = "rsid",
    beta_col          = "beta",
    se_col            = chosen_se_col,  # column found above
    effect_allele_col = "effect_allele",
    other_allele_col  = "other_allele",
    eaf_col           = "effect_allele_frequency",
    pval_col          = "p_value"
  )

  # Skip the outcome if no SNPs match
  if (is.null(outcome_dat) || nrow(outcome_dat) == 0) {
    cat(" Warning: No matching SNPs for this outcome. Skipped.\n")
    next
  }

  outcome_dat$outcome <- disease
  cat("-> Outcome SNPs after format_data:", nrow(outcome_dat), "\n")

  # 2-2. Harmonisation
  harmonized_dat <- harmonise_data(
    exposure_dat = exposure_gout_clumped,
    outcome_dat  = outcome_dat,
    action       = 2
  )
  cat("-> SNPs after harmonisation:", nrow(harmonized_dat), "\n")

  # 2-3. Save the harmonised data
  write.csv(harmonized_dat, file.path(har_all, paste0(disease, "_harmonized_all.csv")), row.names = FALSE)
  write.csv(subset(harmonized_dat, mr_keep == TRUE), file.path(har_keep, paste0(disease, "_harmonized_mr_keep.csv")), row.names = FALSE)

  saveRDS(harmonized_dat, file = file.path(har_all, paste0(disease, "_harmonized_all.rds")))
  saveRDS(subset(harmonized_dat, mr_keep == TRUE), file = file.path(har_keep, paste0(disease, "_harmonized_mr_keep.rds")))

}

cat("\n [Done] Section 2: all outcomes harmonised.\n\n")

# ==============================================================================
# SECTION 3. Steiger filtering and MR
# ==============================================================================
cat("[Section 3] Running Steiger filtering...\n")

# Population prevalences (0-1)
gout_prevalence <- 0.03

outcome_prevalence <- c(
  CKD = 0.09,
  CAD = 0.05,
  CA  = 0.03,
  HF  = 0.02,
  HVD = 0.025
)

for (disease in names(va_files)) {
  cat("\n-----------------------------------------\n")
  cat(" Steiger Filtering for:", disease, "\n")

  dat <- readRDS(file.path(har_keep, paste0(disease, "_harmonized_mr_keep.rds")))

  dat <- dat %>% filter(mr_keep == TRUE)

  ncase_exp <- gout_ncase
  ncontrol_exp <- gout_ncontrol
  ncase_out <- unname(outcome_ncase[disease])
  ncontrol_out <- va_sample_sizes[[disease]] - ncase_out

  K_exp <- gout_prevalence
  K_out <- unname(outcome_prevalence[disease])

  # Check the required values
  required_values <- c(
    ncase_exp, ncontrol_exp, ncase_out, ncontrol_out,
    K_exp, K_out
  )

  if (anyNA(required_values)) {
    stop(disease, ": case/control counts or prevalence are missing.")
  }

  if (any(c(ncase_exp, ncontrol_exp, ncase_out, ncontrol_out) <= 0) ||
      any(c(K_exp, K_out) <= 0 | c(K_exp, K_out) >= 1)) {
    stop(disease, ": check the range of case/control counts and prevalence.")
  }

  if (ncase_exp + ncontrol_exp != n_exp) {
    stop("The gout GWAS sample size does not equal cases plus controls.")
  }

  required_cols <- c(
    "beta.exposure", "beta.outcome",
    "eaf.exposure", "eaf.outcome"
  )

  if (!all(required_cols %in% names(dat))) {
    stop(disease, ": required beta or EAF columns are missing.")
  }

  if (any(!is.finite(as.matrix(dat[, required_cols]))) ||
      any(dat$eaf.exposure <= 0 | dat$eaf.exposure >= 1) ||
      any(dat$eaf.outcome <= 0 | dat$eaf.outcome >= 1)) {
    stop(disease, ": beta or EAF contains missing or invalid values.")
  }

  # Sample size and effect units
  dat$samplesize.exposure <- n_exp
  dat$samplesize.outcome  <- va_sample_sizes[[disease]]
  dat$units.exposure <- "log odds"
  dat$units.outcome  <- "log odds"

  # 1. Gout liability-scale R²
  dat$rsq.exposure <- TwoSampleMR::get_r_from_lor(
    lor = dat$beta.exposure,
    af = dat$eaf.exposure,
    ncase = ncase_exp,
    ncontrol = ncontrol_exp,
    prevalence = K_exp
  )^2

  # 2. CKD/CAD/CA/HF/HVD liability-scale R²
  dat$rsq.outcome <- TwoSampleMR::get_r_from_lor(
    lor = dat$beta.outcome,
    af = dat$eaf.outcome,
    ncase = ncase_out,
    ncontrol = ncontrol_out,
    prevalence = K_out
  )^2

  # 3. Effective sample size
  dat$effective_n.exposure <- TwoSampleMR::effective_n(
    ncase_exp, ncontrol_exp
  )

  dat$effective_n.outcome <- TwoSampleMR::effective_n(
    ncase_out, ncontrol_out
  )

  # 4. Steiger filtering
  steiger_dat <- TwoSampleMR::steiger_filtering(dat)

  # Check the R² values
  valid_rsq <- with(
    steiger_dat,
    is.finite(rsq.exposure) &
      is.finite(rsq.outcome) &
      rsq.exposure >= 0 &
      rsq.exposure < 1 &
      rsq.outcome >= 0 &
      rsq.outcome < 1
  )

  if (!all(valid_rsq)) {
    stop(disease, ": invalid R² values were found.")
  }

  # 5. Save the Steiger results
  print(steiger_dat %>%
          select(SNP, rsq.exposure, rsq.outcome,
                 steiger_dir, steiger_pval))

  write.csv(
    steiger_dat,
    file.path(steiger, paste0(disease, "_steiger_all_snps.csv")),
    row.names = FALSE
  )

  # 6. Group SNPs by direction
  steiger_filtered_dat <- steiger_dat %>%
    filter(!is.na(steiger_dir), steiger_dir == TRUE)

  steiger_outliers <- steiger_dat %>%
    filter(!is.na(steiger_dir), steiger_dir == FALSE)

  cat("Total SNPs:", nrow(steiger_dat), "\n")
  cat("Forward SNPs:", nrow(steiger_filtered_dat), "\n")
  cat("Reverse-direction suggestive SNPs:", nrow(steiger_outliers), "\n")

  # Save SNPs suggesting the reverse direction
  write.csv(
    steiger_outliers,
    file.path(steiger, paste0(disease, "_steiger_outlier_snps.csv")),
    row.names = FALSE
  )

  # 7. Save the Steiger-filtered data
  saveRDS(
    steiger_filtered_dat,
    file.path(steiger, paste0(disease, "_steiger_filtered_data.rds"))
  )

  # 8. MR with the Steiger-filtered instruments
  if (nrow(steiger_filtered_dat) >= 3) {

    steiger_mr_methods <- c(
      "mr_ivw_mre",
      "mr_weighted_median",
      "mr_egger_regression",
      "mr_raps"
    )

    steiger_mr_methods <- intersect(
      steiger_mr_methods,
      TwoSampleMR::mr_method_list()$obj
    )

    steiger_mr_res <- TwoSampleMR::mr(
      steiger_filtered_dat,
      method_list = steiger_mr_methods
    )

    print(steiger_mr_res)

    write.csv(
      steiger_mr_res,
      file.path(mr_data_dir, paste0(disease, "_steiger_mr_results.csv")),
      row.names = FALSE
    )

  } else {
    cat("Fewer than 3 SNPs remain after Steiger filtering. Multi-SNP MR skipped.\n")
  }
}
cat("\n [Done] Section 3: Steiger filtering and MR completed.\n\n")
