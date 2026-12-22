library(tidyverse)
library(TwoSampleMR)
library(mr.raps)

# ============================================================
# 0. Paths
# ============================================================

study <- Sys.getenv("GOUT", "GOUT_with_UA")
stopifnot(study %in% c("GOUT_no_UA","GOUT_with_UA"))
base_dir <- file.path("02_mr/results", study)
har_keep <- file.path(base_dir, "2.steiger")
mr_dir   <- file.path(base_dir, "3.mr")

out_dir <- file.path(mr_dir, "steiger_manual_exclusion")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

target_outcomes <- c("CKD", "CAD")

# ============================================================
# 1. Exclusion scenarios
# MR-PRESSO outliers, SNPs with |z| >= 3, and SNPs assigned to urate-related genes
# ============================================================

# GOUT no UA
if (study == "GOUT_no_UA") {
  exclusion_scenarios <- list(

    "All instruments" = list(
      CKD = character(0),
      CAD = character(0)
    ),

    "MR-PRESSO outlier SNP excluded" = list(
      CKD = c("rs10164318", "rs11634260", "rs12576996", "rs1260326", "rs17173238", "rs61884370", "rs62052820"),
      CAD = c("rs12576996", "rs141973904", "rs7245757", "rs72815843")
    ),

    "Heterogeneity SNP excluded" = list(
      CKD = c("rs10164318", "rs11634260", "rs12576996", "rs1260326", "rs61884370", "rs62052820", "rs17173238"),
      CAD = c("rs12576996", "rs141973904", "rs7245757", "rs72815843")
    ),

    "Core transporters excluded" = list(
      CKD = c(
        "rs1359232", # SLC17A1
        "rs6449137", "rs7697004", "rs141982039", "rs191892884", # SLC2A9
        "rs141471965", # ABCG2
        "rs61884370" # SLC22A12
      ),
      CAD = c(
        "rs1359232", # SLC17A1
        "rs6449137", "rs7697004", "rs141982039", "rs191892884", # SLC2A9
        "rs141471965", # ABCG2
        "rs61884370" # SLC22A12
      )
    ),

    "Core transporters + GCKR excluded" = list(
      CKD = c(
        "rs1359232", # SLC17A1
        "rs1260326", # GCKR
        "rs6449137", "rs7697004", "rs141982039", "rs191892884", # SLC2A9
        "rs141471965", # ABCG2
        "rs61884370" # SLC22A12
      ),
      CAD = c(
        "rs1359232", # SLC17A1
        "rs1260326", # GCKR
        "rs6449137", "rs7697004", "rs141982039", "rs191892884", # SLC2A9
        "rs141471965", # ABCG2
        "rs61884370" # SLC22A12
      )
    ),

    "Core transporters + SLC16A9 excluded" = list(
      CKD = c(
        "rs1359232", # SLC17A1
        "rs6449137", "rs7697004", "rs141982039", "rs191892884", # SLC2A9
        "rs141471965", # ABCG2
        "rs72815843", # SLC16A9
        "rs61884370" # SLC22A12
      ),
      CAD = c(
        "rs1359232", # SLC17A1
        "rs6449137", "rs7697004", "rs141982039", "rs191892884", # SLC2A9
        "rs141471965", # ABCG2
        "rs72815843", # SLC16A9
        "rs61884370" # SLC22A12
      )
    ),

    "Core transporters + SLC22A11 excluded" = list(
      CKD = c(
        "rs1359232", # SLC17A1
        "rs6449137", "rs7697004", "rs141982039", "rs191892884", # SLC2A9
        "rs141471965", # ABCG2
        "rs7943154", # SLC22A11
        "rs61884370" # SLC22A12
      ),
      CAD = c(
        "rs1359232", # SLC17A1
        "rs6449137", "rs7697004", "rs141982039", "rs191892884", # SLC2A9
        "rs141471965", # ABCG2
        "rs7943154", # SLC22A11
        "rs61884370" # SLC22A12
      )
    ),


    "Extended transporters excluded" = list(
      CKD = c(
        "rs1359232", # SLC17A1
        "rs1260326", # GCKR
        "rs6449137", "rs7697004", "rs141982039", "rs191892884", # SLC2A9
        "rs141471965", # ABCG2
        "rs72815843", # SLC16A9
        "rs7943154", # SLC22A11
        "rs61884370" # SLC22A12
      ),
      CAD = c(
        "rs1359232", # SLC17A1
        "rs1260326", # GCKR
        "rs6449137", "rs7697004", "rs141982039", "rs191892884", # SLC2A9
        "rs141471965", # ABCG2
        "rs72815843", # SLC16A9
        "rs7943154", # SLC22A11
        "rs61884370" # SLC22A12
      )
    )
  )

} else {
  # GOUT with UA
  exclusion_scenarios <- list(

    "All instruments" = list(
      CKD = character(0),
      CAD = character(0)
    ),

    "MR-PRESSO outlier SNP excluded" = list(
      CKD = c("rs10164318", "rs11634260", "rs12576996", "rs1260326", "rs61884370", "rs62052820"),
      CAD = c("rs12576996", "rs551676206", "rs7245757", "rs72815843")
    ),

    "Heterogeneity SNP excluded" = list(
      CKD = c("rs10164318", "rs11634260", "rs12576996", "rs1260326", "rs61884370", "rs62052820"),
      CAD = c("rs12576996", "rs551676206", "rs7245757", "rs72815843")
    ),

    "Core transporters excluded" = list(
      CKD = c(
        "rs6449137", "rs7697004", "rs141982039", # SLC2A9
        "rs141471965", # ABCG2
        "rs1359232", # SLC17A1
        "rs61884370" # SLC22A12
      ),
      CAD = c(
        "rs6449137", "rs7697004", "rs141982039", # SLC2A9
        "rs141471965", # ABCG2
        "rs1359232", # SLC17A1
        "rs61884370" # SLC22A12
      )
    ),

    "Core transporters + GCKR excluded" = list(
      CKD = c(
        "rs1260326", # GCKR
        "rs6449137", "rs7697004", "rs141982039", # SLC2A9
        "rs141471965", # ABCG2
        "rs1359232", # SLC17A1
        "rs61884370" # SLC22A12
      ),
      CAD = c(
        "rs1260326", # GCKR
        "rs6449137", "rs7697004", "rs141982039", # SLC2A9
        "rs141471965", # ABCG2
        "rs1359232", # SLC17A1
        "rs61884370" # SLC22A12
      )
    ),

    "Core transporters + SLC16A9 excluded" = list(
      CKD = c(
        "rs6449137", "rs7697004", "rs141982039", # SLC2A9
        "rs141471965", # ABCG2
        "rs1359232", # SLC17A1
        "rs72815843", # SLC16A9
        "rs61884370" # SLC22A12
      ),
      CAD = c(
        "rs6449137", "rs7697004", "rs141982039", # SLC2A9
        "rs141471965", # ABCG2
        "rs1359232", # SLC17A1
        "rs72815843", # SLC16A9
        "rs61884370" # SLC22A12
      )
    ),

    "Core transporters + SLC22A11 excluded" = list(
      CKD = c(
        "rs6449137", "rs7697004", "rs141982039", # SLC2A9
        "rs141471965", # ABCG2
        "rs1359232", # SLC17A1
        "rs7943154", # SLC22A11
        "rs61884370" # SLC22A12
      ),
      CAD = c(
        "rs6449137", "rs7697004", "rs141982039", # SLC2A9
        "rs141471965", # ABCG2
        "rs1359232", # SLC17A1
        "rs7943154", # SLC22A11
        "rs61884370" # SLC22A12
      )
    ),

    "Extended transporters excluded" = list(
      CKD = c(
        "rs1260326", # GCKR
        "rs6449137", "rs7697004", "rs141982039", # SLC2A9
        "rs141471965", # ABCG2
        "rs1359232", # SLC17A1
        "rs72815843", # SLC16A9
        "rs7943154", # SLC22A11
        "rs61884370" # SLC22A12
      ),
      CAD = c(
        "rs1260326", # GCKR
        "rs6449137", "rs7697004", "rs141982039", # SLC2A9
        "rs141471965", # ABCG2
        "rs1359232", # SLC17A1
        "rs72815843", # SLC16A9
        "rs7943154", # SLC22A11
        "rs61884370" # SLC22A12
      )
    )
  )

}

# ============================================================
# 2. Helper: IVW
# ============================================================

run_ivw <- function(dat) {

  res <- tryCatch({
    TwoSampleMR::mr(dat, method_list = c("mr_ivw_mre"))
  }, error = function(e) e)

  if (inherits(res, "error") || nrow(res) == 0) {
    return(tibble(
      method = "IVW",
      nsnp = nrow(dat),
      b = NA_real_,
      se = NA_real_,
      pval = NA_real_,
      tau2 = NA_real_,
      warning_msg = NA_character_,
      status = ifelse(inherits(res, "error"), paste0("error: ", res$message), "no result")
    ))
  }

  res %>%
    slice(1) %>%
    transmute(
      method = "IVW",
      nsnp = nsnp,
      b = b,
      se = se,
      pval = pval,
      tau2 = NA_real_,
      warning_msg = NA_character_,
      status = "ok"
    )
}

# ============================================================
# 3. Helper: MR-RAPS, Huber + overdispersion TRUE
# ============================================================

run_mrraps_huber <- function(dat) {

  raps_dat <- dat %>%
    dplyr::select(beta.exposure, beta.outcome, se.exposure, se.outcome) %>%
    mutate(
      beta.exposure = as.numeric(beta.exposure),
      beta.outcome  = as.numeric(beta.outcome),
      se.exposure   = as.numeric(se.exposure),
      se.outcome    = as.numeric(se.outcome)
    ) %>%
    filter(
      is.finite(beta.exposure),
      is.finite(beta.outcome),
      is.finite(se.exposure),
      is.finite(se.outcome),
      se.exposure > 0,
      se.outcome > 0
    )

  warning_msg <- character(0)

  fit <- tryCatch({
    withCallingHandlers(
      mr.raps::mr.raps(
        data = raps_dat,
        diagnostics = FALSE,
        over.dispersion = TRUE,
        loss.function = "huber"
      ),
      warning = function(w) {
        warning_msg <<- c(warning_msg, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
  }, error = function(e) e)

  if (inherits(fit, "error")) {
    return(tibble(
      method = "MR-RAPS",
      nsnp = nrow(raps_dat),
      b = NA_real_,
      se = NA_real_,
      pval = NA_real_,
      tau2 = NA_real_,
      warning_msg = ifelse(
        length(warning_msg) == 0,
        NA_character_,
        paste(unique(warning_msg), collapse = " | ")
      ),
      status = paste0("error: ", fit$message)
    ))
  }

  b <- if (!is.null(fit$beta.hat)) as.numeric(fit$beta.hat) else NA_real_
  se <- if (!is.null(fit$beta.se)) as.numeric(fit$beta.se) else NA_real_
  pval <- if (!is.null(fit$beta.p.value)) as.numeric(fit$beta.p.value) else NA_real_
  tau2 <- if (!is.null(fit$tau2.hat)) as.numeric(fit$tau2.hat) else NA_real_

  if (is.na(pval) && !is.na(b) && !is.na(se) && se > 0) {
    pval <- 2 * pnorm(abs(b / se), lower.tail = FALSE)
  }

  warn_text <- ifelse(
    length(warning_msg) == 0,
    NA_character_,
    paste(unique(warning_msg), collapse = " | ")
  )

  tibble(
    method = "MR-RAPS",
    nsnp = nrow(raps_dat),
    b = b,
    se = se,
    pval = pval,
    tau2 = tau2,
    warning_msg = warn_text,
    status = ifelse(is.na(warn_text), "ok", "ok_with_warning")
  )
}

# ============================================================
# 4. MR for one scenario
# ============================================================

run_one_scenario <- function(outcome_name, scenario_name, excluded_snps) {

  rds_file <- file.path(har_keep, paste0(outcome_name, "_steiger_filtered_data.rds"))

  if (!file.exists(rds_file)) {
    stop("Steiger-filtered RDS file not found: ", rds_file)
  }

  dat0 <- readRDS(rds_file) %>%
    filter(mr_keep == TRUE)

  excluded_snps <- unique(excluded_snps)
  actual_excluded <- intersect(dat0$SNP, excluded_snps)
  not_found_snps <- setdiff(excluded_snps, dat0$SNP)

  dat <- dat0 %>%
    filter(!SNP %in% actual_excluded)

  if (length(not_found_snps) > 0) {
    message(
      "[", outcome_name, " | ", scenario_name, "] input SNP not found in harmonized data: ",
      paste(not_found_snps, collapse = ", ")
    )
  }

  if (nrow(dat) < 3) {
    return(tibble(
      outcome = outcome_name,
      scenario = scenario_name,
      method = c("IVW", "MR-RAPS"),
      nsnp = nrow(dat),
      b = NA_real_,
      se = NA_real_,
      pval = NA_real_,
      OR = NA_real_,
      OR_LCI = NA_real_,
      OR_UCI = NA_real_,
      tau2 = NA_real_,
      n_excluded = length(actual_excluded),
      excluded_snps = paste(actual_excluded, collapse = ";"),
      not_found_snps = paste(not_found_snps, collapse = ";"),
      warning_msg = NA_character_,
      status = "too few SNPs"
    ))
  }

  bind_rows(
    run_ivw(dat),
    run_mrraps_huber(dat)
  ) %>%
    mutate(
      outcome = outcome_name,
      scenario = scenario_name,
      OR = exp(b),
      OR_LCI = exp(b - 1.96 * se),
      OR_UCI = exp(b + 1.96 * se),
      n_excluded = length(actual_excluded),
      excluded_snps = paste(actual_excluded, collapse = ";"),
      not_found_snps = paste(not_found_snps, collapse = ";")
    ) %>%
    dplyr::select(
      outcome, scenario, method, nsnp,
      b, se, pval, OR, OR_LCI, OR_UCI,
      tau2, n_excluded, excluded_snps, not_found_snps,
      warning_msg, status
    )
}

# ============================================================
# 5. Run all scenarios
# ============================================================

all_results <- list()

for (outcome_name in target_outcomes) {

  outcome_res <- purrr::imap_dfr(
    exclusion_scenarios,
    function(scenario_obj, scenario_name) {

      if (!outcome_name %in% names(scenario_obj)) {
        stop("Scenario '", scenario_name, "' has no SNP list for ", outcome_name, ".")
      }

      excluded_snps <- scenario_obj[[outcome_name]]

      cat("\n========================================\n")
      cat("Outcome:", outcome_name, "\n")
      cat("Scenario:", scenario_name, "\n")
      cat("Input excluded SNPs:", paste(excluded_snps, collapse = ", "), "\n")
      cat("========================================\n")

      run_one_scenario(
        outcome_name = outcome_name,
        scenario_name = scenario_name,
        excluded_snps = excluded_snps
      )
    }
  )

  all_results[[outcome_name]] <- outcome_res
}

manual_exclusion_results <- bind_rows(all_results)

write.csv(
  manual_exclusion_results,
  file.path(out_dir, "Manual_exclusion_MR.csv"),
  row.names = FALSE
)

print(manual_exclusion_results)
