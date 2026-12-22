#!/usr/bin/env Rscript
# =============================================================================
# Reverse MR instrument selection (cardiorenal disease -> gout)
# Harmonized instruments and Steiger filtering
#
# Steps (Methods, "MR analysis"):
#   1. Disease GWAS (MVP, European ancestry; rsID-matched, positions on GRCh37)
#   2. Instruments: P < 5e-8 (HF: P < 5e-6)
#   3. LD clumping: r2 < 0.001 within 10 Mb, 1000 Genomes Phase 3 EUR reference
#   4. Extract instruments from each gout GWAS (GWAS 1 = with_UA, GWAS 2 = no_UA)
#   5. Harmonize alleles: TwoSampleMR action = 2
#      (palindromic SNPs aligned by allele frequency; excluded if EAF 0.42-0.58)
#   6. F statistic = beta^2 / se^2
#   7. Steiger filtering on the liability scale (TwoSampleMR::steiger_filtering)
#        - variance explained: get_r_from_lor with POPULATION prevalences
#            gout 0.03, CKD 0.09, CAD 0.05, VHD 0.025, HF 0.02, CA 0.03
#        - sample size for the Steiger test: effective N = 4 / (1/ncase + 1/ncontrol)
#   8. Included_in_MR = mr_keep & steiger_dir
#
# Usage: Rscript 02_mr/6_reverse_mr_iv_selection.R   (edit the CONFIG block first)
# Requires: TwoSampleMR, ieugwasr, data.table, dplyr; PLINK 1.9 binary; 1000G EUR bfile
# =============================================================================
suppressPackageStartupMessages({
  library(TwoSampleMR); library(ieugwasr); library(data.table); library(dplyr)
})

# ----------------------------------------------------------------------------- CONFIG
cfg <- list(
  out_dir   = "02_mr/results/reverse_IV_selection",
  plink_bin = "02_mr/tools/plink",                         # PLINK 1.9
  ld_bfile  = "02_mr/reference/1000G.EUR.QC",         # bfile prefix (all chromosomes)
  clump_kb  = 10000, clump_r2 = 0.001,

  # MVP summary statistics (already lifted to GRCh37 or matched by rsID)
  diseases = list(
    CKD = list(file = "02_mr/data/mvp/hg19_CKD.tsv",  p = 5e-8, ncase = 63705,  ncontrol = 368937, prev = 0.09),
    CAD = list(file = "02_mr/data/mvp/hg19_CAD.tsv",    p = 5e-8, ncase = 141465, ncontrol = 417274 - 141465, prev = 0.05),
    VHD = list(file = "02_mr/data/mvp/hg19_HVD.tsv",    p = 5e-8, ncase = 32458,  ncontrol = 394581, prev = 0.025),
    HF  = list(file = "02_mr/data/mvp/hg19_HF.tsv",   p = 5e-6, ncase = 4705,   ncontrol = 443760 - 4705, prev = 0.02),
    CA  = list(file = "02_mr/data/mvp/hg19_CA.tsv",     p = 5e-8, ncase = 147555, ncontrol = 247110, prev = 0.03)
  ),
  # column names in the MVP files
  dis_cols = list(snp = "rsid", beta = "beta", se = "se", eaf = "effect_allele_frequency",
                  ea = "effect_allele", oa = "other_allele", p = "p_value", chr = "chromosome", pos = "base_pair_location"),

  # gout GWAS (SAIGE output, GRCh37); Allele2 is the effect allele in SAIGE
  gout = list(
    "Gout GWAS 1" = list(file = "01_gwas/results/GOUT_with_UA.txt", ncase = 11245, ncontrol = 391603, prev = 0.03),
    "Gout GWAS 2" = list(file = "01_gwas/results/GOUT_no_UA.txt",   ncase = 11245, ncontrol = 327987, prev = 0.03)
  ),
  gout_cols = list(snp = "MarkerID", beta = "BETA", se = "SE", eaf = "AF_Allele2",
                   ea = "Allele2", oa = "Allele1", p = "p.value", chr = "CHR", pos = "POS")
)
dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)
neff <- function(ncase, ncontrol) 4 / (1 / ncase + 1 / ncontrol)

# ----------------------------------------------------------------------------- helpers
read_fmt <- function(file, cols, type, snps = NULL, pmax = NULL, phen) {
  d <- fread(file, showProgress = FALSE)
  if (identical(cols$se, "se") && !("se" %in% names(d)) && "standard_error" %in% names(d))
    cols$se <- "standard_error"
  missing_cols <- setdiff(unlist(cols, use.names=FALSE), names(d))
  if (length(missing_cols)) stop("Missing columns in ", file, ": ", paste(missing_cols, collapse=", "))
  if (!is.null(snps)) d <- d[get(cols$snp) %in% snps]
  if (!is.null(pmax)) d <- d[get(cols$p) < pmax]
  d$phen <- phen
  format_data(as.data.frame(d), type = type, phenotype_col = "phen",
              snp_col = cols$snp, beta_col = cols$beta, se_col = cols$se, eaf_col = cols$eaf,
              effect_allele_col = cols$ea, other_allele_col = cols$oa, pval_col = cols$p,
              chr_col = cols$chr, pos_col = cols$pos)
}

clump_local <- function(exp) {
  cl <- ld_clump(dplyr::tibble(rsid = exp$SNP, pval = exp$pval.exposure, id = exp$id.exposure),
                 clump_kb = cfg$clump_kb, clump_r2 = cfg$clump_r2, clump_p = 1,
                 bfile = cfg$ld_bfile, plink_bin = cfg$plink_bin)
  exp[exp$SNP %in% cl$rsid, ]
}

# ----------------------------------------------------------------------------- main
all_out <- list()
for (dis in names(cfg$diseases)) {
  dc <- cfg$diseases[[dis]]
  message("== ", dis, ": selecting instruments at P < ", dc$p)
  exp <- read_fmt(dc$file, cfg$dis_cols, "exposure", pmax = dc$p, phen = dis)
  exp <- clump_local(exp)
  message("   ", nrow(exp), " independent instruments after clumping")
  fwrite(exp, file.path(cfg$out_dir, paste0("instruments_", dis, ".csv")))

  for (g in names(cfg$gout)) {
    gc <- cfg$gout[[g]]
    out <- read_fmt(gc$file, cfg$gout_cols, "outcome", snps = exp$SNP, phen = g)
    dat <- harmonise_data(exp, out, action = 2)

    # Steiger filtering on the liability scale
    dat$units.exposure <- "log odds";  dat$units.outcome <- "log odds"
    dat$ncase.exposure <- dc$ncase;    dat$ncontrol.exposure <- dc$ncontrol
    dat$prevalence.exposure <- dc$prev
    dat$ncase.outcome <- gc$ncase;     dat$ncontrol.outcome <- gc$ncontrol
    dat$prevalence.outcome <- gc$prev
    dat$samplesize.exposure <- neff(dc$ncase, dc$ncontrol)
    dat$samplesize.outcome  <- neff(gc$ncase, gc$ncontrol)
    dat <- steiger_filtering(dat)

    dat$F_statistic    <- (dat$beta.exposure / dat$se.exposure)^2
    dat$P_threshold    <- dc$p
    dat$Palindromic    <- dat$palindromic
    dat$Included_in_MR <- dat$mr_keep & dat$steiger_dir

    res <- data.frame(
      Exposure = dis, Outcome = g, SNP = dat$SNP,
      Chr = dat$chr.outcome, Pos = dat$pos.outcome,              # GRCh37 positions from gout GWAS
      EA = dat$effect_allele.exposure, OA = dat$other_allele.exposure,
      EAF_exposure = dat$eaf.exposure, EAF_outcome = dat$eaf.outcome,
      Beta_exposure = dat$beta.exposure, SE_exposure = dat$se.exposure, P_exposure = dat$pval.exposure,
      Beta_outcome = dat$beta.outcome, SE_outcome = dat$se.outcome, P_outcome = dat$pval.outcome,
      F_statistic = dat$F_statistic, P_threshold = dat$P_threshold, Palindromic = dat$Palindromic,
      R2_exposure = dat$rsq.exposure, R2_outcome = dat$rsq.outcome, Steiger_P = dat$steiger_pval,
      Correct_direction = dat$steiger_dir, mr_keep = dat$mr_keep, Included_in_MR = dat$Included_in_MR)
    all_out[[paste(dis, g)]] <- res
    message(sprintf("   %s: %d harmonized, %d failed Steiger, %d used in MR",
                    g, nrow(res), sum(!res$Correct_direction, na.rm = TRUE), sum(res$Included_in_MR, na.rm = TRUE)))
  }
}
tab <- bind_rows(all_out)
fwrite(tab, file.path(cfg$out_dir, "Reverse_IV_selection_Steiger.csv"))
fwrite(tab %>% group_by(Outcome, Exposure) %>%
         summarise(N_harmonized = n(), N_used_in_MR = sum(Included_in_MR, na.rm = TRUE), .groups = "drop"),
       file.path(cfg$out_dir, "Reverse_IV_counts.csv"))
message("Done. Numbers of instruments in the paper: GWAS 1 CKD 49, CAD 156, VHD 21, HF 14, CA 72; GWAS 2 CKD 48, CAD 156, VHD 21, HF 14, CA 71")
