# O-dominant lead SNPs: proportion with gout P < 0.05 in gout-CKD vs gout-CAD,
# stratified by the strength of the disease association (Table S20).
# Input : 05_enrichment/results/cross_trait/O_dominant_strata.csv, written by 2_fig2B_2E_cross_trait.py
# Output: 05_enrichment/results/cross_trait/O_dominant_mantel_haenszel.csv
#   OR, 95% CI : Mantel-Haenszel common odds ratio, Robins-Breslow-Greenland interval
#   P_exact    : two-sided exact conditional test of a common odds ratio of 1
# Run from the repository root: Rscript 05_enrichment/4_stratified_comparison.R

dir <- "05_enrichment/results/cross_trait"
d <- read.csv(file.path(dir, "O_dominant_strata.csv"), check.names = FALSE, encoding = "UTF-8")
d <- d[d$Analysis == "Disease P-value stratum", ]

res <- do.call(rbind, lapply(split(d, d$Gout_GWAS), function(x) {
  stopifnot(nrow(x) == 3L)
  tab <- array(0, c(2, 2, nrow(x)))
  for (i in seq_len(nrow(x))) {
    ckd <- x[["N_gout_P<0.05_CKD"]][i]; cad <- x[["N_gout_P<0.05_CAD"]][i]
    tab[, , i] <- rbind(c(ckd, x[["N_O-dominant_CKD"]][i] - ckd),
                        c(cad, x[["N_O-dominant_CAD"]][i] - cad))
  }
  mh <- mantelhaen.test(tab)
  data.frame(Gout_GWAS = x$Gout_GWAS[1], N_strata = nrow(x), OR_MH = unname(mh$estimate),
             OR_LCI = mh$conf.int[1], OR_UCI = mh$conf.int[2],
             P_exact = mantelhaen.test(tab, exact = TRUE)$p.value)
}))
write.csv(res, file.path(dir, "O_dominant_mantel_haenszel.csv"), row.names = FALSE)
print(res, row.names = FALSE)
