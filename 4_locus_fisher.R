# Frequency of shared causal variants in gout-CKD and gout-CAD. One row per representative locus.
# Run from the repository root after 2_coloc_abf.R has finished for COLOC_KB=500 and COLOC_KB=250.
# Two-sided Fisher's exact tests, P values unadjusted.
suppressPackageStartupMessages(library(data.table))

read_loci <- function(kb) {
  f <- file.path("04_coloc/results", paste0(kb, "kb"), "coloc", "main", "coloc_locus_results.csv")
  if (!file.exists(f)) stop("Missing input: ", f)
  d <- fread(f)
  if (anyDuplicated(d, by = c("Pair", "Locus_ID")) || any(!is.finite(d$PP.H3) | !is.finite(d$PP.H4)))
    stop("Repeated locus or missing posterior probability in ", f)
  d[, .(kb = kb, def = Gout_definition, Outcome, H3 = PP.H3, H4 = PP.H4)]
}
loci <- rbindlist(lapply(c(500L, 250L), read_loci))

# Each rule returns TRUE or FALSE for the eligible loci.
RULES <- list("PP.H4 >= 0.8" = function(d) d$H4 >= 0.8,
              "PP.H4 >= 0.5" = function(d) d$H4 >= 0.5,
              "PP.H4 > PP.H3 among PP.H3 + PP.H4 >= 0.8" = function(d) d[H3 + H4 >= 0.8, H4 > H3])
grid <- CJ(kb = c(500L, 250L), def = c("with_UA", "no_UA"), rule = names(RULES), sorted = FALSE)
tests <- rbindlist(lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i]
  hits <- lapply(c(CKD = "CKD", CAD = "CAD"), function(tr) RULES[[g$rule]](loci[kb == g$kb & def == g$def & Outcome == tr]))
  if (any(!lengths(hits))) stop("No eligible loci: ", g$def, ", ", g$kb, " kb, ", g$rule)
  n <- vapply(hits, sum, numeric(1)); total <- lengths(hits)
  f <- fisher.test(rbind(n, total - n))
  data.table(Half_width_kb = g$kb, Gout_GWAS = if (g$def == "with_UA") "Gout GWAS 1" else "Gout GWAS 2", Comparison = g$rule,
             CKD_n = n[["CKD"]], CKD_total = total[["CKD"]], CAD_n = n[["CAD"]], CAD_total = total[["CAD"]],
             OR = unname(f$estimate), OR_lower = f$conf.int[1], OR_upper = f$conf.int[2], Fisher_P = f$p.value)
}))
fwrite(tests, "04_coloc/results/locus_frequency_tests.csv")
print(tests)
