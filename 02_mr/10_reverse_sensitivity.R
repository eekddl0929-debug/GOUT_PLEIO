# Heterogeneity of the reverse MR instruments: I2, I2GX and the contribution of each instrument (Qj).
# Uses the Steiger-filtered instruments of step 7. Leave-one-out results are written by step 7 and MR-PRESSO by step 8.
source("02_mr/00_common.R")

d <- read_data(file.path(REV_DIR, "Reverse_Steiger_SNP_results.csv"))
check(d, c("SNP", "Exposure", "gout_definition", "Steiger_pass", "beta.exposure", "se.exposure", "beta.outcome", "se.outcome"))
d <- d[flag(Steiger_pass) %in% TRUE, .(Exposure = norm_trait(Exposure), Outcome = gwas_label(gout_definition), SNP,
                                       bx = beta.exposure, sx = se.exposure, by = beta.outcome, sy = se.outcome)]
if (any(!is.finite(d$bx) | !is.finite(d$by) | !is.finite(d$sx) | !is.finite(d$sy) | d$sx <= 0 | d$sy <= 0))
  stop("Missing or invalid effect estimate")
if (anyDuplicated(d, by = c("Exposure", "Outcome", "SNP"))) stop("Repeated instrument")
setorder(d, Outcome, Exposure, SNP)

i2 <- function(q, df) 100 * max(0, (q - df) / q)
# Standardized residual z = (by - b_ivw * bx) / sy and Qj = z^2. SNPs with |z| >= 3 are flagged.
d[, IVW_beta := sum(bx * by / sy^2) / sum(bx^2 / sy^2), by = .(Exposure, Outcome)]
d[, Z_residual := (by - IVW_beta * bx) / sy]
d[, Qj := Z_residual^2]
d[, Qj_contribution_pct := 100 * Qj / sum(Qj), by = .(Exposure, Outcome)]
qj <- d[, .(Exposure, Outcome, SNP, Qj, Qj_contribution_pct, Z_residual, Abs_z_ge3 = abs(Z_residual) >= 3, IVW_beta)]

# Exposure effects are oriented to be positive for MR-Egger and I2GX.
summary <- d[, {
  x <- abs(bx); y <- by * sign(bx); w <- 1 / sy^2; n <- .N
  q_ivw <- sum(Qj)
  if (n >= 3L) { fit <- lm(y ~ x, weights = w); q_egger <- sum(w * residuals(fit)^2) } else q_egger <- NA_real_
  wx <- 1 / sx^2
  .(N_SNPs = n, IVW_Q = q_ivw, IVW_Q_df = n - 1L, IVW_Q_P = pchisq(q_ivw, n - 1L, lower.tail = FALSE), I2_IVW_pct = i2(q_ivw, n - 1L),
    Egger_Q = q_egger, Egger_Q_df = n - 2L, Egger_Q_P = pchisq(q_egger, n - 2L, lower.tail = FALSE), I2_Egger_pct = i2(q_egger, n - 2L),
    I2_GX_pct = i2(sum(wx * (x - sum(wx * x) / sum(wx))^2), n - 1L))
}, by = .(Exposure, Outcome)]

fwrite(qj, file.path(REV_DIR, "Reverse_Steiger_Qj.csv"))
fwrite(summary, file.path(REV_DIR, "Reverse_Steiger_I2.csv"), na = "NA")
print(summary)
