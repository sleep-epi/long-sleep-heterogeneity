# =============================================================================
# Share of the reported between-group duration difference present in the
# accelerometer recording, with bootstrap confidence intervals
#
# Implements the sentence in the "Accelerometry." paragraph of Statistical
# analysis:
#
#   "The share of the reported difference present in the recording was the
#   ratio of the between-group difference in accelerometer-derived duration
#   to that in reported duration, with 95% CIs from 2,000 bootstrap
#   replicates (participants within group in the UK Biobank; primary
#   sampling units within strata, with Rao-Wu rescaling, in NHANES)."
#
# For each end of the reported-duration distribution (<7 h and >9 h, each
# against the 7-9 h reference group), the ratio is
#   pct_recovered = 100 * (accelerometer_mean[end] - accelerometer_mean[ref])
#                       / (reported_mean[end]      - reported_mean[ref])
# computed on the same participants for both the numerator and denominator,
# so the two means share sampling variability; the bootstrap resamples
# participants so that covariance is preserved.
#
# Input objects (analysis-ready; not included in this repository):
#   H    harmonized accelerometer measures, UK Biobank and NHANES, one row
#        per participant (the same object as in
#        accelerometer_measure_comparison.R)
#   DM   NHANES demographic and examination-weight data (SEQN, WTMEC2YR,
#        PSU, strata)
#
# Output:
#   recovery_ratio_bootstrap.csv: one row per cohort x end (<7 h, >9 h) with
#     the point estimate, 95% bootstrap CI, and the reported-vs-recorded
#     group-mean differences the ratio is built from.
# =============================================================================

suppressMessages({ library(dplyr); library(tidyr) })
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

set.seed(20260906)
B <- 2000L   # bootstrap replicates, per Methods

A <- H %>% mutate(pid = as.character(participant_id),
                  grp = cut(sleep_duration_self_report_h, c(-Inf, 6.99, 9.0, Inf),
                            labels = c("<7 h", "7-9 h", ">9 h"))) %>%
  left_join(DM %>% transmute(pid = as.character(SEQN), w = WTMEC2YR * 2 / 4,
                             psu = PSU, strata = strata), by = "pid")

GROUP_LEVELS <- c("<7 h", "7-9 h", ">9 h")
ENDS <- c("<7 h", ">9 h")

ratio_from <- function(reported_mean, accel_mean, ends) {
  vapply(ends, function(g) (accel_mean[[g]] - accel_mean[["7-9 h"]]) /
                            (reported_mean[[g]] - reported_mean[["7-9 h"]]), 0)
}

## ---- UK Biobank: resample participants with replacement, within group -----
## Each participant carries both their reported and accelerometer-derived
## duration, so a within-group participant bootstrap keeps the covariance
## between the two means intact.
U <- A %>% filter(cohort == "UK Biobank", is.finite(objective_sleep_h),
                  is.finite(sleep_duration_self_report_h), !is.na(grp))
uv <- lapply(GROUP_LEVELS, function(g) { i <- which(U$grp == g)
  list(reported = U$sleep_duration_self_report_h[i], accel = U$objective_sleep_h[i]) })
names(uv) <- GROUP_LEVELS
u_reported_mean <- sapply(uv, function(z) mean(z$reported))
u_accel_mean    <- sapply(uv, function(z) mean(z$accel))
u_point         <- ratio_from(as.list(u_reported_mean), as.list(u_accel_mean), ENDS)

# Resample indices are generated in chunks of `chunk` replicates at a time;
# generating all n*B indices in one call can exhaust memory for the larger
# UK Biobank groups.
bootstrap_group_means <- function(reported, accel, B, chunk = 100) {
  n <- length(reported); out <- matrix(0, B, 2)
  for (s in seq(1, B, by = chunk)) {
    k  <- min(chunk, B - s + 1)
    ix <- sample.int(n, n * k, replace = TRUE)
    out[s:(s + k - 1), 1] <- colMeans(matrix(reported[ix], n, k))
    out[s:(s + k - 1), 2] <- colMeans(matrix(accel[ix],    n, k))
  }
  out
}
u_boot <- lapply(uv, function(z) bootstrap_group_means(z$reported, z$accel, B))
u_boot_ratio <- t(sapply(ENDS, function(g)
  (u_boot[[g]][, 2] - u_boot[["7-9 h"]][, 2]) / (u_boot[[g]][, 1] - u_boot[["7-9 h"]][, 1])))

## ---- NHANES: Rao-Wu rescaling bootstrap of PSUs within strata --------------
## In each stratum, n_h - 1 PSUs are drawn with replacement and each PSU's
## weights are multiplied by n_h / (n_h - 1) x (times drawn); single-PSU
## strata keep their weights.
N <- A %>% filter(cohort == "NHANES", is.finite(objective_sleep_h),
                  is.finite(sleep_duration_self_report_h), !is.na(grp),
                  !is.na(w), w > 0, !is.na(psu), !is.na(strata))
grp_idx   <- as.integer(factor(N$grp, GROUP_LEVELS))
wt        <- N$w
reported  <- N$sleep_duration_self_report_h
accel     <- N$objective_sleep_h

weighted_group_means <- function(i) {
  M <- rowsum(cbind(wt[i], wt[i] * reported[i], wt[i] * accel[i]), grp_idx[i])
  list(reported = setNames(M[, 2] / M[, 1], GROUP_LEVELS[as.integer(rownames(M))]),
       accel    = setNames(M[, 3] / M[, 1], GROUP_LEVELS[as.integer(rownames(M))]))
}
m0 <- weighted_group_means(seq_len(nrow(N)))
n_point <- ratio_from(as.list(m0$reported), as.list(m0$accel), ENDS)

psu_clusters   <- split(seq_len(nrow(N)), list(N$strata, N$psu), drop = TRUE)
strata_of_psu  <- split(seq_along(psu_clusters), sub("\\.[^.]*$", "", names(psu_clusters)))
psu_of_row <- integer(nrow(N)); for (j in seq_along(psu_clusters)) psu_of_row[psu_clusters[[j]]] <- j
weighted_group_means_mult <- function(mu) {
  ww <- wt * mu
  M <- rowsum(cbind(ww, ww * reported, ww * accel), grp_idx)
  list(reported = setNames(M[, 2] / M[, 1], GROUP_LEVELS[as.integer(rownames(M))]),
       accel    = setNames(M[, 3] / M[, 1], GROUP_LEVELS[as.integer(rownames(M))]))
}
n_boot_ratio <- replicate(B, {
  mult <- numeric(length(psu_clusters))
  for (k in strata_of_psu) {
    nh <- length(k)
    mult[k] <- if (nh == 1) 1 else nh / (nh - 1) * tabulate(sample.int(nh, nh - 1, replace = TRUE), nh)
  }
  m <- weighted_group_means_mult(mult[psu_of_row])
  ratio_from(as.list(m$reported), as.list(m$accel), ENDS)
})

## ---- assemble ----------------------------------------------------------------
boot_ci <- function(x) quantile(x, c(.025, .975), na.rm = TRUE)
REC <- bind_rows(
  tibble(cohort = "UK Biobank", grp = ENDS, pct_recovered = 100 * u_point,
         lo = 100 * apply(u_boot_ratio, 1, function(z) boot_ci(z)[1]),
         hi = 100 * apply(u_boot_ratio, 1, function(z) boot_ci(z)[2]),
         reported_diff_h = u_reported_mean[ENDS] - u_reported_mean[["7-9 h"]],
         accel_diff_h    = u_accel_mean[ENDS]    - u_accel_mean[["7-9 h"]],
         n = sapply(ENDS, function(g) sum(U$grp == g)), weighted = FALSE),
  tibble(cohort = "NHANES", grp = ENDS, pct_recovered = 100 * n_point,
         lo = 100 * apply(n_boot_ratio, 1, function(z) boot_ci(z)[1]),
         hi = 100 * apply(n_boot_ratio, 1, function(z) boot_ci(z)[2]),
         reported_diff_h = sapply(ENDS, function(g) m0$reported[[g]] - m0$reported[["7-9 h"]]),
         accel_diff_h    = sapply(ENDS, function(g) m0$accel[[g]]    - m0$accel[["7-9 h"]]),
         n = sapply(ENDS, function(g) sum(N$grp == g)), weighted = TRUE)
) %>%
  mutate(minutes_per_reported_hour = .6 * pct_recovered,
         minutes_lo = .6 * lo, minutes_hi = .6 * hi,
         end = ifelse(grp == "<7 h", "Short end", "Long end"), bootstrap_replicates = B)
write.csv(REC, "recovery_ratio_bootstrap.csv", row.names = FALSE)

cat("=== share of the reported difference present in the recording (bootstrap B = 2000) ===\n")
print(as.data.frame(REC %>% transmute(cohort, end, n,
  reported_diff_h = round(reported_diff_h, 2), accel_diff_h = round(accel_diff_h, 2),
  pct_recovered = sprintf("%.1f%% (%.1f, %.1f)", pct_recovered, lo, hi),
  minutes_per_reported_hour = round(minutes_per_reported_hour, 1))), row.names = FALSE)
