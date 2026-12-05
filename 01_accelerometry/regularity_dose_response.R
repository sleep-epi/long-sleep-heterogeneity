# =============================================================================
# Sleep regularity and night-to-night variability across reported duration
#
# Implements the sentence in the "Accelerometry." paragraph of Statistical
# analysis:
#
#   "Regularity and night-to-night variability across reported duration were
#   modelled in 1-h groups, with curvature tested by a quadratic term."
#
# Two accelerometer measures are modelled against self-reported sleep
# duration, rounded to the nearest whole hour, in both cohorts: the sleep
# regularity index and the night-to-night s.d. of sleep onset. For each
# measure x cohort:
#   - a linear + quadratic regression on continuous rounded hours (5-11 h),
#     adjusted for age and sex, used for the linear/quadratic P-values and
#     the vertex (peak) of the fitted curve, with its 95% CI from the delta
#     method;
#   - the same adjustment set fitted on 1-h duration bins (5, 6, 7, 8, 9,
#     >9 h, each with >= 30 participants), reference = 7 h, giving the
#     adjusted difference from the 7 h bin plotted at each bin.
# NHANES models are survey-weighted (two-cycle MEC weight, matching
# accelerometer_measure_comparison.R); UK Biobank models are unweighted.
#
# Adjustment is deliberately limited to age and sex: the full 13/10-covariate
# set used elsewhere in this repository includes insomnia, itself a
# measure of sleep organisation. The sensitivity analysis that adds insomnia
# and the full covariate set (NHANES only) is nhanes_dose_response.R.
#
# Input objects (analysis-ready; not included in this repository):
#   H    harmonized accelerometer measures, UK Biobank and NHANES, one row
#        per participant (the same object as in
#        accelerometer_measure_comparison.R)
#   DM   NHANES demographic and examination-weight data (SEQN, WTMEC2YR,
#        PSU, strata)
#
# Output:
#   dose_response_adjusted_means.csv: adjusted difference from the 7 h bin
#     at each duration bin, by cohort and measure
#   dose_response_trend_tests.csv: linear term, quadratic (curvature)
#     term, and the fitted vertex with its 95% CI, by cohort and measure
# =============================================================================

suppressMessages({ library(dplyr); library(tidyr); library(survey) })
options(survey.lonely.psu = "adjust")
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

A <- H %>% mutate(pid = as.character(participant_id),
                  h = round(sleep_duration_self_report_h)) %>%
  left_join(DM %>% transmute(pid = as.character(SEQN), w = WTMEC2YR * 2 / 4,
                             psu = PSU, strata = strata), by = "pid")

MEASURES <- c(sleep_regularity_index = "Sleep regularity index",
              sleep_onset_sd_h       = "Sleep onset night-to-night SD (h)")
BINS <- c("5", "6", "7", "8", "9", ">9 h")

fit_one <- function(cohort_name, measure) {
  d0 <- A %>% filter(cohort == cohort_name, is.finite(.data[[measure]]), !is.na(age), !is.na(sex)) %>%
        mutate(Age = age, Sex = factor(sex))
  if (cohort_name == "NHANES") d0 <- d0 %>% filter(!is.na(w), w > 0, !is.na(psu))

  ## continuous trend/curvature: integer hours 5-11 (12 excluded: too few
  ## participants)
  d  <- d0 %>% filter(h >= 5, h <= 11) %>% mutate(y = .data[[measure]], h2 = h^2)
  design <- if (cohort_name == "NHANES") svydesign(ids = ~psu, strata = ~strata, weights = ~w, data = d, nest = TRUE) else NULL
  fit_lin  <- if (cohort_name == "NHANES") svyglm(y ~ h + Age + Sex, design)      else lm(y ~ h + Age + Sex, d)
  fit_quad <- if (cohort_name == "NHANES") svyglm(y ~ h + h2 + Age + Sex, design) else lm(y ~ h + h2 + Age + Sex, d)
  s_lin <- coef(summary(fit_lin)); s_quad <- coef(summary(fit_quad)); V <- vcov(fit_quad)
  b1 <- s_quad["h", 1]; b2 <- s_quad["h2", 1]; vertex <- -b1 / (2 * b2)
  # delta-method SE of the vertex, -b1/(2*b2)
  g  <- c(-1 / (2 * b2), b1 / (2 * b2^2))
  se_vertex <- sqrt(as.numeric(t(g) %*% V[c("h", "h2"), c("h", "h2")] %*% g))
  crit <- function(f) if (cohort_name == "NHANES") qt(0.975, f$df.residual) else 1.96

  ## adjusted marginal means by 1-h bin, reference = 7 h
  dd <- d0 %>% mutate(bin = ifelse(h > 9, ">9 h", as.character(h))) %>% filter(bin %in% BINS)
  keep_bins <- dd %>% count(bin) %>% filter(n >= 30) %>% pull(bin)
  dd <- dd %>% filter(bin %in% keep_bins) %>%
        mutate(bin = relevel(droplevels(factor(bin, BINS)), ref = "7"), y = .data[[measure]])
  fit_bin <- if (cohort_name == "NHANES")
               svyglm(y ~ bin + Age + Sex, svydesign(ids = ~psu, strata = ~strata, weights = ~w, data = dd, nest = TRUE)) else
               lm(y ~ bin + Age + Sex, dd)
  s_bin <- coef(summary(fit_bin)); levs <- levels(dd$bin); rn <- paste0("bin", levs[-1])
  crude <- dd %>% group_by(bin) %>% summarise(crude_mean = mean(y), n = n(), .groups = "drop")

  list(
    adjusted_means = tibble(cohort = cohort_name, metric = measure, bin = levs,
                            adjusted_diff_from_7h = c(0, s_bin[rn, 1]), se = c(0, s_bin[rn, 2])) %>%
      mutate(lo = adjusted_diff_from_7h - crit(fit_bin) * se, hi = adjusted_diff_from_7h + crit(fit_bin) * se) %>%
      left_join(crude, by = "bin") %>% mutate(bin = factor(bin, BINS)) %>% arrange(bin),
    trend_tests = tibble(cohort = cohort_name, metric = measure, n = nrow(d),
                         beta_linear = s_lin["h", 1], p_linear = s_lin["h", 4],
                         beta_quadratic = b2, p_quadratic = s_quad["h2", 4],
                         vertex_h = vertex, vertex_lo = vertex - crit(fit_quad) * se_vertex,
                         vertex_hi = vertex + crit(fit_quad) * se_vertex, vertex_se = se_vertex))
}

R  <- lapply(names(MEASURES), function(m) lapply(c("UK Biobank", "NHANES"), function(co) fit_one(co, m)))
MM <- bind_rows(lapply(R, function(x) bind_rows(lapply(x, `[[`, "adjusted_means"))))
TS <- bind_rows(lapply(R, function(x) bind_rows(lapply(x, `[[`, "trend_tests"))))
write.csv(MM, "dose_response_adjusted_means.csv", row.names = FALSE)
write.csv(TS, "dose_response_trend_tests.csv", row.names = FALSE)

cat("\n=== linear + quadratic trend (age- and sex-adjusted), reference 7 h ===\n")
print(as.data.frame(TS %>% transmute(cohort, metric = substr(MEASURES[metric], 1, 26),
  linear = sprintf("%+.3f (P=%.2g)", beta_linear, p_linear),
  quadratic = sprintf("%+.4f (P=%.1g)", beta_quadratic, p_quadratic),
  peak_h = sprintf("%.2f (%.2f, %.2f)", vertex_h, vertex_lo, vertex_hi))), row.names = FALSE)
cat("\n=== adjusted difference at >9 h, relative to 7 h ===\n")
print(as.data.frame(MM %>% filter(bin == ">9 h") %>%
  transmute(cohort, metric = substr(MEASURES[metric], 1, 26),
            adjusted_diff_from_7h = round(adjusted_diff_from_7h, 3), n)), row.names = FALSE)
