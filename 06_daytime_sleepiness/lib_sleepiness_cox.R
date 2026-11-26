# Shared helper functions for the daytime-sleepiness analysis
# (used by sleepiness_mortality_attenuation.R; sleepiness_associations.R uses
# ordinary glm/svyglm and does not need this file).
#
# This mirrors the helper functions in
# 01_accelerometry/sri_mortality_attenuation.R, with one deliberate difference:
# daytime sleepiness (UK Biobank field 1220) was recorded on the same baseline
# questionnaire as the other sleep covariates (napping, insomnia, chronotype,
# snoring), not on the day the accelerometer was worn. Models therefore use the
# baseline questionnaire date as the time origin and age at baseline ("Age")
# rather than age at accelerometer wear, and the risk set is the full main
# analytic sample rather than the accelerometer sub-sample. Event/censoring
# logic is otherwise identical to that script: prevalent cases (event on or
# before baseline) are excluded, and an event counts only if it occurs after
# baseline and on or before the follow-up cutoff.
#
# The mortality-attenuation analysis below only needs the two mortality
# outcomes, already carried by the analysis-ready data set.

suppressMessages({ library(data.table); library(survival) })

# 13 UK Biobank covariates used throughout the daytime-sleepiness analysis.
COVS <- c("Age", "Sex", "Race", "Income_cat", "Education_college", "Smoking", "Alcohol", "PA", "BMI_3cat",
          "sleep_chronotype1", "sleep_insomnia1", "sleep_snoring", "sleep_napping")

# Build a survival data set for one outcome.
#   base              data.table with at least baseline_date, fu_end, and keep_cols
#   ev                vector of first-occurrence dates for this outcome, aligned to base's rows
#   keep_cols         columns to retain (exposure + covariates + id/date columns)
#   exclude_prevalent drop participants whose event occurred on or before baseline
#                     (TRUE for incident-disease outcomes; FALSE for mortality,
#                     where everyone at risk from baseline is retained)
#   lag               optional landmark lag in years (not used in the mortality
#                     attenuation analysis here, kept for fidelity with the
#                     shared design used elsewhere in the project)
surv_data <- function(base, ev, keep_cols, exclude_prevalent = TRUE, lag = 0) {
  d <- base[, ..keep_cols]
  d[, ev_date := ev]
  if (exclude_prevalent) d <- d[is.na(ev_date) | ev_date > baseline_date]
  d[, event := as.integer(!is.na(ev_date) & ev_date <= fu_end)]
  d[, time := as.numeric(fifelse(event == 1L, ev_date, fu_end) - baseline_date) / 365.25]
  if (lag > 0) { d <- d[time > lag]; d[, time := time - lag] }
  d[time > 0]
}

# Build a survival data set for one outcome from an already-computed
# event-flag + follow-up-time pair, rather than from raw dates. Used for the
# two mortality outcomes, whose analysis-ready columns (the re-censored UK
# Biobank death outcomes also used by
# 03_phenome_wide_disease/mortality_by_window.R) already carry a binary
# new_onset_death_* flag and a precomputed
# cox_time_death_* duration -- there is no separate raw date to construct
# "time" from, and prevalent-case exclusion does not apply to mortality (no
# one has "already died" at baseline).
#   base       data.table with at least keep_cols
#   event_col  name of the binary (0/1) event column in base
#   time_col   name of the precomputed follow-up-time column in base
#   keep_cols  columns to retain (exposure + covariates)
surv_data_precomputed <- function(base, event_col, time_col, keep_cols) {
  d <- base[, ..keep_cols]
  d[, event := as.integer(base[[event_col]])]
  d[, time := as.numeric(base[[time_col]])]
  d[!is.na(event) & !is.na(time) & time > 0]
}

# Fit a Cox model and return the HR (with 95% CI and P) for each term of interest.
# If events are almost entirely confined to one sex (<1% in the other), the
# model is refit restricted to that sex with Sex dropped from the covariate set
# (this only matters for sex-specific outcomes; it has no effect for mortality,
# which is not sex-restricted in this data set).
cox_hr <- function(d, rhs, covs, terms) {
  sx <- prop.table(table(d[event == 1, Sex]))
  if (length(sx) && min(sx) < 0.01) { d <- d[Sex == names(which.max(sx))]; covs <- setdiff(covs, "Sex") }
  f <- tryCatch(coxph(reformulate(c(rhs, covs), "Surv(time, event)"), data = d), error = function(e) NULL)
  if (is.null(f)) return(NULL)
  cf <- summary(f)$coefficients; ci <- exp(confint(f))
  rbindlist(lapply(terms, function(t) data.table(term = t, hr = exp(cf[t, 1]), lo = ci[t, 1], hi = ci[t, 2],
                                                 p = cf[t, ncol(cf)], n = nrow(d), events = sum(d$event))))
}
