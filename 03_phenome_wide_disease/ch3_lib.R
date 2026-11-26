# =============================================================================
# Shared helper functions for the phenome-wide disease analysis
#
# Loaded (via source()) by phewas_cox_and_lag.R, sex_age_stratified.R and
# followup_windows_and_landmark.R in this folder.
#
# No inputs/outputs of its own; defines four functions only.
# =============================================================================

suppressMessages({ library(data.table); library(survival); library(parallel) })

# Pulls one outcome's 4 derived columns out of a per-block outcome-extract
# table `o` (one element of the input list outcome_blocks) and attaches them
# to the base cohort.
#   prev  = diagnosed with this outcome before baseline (1/0)
#   event = incident diagnosis during follow-up (1/0)
#   y2    = incident diagnosis within the first 2 years after baseline (1/0),
#           used by the lagged sensitivity analysis
#   time  = Cox follow-up time in years (baseline to first of diagnosis,
#           death, loss to follow-up, or administrative censoring)
outcome_data <- function(base, o, dn) {
  data.table(base, prev = o[[paste0("baseline_", dn)]], event = o[[paste0("new_onset_", dn)]],
             y2 = o[[paste0(dn, "_2y_after_baseline")]], time = o[[paste0("cox_time_", dn)]])
}

# Fits the Cox model "Surv(time, event) ~ LS + covs" (optionally left-truncated
# via `start`) and extracts the self-reported-long-sleep (LS = "long" vs
# "normal") hazard ratio, Wald 95% CI and P value. Returns sample/event counts
# alongside so that per-outcome/per-window minimum-event rules can be applied
# by the caller.
fit_ls <- function(d, covs, tvar = "time", start = NULL) {
  lhs <- if (is.null(start)) sprintf("Surv(%s, event)", tvar) else sprintf("Surv(%s, %s, event)", start, tvar)
  f <- tryCatch(coxph(as.formula(paste(lhs, "~ LS +", paste(covs, collapse = " + "))), data = d), error = function(e) NULL)
  base_n <- list(n = nrow(d), events = sum(d$event), n_long = sum(d$LS == "long"), events_long = sum(d$event[d$LS == "long"]))
  if (is.null(f) || !"LSlong" %in% rownames(summary(f)$coefficients)) return(c(base_n, HR = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_))
  s <- summary(f); ci <- s$conf.int["LSlong", ]
  c(base_n, HR = unname(ci[1]), lo = unname(ci[3]), hi = unname(ci[4]), P = unname(s$coefficients["LSlong", "Pr(>|z|)"]))
}

# Wald P value for the multiplicative LS x modifier interaction, from a Cox
# model "Surv(time, event) ~ LS * md + covs" (md = "Sex" or "Age_group").
p_int <- function(d, covs, md) {
  f <- tryCatch(coxph(as.formula(paste0("Surv(time, event) ~ LS * ", md, " + ", paste(covs, collapse = " + "))), data = d), error = function(e) NULL)
  if (is.null(f)) return(c(beta_int = NA_real_, P_int = NA_real_))
  k <- grep("^LSlong:", names(coef(f)), value = TRUE)[1]
  if (is.na(k)) return(c(beta_int = NA_real_, P_int = NA_real_))
  c(beta_int = unname(coef(f)[k]), P_int = unname(summary(f)$coefficients[k, "Pr(>|z|)"]))
}

fmt_ci <- function(lo, hi) sprintf("[%.3f, %.3f]", lo, hi)
