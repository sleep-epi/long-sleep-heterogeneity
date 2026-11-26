# =============================================================================
# Part 4 ("Burden and disease risk") -- bootstrap confidence intervals for
# the attenuation percentage, type 2 diabetes and the two mortality outcomes
#
# Implements the Methods sentence:
#   "Confidence intervals for type 2 diabetes and the two mortality outcomes
#   were obtained from 200 bootstrap resamples of participants, refitting
#   both models (primary sampling units within strata in NHANES)."
#
# For each of the 3 outcomes (type 2 diabetes, all-cause mortality,
# cardiovascular mortality), M2 and M3 (defined exactly as in
# 01_attenuation_M2_M3.R) are refit on 200 bootstrap resamples and the
# attenuation percentage is recomputed each time; the reported CI is the
# empirical 2.5th/97.5th percentile of the bootstrap distribution.
#   - UK Biobank: simple resampling of participants with replacement.
#   - NHANES: a two-stage resample of primary sampling units (PSUs) within
#     strata (the survey design variables SDMVPSU/SDMVSTRA), which is the
#     standard bootstrap for NHANES' complex design; models are fit with
#     survey::svycoxph using the examination weight.
# Type 2 diabetes is only analysed in the UK Biobank (it is not one of the
# two mortality outcomes NHANES contributes to in this part).
#
# Input objects (analysis-ready; not included in this repository):
#   u    UK Biobank analytic sample with the 22 outcomes' columns
#        (new_onset_*/cox_time_*), follow-up set to missing for each
#        disease's prevalent cases, and the re-censored mortality columns
#   S    burden-index object, output of
#        02_subclinical_burden/build_indicators_and_burden_index.R; its
#        NHANES$d data frame also carries the NHANES mortality follow-up,
#        covariates, weights and PSU/strata
#
# Output:
#   bootstrap_CI_attenuation.csv -- one row per cohort x outcome: point
#     estimate of the attenuation percentage, its 200-resample 95% CI, and
#     the number of resamples that produced a finite estimate.
#
# Runtime note: 200 resamples x 2 Cox/svycoxph refits x 4 cohort-outcome
# combinations is the computationally heaviest step in this folder (the
# original analysis took on the order of an hour on a single core for the UK
# Biobank arm alone).
# =============================================================================

suppressMessages({ library(survival); library(survey); library(dplyr); library(tidyr) })
options(survey.lonely.psu = "adjust")
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))
set.seed(20260824)
B_BOOT <- 200

COVU <- c("Age", "Sex", "Race", "Income_cat", "Education_college", "Smoking", "Alcohol", "BMI_3cat", "PA",
          "sleep_chronotype1", "sleep_insomnia1", "sleep_snoring", "sleep_napping")
COVN <- c("Age", "Sex", "Race_ethnicity", "Poverty_income_ratio", "College_education",
          "Smoking_status", "Alcohol_intake", "BMI_category", "Physical_activity", "Insomnia")

pick <- function(D, vs) vs[vapply(vs, function(v) length(unique(na.omit(D[[v]]))) >= 2, logical(1))]
qb   <- function(x) { x <- x[is.finite(x)]; if (length(x) < 20) c(NA, NA, 0) else c(unname(quantile(x, c(.025, .975))), length(x)) }
att  <- function(h2, h3) if (is.na(h2) || h2 < 1.05) NA_real_ else 100 * (h2 - h3) / (h2 - 1)

## ---- UK Biobank: type 2 diabetes + both mortality outcomes ----------------
d <- u %>%
  select(eid, long_sleep_category_10H_2cat, all_of(COVU),
         cox_time_Non_Insulin_Dependent_Diabetes_Mellitus, new_onset_Non_Insulin_Dependent_Diabetes_Mellitus,
         cox_time_death_Any_Cause, new_onset_death_Any_Cause,
         cox_time_death_cardiovascular_disease_any, new_onset_death_cardiovascular_disease_any) %>%
  filter(!is.na(long_sleep_category_10H_2cat))
d$LS <- factor(ifelse(d$long_sleep_category_10H_2cat == "long_sleep", "long", "normal"), levels = c("normal", "long"))
d$B  <- S$UKB$B$scores[["1 Quantile (main)"]][match(d$eid, S$UKB$d$eid)]

VAR_U <- tribble(~outcome, ~ev, ~tm,
  "Type 2 diabetes",         "new_onset_Non_Insulin_Dependent_Diabetes_Mellitus", "cox_time_Non_Insulin_Dependent_Diabetes_Mellitus",
  "All-cause mortality",     "new_onset_death_Any_Cause",                         "cox_time_death_Any_Cause",
  "Cardiovascular mortality","new_onset_death_cardiovascular_disease_any",        "cox_time_death_cardiovascular_disease_any")

res <- list()
for (k in seq_len(nrow(VAR_U))) {
  D <- data.frame(t = d[[VAR_U$tm[k]]], e = d[[VAR_U$ev[k]]], LS = d$LS, B = d$B, d[, COVU])
  D <- D[complete.cases(D) & D$t > 0, ]
  cv <- paste(pick(D, COVU), collapse = " + ")
  fit_once <- function(dd) {
    a <- tryCatch(coxph(as.formula(paste0("Surv(t,e) ~ LS + ", cv)), dd), error = function(e) NULL)
    b <- tryCatch(coxph(as.formula(paste0("Surv(t,e) ~ LS + B + ", cv)), dd), error = function(e) NULL)
    if (is.null(a) || is.null(b)) return(c(NA_real_, NA_real_))
    c(exp(coef(a)["LSlong"]), exp(coef(b)["LSlong"]))
  }
  h <- fit_once(D); h2 <- h[1]; h3 <- h[2]
  bt <- replicate(B_BOOT, { hb <- fit_once(D[sample.int(nrow(D), replace = TRUE), ]); att(hb[1], hb[2]) })
  q <- qb(bt)
  res[[length(res) + 1]] <- tibble(cohort = "UKB", outcome = VAR_U$outcome[k],
    N = nrow(D), events = sum(D$e == 1), HR_M2 = h2, HR_M3 = h3,
    pct_attenuation = att(h2, h3), boot_lo = q[1], boot_hi = q[2], boot_n = q[3])
  cat(sprintf("  [UKB] %-26s attenuation %.1f%%  boot 95%% CI %.1f to %.1f (n=%d)\n",
              VAR_U$outcome[k], att(h2, h3), q[1], q[2], q[3]))
}

## ---- NHANES: both mortality outcomes, PSU-within-strata bootstrap --------
nd <- S$NHANES$d
nd$LS <- factor(ifelse(nd$Long_sleep == 1, "long", "normal"), levels = c("normal", "long"))
nd$B  <- S$NHANES$B$scores[["1 Quantile (main)"]]

VAR_N <- tribble(~outcome, ~ev,
  "All-cause mortality", "AllCauseDeath",
  "Cardiovascular mortality", "BroadCVDDeath")

for (k in seq_len(nrow(VAR_N))) {
  D <- data.frame(t = nd$FollowupMonths / 12, e = nd[[VAR_N$ev[k]]], LS = nd$LS, B = nd$B,
                   w = nd$analysis_weight, psu = nd$SDMVPSU, str = nd$SDMVSTRA, nd[, COVN])
  D <- D[complete.cases(D) & D$t > 0 & D$w > 0, ]
  cv <- paste(pick(D, COVN), collapse = " + ")
  mk_design <- function(dd) svydesign(ids = ~psu, strata = ~str, weights = ~w, data = dd, nest = TRUE)
  fit_once <- function(dd) {
    de <- mk_design(dd)
    a <- tryCatch(svycoxph(as.formula(paste0("Surv(t,e) ~ LS + ", cv)), design = de), error = function(e) NULL)
    b <- tryCatch(svycoxph(as.formula(paste0("Surv(t,e) ~ LS + B + ", cv)), design = de), error = function(e) NULL)
    if (is.null(a) || is.null(b)) return(c(NA_real_, NA_real_))
    c(exp(coef(a)["LSlong"]), exp(coef(b)["LSlong"]))
  }
  h <- fit_once(D); h2 <- h[1]; h3 <- h[2]
  ## Two-stage PSU-within-strata bootstrap: resample PSUs with replacement
  ## within each stratum, then take every observation of each resampled PSU
  ## (relabelling PSU id so svydesign treats each draw as independent).
  strata_psu <- unique(D[, c("str", "psu")])
  by_strata <- split(strata_psu, strata_psu$str)
  bt <- replicate(B_BOOT, {
    picked <- do.call(rbind, lapply(by_strata, function(g) g[sample.int(nrow(g), replace = TRUE), , drop = FALSE]))
    sm <- do.call(rbind, lapply(seq_len(nrow(picked)), function(j) {
      r <- D[D$str == picked$str[j] & D$psu == picked$psu[j], ]
      r$psu <- j; r$str <- picked$str[j]; r
    }))
    hb <- fit_once(sm); att(hb[1], hb[2])
  })
  q <- qb(bt)
  res[[length(res) + 1]] <- tibble(cohort = "NHANES", outcome = VAR_N$outcome[k],
    N = nrow(D), events = sum(D$e == 1), HR_M2 = h2, HR_M3 = h3,
    pct_attenuation = att(h2, h3), boot_lo = q[1], boot_hi = q[2], boot_n = q[3])
  cat(sprintf("  [NHANES] %-26s attenuation %.1f%%  boot 95%% CI %.1f to %.1f (n=%d)\n",
              VAR_N$outcome[k], att(h2, h3), q[1], q[2], q[3]))
}

res <- bind_rows(res)
write.csv(res, "bootstrap_CI_attenuation.csv", row.names = FALSE)
cat("\n== Bootstrap CIs for the attenuation percentage ==\n")
print(as.data.frame(res), right = FALSE)
