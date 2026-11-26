# =============================================================================
# Sleep regularity index (SRI): incident disease, and attenuation of the
# self-reported long-sleep hazard ratio
#
# Implements the "Sleep regularity and disease." paragraph of
# Statistical analysis (UK Biobank only):
#
#   "In the UK Biobank, Cox models related the SRI, per s.d. lower, to the
#   242 outcomes with more than 200 cases after the recording, with
#   follow-up from the recording, the 13 covariates and age at wear, and FDR
#   correction across the 242 outcomes; the analysis was repeated after
#   excluding the first 2 years after the recording.
#   In the accelerometry subsample, the SRI was added to models of
#   self-reported long sleep for the 152 outcomes with at least 10 events
#   among long sleepers, and the change was expressed as attenuation of the
#   log HR, 1 - log HR(with SRI)/log HR(without SRI). This scale differs
#   from the excess-HR scale used for the burden index; the median is
#   reported across the 34 outcomes with at least 20 events among long
#   sleepers and a lower confidence limit above 1."
#
# and the matching numbers for all-cause/cardiovascular mortality reported
# alongside it in Results.
#
# Population: main analytic UK Biobank participants (self-reported 7-9 h or
# > 9 h) who also have an accelerometer-derived sleep regularity index
# (n = 74,088). The SRI is oriented so that a higher value means more
# irregular sleep (sign-flipped from the raw index, which runs the other
# way) and standardized within this population, so "SRI_low_sd" below is
# "per s.d. lower regularity".
#
# Four nested/alternative Cox models are fit for every outcome:
#   main   SRI_low_sd + 13 covariates (age at wear in place of baseline age)
#   lag2   same, with follow-up restarted 2 years after the recording,
#          dropping participants with an event or censoring in that window
#   lsA    self-reported long sleep (LS) + 13 covariates, no SRI
#   lsB    LS + SRI_low_sd + 13 covariates (the attenuation comparison)
# "main" and "lag2" are fit for the 242 disease outcomes only; "lsA"/"lsB"
# are fit for the 242 disease outcomes and for all-cause/cardiovascular
# mortality, since the attenuation statistic is reported for both.
#
# A sex is dropped from the covariate set, and the model restricted to the
# majority sex, when the other sex has under 1% of events (the same rule
# used throughout this repository for sex-specific outcomes).
#
# Input objects (analysis-ready; not included in this repository):
#   base         SRI analysis population, one row per participant: eid,
#                acc_date (recording date), age_acc (age at wear), sri
#                (GGIR-derived sleep regularity index), the covariates in
#                COVS below, LS (1 = long sleep, 0 = 7-9 h), fu_end (disease
#                follow-up end), fu_end_death (mortality follow-up end),
#                death_all_date, death_cvd_date, and one first-occurrence
#                date column per outcome, named as in disease_name of the
#                outcome list
#   outcomes554  outcome list: the same disease outcomes used in the
#                phenome-wide disease analysis (03_phenome_wide_disease/),
#                restricted below to those with more than 200 new cases
#                after the accelerometer recording. Columns: icd_code,
#                disease_name (the matching first-occurrence-date column
#                name in base), chapter, outcome (display label),
#                hr_long_sleep (the main-analysis self-reported-long-sleep
#                HR for that outcome, used only for the reported Spearman
#                correlation against the SRI HR profile)
#
# Output:
#   sri_disease_cox.csv        SRI -> disease, main and 2-year-lag models
#                               (242 outcomes, FDR within model)
#   sri_attenuation.csv        self-reported long sleep HR before/after
#                               adding SRI, and the attenuation of the log
#                               HR, for the 242 disease outcomes and the two
#                               mortality endpoints
#   sri_attenuation_summary.csv  the Methods-reported summary statistics:
#                               median (IQR) attenuation among the 34 robust
#                               disease outcomes, and the mortality figures
# =============================================================================

suppressMessages({ library(data.table); library(survival) })
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

MIN_EVENTS <- 200L   # "more than 200 cases after the recording"

## 13 covariates: as elsewhere in this repository, but with age at
## accelerometer wear (age_acc) in place of baseline age, per Methods ("the
## 13 covariates and age at wear").
COVS <- c("age_acc", "Sex", "Race", "Income_cat", "Education_college", "Smoking", "Alcohol", "PA", "BMI_3cat",
          "sleep_chronotype1", "sleep_insomnia1", "sleep_snoring", "sleep_napping")

## ---- 1-2. analysis population and outcome list ------------------------------
base <- as.data.table(base)
outcomes554 <- as.data.table(outcomes554)

# SRI oriented so that higher = more irregular, standardized within this population
base[, SRI_low_sd := -(sri - mean(sri)) / sd(sri)]

cat(sprintf("SRI population: %d participants, %d long sleepers; SRI-LS Spearman rho = %.2f\n",
            nrow(base), sum(base$LS), cor(base$SRI_low_sd, base$LS, method = "spearman")))

## ---- 3. shared survival-data and Cox helpers --------------------------------
# event = first occurrence strictly after the recording, no later than
# follow-up end; prevalent cases (on or before the recording date) are
# excluded. `lag` restarts follow-up `lag` years after the recording,
# dropping anyone with an event or censoring before that point (robustness
# check: rules out disease already developing at the time of wear).
surv_data <- function(d, event_date_col, fu_end_col, exclude_prevalent = TRUE, lag = 0) {
  d <- copy(d); d[, ev_date := get(event_date_col)]
  if (exclude_prevalent) d <- d[is.na(ev_date) | ev_date > acc_date]
  d[, event := as.integer(!is.na(ev_date) & ev_date <= get(fu_end_col))]
  d[, time  := as.numeric(fifelse(event == 1L, ev_date, get(fu_end_col)) - acc_date) / 365.25]
  if (lag > 0) { d <- d[time > lag]; d[, time := time - lag] }
  d[time > 0]
}
cox_hr <- function(d, rhs, covs, terms) {
  sex_balance <- prop.table(table(d[event == 1, Sex]))
  if (length(sex_balance) && min(sex_balance) < 0.01) {
    d <- d[Sex == names(which.max(sex_balance))]; covs <- setdiff(covs, "Sex")
  }
  fit <- tryCatch(coxph(reformulate(c(rhs, covs), "Surv(time, event)"), data = d), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  cf <- summary(fit)$coefficients; ci <- exp(confint(fit))
  rbindlist(lapply(terms, function(term) data.table(
    term = term, hr = exp(cf[term, 1]), lo = ci[term, 1], hi = ci[term, 2],
    p = cf[term, ncol(cf)], n = nrow(d), events = sum(d$event))))
}

## ---- 4. SRI -> 242 disease outcomes (main model + FDR) ----------------------
disease_main <- rbindlist(lapply(outcomes554$disease_name, function(v) {
  d <- surv_data(base, v, "fu_end")
  r <- cox_hr(d, "SRI_low_sd", COVS, "SRI_low_sd")
  if (is.null(r) || r$events <= MIN_EVENTS) return(NULL)
  cbind(outcomes554[disease_name == v, .(icd_code, disease_name, chapter, outcome, hr_long_sleep)], r)
}))
disease_main[, fdr := p.adjust(p, "BH")]
DISEASE242 <- disease_main[, disease_name]   # the 242 outcomes carried forward below
stopifnot(length(DISEASE242) > 0)
cat(sprintf("SRI -> disease: %d of %d candidate outcomes exceed %d incident cases (FDR < 0.05: %d)\n",
            nrow(disease_main), nrow(outcomes554), MIN_EVENTS, sum(disease_main$fdr < .05)))

## ---- 5. the same 242 outcomes, follow-up restarted 2 years after wear ------
disease_lag2 <- rbindlist(lapply(DISEASE242, function(v) {
  d <- surv_data(base, v, "fu_end", lag = 2)
  r <- cox_hr(d, "SRI_low_sd", COVS, "SRI_low_sd")
  if (is.null(r)) return(NULL)
  cbind(outcomes554[disease_name == v, .(icd_code, disease_name, chapter, outcome, hr_long_sleep)], r)
}))
disease_lag2[, fdr := p.adjust(p, "BH")]

sri_disease <- rbind(cbind(analysis = "main", disease_main), cbind(analysis = "lag2_excl_first_2y", disease_lag2))
fwrite(sri_disease, "sri_disease_cox.csv", bom = TRUE)

rho_main <- cor(log(disease_main$hr), log(disease_main$hr_long_sleep), method = "spearman")
rho_lag2 <- cor(disease_main[match(disease_lag2$disease_name, disease_name), hr],
                disease_lag2$hr, method = "spearman")
cat(sprintf("Spearman rho (SRI HR vs reported-long-sleep HR, main): %.2f\n", rho_main))
cat(sprintf("Spearman rho (SRI HR, main vs 2-year-lag): %.2f\n", rho_lag2))

## ---- 6. attenuation: self-reported long sleep, before/after adding SRI -----
## lsA: long sleep + 13 covariates. lsB: long sleep + SRI + 13 covariates.
## Attenuation of the log HR = 1 - log(HR_lsB) / log(HR_lsA), reported as a
## percentage. Computed for the 242 disease outcomes and for mortality.
fit_ls_pair <- function(d, outcome_label, kind) {
  a <- cox_hr(d, "LS", COVS, "LS")
  b <- cox_hr(d, c("LS", "SRI_low_sd"), COVS, "LS")
  if (is.null(a) || is.null(b)) return(NULL)
  data.table(outcome = outcome_label, kind = kind, n = a$n, events = a$events,
             ls_events = d[LS == 1, sum(event)],
             hrA = a$hr, loA = a$lo, hiA = a$hi,
             hrB = b$hr, loB = b$lo, hiB = b$hi,
             pct_attenuation = 100 * (log(a$hr) - log(b$hr)) / log(a$hr))
}
atten_disease <- rbindlist(lapply(DISEASE242, function(v) {
  d <- surv_data(base, v, "fu_end")
  fit_ls_pair(d, outcomes554[disease_name == v, outcome], "disease")
}))
atten_death <- rbindlist(list(
  fit_ls_pair(surv_data(base, "death_all_date", "fu_end_death", exclude_prevalent = FALSE), "All-cause mortality", "death"),
  fit_ls_pair(surv_data(base, "death_cvd_date",  "fu_end_death", exclude_prevalent = FALSE), "Cardiovascular mortality", "death")))
atten <- rbind(atten_disease, atten_death)
fwrite(atten, "sri_attenuation.csv", bom = TRUE)

## ---- 7. the Methods-reported summary statistics -----------------------------
robust <- atten[kind == "disease" & ls_events >= 20 & loA > 1]   # the "34 outcomes" denominator
summary_stats <- rbind(
  data.table(group = "disease, >=10 LS events (152-outcome denominator in Methods)",
             n = atten[kind == "disease" & ls_events >= 10, .N],
             median_pct_attenuation = atten[kind == "disease" & ls_events >= 10, median(pct_attenuation)],
             iqr_lo = atten[kind == "disease" & ls_events >= 10, quantile(pct_attenuation, .25)],
             iqr_hi = atten[kind == "disease" & ls_events >= 10, quantile(pct_attenuation, .75)]),
  data.table(group = "disease, robust (>=20 LS events & lower CI of HR_A > 1; the 34-outcome figure in Methods)",
             n = robust[, .N], median_pct_attenuation = robust[, median(pct_attenuation)],
             iqr_lo = robust[, quantile(pct_attenuation, .25)], iqr_hi = robust[, quantile(pct_attenuation, .75)]),
  atten_death[, .(group = outcome, n = 1L, median_pct_attenuation = pct_attenuation, iqr_lo = NA_real_, iqr_hi = NA_real_)])
fwrite(summary_stats, "sri_attenuation_summary.csv")

cat("\n== attenuation of the log HR for self-reported long sleep after adding the SRI ==\n")
print(summary_stats[, .(group, n, median_pct_attenuation = round(median_pct_attenuation, 1),
                        iqr = sprintf("%.1f-%.1f", iqr_lo, iqr_hi))])
cat("\n== mortality detail ==\n")
print(atten_death[, .(outcome, hrA = round(hrA, 2), hrB = round(hrB, 2),
                      pct_attenuation = round(pct_attenuation, 1), ls_events)])
