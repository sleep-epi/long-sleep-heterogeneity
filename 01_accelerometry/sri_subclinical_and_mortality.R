# =============================================================================
# Sleep regularity index (SRI): sample, subclinical indicators, burden index
# and mortality
#
# The Methods paragraph "Sleep regularity and disease." (incident disease and
# the attenuation of the self-reported long-sleep HR) is implemented in
# sri_mortality_attenuation.R. This script produces the remaining analyses.
#
#   Exposure: sleep regularity index (SRI) per 1 s.d. lower (s.d. 12.0 in the
#   UK Biobank and 15.1 in NHANES), in main analytic participants with an SRI:
#   74,088 in the UK Biobank (1,077 self-reported long sleepers) and 5,353 in
#   NHANES 2011-2014 (254 self-reported long sleepers). Models adjusted for 13
#   covariates (UK Biobank; age at wear in time-to-event models) or 10
#   covariates with survey weights (NHANES). Outcomes: the 10 subclinical
#   indicators (C-reactive protein was not measured in NHANES in 2011-2014),
#   the burden index across SRI quintiles (Q1, most regular), burden index
#   points per s.d. lower SRI overall and by sex and age, and all-cause and
#   cardiovascular mortality.
#
# Timing: in the UK Biobank the indicators were measured at baseline
# (2006-2010) and the accelerometer was worn in 2013-2015, so the indicator
# and burden models use baseline age, and the mortality models use age at
# wear with follow-up from the recording. In NHANES the indicators and the
# recording come from the same examination.
#
# NHANES: accelerometry covers the 2011-2012 and 2013-2014 cycles only, so the
# weight is the two-cycle examination weight, WTMEC2YR x 2/4. The survey
# design is built on all main-analytic participants of these two cycles and
# then restricted to those with an SRI, so that variances refer to that
# subpopulation.
#
# Input objects (analysis-ready; not included in this repository):
#   ukb       UK Biobank participants of the main analytic sample (self-
#             reported 7-9 h or > 9 h) with an accelerometer-derived SRI, one
#             row per participant: eid; sri; acc_date (recording date, Date);
#             age_acc (age at wear); Age (baseline age) and Age_2cat; the 13
#             covariates; long_sleep_category_10H_2cat; fu_end (end of
#             follow-up, Date); death_all_date and death_cvd_date (Date);
#             Z_<indicator>, the 10 oriented indicator z-scores standardized
#             over the whole analytic sample; Q_<indicator>,
#             the 0/1 indicator flags of the main (quantile) scoring; sbi_q,
#             sbi_z and sbi_c, the burden index under the quantile (main),
#             continuous (z) and clinical-threshold scorings (the indicator
#             and burden columns come from 02_subclinical_burden/)
#   nh        NHANES 2011-2014 participants of the main analytic sample with
#             an SRI, one row per participant: SEQN; sri; Age, Age_2cat and
#             the other covariates in COV_NH; Long_sleep (1 = > 9 h);
#             MortalityEligible, FollowupYears, AllCauseDeath and
#             BroadCVDDeath (public-use linked mortality file); Z_, Q_ and
#             sbi_ columns as for ukb
#   nh_frame  NHANES design frame: all main-analytic participants of the
#             2011-2012 and 2013-2014 cycles, with SEQN, SDMVPSU, SDMVSTRA and
#             w_acc (WTMEC2YR x 2/4)
#
# Output:
#   sri_sample.csv               n, long sleepers, SRI mean (s.d.), n with a
#                                  burden index, median follow-up
#   sri_indicators_per_sd.csv    each indicator per
#                                  1 s.d. lower SRI; FDR across the 10
#                                  indicators within population
#   sri_flagged_by_quintile.csv  share flagged on each indicator by SRI
#                                  quintile, chi-squared test (Rao-Scott in
#                                  NHANES) and FDR across indicators within
#                                  population
#   sri_burden_by_quintile.csv   mean burden index
#                                  (three scorings) by SRI quintile
#   sri_burden_trend.csv         adjusted burden index per quintile and per
#                                  1 s.d. lower SRI (three scorings)
#   sri_burden_strata.csv        burden index (main
#                                  scoring) per 1 s.d. lower SRI, overall and
#                                  by sex and age
#   sri_burden_interaction.csv   P for interaction with sex and age group,
#                                  FDR within population
#   sri_mortality.csv            all-cause and
#                                  cardiovascular mortality per 1 s.d. lower
#                                  SRI and by quintile
# =============================================================================

suppressMessages({ library(data.table); library(survey); library(survival) })
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))
options(survey.lonely.psu = "adjust")

ITEMS   <- c("CRP", "HbA1c", "HDL_C", "eGFR", "Albumin", "GGT", "RDW", "FEV1", "Cognition", "Grip")
SCHEMES <- c(sbi_q = "Quantile (main)", sbi_z = "Continuous (z)", sbi_c = "Clinical thresholds")

## UK Biobank: 13 covariates, with baseline age for the indicator and burden
## models and age at wear for mortality; NHANES: 10 covariates.
COV_UKB      <- c("Age", "Sex", "Race", "Income_cat", "Education_college", "Smoking", "Alcohol", "PA", "BMI_3cat",
                  "sleep_chronotype1", "sleep_insomnia1", "sleep_snoring", "sleep_napping")
COV_UKB_WEAR <- c("age_acc", "Sex", "Race", "Income_cat", "Education_college", "Smoking", "Alcohol", "PA", "BMI_3cat",
                  "sleep_chronotype1", "sleep_insomnia1", "sleep_snoring", "sleep_napping")
COV_NH       <- c("Age", "Sex", "Race_ethnicity", "Poverty_income_ratio", "College_education", "Smoking_status",
                  "Alcohol_intake", "Physical_activity", "BMI_category", "Insomnia")

## ---- 1. exposure: SRI per 1 s.d. lower, and quintiles ----------------------
## Standardized within each population and sign-flipped, so that a higher
## value means more irregular sleep (the same direction as the indicators,
## higher = worse). Quintiles within population, Q1 = most regular
## (reference); SRI_q_num codes Q1-Q5 as 0-4 for the trend test.
orient_sri <- function(dt) {
  dt[, SRI_low_sd := -(sri - mean(sri)) / sd(sri)]
  dt[, SRI_q := factor(paste0("Q", 6L - as.integer(cut(sri, quantile(sri, 0:5 / 5), include.lowest = TRUE))),
                       levels = paste0("Q", 1:5))]
  dt[, SRI_q_num := as.integer(SRI_q) - 1L]
  dt
}
ukb <- orient_sri(as.data.table(ukb))
nh  <- orient_sri(as.data.table(nh))

## ---- 2. sample --------------------------------------------------------------
sample_tab <- rbind(
  ukb[, .(cohort = "UKB", n = .N, long = sum(long_sleep_category_10H_2cat == "long_sleep"),
          sri_mean = mean(sri), sri_sd = sd(sri), burden_n = sum(!is.na(sbi_q)),
          fu_median_y = median(as.numeric(fu_end - acc_date)) / 365.25)],
  nh[, .(cohort = "NHANES", n = .N, long = sum(Long_sleep == 1),
         sri_mean = mean(sri), sri_sd = sd(sri), burden_n = sum(!is.na(sbi_q)),
         fu_median_y = median(FollowupYears, na.rm = TRUE))])
fwrite(sample_tab, "sri_sample.csv", bom = TRUE)

## ---- 3. NHANES survey design ------------------------------------------------
frame <- merge(as.data.table(nh_frame),
               nh[, setdiff(names(nh), c("SDMVPSU", "SDMVSTRA", "w_acc")), with = FALSE],
               by = "SEQN", all.x = TRUE)
frame[, in_acc := !is.na(sri)]
des <- subset(svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_acc, nest = TRUE, data = frame), in_acc)

fml <- function(y, x, covs) reformulate(c(x, covs), response = y)
# When the design has fewer than 1 residual d.f. (an NHANES indicator measured
# in a single cycle has too few PSUs, e.g. FEV1, 2011-2012 only), the CI and P
# use the normal approximation, flagged in df_note.
tidy <- function(fit, term, df = Inf) {
  cf <- summary(fit, df.resid = max(df, 1))$coefficients
  if (!term %in% rownames(cf)) return(data.table(beta = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, df_note = ""))
  b <- cf[term, 1]; se <- cf[term, 2]
  if (df < 1) return(data.table(beta = b, lo = b - 1.96 * se, hi = b + 1.96 * se,
                                p = 2 * pnorm(-abs(b / se)), df_note = "df < 1, normal approximation"))
  q <- qt(.975, df)
  data.table(beta = b, lo = b - q * se, hi = b + q * se, p = cf[term, ncol(cf)], df_note = "")
}
fit_ukb <- function(y, x, covs, data = ukb) lm(fml(y, x, covs), data = data)
fit_nh  <- function(y, x, covs, d = des)    svyglm(fml(y, x, covs), design = d)

## ---- 4. ten indicators per 1 s.d. lower SRI ---------------------------------
res_b <- rbindlist(lapply(ITEMS, function(it) {
  y <- paste0("Z_", it)
  cu <- if (it == "FEV1") setdiff(COV_UKB, "Race") else COV_UKB      # UK Biobank FEV1: White participants only
  r_u <- cbind(cohort = "UKB", item = it, n = sum(complete.cases(ukb[, c(y, "SRI_low_sd", cu), with = FALSE])),
               tidy(fit_ukb(y, "SRI_low_sd", cu), "SRI_low_sd"))
  n_nh <- sum(!is.na(nh[[y]]))
  r_n <- if (n_nh < 50) data.table(cohort = "NHANES", item = it, n = n_nh, beta = NA, lo = NA, hi = NA, p = NA,
                                   df_note = "not measured in 2011-2014") else {
    f <- fit_nh(y, "SRI_low_sd", COV_NH)
    cbind(cohort = "NHANES", item = it, n = n_nh, tidy(f, "SRI_low_sd", f$df.residual))
  }
  rbind(r_u, r_n)
}))
res_b[, fdr := p.adjust(p, "BH"), by = cohort]
fwrite(res_b, "sri_indicators_per_sd.csv", bom = TRUE)

## ---- 5. SRI quintiles: share flagged and burden index -----------------------
flag_u <- rbindlist(lapply(ITEMS, function(it) {
  v <- paste0("Q_", it); d <- ukb[!is.na(get(v))]
  tab <- d[, .(pct = 100 * mean(get(v)), n = .N), by = SRI_q]
  cbind(cohort = "UKB", item = it, tab, p = chisq.test(table(d$SRI_q, d[[v]]))$p.value)
}))
flag_n <- rbindlist(lapply(ITEMS, function(it) {
  v <- paste0("Q_", it)
  if (sum(!is.na(nh[[v]])) < 50) return(NULL)
  d  <- subset(des, !is.na(get(v)))
  m  <- svyby(reformulate(v), ~SRI_q, d, svymean, na.rm = TRUE)
  p  <- svychisq(reformulate(c("SRI_q", v)), d, statistic = "F")$p.value
  data.table(cohort = "NHANES", item = it, SRI_q = m$SRI_q, pct = 100 * m[[v]],
             n = as.integer(table(nh[!is.na(get(v)), SRI_q])), p = as.numeric(p))
}))
flag <- rbind(flag_u, flag_n)
# one P per indicator (repeated across quintile rows); BH across indicators within population
flag[, fdr := { u <- unique(.SD[, .(item, p)]); u$fdr <- p.adjust(u$p, "BH"); u$fdr[match(item, u$item)] }, by = cohort]
fwrite(flag[order(cohort, item, SRI_q)], "sri_flagged_by_quintile.csv", bom = TRUE)

means_u <- rbindlist(lapply(names(SCHEMES), function(s)
  ukb[!is.na(get(s)), .(cohort = "UKB", scheme = SCHEMES[[s]], mean = mean(get(s)),
                        lo = mean(get(s)) - 1.96 * sd(get(s)) / sqrt(.N), hi = mean(get(s)) + 1.96 * sd(get(s)) / sqrt(.N),
                        n = .N), by = SRI_q]))
means_n <- rbindlist(lapply(names(SCHEMES), function(s) {
  m <- svyby(reformulate(s), ~SRI_q, subset(des, !is.na(get(s))), svymean, na.rm = TRUE)
  data.table(SRI_q = m$SRI_q, cohort = "NHANES", scheme = SCHEMES[[s]], mean = m[[s]],
             lo = m[[s]] - 1.96 * SE(m), hi = m[[s]] + 1.96 * SE(m),
             n = as.integer(table(nh[!is.na(get(s)), SRI_q])))
}))
fwrite(rbind(means_u, means_n)[order(cohort, scheme, SRI_q)], "sri_burden_by_quintile.csv", bom = TRUE)

# adjusted burden index per quintile (trend) and per 1 s.d. lower SRI, three scorings
trend <- rbindlist(lapply(names(SCHEMES), function(s) rbindlist(lapply(c("SRI_q_num", "SRI_low_sd"), function(x) {
  fn <- fit_nh(s, x, COV_NH)
  rbind(cbind(cohort = "UKB",    scheme = SCHEMES[[s]], term = x, tidy(fit_ukb(s, x, COV_UKB), x)),
        cbind(cohort = "NHANES", scheme = SCHEMES[[s]], term = x, tidy(fn, x, fn$df.residual)))
}))))
fwrite(trend, "sri_burden_trend.csv", bom = TRUE)

## ---- 6. burden index per 1 s.d. lower SRI by sex and age --------------------
strata <- list(Overall = NULL, Male = quote(Sex == "Male"), Female = quote(Sex == "Female"),
               `<60` = quote(Age_2cat == "<60"), `>=60` = quote(Age_2cat != "<60"))
res_d <- rbindlist(lapply(names(strata), function(g) {
  e  <- strata[[g]]
  cu <- setdiff(COV_UKB, if (g %in% c("Male", "Female")) "Sex")
  cn <- setdiff(COV_NH,  if (g %in% c("Male", "Female")) "Sex")
  du <- if (is.null(e)) ukb else ukb[eval(e)]
  dn <- if (is.null(e)) des else subset(des, eval(e))
  fn <- fit_nh("sbi_q", "SRI_low_sd", cn, dn)
  rbind(cbind(cohort = "UKB",    stratum = g, n = du[!is.na(sbi_q), .N], tidy(fit_ukb("sbi_q", "SRI_low_sd", cu, du), "SRI_low_sd")),
        cbind(cohort = "NHANES", stratum = g, n = nrow(dn$variables[!is.na(dn$variables$sbi_q), ]),
              tidy(fn, "SRI_low_sd", fn$df.residual)))
}))
inter <- rbindlist(lapply(c("Sex", "Age_2cat"), function(m) {
  fu <- lm(update(fml("sbi_q", "SRI_low_sd", COV_UKB), as.formula(paste("~ . + SRI_low_sd:", m, "+", m))), data = ukb)
  fn <- svyglm(update(fml("sbi_q", "SRI_low_sd", COV_NH), as.formula(paste("~ . + SRI_low_sd:", m, "+", m))), design = des)
  pick <- function(f) { cf <- summary(f)$coefficients; cf[grep("^SRI_low_sd:", rownames(cf)), ncol(cf)][1] }
  data.table(modifier = m, cohort = c("UKB", "NHANES"), p_int = c(pick(fu), pick(fn)))
}))
inter[, fdr_int := p.adjust(p_int, "BH"), by = cohort]
fwrite(res_d, "sri_burden_strata.csv", bom = TRUE)
fwrite(inter, "sri_burden_interaction.csv", bom = TRUE)

## ---- 7. mortality -----------------------------------------------------------
hr_row <- function(fit, terms) {
  cf <- summary(fit)$coefficients; ci <- exp(confint(fit))
  rbindlist(lapply(terms, function(t) data.table(term = t, hr = exp(cf[t, 1]), lo = ci[t, 1], hi = ci[t, 2],
                                                 p = cf[t, ncol(cf)])))
}
QTERMS <- paste0("SRI_q", c("Q2", "Q3", "Q4", "Q5"))

# UK Biobank: follow-up from the recording; event = death no later than the
# end of follow-up. Death records are complete to early July 2024, so
# mortality follow-up ends on 2024-06-30.
ukb_m <- copy(ukb)[, fu_end := pmin(fu_end, as.Date("2024-06-30"))]
surv_death <- function(d, ev) {
  d <- copy(d); d[, ev_date := ev]
  d[, event := as.integer(!is.na(ev_date) & ev_date <= fu_end)]
  d[, time := as.numeric(fifelse(event == 1L, ev_date, fu_end) - acc_date) / 365.25]
  d[time > 0]
}
fit_cox <- function(d, covs) {
  # outcome confined to one sex (other sex < 1% of events): restrict to that sex and drop Sex
  sx <- d[event == 1, prop.table(table(Sex))]
  if (min(sx) < 0.01) { keep <- names(which.max(sx)); d <- d[Sex == keep]; covs <- setdiff(covs, "Sex") }
  f1 <- coxph(reformulate(c("SRI_low_sd", covs), "Surv(time, event)"), data = d)
  f2 <- coxph(reformulate(c("SRI_q", covs),      "Surv(time, event)"), data = d)
  list(sd = hr_row(f1, "SRI_low_sd"), q = hr_row(f2, QTERMS), n = nrow(d), events = sum(d$event))
}
mort_u <- rbindlist(lapply(c(all = "death_all_date", cvd = "death_cvd_date"), function(v) {
  r <- fit_cox(surv_death(ukb_m, ukb_m[[v]]), COV_UKB_WEAR)
  cbind(cohort = "UKB", outcome = v, n = r$n, events = r$events, rbind(r$sd, r$q))
}))

# NHANES: survey-weighted Cox models among participants eligible for
# mortality linkage with follow-up > 0
frame[, use := !is.na(sri) & MortalityEligible %in% TRUE & FollowupYears > 0]
des_m <- subset(svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_acc, nest = TRUE, data = frame), use)
mort_n <- rbindlist(lapply(c(all = "AllCauseDeath", cvd = "BroadCVDDeath"), function(v) {
  dd <- subset(des_m, !is.na(get(v)))
  f1 <- svycoxph(reformulate(c("SRI_low_sd", COV_NH), sprintf("Surv(FollowupYears, %s)", v)), design = dd)
  f2 <- svycoxph(reformulate(c("SRI_q", COV_NH),      sprintf("Surv(FollowupYears, %s)", v)), design = dd)
  cbind(cohort = "NHANES", outcome = v, n = nrow(dd$variables), events = sum(dd$variables[[v]]),
        rbind(hr_row(f1, "SRI_low_sd"), hr_row(f2, QTERMS)))
}))
mort <- rbind(mort_u, mort_n)
fwrite(mort, "sri_mortality.csv", bom = TRUE)

## ---- 8. printed summary -----------------------------------------------------
print(sample_tab)
cat("\n== B. Indicators per 1 s.d. lower SRI (oriented z) ==\n")
print(res_b[, .(cohort, item, n, beta = round(beta, 3), lo = round(lo, 3), hi = round(hi, 3), fdr = signif(fdr, 2))])
cat("\n== C. Burden index per quintile / per 1 s.d. lower SRI ==\n")
print(trend[, .(cohort, scheme, term, beta = round(beta, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2))])
cat("\n== C. Mean burden index (main scoring) by SRI quintile ==\n")
print(dcast(rbind(means_u, means_n)[scheme == "Quantile (main)"], cohort ~ SRI_q, value.var = "mean"), digits = 3)
cat("\n== D. Burden index (main scoring) per 1 s.d. lower SRI, by stratum ==\n")
print(res_d[, .(cohort, stratum, n, beta = round(beta, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2))])
print(inter)
cat("\n== E. Mortality ==\n")
print(mort[, .(cohort, outcome, n, events, term, hr = round(hr, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2))])
