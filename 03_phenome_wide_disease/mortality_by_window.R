# =============================================================================
# Mortality by follow-up window, UK Biobank and NHANES
#
# Implements the mortality side of the Methods subsection "Incident disease
# and mortality":
#
#   "UK Biobank deaths were obtained from national registrations to 30 June
#   2024 (median follow-up 15.3 years; IQR, 14.5-16.0; 39,853 deaths, 2,072
#   among long sleepers). Cardiovascular death was defined by a list of
#   ICD-10 codes for heart disease, excluding cerebrovascular disease. A
#   death was counted as cardiovascular when any recorded cause was on the
#   list (12,404 deaths, 784 among long sleepers). NHANES deaths were
#   obtained by linkage to the National Death Index to 31 December 2019. The
#   public-use file provides underlying leading-cause groups rather than
#   individual ICD-10 codes. NHANES cardiovascular death was defined as
#   diseases of the heart (UCOD_LEADING group 1) or cerebrovascular diseases
#   (group 5; Supplementary Note). Because group 5 was not separately
#   released for the 2015-2016 cycle, the cardiovascular analysis used the
#   2005-2006 to 2013-2014 cycles (17,903 participants; 764 cardiovascular
#   deaths, 85 among long sleepers). All-cause mortality used the 2005-2006
#   to 2015-2016 cycles (22,333 participants; 2,626 deaths, 324 among long
#   sleepers). The 2017-March 2020 release had too little follow-up and was
#   not used for mortality."
#
# and the mortality sentence of "Statistical analysis" / "Follow-up windows":
#
#   "Mortality was analysed in the same windows in both populations
#   (survey-weighted in NHANES). The NHANES window beyond 10 years contained
#   only 15 deaths among long sleepers, so the NHANES trend
#   uses the first three windows."
#
# For each of all-cause and cardiovascular mortality, in each population, a
# Cox (UK Biobank) or survey-weighted Cox (NHANES, svycoxph) model of
# self-reported long sleep is fitted overall and within the same four
# follow-up windows as the disease analysis (0-2, 2-5, 5-10, >10 years), with
# left truncation at the window start. A cross-window trend is tested by an
# inverse-variance-weighted regression of the log HR on window midpoint,
# using the same method as the disease-side trend test in
# followup_windows_and_landmark.R.
#
# The UK Biobank mortality objects below are already re-censored to the 30
# June 2024 cut-off stated in Methods (events after it recoded to censored,
# follow-up time capped accordingly).
#
# Input objects (analysis-ready; not included in this repository):
#   u    UK Biobank main analytic sample (eid, long_sleep_category_10H_2cat,
#        the 13 covariates)
#   da   UK Biobank all-cause death outcome, re-censored to 30 June 2024
#        (eid, new_onset_death_Any_Cause, cox_time_death_Any_Cause)
#   dc   UK Biobank cardiovascular death outcome, re-censored likewise
#        (eid, new_onset_death_cardiovascular_disease_any,
#        cox_time_death_cardiovascular_disease_any)
#   nd   NHANES main analytic sample, pooled across cycles, with the survey
#        design variables, FollowupMonths and the two death outcomes
#        (AllCauseDeath, BroadCVDDeath)
#
# Output:
#   mortality_by_window.csv: one row per cohort x outcome x window
#     (Overall, 0-2y, 2-5y, 5-10y, >10y): N/deaths/HR/CI/P, plus (one row per
#     cohort x outcome, repeated across its window rows) the cross-window
#     trend slope and p_trend.
#   mortality_nhanes_trend_3windows.csv: the NHANES all-cause mortality
#     trend over the first three windows.
# =============================================================================

suppressMessages({ library(survival); library(survey); library(dplyr); library(tidyr) })
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))
options(survey.lonely.psu = "adjust")

# Follow-up windows, matching the disease-side analysis; "Overall" (no
# truncation) is included for reference alongside the four Methods-defined
# windows.
WIN <- tribble(~win, ~a, ~b, ~mid,
  "Overall", 0, Inf, NA_real_,
  "0-2y",    0, 2,   1,
  "2-5y",    2, 5,   3.5,
  "5-10y",   5, 10,  7.5,
  ">10y",   10, Inf, 12)

# Drops any covariate with fewer than 2 non-missing levels within the
# current window's data (can happen in small windows), so coxph/svycoxph
# does not fail on a degenerate factor.
pick <- function(D, vs) vs[vapply(vs, function(v) length(unique(na.omit(D[[v]]))) >= 2, logical(1))]

# Extracts the long-sleep (LS = "long" vs "normal") HR, 95% CI and P from a
# fitted coxph/svycoxph object (design-based SE for svycoxph).
gr <- function(fit) {
  s <- summary(fit)$coefficients
  k <- grep("^LSlong$", rownames(s), value = TRUE)
  if (!length(k)) return(rep(NA_real_, 4))
  b <- s[k, 1]; se <- sqrt(diag(vcov(fit)))[[k]]; p <- s[k, ncol(s)]
  c(exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), p)
}

res <- list()

## ---- UK Biobank: Cox, left-truncated within each window ------------------
COV_A <- c("Age", "Sex", "Race", "Income_cat", "Education_college", "Smoking", "Alcohol",
           "BMI_3cat", "PA", "sleep_chronotype1", "sleep_insomnia1", "sleep_snoring", "sleep_napping")
da <- as.data.frame(da)[, c("eid", "new_onset_death_Any_Cause", "cox_time_death_Any_Cause")]
dc <- as.data.frame(dc)[, c("eid", "new_onset_death_cardiovascular_disease_any",
                            "cox_time_death_cardiovascular_disease_any")]
du <- u %>% select(eid, long_sleep_category_10H_2cat, all_of(COV_A)) %>%
  left_join(da, by = "eid") %>% left_join(dc, by = "eid") %>%
  filter(!is.na(long_sleep_category_10H_2cat))
du$LS <- factor(ifelse(du$long_sleep_category_10H_2cat == "long_sleep", "long", "normal"),
                levels = c("normal", "long"))
OU <- tribble(~ev, ~tm, ~label,
  "new_onset_death_Any_Cause", "cox_time_death_Any_Cause", "All-cause mortality",
  "new_onset_death_cardiovascular_disease_any",
    "cox_time_death_cardiovascular_disease_any", "Cardiovascular mortality")

for (k in seq_len(nrow(OU))) {
  D0 <- data.frame(t = du[[OU$tm[k]]], e = du[[OU$ev[k]]], LS = du$LS, du[, COV_A])
  D0 <- D0[complete.cases(D0) & !is.na(D0$t) & D0$t > 0, ]
  for (w in seq_len(nrow(WIN))) {
    a <- WIN$a[w]; b <- WIN$b[w]
    D <- D0[D0$t > a, ]; if (nrow(D) < 100) next
    D$entry <- a; D$exit <- pmin(D$t, b); D$ev <- as.integer(D$e == 1 & D$t <= b)
    if (sum(D$ev) < 10) next
    cv <- pick(D, COV_A)
    f <- tryCatch(coxph(as.formula(paste0("Surv(entry,exit,ev) ~ LS + ",
           paste(cv, collapse = " + "))), data = D), error = function(e) NULL)
    if (is.null(f)) next
    g <- gr(f)
    res[[length(res) + 1]] <- tibble(
      cohort = "UKB", outcome = OU$label[k], window = WIN$win[w], mid = WIN$mid[w],
      N = nrow(D), deaths = sum(D$ev), N_long = sum(D$LS == "long"),
      deaths_long = sum(D$ev == 1 & D$LS == "long"),
      HR = g[1], lo = g[2], hi = g[3], P = g[4], n_cov = length(cv))
  }
}

## ---- NHANES: survey-weighted Cox (svycoxph), same windows -----------------
COV_N <- c("Age", "Sex", "Race_ethnicity", "Poverty_income_ratio", "College_education",
           "Smoking_status", "Alcohol_intake", "BMI_category", "Physical_activity", "Insomnia")
nd$LS <- factor(ifelse(nd$Long_sleep == 1, "long", "normal"), levels = c("normal", "long"))
ON <- tribble(~ev, ~label,
  "AllCauseDeath", "All-cause mortality", "BroadCVDDeath", "Cardiovascular mortality")

for (k in seq_len(nrow(ON))) {
  D0 <- data.frame(t = nd$FollowupMonths / 12, e = nd[[ON$ev[k]]], LS = nd$LS,
                   w = nd$analysis_weight, psu = nd$SDMVPSU, str = nd$SDMVSTRA, nd[, COV_N])
  D0 <- D0[complete.cases(D0) & D0$t > 0 & D0$w > 0, ]
  for (w in seq_len(nrow(WIN))) {
    a <- WIN$a[w]; b <- WIN$b[w]
    D <- D0[D0$t > a, ]; if (nrow(D) < 200) next
    D$entry <- a; D$exit <- pmin(D$t, b); D$ev <- as.integer(D$e == 1 & D$t <= b)
    if (sum(D$ev) < 10) next
    de <- svydesign(ids = ~psu, strata = ~str, weights = ~w, data = D, nest = TRUE)
    cv <- pick(D, COV_N)
    f <- tryCatch(svycoxph(as.formula(paste0("Surv(entry,exit,ev) ~ LS + ",
           paste(cv, collapse = " + "))), design = de), error = function(e) NULL)
    if (is.null(f)) next
    g <- gr(f)
    res[[length(res) + 1]] <- tibble(
      cohort = "NHANES", outcome = ON$label[k], window = WIN$win[w], mid = WIN$mid[w],
      N = nrow(D), deaths = sum(D$ev), N_long = sum(D$LS == "long"),
      deaths_long = sum(D$ev == 1 & D$LS == "long"),
      HR = g[1], lo = g[2], hi = g[3], P = g[4], n_cov = length(cv))
  }
}

R <- bind_rows(res) %>%
  mutate(window = factor(window, WIN$win), cohort = factor(cohort, c("UKB", "NHANES")))

## ---- Cross-window trend: log(HR) on window midpoint, 1/SE^2-weighted -----
## (same method as the disease-side p_trend in followup_windows_and_landmark.R)
trend <- R %>% filter(window != "Overall", !is.na(HR)) %>%
  group_by(cohort, outcome) %>%
  group_modify(~{
    d <- .x %>% mutate(logHR = log(HR),
                       se = (log(hi) - log(lo)) / (2 * 1.96),
                       wt = 1 / se^2)
    if (nrow(d) < 3) return(tibble(n_win = nrow(d), slope = NA_real_, p_trend = NA_real_))
    fit <- lm(logHR ~ mid, data = d, weights = wt)
    s <- summary(fit)$coefficients
    tibble(n_win = nrow(d), slope = s[2, 1], p_trend = s[2, 4])
  }) %>% ungroup()

R <- left_join(R, trend, by = c("cohort", "outcome"))
write.csv(R, "mortality_by_window.csv", row.names = FALSE)

## ---- NHANES all-cause mortality: trend over the first three windows ------
## The NHANES window beyond 10 years has only 15 deaths among long sleepers,
## so the NHANES trend uses the windows up to 10 years (same
## 1/SE^2-weighted regression of log HR on window midpoint).
nh3 <- R %>% filter(cohort == "NHANES", outcome == "All-cause mortality",
                    window %in% c("0-2y", "2-5y", "5-10y"), !is.na(HR)) %>%
  mutate(se = (log(hi) - log(lo)) / (2 * 1.96))
s3 <- summary(lm(log(HR) ~ mid, data = nh3, weights = 1 / se^2))$coefficients
trend3 <- tibble(cohort = "NHANES", outcome = "All-cause mortality", windows = "0-2y, 2-5y, 5-10y",
                 n_win = nrow(nh3), slope = s3[2, 1], p_trend = s3[2, 4])
write.csv(trend3, "mortality_nhanes_trend_3windows.csv", row.names = FALSE)

cat("\n== Mortality by window (incl. NHANES >10y, not used for the NHANES trend) ==\n")
print(as.data.frame(R %>% transmute(cohort, outcome, window, N, deaths, deaths_long,
  `HR (95% CI)` = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi),
  P = ifelse(P < .001, formatC(P, format = "e", digits = 1), sprintf("%.3f", P)))),
  right = FALSE, row.names = FALSE)
cat("\n== Cross-window trend (log HR on window midpoint, 1/SE^2-weighted) ==\n")
print(as.data.frame(trend %>% mutate(
  slope = sprintf("%+.4f", slope),
  `HR ratio per year` = sprintf("%.3f", exp(as.numeric(sub("\\+", "", slope)))),
  p_trend = ifelse(p_trend < .001, formatC(p_trend, format = "e", digits = 1),
                   sprintf("%.3f", p_trend)))), right = FALSE, row.names = FALSE)
cat("\n== NHANES all-cause mortality, trend over the first three windows ==\n")
cat(sprintf("slope %+.3f log HR per year, P = %.3f\n", trend3$slope, trend3$p_trend))
