# =============================================================================
# NHANES dose-response covariate sensitivity (the full-covariate numbers
# quoted for the sleep-regularity dose-response curves)
#
# regularity_dose_response.R fits the sleep regularity index and sleep-onset
# night-to-night s.d. against self-reported duration adjusted only for age and
# sex, because the full covariate set used elsewhere in this repository
# includes insomnia (itself a measure of sleep organisation). This script
# re-fits the same quadratic model (duration 5-11 h, linear + quadratic term)
# under three covariate sets, on the NHANES cohort only (the UK Biobank's main
# dataset has no covariates for participants reporting < 7 h, so the
# full-covariate sensitivity cannot be run over the same duration range
# there):
#
#   M0  age + sex                              (regularity_dose_response.R, for comparison)
#   M1  age + sex + insomnia (NHANES SLQ050)
#   M2  age + sex + the 8-covariate NHANES set used in the main analysis
#
# All three models are fit on the same participants (those with complete
# data on the full M2 covariate set), so the comparison across M0/M1/M2
# isolates the effect of adjustment, not of a changing sample.
#
# Input objects (analysis-ready; not included in this repository):
#   H    harmonized accelerometer measures, UK Biobank and NHANES, one row
#        per participant (the same object as in
#        accelerometer_measure_comparison.R); only the NHANES rows are used
#   DM   NHANES demographic and examination-weight data (SEQN, WTMEC2YR,
#        PSU, strata)
#   CV   NHANES covariates for all seven cycles, including participants
#        reporting < 7 h (unlike the main analytic sample)
#
# Output:
#   nhanes_dose_response_covariate_sensitivity.csv: one row per metric x
#     model, with the quadratic term, its P-value, and the fitted vertex
#     with its 95% CI
# =============================================================================

suppressMessages({ library(data.table); library(survey) })
options(survey.lonely.psu = "adjust")
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

H  <- as.data.table(H)[cohort == "NHANES"]
DM <- as.data.table(DM)[, .(pid = as.character(SEQN), w = WTMEC2YR * 2 / 4, psu = PSU, strata)]
CV <- as.data.table(CV)

COV_FULL <- c("Race_ethnicity", "Poverty_income_ratio", "College_education", "Smoking_status",
              "Alcohol_intake", "BMI_category", "Physical_activity", "Insomnia")

d0 <- merge(H[, .(pid = as.character(participant_id), h = round(sleep_duration_self_report_h),
                  Age = age, Sex = factor(sex), sleep_regularity_index, sleep_onset_sd_h)],
            DM, by = "pid")
d0 <- merge(d0, CV[, c("SEQN", COV_FULL), with = FALSE][, pid := as.character(SEQN)][, SEQN := NULL],
            by = "pid", all.x = TRUE)
d0 <- d0[!is.na(w) & w > 0 & !is.na(psu) & h >= 5 & h <= 11][, h2 := h^2]

MODELS <- list(M0 = c("Age", "Sex"), M1 = c("Age", "Sex", "Insomnia"), M2 = c("Age", "Sex", COV_FULL))

res <- rbindlist(lapply(c("sleep_regularity_index", "sleep_onset_sd_h"), function(measure) {
  rbindlist(lapply(names(MODELS), function(model_key) {
    # the same complete-case-on-M2 subsample is used for all three models,
    # so M0/M1/M2 differ only in adjustment, not in who is included
    d <- d0[is.finite(get(measure)) & complete.cases(d0[, MODELS$M2, with = FALSE])][, y := get(measure)]
    design <- svydesign(ids = ~psu, strata = ~strata, weights = ~w, data = d, nest = TRUE)
    fit <- svyglm(reformulate(c("h", "h2", MODELS[[model_key]]), "y"), design)
    s <- coef(summary(fit)); V <- vcov(fit)
    b1 <- s["h", 1]; b2 <- s["h2", 1]; vertex <- -b1 / (2 * b2)
    g  <- c(-1 / (2 * b2), b1 / (2 * b2^2))
    se <- sqrt(drop(t(g) %*% V[c("h", "h2"), c("h", "h2")] %*% g))
    data.table(cohort = "NHANES", metric = measure, model = model_key,
               covariates = paste(MODELS[[model_key]], collapse = ", "), n = nrow(d),
               beta_quadratic = b2, p_quadratic = s["h2", 4],
               vertex_h = vertex, vertex_lo = vertex - qt(0.975, fit$df.residual) * se,
               vertex_hi = vertex + qt(0.975, fit$df.residual) * se)
  }))
}))
fwrite(res, "nhanes_dose_response_covariate_sensitivity.csv")
print(res[, .(metric, model, n, p_quadratic = signif(p_quadratic, 2),
             vertex_h = round(vertex_h, 2), vertex_lo = round(vertex_lo, 2), vertex_hi = round(vertex_hi, 2))])
