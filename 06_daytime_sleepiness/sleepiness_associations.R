# Daytime sleepiness: descriptive comparison by sleep group, logistic
# association with self-reported long sleep, and linear association with the
# subclinical-burden index (overall and by sex/age strata).
#
# Implements the Methods sentence: "Sleepiness was related to self-reported
# long sleep and to the burden index as for the other covariates and
# indicators above" (same modelling approach as used for the other sleep
# covariates/indicators in "Statistical analysis"), applied to both UK
# Biobank and NHANES.
#
#   a. Descriptive: prevalence of sleepiness (binary) in the long-sleep
#      (>9h) group vs. the 7-9h reference group, raw and survey-weighted,
#      chi-square / Rao-Scott test.
#   b. Association: sleepiness (binary, outcome) ~ long-sleep category +
#      covariates, adjusted OR (95% CI).
#   c. Burden: quantile burden index sbi_q (outcome) ~ sleepiness (binary,
#      exposure) + covariates; overall and stratified by sex and age.
#
# NHANES is restricted to the 4 cycles in which SLQ120 was asked
# (2005-2006/2007-2008/2015-2016/2017-March 2020).
# The survey design is built on the full 4-cycle baseline frame (analysis_weight)
# and then subset to sleepiness non-missing, so that variance estimation uses
# the correct sub-population approach rather than simply dropping rows first.
#
# Input objects (analysis-ready; not included in this repository):
#   ukb  UK Biobank main analytic sample (data.table) with the binary
#        sleepiness exposure, long_sleep_category_10H_2cat, the 13
#        covariates, Age_2cat and the quantile burden index sbi_q
#   nh   NHANES main analytic sample (data.table) with sleepiness,
#        Long_sleep, cycle, the 10 covariates, Age_2cat, sbi_q and the survey
#        design variables (SDMVPSU, SDMVSTRA, analysis_weight)
#
# Output: sleepiness_descriptive.csv, sleepiness_association.csv,
#         sleepiness_burden_strata.csv

suppressMessages({ library(data.table); library(survey) })
options(survey.lonely.psu = "adjust")

COVS_UKB <- c("Age", "Sex", "Race", "Income_cat", "Education_college", "Smoking", "Alcohol", "PA", "BMI_3cat",
              "sleep_chronotype1", "sleep_insomnia1", "sleep_snoring", "sleep_napping")
COVS_NH  <- c("Age", "Sex", "Race_ethnicity", "Poverty_income_ratio", "College_education", "Smoking_status",
              "Alcohol_intake", "Physical_activity", "BMI_category", "Insomnia")

NH_CYCLES <- c("2005-2006", "2007-2008", "2015-2016", "2017-March 2020")
frame <- nh[cycle %in% NH_CYCLES]
des_all <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~analysis_weight, nest = TRUE, data = frame)
des <- subset(des_all, !is.na(sleepiness))

fml <- function(y, x, covs) reformulate(c(x, covs), response = y)
tidy_glm <- function(fit, term, df = Inf, exp_it = FALSE) {
  cf <- summary(fit, df.resid = max(df, 1))$coefficients
  if (!term %in% rownames(cf)) return(data.table(beta = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, df_note = ""))
  b <- cf[term, 1]; se <- cf[term, 2]
  if (df < 1) {
    out <- data.table(beta = b, lo = b - 1.96 * se, hi = b + 1.96 * se, p = 2 * pnorm(-abs(b / se)), df_note = "df<1, normal approximation")
  } else {
    q <- qt(.975, df)
    out <- data.table(beta = b, lo = b - q * se, hi = b + q * se, p = cf[term, ncol(cf)], df_note = "")
  }
  if (exp_it) out[, c("beta", "lo", "hi") := .(exp(beta), exp(lo), exp(hi))]
  out
}

# =============================================================================
# a. Descriptive: sleepiness prevalence, long sleep vs. 7-9h reference
# =============================================================================
desc_u <- ukb[!is.na(sleepiness), {
  tab <- table(long_sleep_category_10H_2cat, sleepiness)
  list(group = c("normal_sleep", "long_sleep"),
       n = as.integer(table(long_sleep_category_10H_2cat)),
       pct = 100 * tab[, "1"] / rowSums(tab))
}]
p_u <- ukb[!is.na(sleepiness), chisq.test(table(long_sleep_category_10H_2cat, sleepiness))$p.value]
desc_u <- cbind(cohort = "UKB", weighting = "raw", desc_u, p = p_u)

d_nh <- subset(des, !is.na(Long_sleep))
m_nh <- svyby(~sleepiness, ~Long_sleep, d_nh, svymean, na.rm = TRUE)
p_nh <- svychisq(~Long_sleep + sleepiness, d_nh, statistic = "F")$p.value
desc_n <- data.table(cohort = "NHANES", weighting = "survey-weighted",
                      group = fifelse(m_nh$Long_sleep == 1, "long_sleep", "normal_sleep"),
                      n = as.integer(table(d_nh$variables$Long_sleep)),
                      pct = 100 * m_nh$sleepiness, p = as.numeric(p_nh))
# Unweighted NHANES proportions, for reference
raw_nh <- nh[!is.na(sleepiness) & !is.na(Long_sleep), .(n = .N, pct = 100 * mean(sleepiness)), by = Long_sleep][
  , .(cohort = "NHANES", weighting = "raw", group = fifelse(Long_sleep == 1, "long_sleep", "normal_sleep"), n, pct, p = p_nh)]

desc <- rbind(desc_u, desc_n, raw_nh, use.names = TRUE)
fwrite(desc[order(cohort, weighting, group)], "sleepiness_descriptive.csv", bom = TRUE)

# =============================================================================
# b. Association: sleepiness (outcome) ~ long-sleep category + covariates, OR
# =============================================================================
fu <- glm(fml("sleepiness", "long_sleep_category_10H_2cat", COVS_UKB), data = ukb, family = binomial())
assoc_u <- cbind(cohort = "UKB", n = nobs(fu),
                 tidy_glm(fu, "long_sleep_category_10H_2catlong_sleep", exp_it = TRUE))

fn <- svyglm(fml("sleepiness", "Long_sleep", COVS_NH), design = des, family = quasibinomial())
assoc_n <- cbind(cohort = "NHANES", n = nrow(fn$data), tidy_glm(fn, "Long_sleep", fn$df.residual, exp_it = TRUE))

assoc <- setnames(rbind(assoc_u, assoc_n), c("beta", "lo", "hi"), c("OR", "lo", "hi"))
fwrite(assoc, "sleepiness_association.csv", bom = TRUE)

# =============================================================================
# c. Burden: sbi_q (outcome) ~ sleepiness (exposure) + covariates; overall/strata
# =============================================================================
fit_ukb <- function(y, x, covs, data = ukb) lm(fml(y, x, covs), data = data)
fit_nh  <- function(y, x, covs, d = des)    svyglm(fml(y, x, covs), design = d)

strata <- list(Overall = NULL, Male = quote(Sex == "Male"), Female = quote(Sex == "Female"),
               `<60` = quote(Age_2cat == "<60"), `>=60` = quote(Age_2cat != "<60"))
burden <- rbindlist(lapply(names(strata), function(g) {
  e  <- strata[[g]]
  cu <- setdiff(COVS_UKB, if (g %in% c("Male", "Female")) "Sex")
  cn <- setdiff(COVS_NH,  if (g %in% c("Male", "Female")) "Sex")
  du <- if (is.null(e)) ukb else ukb[eval(e)]
  dn <- if (is.null(e)) des else subset(des, eval(e))
  fn <- fit_nh("sbi_q", "sleepiness", cn, dn)
  rbind(cbind(cohort = "UKB",    stratum = g, n = du[!is.na(sbi_q) & !is.na(sleepiness), .N],
              tidy_glm(fit_ukb("sbi_q", "sleepiness", cu, du[!is.na(sleepiness)]), "sleepiness")),
        cbind(cohort = "NHANES", stratum = g, n = nrow(dn$variables[!is.na(dn$variables$sbi_q) & !is.na(dn$variables$sleepiness), ]),
              tidy_glm(fn, "sleepiness", fn$df.residual)))
}))
fwrite(burden, "sleepiness_burden_strata.csv", bom = TRUE)

# =============================================================================
cat("\n== a. Sleepiness prevalence (%), long sleep vs. 7-9h ==\n"); print(desc)
cat("\n== b. Sleepiness (outcome) ~ long sleep: adjusted OR ==\n")
print(assoc[, .(cohort, n, OR = round(OR, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2))])
cat("\n== c. Quantile burden index ~ sleepiness: overall/strata (beta) ==\n")
print(burden[, .(cohort, stratum, n, beta = round(beta, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2))])
