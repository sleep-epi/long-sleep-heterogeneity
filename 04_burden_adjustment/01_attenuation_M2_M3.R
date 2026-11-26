# =============================================================================
# Part 4 ("Burden and disease risk") -- M2 vs M3 attenuation Cox models
#
# Implements the Methods sentences:
#   "Twenty diseases were chosen on clinical grounds from the 278 to cover
#   circulatory (seven), endocrine and metabolic (three), respiratory
#   (three), psychiatric (three), renal (two), immune (one) and neurological
#   (one) disease; with all-cause and cardiovascular
#   mortality, they formed 22 outcomes. Models were fitted in participants
#   with a burden index. For each outcome, a model with the 13 covariates
#   (M2) was compared with the same model plus the continuous index (M3), and
#   attenuation of the excess hazard ratio was computed as
#       attenuation = (HR(M2) - HR(M3)) / (HR(M2) - 1)."
#
# M2 : Surv(t, e) ~ long_sleep + 13 covariates
# M3 : Surv(t, e) ~ long_sleep + burden_index + 13 covariates
# Both are fitted on the same complete-case sample per outcome. The burden
# index used here is scheme 1, "1 Quantile (main)" (0-10 points, continuous,
# per 1-point unit), built in 02_subclinical_burden/.
#
# Input objects (analysis-ready; not included in this repository):
#   u    UK Biobank analytic sample with the 22 outcomes' columns
#        (new_onset_*/cox_time_*), follow-up set to missing for each
#        disease's prevalent cases, and the re-censored mortality columns
#   S    burden-index object, output of
#        02_subclinical_burden/build_indicators_and_burden_index.R
#        (S$UKB$B$scores, S$UKB$d$eid)
#
# Output:
#   attenuation_M2_M3.csv -- one row per outcome: N, events, HR(M2),
#     HR(M3), HR per burden point in M3, and the attenuation percentage.
# =============================================================================

suppressMessages({ library(survival); library(dplyr); library(tidyr) })
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

## The 13 covariates (same set used throughout the main text).
COV <- c("Age", "Sex", "Race", "Income_cat", "Education_college", "Smoking", "Alcohol", "BMI_3cat", "PA",
         "sleep_chronotype1", "sleep_insomnia1", "sleep_snoring", "sleep_napping")

## The 20 diseases, with their reporting system and
## display label.
DIS <- tribble(~var, ~system, ~label,
  "Heart_Failure", "Circulatory", "Heart failure",
  "Atrial_Fibrillation_and_Flutter", "Circulatory", "Atrial fibrillation and flutter",
  "Cerebral_Infarction", "Circulatory", "Cerebral infarction",
  "Angina_Pectoris", "Circulatory", "Angina pectoris",
  "Atherosclerosis", "Circulatory", "Atherosclerosis",
  "Sequelae_of_Cerebrovascular_Disease", "Circulatory", "Sequelae of cerebrovascular disease",
  "Pulmonary_Embolism", "Circulatory", "Pulmonary embolism",
  "Non_Insulin_Dependent_Diabetes_Mellitus", "Endocrine", "Type 2 diabetes",
  "Other_Disorders_of_Fluid_Electrolyte_and_Acid_Base_Balance", "Endocrine", "Fluid and electrolyte disorders",
  "Other_Hypothyroidism", "Endocrine", "Hypothyroidism",
  "Schizophrenia", "Psychiatric", "Schizophrenia",
  "Bipolar_Affective_Disorder", "Psychiatric", "Bipolar disorder",
  "Mental_and_Behavioral_Disorders_Due_to_Alcohol_Use", "Psychiatric", "Alcohol use disorder",
  "Alzheimers_Disease", "Neurological", "Alzheimer's disease",
  "Other_Chronic_Obstructive_Pulmonary_Disease", "Respiratory", "COPD",
  "Emphysema", "Respiratory", "Pulmonary emphysema",
  "Bacterial_Pneumonia_Not_Elsewhere_Classified", "Respiratory", "Bacterial pneumonia",
  "Chronic_renal_failure", "Renal", "Chronic kidney disease",
  "Acute_renal_failure", "Renal", "Acute kidney injury",
  "Lupus_Erythematosus", "Immune", "Systemic lupus erythematosus")

## ---- Data -------------------------------------------------------------------
d <- u %>%
  select(eid, long_sleep_category_10H_2cat, all_of(COV),
         starts_with("cox_time_"), starts_with("new_onset_")) %>%
  filter(!is.na(long_sleep_category_10H_2cat))
d$LS <- factor(ifelse(d$long_sleep_category_10H_2cat == "long_sleep", "long", "normal"),
               levels = c("normal", "long"))
## Burden index: scheme 1 ("1 Quantile (main)"), matched by eid to the
## 02_subclinical_burden output.
d$B <- S$UKB$B$scores[["1 Quantile (main)"]][match(d$eid, S$UKB$d$eid)]
cat(sprintf("[data] N=%d  long sleep=%d  has burden index=%d\n",
            nrow(d), sum(d$LS == "long"), sum(!is.na(d$B))))

OUTC <- bind_rows(
  DIS %>% transmute(ev = paste0("new_onset_", var), tm = paste0("cox_time_", var), system, label, kind = "Disease"),
  tibble(ev = "new_onset_death_Any_Cause", tm = "cox_time_death_Any_Cause",
         system = "Mortality", label = "All-cause mortality", kind = "Mortality"),
  tibble(ev = "new_onset_death_cardiovascular_disease_any", tm = "cox_time_death_cardiovascular_disease_any",
         system = "Mortality", label = "Cardiovascular mortality", kind = "Mortality"))

## Drops a covariate from a given complete-case subsample if it has fewer
## than 2 non-missing levels there (happens occasionally in small strata).
pick <- function(D, vs) vs[vapply(vs, function(v) length(unique(na.omit(D[[v]]))) >= 2, logical(1))]
get_coef <- function(m, row) if (row %in% rownames(m)) m[row, ] else rep(NA_real_, ncol(m))

res <- list()
for (k in seq_len(nrow(OUTC))) {
  D <- data.frame(t = d[[OUTC$tm[k]]], e = d[[OUTC$ev[k]]], LS = d$LS, B = d$B, d[, COV])
  D <- D[complete.cases(D) & D$t > 0, ]
  if (nrow(D) < 500 || sum(D$e == 1) < 50) next
  cv <- paste(pick(D, COV), collapse = " + ")
  m2 <- tryCatch(coxph(as.formula(paste0("Surv(t,e) ~ LS + ", cv)), D), error = function(e) NULL)
  m3 <- tryCatch(coxph(as.formula(paste0("Surv(t,e) ~ LS + B + ", cv)), D), error = function(e) NULL)
  if (is.null(m2) || is.null(m3)) next
  s2 <- get_coef(summary(m2)$coefficients, "LSlong")
  s3 <- get_coef(summary(m3)$coefficients, "LSlong")
  sb <- get_coef(summary(m3)$coefficients, "B")
  h2 <- exp(s2[1]); h3 <- exp(s3[1])
  res[[length(res) + 1]] <- tibble(
    cohort = "UKB", kind = OUTC$kind[k], system = OUTC$system[k], outcome = OUTC$label[k],
    N = nrow(D), events = sum(D$e == 1),
    HR_M2 = h2, M2_lo = exp(s2[1] - 1.96 * s2[3]), M2_hi = exp(s2[1] + 1.96 * s2[3]), P_M2 = s2[5],
    HR_M3 = h3, M3_lo = exp(s3[1] - 1.96 * s3[3]), M3_hi = exp(s3[1] + 1.96 * s3[3]), P_M3 = s3[5],
    HR_burden = exp(sb[1]), burden_lo = exp(sb[1] - 1.96 * sb[3]), burden_hi = exp(sb[1] + 1.96 * sb[3]), P_burden = sb[5],
    ## The attenuation denominator is (HR(M2) - 1); it blows up and is
    ## uninterpretable as HR(M2) -> 1, so it is only reported once
    ## HR(M2) >= 1.05 (all 22 outcomes here clear this bar).
    pct_attenuation = ifelse(h2 >= 1.05, 100 * (h2 - h3) / (h2 - 1), NA_real_),
    attenuation_estimable = h2 >= 1.05)
  cat(sprintf("  [%2d/%d] %-36s M2 %.3f -> M3 %.3f  attenuation %5.1f%%\n",
              k, nrow(OUTC), OUTC$label[k], h2, h3, 100 * (h2 - h3) / (h2 - 1)))
}
res <- bind_rows(res) %>% arrange(desc(pct_attenuation))
write.csv(res, "attenuation_M2_M3.csv", row.names = FALSE)

cat("\n== M2 vs M3, ranked by attenuation % ==\n")
print(as.data.frame(res %>% transmute(outcome, events,
  M2 = sprintf("%.3f (%.3f,%.3f)", HR_M2, M2_lo, M2_hi),
  M3 = sprintf("%.3f (%.3f,%.3f)", HR_M3, M3_lo, M3_hi),
  `attenuation%` = sprintf("%.1f", pct_attenuation),
  `HR/burden point` = sprintf("%.3f", HR_burden))), right = FALSE)
