# =============================================================================
# Part 4 ("Burden and disease risk") -- self-reported long sleep within
# tertiles of baseline burden: Cox models, interaction tests and absolute
# risks
#
# For a subset of outcomes (the disease outcomes with the most events among
# the 20, plus both mortality outcomes -- see "Outcome selection" below),
# participants are split into sex-specific tertiles of the burden index,
# with the tertile cut-points estimated in the 7-9 h (normal-sleep)
# reference group only. Two analyses are run within these tertiles:
#
#   Within-tertile Cox models. In each tertile, Surv(t, e) ~ long_sleep +
#      burden_index + 13 covariates (the M2 covariates of
#      01_attenuation_M2_M3.R; the continuous burden term absorbs the
#      residual burden gradient within the tertile). Tertile estimates with
#      fewer than 30 events among long sleepers are not estimated. The
#      long-sleep x tertile interaction is tested on the whole sample in two
#      ways: as a trend (tertile coded 1-3, Wald P of the product term) and
#      as a categorical term (likelihood ratio test of the two product
#      terms).
#   Absolute risks. Within each tertile, the crude proportion with the event
#      is computed separately for long sleepers and normal sleepers, and
#      reported alongside the risk difference (long minus normal) with a
#      normal-approximation 95% CI. This is a descriptive, covariate-
#      unadjusted complement to the hazard-ratio-scale results -- it answers
#      "how much bigger is the absolute excess risk in long sleepers with a
#      high burden than with a low one", which the hazard-ratio-scale
#      attenuation cannot show directly.
#
# Outcome selection: the 10 disease outcomes (of the 20) with the most Cox
# events in 01_attenuation_M2_M3.R's output, plus all-cause and
# cardiovascular mortality.
#
# Input objects (analysis-ready; not included in this repository):
#   u      UK Biobank analytic sample with the 22 outcomes' columns
#          (new_onset_*/cox_time_*), follow-up set to missing for each
#          disease's prevalent cases, and the re-censored mortality columns
#   S      burden-index object, output of
#          02_subclinical_burden/build_indicators_and_burden_index.R
#          (S$UKB$B$scores, S$UKB$d$eid)
#   atten  M2/M3 attenuation table, output of 01_attenuation_M2_M3.R
#          (attenuation_M2_M3.csv; used for the outcome-selection rule)
#
# Output:
#   tertile_cox.csv -- per outcome x burden tertile: N, events, events among
#     long sleepers, and the within-tertile long-sleep HR (95% CI, P), or a
#     note when fewer than 30 long-sleeper events.
#   tertile_interaction.csv -- per outcome: P interaction (trend) and
#     P interaction (categorical).
#   absolute_risk_by_tertile.csv -- per outcome x burden tertile: N, events
#     and crude risk (%) in each sleep group, the risk difference (long
#     minus normal) and its 95% CI.
# =============================================================================

suppressMessages({ library(survival); library(dplyr); library(tidyr) })
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

## The 13 covariates (same set as 01_attenuation_M2_M3.R).
COV <- c("Age", "Sex", "Race", "Income_cat", "Education_college", "Smoking", "Alcohol", "BMI_3cat", "PA",
         "sleep_chronotype1", "sleep_insomnia1", "sleep_snoring", "sleep_napping")

d <- u %>%
  select(eid, long_sleep_category_10H_2cat, all_of(COV), starts_with("new_onset_"), starts_with("cox_time_")) %>%
  filter(!is.na(long_sleep_category_10H_2cat))
d$LS <- factor(ifelse(d$long_sleep_category_10H_2cat == "long_sleep", "Long sleep", "Normal sleep"),
               levels = c("Normal sleep", "Long sleep"))
d$B  <- S$UKB$B$scores[["1 Quantile (main)"]][match(d$eid, S$UKB$d$eid)]

## Sex-specific burden tertiles, cut-points estimated in the 7-9 h (normal
## sleep) reference group only.
ref <- d$LS == "Normal sleep" & !is.na(d$B); d$Bt <- NA_character_
for (sx in levels(d$Sex)) {
  i <- d$Sex == sx & !is.na(d$B)
  q <- quantile(d$B[ref & i], c(1 / 3, 2 / 3), na.rm = TRUE)
  d$Bt[i] <- as.character(cut(d$B[i], c(-Inf, q, Inf), labels = c("T1 low", "T2 mid", "T3 high")))
}
d$Bt <- factor(d$Bt, levels = c("T1 low", "T2 mid", "T3 high"))

## ---- Outcome selection: top-10-events diseases from 01_attenuation_M2_M3.R, plus mortality --
top10 <- atten %>% filter(kind == "Disease") %>% arrange(desc(events)) %>% slice_head(n = 10) %>% pull(outcome)
SEL <- c(top10, "All-cause mortality", "Cardiovascular mortality")

VARS <- tribble(~outcome, ~ev,
  "Heart failure", "new_onset_Heart_Failure",
  "Atrial fibrillation and flutter", "new_onset_Atrial_Fibrillation_and_Flutter",
  "Cerebral infarction", "new_onset_Cerebral_Infarction",
  "Angina pectoris", "new_onset_Angina_Pectoris",
  "Atherosclerosis", "new_onset_Atherosclerosis",
  "Sequelae of cerebrovascular disease", "new_onset_Sequelae_of_Cerebrovascular_Disease",
  "Pulmonary embolism", "new_onset_Pulmonary_Embolism",
  "Type 2 diabetes", "new_onset_Non_Insulin_Dependent_Diabetes_Mellitus",
  "Fluid and electrolyte disorders", "new_onset_Other_Disorders_of_Fluid_Electrolyte_and_Acid_Base_Balance",
  "Hypothyroidism", "new_onset_Other_Hypothyroidism",
  "COPD", "new_onset_Other_Chronic_Obstructive_Pulmonary_Disease",
  "Pulmonary emphysema", "new_onset_Emphysema",
  "Bacterial pneumonia", "new_onset_Bacterial_Pneumonia_Not_Elsewhere_Classified",
  "Chronic kidney disease", "new_onset_Chronic_renal_failure",
  "Acute kidney injury", "new_onset_Acute_renal_failure",
  "Schizophrenia", "new_onset_Schizophrenia",
  "Bipolar disorder", "new_onset_Bipolar_Affective_Disorder",
  "Alcohol use disorder", "new_onset_Mental_and_Behavioral_Disorders_Due_to_Alcohol_Use",
  "Alzheimer's disease", "new_onset_Alzheimers_Disease",
  "Systemic lupus erythematosus", "new_onset_Lupus_Erythematosus",
  "All-cause mortality", "new_onset_death_Any_Cause",
  "Cardiovascular mortality", "new_onset_death_cardiovascular_disease_any") %>%
  mutate(tm = sub("^new_onset_", "cox_time_", ev)) %>%
  filter(outcome %in% SEL)

## ---- Within-tertile Cox models and interaction tests ------------------------
## Drops a covariate from a given complete-case subsample if it has fewer
## than 2 non-missing levels there (as in 01_attenuation_M2_M3.R).
pick <- function(D, vs) vs[vapply(vs, function(v) length(unique(na.omit(D[[v]]))) >= 2, logical(1))]
get_coef <- function(m, row) if (row %in% rownames(m)) m[row, ] else rep(NA_real_, ncol(m))
LSc <- factor(ifelse(d$LS == "Long sleep", "long", "normal"), levels = c("normal", "long"))

tert <- list(); inter <- list()
for (k in seq_len(nrow(VARS))) {
  D <- data.frame(t = d[[VARS$tm[k]]], e = d[[VARS$ev[k]]], LS = LSc, B = d$B, Bt = d$Bt, d[, COV])
  D <- D[complete.cases(D) & D$t > 0, ]
  if (nrow(D) < 500) next
  cv <- paste(pick(D, COV), collapse = " + ")
  ## Within-tertile HR, additionally adjusted for the continuous burden index
  for (tt in levels(D$Bt)) {
    Ds <- D[D$Bt == tt, ]
    if (sum(Ds$e == 1 & Ds$LS == "long") < 30) {
      tert[[length(tert) + 1]] <- tibble(cohort = "UKB", outcome = VARS$outcome[k], tertile = tt, N = nrow(Ds),
        events = sum(Ds$e == 1), exposed_events = sum(Ds$e == 1 & Ds$LS == "long"),
        HR = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_, note = "exposed events < 30")
      next
    }
    cvs <- paste(pick(Ds, COV), collapse = " + ")
    f <- tryCatch(coxph(as.formula(paste0("Surv(t,e) ~ LS + B + ", cvs)), Ds), error = function(e) NULL)
    s <- if (is.null(f)) rep(NA_real_, 5) else get_coef(summary(f)$coefficients, "LSlong")
    tert[[length(tert) + 1]] <- tibble(cohort = "UKB", outcome = VARS$outcome[k], tertile = tt, N = nrow(Ds),
      events = sum(Ds$e == 1), exposed_events = sum(Ds$e == 1 & Ds$LS == "long"),
      HR = exp(s[1]), lo = exp(s[1] - 1.96 * s[3]), hi = exp(s[1] + 1.96 * s[3]), P = s[5], note = "")
  }
  ## Multiplicative interaction: ordinal trend (Wald P of LS x tertile coded
  ## 1-3) and categorical (likelihood ratio test of the LS x tertile terms)
  D$Bn <- as.integer(D$Bt)
  ft <- tryCatch(coxph(as.formula(paste0("Surv(t,e) ~ LS*Bn + ", cv)), D), error = function(e) NULL)
  fc <- tryCatch(coxph(as.formula(paste0("Surv(t,e) ~ LS*Bt + ", cv)), D), error = function(e) NULL)
  p_tr <- if (is.null(ft)) NA_real_ else get_coef(summary(ft)$coefficients, "LSlong:Bn")[5]
  p_ca <- if (is.null(fc)) NA_real_ else {
    a <- anova(coxph(as.formula(paste0("Surv(t,e) ~ LS+Bt+", cv)), D), fc, test = "Chisq"); a$`Pr(>|Chi|)`[2] }
  inter[[length(inter) + 1]] <- tibble(cohort = "UKB", outcome = VARS$outcome[k],
    P_int_trend = p_tr, P_int_categorical = p_ca)
  cat(sprintf("  [%2d/%d] %-36s P_trend=%.3g  P_categorical=%.3g\n", k, nrow(VARS), VARS$outcome[k], p_tr, p_ca))
}
write.csv(bind_rows(tert), "tertile_cox.csv", row.names = FALSE)
write.csv(bind_rows(inter), "tertile_interaction.csv", row.names = FALSE)

## ---- Absolute risks ---------------------------------------------------------
res <- bind_rows(lapply(seq_len(nrow(VARS)), function(k) {
  e <- d[[VARS$ev[k]]]; tm <- d[[VARS$tm[k]]]
  bind_rows(lapply(levels(d$Bt), function(tt) {
    i <- d$Bt == tt & !is.na(d$Bt) & !is.na(e) & !is.na(tm) & tm > 0   # prevalent cases excluded
    g <- lapply(levels(d$LS), function(gg) {
      j <- i & d$LS == gg
      n <- sum(j); x <- sum(e[j] == 1); p <- x / n
      c(n = n, ev = x, risk = 100 * p, se = 100 * sqrt(p * (1 - p) / n))
    })
    rd <- g[[2]]["risk"] - g[[1]]["risk"]
    se <- sqrt(g[[1]]["se"]^2 + g[[2]]["se"]^2)
    tibble(outcome = VARS$outcome[k], tertile = tt,
      n_normal = g[[1]]["n"], events_normal = g[[1]]["ev"], risk_normal = g[[1]]["risk"],
      n_long = g[[2]]["n"], events_long = g[[2]]["ev"], risk_long = g[[2]]["risk"],
      risk_diff = rd, RD_lo = rd - 1.96 * se, RD_hi = rd + 1.96 * se)
  }))
}))
write.csv(res, "absolute_risk_by_tertile.csv", row.names = FALSE)

cat("\n== Within-tertile long-sleep HR ==\n")
print(as.data.frame(bind_rows(tert) %>% transmute(outcome, tertile, events, exposed_events,
  HR = ifelse(is.na(HR), note, sprintf("%.2f (%.2f, %.2f)", HR, lo, hi)))), right = FALSE)
cat("\n== Crude proportion with the event (%) and absolute risk difference ==\n")
print(as.data.frame(res %>% transmute(outcome, tertile,
  `normal%` = sprintf("%.2f", risk_normal), `long%` = sprintf("%.2f", risk_long),
  exposed_events = events_long,
  `RD (95% CI)` = sprintf("%+.2f (%+.2f, %+.2f)", risk_diff, RD_lo, RD_hi))), right = FALSE)
cat("\n== Risk difference by burden tertile (T3 minus T1) ==\n")
print(as.data.frame(res %>% select(outcome, tertile, risk_diff) %>%
  pivot_wider(names_from = tertile, values_from = risk_diff) %>%
  mutate(across(where(is.numeric), ~round(.x, 2)), `T3-T1` = round(`T3 high` - `T1 low`, 2)) %>%
  arrange(desc(`T3-T1`))), right = FALSE)
