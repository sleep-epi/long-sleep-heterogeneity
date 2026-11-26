# =============================================================================
# Part 4 ("Burden and disease risk") -- sensitivity of the attenuation
# percentage to the burden-index scoring scheme and to the follow-up window
#
# Three pieces, all run on the 22 outcomes of 01_attenuation_M2_M3.R:
#
#   Proportional-hazards check. cox.zph() on the M2 and M3 models for
#      each outcome. This is the empirical basis for the time-window
#      re-estimation below: several outcomes' long-sleep hazard ratio
#      declines over follow-up (the same phenomenon documented for the
#      phenome-wide screen in 03_phenome_wide_disease/), so the single,
#      whole-follow-up attenuation percentage is itself a follow-up-length-
#      weighted average and is re-estimated within shorter windows below.
#   Alternative burden scorings. M2/M3 and the attenuation percentage
#      are recomputed substituting each of the burden index's other two
#      scoring schemes for the "1 Quantile (main)" index used in the main
#      analysis: "2 Continuous (z)" (mean of the 10 indicators' z-scores,
#      no thresholding) and "3 Clinical thresholds" (percentage of
#      indicators beyond a fixed guideline cut-off). Built in
#      02_subclinical_burden/.
#   Time-window re-estimation. Follow-up is split into 0-5 / 5-10 / >10
#      years; within each window the risk set is restricted to participants
#      still at risk (event-free) at the window's start, time is re-origined
#      to the window start, and administrative censoring is applied at the
#      window's end. M2 and M3 (and their attenuation percentage) are then
#      refit within each window, and cox.zph() is repeated to check whether
#      proportional hazards holds better within windows.
#
# Input objects (analysis-ready; not included in this repository):
#   u    UK Biobank analytic sample with the 22 outcomes' columns
#        (new_onset_*/cox_time_*), follow-up set to missing for each
#        disease's prevalent cases, and the re-censored mortality columns
#   S    burden-index object, output of
#        02_subclinical_burden/build_indicators_and_burden_index.R
#        (S$UKB$B$scores under all three scoring schemes, S$UKB$d$eid)
#
# Output:
#   PH_assumption_check.csv       -- Schoenfeld-residual P values for the
#     long-sleep term (and, for M3, the burden term) in M2 and M3, per
#     outcome, whole follow-up.
#   scheme_sensitivity.csv        -- HR(M2), HR(M3) and attenuation
#     percentage per outcome x burden-scoring scheme.
#   timewindow_attenuation.csv    -- HR(M2), HR(M3), attenuation percentage
#     and the long-sleep Schoenfeld P value per outcome x window.
# =============================================================================

suppressMessages({ library(survival); library(dplyr); library(tidyr) })
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

COV <- c("Age", "Sex", "Race", "Income_cat", "Education_college", "Smoking", "Alcohol", "BMI_3cat", "PA",
         "sleep_chronotype1", "sleep_insomnia1", "sleep_snoring", "sleep_napping")

## The 22 outcomes (20 diseases + 2 mortality), with the column-name stem
## used in the main dataset.
VAR <- tribble(~outcome, ~stub,
  "Heart failure", "Heart_Failure",
  "Atrial fibrillation and flutter", "Atrial_Fibrillation_and_Flutter",
  "Cerebral infarction", "Cerebral_Infarction",
  "Angina pectoris", "Angina_Pectoris",
  "Atherosclerosis", "Atherosclerosis",
  "Sequelae of cerebrovascular disease", "Sequelae_of_Cerebrovascular_Disease",
  "Pulmonary embolism", "Pulmonary_Embolism",
  "Type 2 diabetes", "Non_Insulin_Dependent_Diabetes_Mellitus",
  "Fluid and electrolyte disorders", "Other_Disorders_of_Fluid_Electrolyte_and_Acid_Base_Balance",
  "Hypothyroidism", "Other_Hypothyroidism",
  "Schizophrenia", "Schizophrenia",
  "Bipolar disorder", "Bipolar_Affective_Disorder",
  "Alcohol use disorder", "Mental_and_Behavioral_Disorders_Due_to_Alcohol_Use",
  "Alzheimer's disease", "Alzheimers_Disease",
  "COPD", "Other_Chronic_Obstructive_Pulmonary_Disease",
  "Pulmonary emphysema", "Emphysema",
  "Bacterial pneumonia", "Bacterial_Pneumonia_Not_Elsewhere_Classified",
  "Chronic kidney disease", "Chronic_renal_failure",
  "Acute kidney injury", "Acute_renal_failure",
  "Systemic lupus erythematosus", "Lupus_Erythematosus")
MORT <- tribble(~outcome, ~ev, ~tm,
  "All-cause mortality", "new_onset_death_Any_Cause", "cox_time_death_Any_Cause",
  "Cardiovascular mortality", "new_onset_death_cardiovascular_disease_any", "cox_time_death_cardiovascular_disease_any")

pick <- function(D, vs) vs[vapply(vs, function(v) length(unique(na.omit(D[[v]]))) >= 2, logical(1))]

## ---- Data: main covariates + burden scores under all 3 scoring schemes ---
d <- u %>%
  select(eid, long_sleep_category_10H_2cat, all_of(COV),
         starts_with("cox_time_"), starts_with("new_onset_")) %>%
  filter(!is.na(long_sleep_category_10H_2cat))
d$LS <- factor(ifelse(d$long_sleep_category_10H_2cat == "long_sleep", "long", "normal"), levels = c("normal", "long"))
mi <- match(d$eid, S$UKB$d$eid)
for (sc in names(S$UKB$B$scores)) d[[paste0("B_", make.names(sc))]] <- S$UKB$B$scores[[sc]][mi]
d$B <- d$B_X1.Quantile..main.

## Resolves a display outcome name to its event/time column names.
ev_tm <- function(outcome) {
  r <- VAR[VAR$outcome == outcome, ]
  if (nrow(r)) return(c(ev = paste0("new_onset_", r$stub), tm = paste0("cox_time_", r$stub)))
  r <- MORT[MORT$outcome == outcome, ]
  c(ev = r$ev, tm = r$tm)
}
ALL_OUTCOMES <- c(VAR$outcome, MORT$outcome)

get_data <- function(outcome, bcol = "B") {
  et <- ev_tm(outcome)
  D <- data.frame(t = d[[et["tm"]]], e = d[[et["ev"]]], LS = d$LS, B = d[[bcol]], d[, COV])
  D[complete.cases(D[, c("t", "e", "LS", "B", COV)]) & D$t > 0, ]
}

## ---- PH check + alternative scorings ------------------------------------
ph_rows <- list(); scheme_rows <- list(); t0 <- Sys.time()
for (outcome in ALL_OUTCOMES) {
  D <- get_data(outcome); if (nrow(D) < 500 || sum(D$e == 1) < 50) next
  cv <- paste(pick(D, COV), collapse = " + ")
  m2 <- coxph(as.formula(paste0("Surv(t,e) ~ LS + ", cv)), D)
  m3 <- coxph(as.formula(paste0("Surv(t,e) ~ LS + B + ", cv)), D)

  z2 <- tryCatch(cox.zph(m2), error = function(e) NULL)
  z3 <- tryCatch(cox.zph(m3), error = function(e) NULL)
  gp <- function(z, r) if (is.null(z) || !(r %in% rownames(z$table))) NA_real_ else z$table[r, "p"]
  ph_rows[[length(ph_rows) + 1]] <- tibble(outcome = outcome,
    PH_P_LS_M2 = gp(z2, "LS"), PH_P_global_M2 = gp(z2, "GLOBAL"),
    PH_P_LS_M3 = gp(z3, "LS"), PH_P_burden_M3 = gp(z3, "B"), PH_P_global_M3 = gp(z3, "GLOBAL"))

  for (sc in names(S$UKB$B$scores)) {
    Ds <- get_data(outcome, paste0("B_", make.names(sc)))
    if (nrow(Ds) < 500 || sum(Ds$e == 1) < 50) next
    cvs <- paste(pick(Ds, COV), collapse = " + ")
    a2 <- coxph(as.formula(paste0("Surv(t,e) ~ LS + ", cvs)), Ds)
    a3 <- coxph(as.formula(paste0("Surv(t,e) ~ LS + B + ", cvs)), Ds)
    h2 <- exp(coef(a2)["LSlong"]); h3 <- exp(coef(a3)["LSlong"])
    scheme_rows[[length(scheme_rows) + 1]] <- tibble(outcome = outcome, scheme = sc, N = nrow(Ds), events = sum(Ds$e == 1),
      HR_M2 = h2, HR_M3 = h3, pct_attenuation = 100 * (h2 - h3) / (h2 - 1))
  }
  cat(sprintf("  [%s] %.1f min\n", outcome, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
write.csv(bind_rows(ph_rows), "PH_assumption_check.csv", row.names = FALSE)
write.csv(bind_rows(scheme_rows), "scheme_sensitivity.csv", row.names = FALSE)

## ---- Time-window re-estimation (0-5 / 5-10 / >10 years) -------------------
WIN <- tribble(~win, ~s, ~e, "0-5 y", 0, 5, "5-10 y", 5, 10, ">10 y", 10, Inf)
rw <- list(); t0 <- Sys.time()
for (outcome in ALL_OUTCOMES) {
  et <- ev_tm(outcome)
  base <- data.frame(t = d[[et["tm"]]], e = d[[et["ev"]]], LS = d$LS, B = d$B, d[, COV])
  base <- base[complete.cases(base) & base$t > 0, ]
  for (w in seq_len(nrow(WIN))) {
    s0 <- WIN$s[w]; e0 <- WIN$e[w]
    D <- base[base$t > s0, ]
    D$te <- pmin(D$t, e0) - s0
    D$ee <- as.integer(D$e == 1 & D$t <= e0)
    D <- D[D$te > 0, ]
    if (nrow(D) < 500 || sum(D$ee == 1) < 40 || sum(D$ee == 1 & D$LS == "long") < 15) {
      rw[[length(rw) + 1]] <- tibble(outcome = outcome, window = WIN$win[w], N = nrow(D),
        events = sum(D$ee == 1), exposed_events = sum(D$ee == 1 & D$LS == "long"),
        HR_M2 = NA_real_, HR_M3 = NA_real_, pct_attenuation = NA_real_, PH_P_LS = NA_real_,
        note = "insufficient events")
      next
    }
    cv <- paste(pick(D, COV), collapse = " + ")
    m2 <- tryCatch(coxph(as.formula(paste0("Surv(te,ee) ~ LS + ", cv)), D), error = function(e) NULL)
    m3 <- tryCatch(coxph(as.formula(paste0("Surv(te,ee) ~ LS + B + ", cv)), D), error = function(e) NULL)
    if (is.null(m2) || is.null(m3)) next
    s2 <- summary(m2)$coefficients["LSlong", ]; s3 <- summary(m3)$coefficients["LSlong", ]
    h2 <- exp(s2[1]); h3 <- exp(s3[1])
    z <- tryCatch(cox.zph(m2), error = function(e) NULL)
    rw[[length(rw) + 1]] <- tibble(outcome = outcome, window = WIN$win[w], N = nrow(D),
      events = sum(D$ee == 1), exposed_events = sum(D$ee == 1 & D$LS == "long"),
      HR_M2 = h2, M2_lo = exp(s2[1] - 1.96 * s2[3]), M2_hi = exp(s2[1] + 1.96 * s2[3]),
      HR_M3 = h3, M3_lo = exp(s3[1] - 1.96 * s3[3]), M3_hi = exp(s3[1] + 1.96 * s3[3]),
      pct_attenuation = 100 * (h2 - h3) / (h2 - 1),
      PH_P_LS = if (is.null(z) || !("LS" %in% rownames(z$table))) NA_real_ else z$table["LS", "p"], note = "")
  }
  cat(sprintf("  [window] %s  %.1f min\n", outcome, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
rw <- bind_rows(rw) %>% mutate(window = factor(window, levels = WIN$win))
write.csv(rw, "timewindow_attenuation.csv", row.names = FALSE)

cat("\n== PH violated (Schoenfeld P<0.05 on the long-sleep term) by window ==\n")
print(as.data.frame(rw %>% filter(!is.na(PH_P_LS)) %>% group_by(window) %>%
  summarise(n = n(), violated = sum(PH_P_LS < 0.05), .groups = "drop")))
cat("\n== Median attenuation % by window ==\n")
print(as.data.frame(rw %>% filter(!is.na(pct_attenuation), HR_M2 > 1) %>% group_by(window) %>%
  summarise(n = n(), median_att = round(median(pct_attenuation), 1),
            q25 = round(quantile(pct_attenuation, .25), 1), q75 = round(quantile(pct_attenuation, .75), 1), .groups = "drop")))
