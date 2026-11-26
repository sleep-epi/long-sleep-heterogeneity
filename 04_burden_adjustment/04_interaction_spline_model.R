# =============================================================================
# Part 4 ("Burden and disease risk") -- long-sleep x burden interaction Cox
# model, conditional hazard ratios and the non-linearity (spline) test
#
# Implements the Methods sentences:
#   "Variation of the long-sleep HR with burden was modelled as
#       h(t) = h0(t) exp(beta1 L + beta2 Bc + beta3 L Bc + gamma^T C),
#   where L is self-reported long sleep and Bc the burden index centred at
#   its median, so that exp(beta3) is the ratio of hazard ratios per burden
#   point. Conditional HRs were exp(beta1 + beta3 b), with variance
#       Var[log HR(b)] = Var(beta1) + b^2 Var(beta3) + 2 b Cov(beta1,beta3).
#   Non-linearity was tested by replacing Bc with a natural cubic spline
#   (likelihood ratio test; FDR across the 22 outcomes)."
#
# Fitted on the same 22 outcomes (20 diseases + 2 mortality) and the same 13
# covariates as 01_attenuation_M2_M3.R, in the UK Biobank only (this is the
# linear-interaction model; the mortality
# spline curve is in 05_mortality_spline_and_indicator_modification.R).
#
# b is centred, Bc = B - median(B); beta1 is then the long-sleep HR at the
# median burden score, and exp(beta3) is reported per 1 burden point (the
# same unit as the main index, 0-10 points) -- centering does not change
# beta3 itself, only the reference point for beta1.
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
#   interaction_linear.csv -- one row per outcome: the interaction
#     coefficient and ratio-of-hazard-ratios per burden point (with 95% CI,
#     P, FDR-adjusted Q), the conditional long-sleep HR at burden Q1 /
#     median / Q3 (delta-method CI), and the spline-vs-linear non-linearity
#     LRT P value (with FDR-adjusted Q).
#   interaction_curves.csv -- the conditional long-sleep HR traced across a
#     60-point grid of the burden index, per outcome, for both the linear
#     model (HR, lo, hi) and the spline fit (beta_spline), for plotting.
# =============================================================================

suppressMessages({ library(survival); library(dplyr); library(tidyr); library(splines) })
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

COV <- c("Age", "Sex", "Race", "Income_cat", "Education_college", "Smoking", "Alcohol", "BMI_3cat", "PA",
         "sleep_chronotype1", "sleep_insomnia1", "sleep_snoring", "sleep_napping")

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

d <- u %>%
  select(eid, long_sleep_category_10H_2cat, all_of(COV),
         starts_with("cox_time_"), starts_with("new_onset_")) %>%
  filter(!is.na(long_sleep_category_10H_2cat))
d$LS <- factor(ifelse(d$long_sleep_category_10H_2cat == "long_sleep", "long", "normal"), levels = c("normal", "long"))
d$B  <- S$UKB$B$scores[["1 Quantile (main)"]][match(d$eid, S$UKB$d$eid)]
QB   <- quantile(d$B, c(.25, .5, .75), na.rm = TRUE)
Bmed <- unname(QB[2]); d$Bc <- d$B - Bmed
cat(sprintf("[data] N=%d  has burden=%d  long sleep=%d | burden Q1=%.2f median=%.2f Q3=%.2f (interaction reported per 1 point)\n",
            nrow(d), sum(!is.na(d$B)), sum(d$LS == "long"), QB[1], QB[2], QB[3]))

OUTC <- bind_rows(
  DIS %>% transmute(ev = paste0("new_onset_", var), tm = paste0("cox_time_", var), system, label, kind = "Disease"),
  tibble(ev = "new_onset_death_Any_Cause", tm = "cox_time_death_Any_Cause",
         system = "Mortality", label = "All-cause mortality", kind = "Mortality"),
  tibble(ev = "new_onset_death_cardiovascular_disease_any", tm = "cox_time_death_cardiovascular_disease_any",
         system = "Mortality", label = "Cardiovascular mortality", kind = "Mortality"))
pick <- function(D, vs) vs[vapply(vs, function(v) length(unique(na.omit(D[[v]]))) >= 2, logical(1))]

res <- list(); curves <- list(); t0 <- Sys.time()
GRID <- seq(quantile(d$B, .01, na.rm = TRUE), quantile(d$B, .99, na.rm = TRUE), length.out = 60)
for (k in seq_len(nrow(OUTC))) {
  D <- data.frame(t = d[[OUTC$tm[k]]], e = d[[OUTC$ev[k]]], LS = d$LS, B = d$B, Bc = d$Bc, d[, COV])
  D <- D[complete.cases(D) & !is.na(D$t) & D$t > 0, ]
  if (nrow(D) < 500 || sum(D$e == 1) < 50) next
  cv <- paste(pick(D, COV), collapse = " + ")

  ## ---- Linear interaction: h(t) = h0(t) exp(b1 L + b2 Bc + b3 L*Bc + gC) --
  f1 <- tryCatch(coxph(as.formula(paste0("Surv(t,e) ~ LS*Bc + ", cv)), D), error = function(e) NULL)
  if (is.null(f1)) next
  cf <- summary(f1)$coefficients; V <- vcov(f1)
  rL <- grep("^LSlong$", rownames(cf), value = TRUE)
  rI <- grep("^LSlong:Bc$|^Bc:LSlong$", rownames(cf), value = TRUE)
  if (!length(rL) || !length(rI)) next
  bL <- cf[rL, 1]; bI <- cf[rI, 1]; seI <- cf[rI, 3]; pI <- cf[rI, ncol(cf)]

  ## Conditional HR at burden = Q1 / median / Q3 (delta method):
  ##   log HR(b) = beta1 + beta3*b
  ##   Var[log HR(b)] = Var(beta1) + b^2 Var(beta3) + 2 b Cov(beta1,beta3)
  ## b is measured from the centring point (median), so b = Q - median here.
  cond <- sapply(QB - Bmed, function(b) {
    v <- V[rL, rL] + b^2 * V[rI, rI] + 2 * b * V[rL, rI]
    lp <- bL + bI * b
    c(exp(lp), exp(lp - 1.96 * sqrt(v)), exp(lp + 1.96 * sqrt(v)))
  })

  ## ---- Non-linearity test: replace Bc with a 3-df natural cubic spline ---
  ## ns(B,3) spans the linear term, so f1 is nested in f2 and anova() gives a
  ## valid likelihood ratio test.
  f2 <- tryCatch(coxph(as.formula(paste0("Surv(t,e) ~ LS*ns(B,3) + ", cv)), D), error = function(e) NULL)
  p_nl <- NA_real_; spline_beta <- rep(NA_real_, length(GRID))
  if (!is.null(f2)) {
    an <- tryCatch(anova(f1, f2), error = function(e) NULL)
    if (!is.null(an)) p_nl <- an$`Pr(>|Chi|)`[2]
    c2 <- summary(f2)$coefficients
    sL <- grep("^LSlong$", rownames(c2), value = TRUE)
    sI <- grep("^LSlong:ns\\(B|^ns\\(B.*:LSlong$", rownames(c2), value = TRUE)
    if (length(sL) && length(sI)) {
      basis <- splines::ns(D$B, df = 3); sg <- predict(basis, newx = GRID)
      spline_beta <- as.numeric(c2[sL, 1] + sg %*% c2[sI, 1])
    }
  }

  ## ---- Curve: conditional long-sleep log HR across the burden grid -------
  gs <- GRID - Bmed
  cc <- t(sapply(gs, function(b) {
    v <- V[rL, rL] + b^2 * V[rI, rI] + 2 * b * V[rL, rI]
    lp <- bL + bI * b
    c(lp, lp - 1.96 * sqrt(v), lp + 1.96 * sqrt(v))
  }))
  curves[[length(curves) + 1]] <- tibble(outcome = OUTC$label[k], system = OUTC$system[k], kind = OUTC$kind[k],
    B = GRID, beta = cc[, 1], beta_lo = cc[, 2], beta_hi = cc[, 3],
    HR = exp(cc[, 1]), lo = exp(cc[, 2]), hi = exp(cc[, 3]), beta_spline = spline_beta)

  res[[length(res) + 1]] <- tibble(
    cohort = "UKB", system = OUTC$system[k], outcome = OUTC$label[k], kind = OUTC$kind[k],
    N = nrow(D), events = sum(D$e == 1), events_long = sum(D$e == 1 & D$LS == "long"),
    beta_int_per_point = bI, se_int = seI,
    RHR_per_point = exp(bI), rhr_lo = exp(bI - 1.96 * seI), rhr_hi = exp(bI + 1.96 * seI), P_int = pI,
    HR_at_Q1 = cond[1, 1], lo_at_Q1 = cond[2, 1], hi_at_Q1 = cond[3, 1],
    HR_at_median = cond[1, 2], lo_at_median = cond[2, 2], hi_at_median = cond[3, 2],
    HR_at_Q3 = cond[1, 3], lo_at_Q3 = cond[2, 3], hi_at_Q3 = cond[3, 3],
    P_nonlinear = p_nl)
  cat(sprintf("  [%2d/%2d] %-36s RHR/point=%.3f  P=%.2e  P_nonlinear=%.3f\n",
              k, nrow(OUTC), substr(OUTC$label[k], 1, 36), exp(bI), pI, p_nl))
}
R <- bind_rows(res) %>%
  mutate(FDR_int = p.adjust(P_int, "BH"), FDR_nonlinear = p.adjust(P_nonlinear, "BH"),
         direction = ifelse(RHR_per_point > 1, "Amplification (RHR>1)", "Attenuation (RHR<1)"),
         sig_FDR = !is.na(FDR_int) & FDR_int < 0.05,
         burden_Q1 = unname(QB[1]), burden_median = Bmed, burden_Q3 = unname(QB[3])) %>%
  arrange(desc(RHR_per_point))
write.csv(R, "interaction_linear.csv", row.names = FALSE)

CURVES <- bind_rows(curves) %>%
  left_join(R %>% select(outcome, beta_int = beta_int_per_point, RHR_per_point,
                          P_int, FDR_int, sig_FDR, P_nonlinear, FDR_nonlinear),
             by = "outcome") %>%
  mutate(burden_median = Bmed)
write.csv(CURVES, "interaction_curves.csv", row.names = FALSE)

cat(sprintf("\n%.1f min; FDR<0.05 on the interaction: %d/%d; FDR<0.05 on non-linearity: %d\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(R$sig_FDR), nrow(R),
            sum(R$FDR_nonlinear < 0.05, na.rm = TRUE)))
print(as.data.frame(R %>% transmute(outcome, events_long,
  `beta/point` = sprintf("%+.4f", beta_int_per_point),
  `RHR/point` = sprintf("%.3f (%.3f-%.3f)", RHR_per_point, rhr_lo, rhr_hi),
  FDR = signif(FDR_int, 2), `HR@Q1` = round(HR_at_Q1, 2), `HR@median` = round(HR_at_median, 2),
  `HR@Q3` = round(HR_at_Q3, 2), P_nonlinear = signif(P_nonlinear, 2))), right = FALSE)
