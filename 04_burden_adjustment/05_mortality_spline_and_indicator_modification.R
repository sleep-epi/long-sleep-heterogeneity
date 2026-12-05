# =============================================================================
# Part 4 ("Burden and disease risk") -- mortality-specific burden spline with
# a joint interaction test (UK Biobank + NHANES), and modification of the
# mortality association by each individual subclinical indicator
#
# Implements the Methods sentences:
#   "For mortality, the conditional HR was traced across the burden range
#   with a spline and delta-method confidence band, and the joint test of
#   all interaction terms is reported."
#   "... modification of the mortality association by each indicator."
#
# Part A -- mortality spline (both cohorts).
#   The natural-spline basis ns(B, df) is re-expressed as a linear term in B
#   plus an orthogonal non-linear remainder NL (via an SVD of the residuals
#   of regressing the spline basis on B), giving the model
#       Surv(t,e) ~ LS*B + LS*NL + covariates
#   fit identically in coxph (UK Biobank) and svycoxph (NHANES, examination-
#   weighted, PSU-within-strata design). This reparameterization lets both
#   cohorts use the same two Wald tests without relying on anova():
#     - non-linearity: the joint Wald test of the LS:NL terms alone
#     - overall interaction: the joint Wald test of LS:B and LS:NL together
#       (i.e. every term that lets the long-sleep effect vary with burden,
#       excluding the long-sleep main effect itself)
#   The conditional long-sleep log HR is then traced across a grid of B with
#   a delta-method confidence band, using the same basis/projection used to
#   fit the model.
#   df = 4 in the UK Biobank, 3 in NHANES (smaller NHANES sample).
#
# Part B -- modification by each individual indicator (not just the
#   composite index). For each of the 10 subclinical indicators plus the 3
#   burden-index scoring schemes, each standardized to a z-score (z = 0 is
#   the cohort mean, population direction oriented so higher = worse),
#   fits
#       Surv(t,e) ~ LS * Z + covariates
#   and reports the conditional long-sleep HR at Z = -1 / 0 / +1 (delta
#   method), separately for all-cause and cardiovascular mortality, in both
#   cohorts, with FDR correction applied within each cohort x outcome over
#   the 13 exposures tested (10 indicators + 3 burden schemes).
#   Single-indicator z-scores and their per-indicator NHANES weights are
#   taken directly from the burden-index object's "Zs"/"W" components
#   (02_subclinical_burden/build_indicators_and_burden_index.R), so the
#   z-scoring here is identical to the one used for the forward/reverse
#   regressions in that topic.
#
# Input objects (analysis-ready; not included in this repository):
#   u    UK Biobank analytic sample with the 22 outcomes' columns
#        (new_onset_*/cox_time_*), follow-up set to missing for each
#        disease's prevalent cases, and the re-censored mortality columns
#   S    burden-index and indicator object, output of
#        02_subclinical_burden/build_indicators_and_burden_index.R (IT,
#        B$scores, Zs and W for each cohort); its NHANES$d data frame also
#        carries the NHANES mortality follow-up, covariates, weights and
#        survey design variables
#
# Output:
#   mortality_attenuation_both_cohorts.csv -- M2/M3 attenuation for
#     all-cause and cardiovascular mortality, UK Biobank and NHANES side by
#     side (point estimates only; see 02_bootstrap_CI_attenuation.R for the
#     bootstrap CIs on these same 4 rows).
#   mortality_spline_curve.csv  -- conditional long-sleep HR across the
#     burden grid, per cohort, with delta-method CI.
#   mortality_spline_tests.csv  -- non-linearity and overall interaction
#     joint-Wald P values, per cohort.
#   mortality_indicator_modification.csv -- conditional long-sleep HR at
#     Z = -1/0/+1 for each of the 10 indicators and 3 burden schemes, per
#     outcome x cohort, with FDR-adjusted Q.
# =============================================================================

suppressMessages({ library(survival); library(survey); library(dplyr); library(tidyr); library(splines) })
options(survey.lonely.psu = "adjust")
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))
set.seed(20260829)

COVU <- c("Age", "Sex", "Race", "Income_cat", "Education_college", "Smoking", "Alcohol", "BMI_3cat", "PA",
          "sleep_chronotype1", "sleep_insomnia1", "sleep_snoring", "sleep_napping")
COVN <- c("Age", "Sex", "Race_ethnicity", "Poverty_income_ratio", "College_education",
          "Smoking_status", "Alcohol_intake", "BMI_category", "Physical_activity", "Insomnia")

pick <- function(D, vs) vs[vapply(vs, function(v) length(unique(na.omit(D[[v]]))) >= 2, logical(1))]
get_coef <- function(f, row) { s <- summary(f)$coefficients; if (!row %in% rownames(s)) return(rep(NA_real_, 3)); c(s[row, 1], sqrt(diag(vcov(f)))[[row]], s[row, ncol(s)]) }

## =================== Part A: mortality burden spline =======================

## ---- UK Biobank mortality data --------------------------------------------
DU <- u %>%
  select(eid, long_sleep_category_10H_2cat, all_of(COVU), cox_time_death_Any_Cause, new_onset_death_Any_Cause) %>%
  filter(!is.na(long_sleep_category_10H_2cat)) %>%
  mutate(LS = factor(ifelse(long_sleep_category_10H_2cat == "long_sleep", "long", "normal"), levels = c("normal", "long")),
         B = S$UKB$B$scores[["1 Quantile (main)"]][match(eid, S$UKB$d$eid)]) %>%
  transmute(t = cox_time_death_Any_Cause, e = new_onset_death_Any_Cause, LS, B, across(all_of(COVU)))
DU <- DU[complete.cases(DU) & !is.na(DU$t) & DU$t > 0, ]

DUc <- u %>%
  select(eid, long_sleep_category_10H_2cat, all_of(COVU),
         cox_time_death_cardiovascular_disease_any, new_onset_death_cardiovascular_disease_any) %>%
  filter(!is.na(long_sleep_category_10H_2cat)) %>%
  mutate(LS = factor(ifelse(long_sleep_category_10H_2cat == "long_sleep", "long", "normal"), levels = c("normal", "long")),
         B = S$UKB$B$scores[["1 Quantile (main)"]][match(eid, S$UKB$d$eid)]) %>%
  transmute(t = cox_time_death_cardiovascular_disease_any, e = new_onset_death_cardiovascular_disease_any, LS, B, across(all_of(COVU)))
DUc <- DUc[complete.cases(DUc) & !is.na(DUc$t) & DUc$t > 0, ]

## ---- NHANES mortality data (all covariates/weights/design in S$NHANES$d) --
nd <- S$NHANES$d
nd$LS <- factor(ifelse(nd$Long_sleep == 1, "long", "normal"), levels = c("normal", "long"))
nd$B  <- S$NHANES$B$scores[["1 Quantile (main)"]]
DN <- data.frame(t = nd$FollowupMonths / 12, e = nd$AllCauseDeath, LS = nd$LS, B = nd$B,
                  w = nd$analysis_weight, psu = nd$SDMVPSU, str = nd$SDMVSTRA, nd[, COVN])
DN <- DN[complete.cases(DN) & DN$t > 0 & DN$w > 0, ]
DNc <- data.frame(t = nd$FollowupMonths / 12, e = nd$BroadCVDDeath, LS = nd$LS, B = nd$B,
                   w = nd$analysis_weight, psu = nd$SDMVPSU, str = nd$SDMVSTRA, nd[, COVN])
DNc <- DNc[complete.cases(DNc) & DNc$t > 0 & DNc$w > 0, ]
cat(sprintf("[UKB] N=%d deaths=%d long=%d | [NHANES] N=%d deaths=%d long=%d\n",
            nrow(DU), sum(DU$e == 1), sum(DU$LS == "long"), nrow(DN), sum(DN$e == 1), sum(DN$LS == "long")))

## ---- M2/M3 attenuation, both cohorts, both mortality outcomes -------------
cvU <- paste(pick(DU, COVU), collapse = " + "); cvN <- paste(pick(DN, COVN), collapse = " + ")
att <- function(h2, h3) if (is.na(h2) || h2 < 1.05) NA_real_ else 100 * (h2 - h3) / (h2 - 1)

fit_u <- function(D) list(m2 = coxph(as.formula(paste0("Surv(t,e) ~ LS + ", cvU)), D),
                           m3 = coxph(as.formula(paste0("Surv(t,e) ~ LS + B + ", cvU)), D))
mk_design <- function(D) svydesign(ids = ~psu, strata = ~str, weights = ~w, data = D, nest = TRUE)
fit_n <- function(de) list(m2 = svycoxph(as.formula(paste0("Surv(t,e) ~ LS + ", cvN)), design = de),
                            m3 = svycoxph(as.formula(paste0("Surv(t,e) ~ LS + B + ", cvN)), design = de))

mortality_row <- function(cohort, D, outcome) {
  if (cohort == "UKB") f <- fit_u(D) else f <- fit_n(mk_design(D))
  a2 <- get_coef(f$m2, "LSlong"); a3 <- get_coef(f$m3, "LSlong"); ab <- get_coef(f$m3, "B")
  tibble(cohort = cohort, outcome = outcome,
    N = nrow(D), deaths = sum(D$e == 1), deaths_long = sum(D$e == 1 & D$LS == "long"),
    HR_M2 = exp(a2[1]), M2_lo = exp(a2[1] - 1.96 * a2[2]), M2_hi = exp(a2[1] + 1.96 * a2[2]),
    HR_M3 = exp(a3[1]), M3_lo = exp(a3[1] - 1.96 * a3[2]), M3_hi = exp(a3[1] + 1.96 * a3[2]),
    HR_burden = exp(ab[1]), burden_lo = exp(ab[1] - 1.96 * ab[2]), burden_hi = exp(ab[1] + 1.96 * ab[2]),
    pct_attenuation = att(exp(a2[1]), exp(a3[1])))
}
C1 <- bind_rows(
  mortality_row("UKB", DU, "All-cause mortality"), mortality_row("NHANES", DN, "All-cause mortality"),
  mortality_row("UKB", DUc, "Cardiovascular mortality"), mortality_row("NHANES", DNc, "Cardiovascular mortality"))
write.csv(C1, "mortality_attenuation_both_cohorts.csv", row.names = FALSE)

## ---- Spline curve + joint tests, all-cause mortality ----------------------
## Joint-Wald test of a set of coefficient rows against the null that all are 0.
wald <- function(cf, V, rows) {
  rows <- rows[rows %in% rownames(cf)]
  if (!length(rows)) return(NA_real_)
  b <- cf[rows, 1]; Vs <- V[rows, rows, drop = FALSE]
  st <- tryCatch(as.numeric(t(b) %*% solve(Vs) %*% b), error = function(e) NA_real_)
  if (is.na(st)) NA_real_ else pchisq(st, df = length(rows), lower.tail = FALSE)
}

## Fits Surv ~ LS*B + LS*NL + covariates, where NL is an orthogonal-to-B
## reparameterization of a kdf-df natural spline basis in B (so the same two
## Wald tests work for both coxph and svycoxph without anova()). Returns the
## fitted conditional-HR curve across a 60-point grid plus the two test P
## values and the linear interaction HR.
rcs_mortality <- function(cohort, D, cv, kdf) {
  basis <- splines::ns(D$B, df = kdf)
  lin_fit <- lm(basis ~ D$B)                      # linear projection of the spline basis onto B
  R0 <- residuals(lin_fit)                        # residual space, orthogonal to the linear term
  sv <- svd(R0); keep <- which(sv$d > 1e-8 * sv$d[1]); Vk <- sv$v[, keep, drop = FALSE]
  NL <- R0 %*% Vk                                 # full-rank non-linear subspace (avoids collinearity)
  colnames(NL) <- paste0("NL", seq_len(ncol(NL)))
  D2 <- cbind(D, as.data.frame(NL))
  nl_terms <- paste0("LS*", colnames(NL), collapse = " + ")
  fo <- paste0("Surv(t,e) ~ LS*B + ", nl_terms, " + ", cv)
  f <- if (cohort == "UKB") coxph(as.formula(fo), D2) else svycoxph(as.formula(fo), design = mk_design(D2))
  cf <- summary(f)$coefficients; V <- vcov(f)
  rL <- "LSlong"; rB <- grep("^LSlong:B$|^B:LSlong$", rownames(cf), value = TRUE)
  rN <- grep("^LSlong:NL[0-9]+$|^NL[0-9]+:LSlong$", rownames(cf), value = TRUE)
  p_nonlinear <- wald(cf, V, rN)
  p_interaction_overall <- wald(cf, V, c(rB, rN))   # excludes the LS main effect
  ## Curve: log HR(b) = b_LS + b_LSB*b + sum_j b_LSNLj * nl_j(b), delta-method CI
  grid <- seq(quantile(D$B, .01), quantile(D$B, .99), length.out = 60)
  bn <- predict(basis, newx = grid)
  nl_grid <- (bn - cbind(1, grid) %*% coef(lin_fit)) %*% Vk   # same projection/basis as the fit
  rows <- c(rL, rB, rN)
  out <- t(sapply(seq_along(grid), function(j) {
    x <- c(1, grid[j], nl_grid[j, ])
    lp <- sum(x * cf[rows, 1]); v <- as.numeric(t(x) %*% V[rows, rows] %*% x)
    c(exp(lp), exp(lp - 1.96 * sqrt(v)), exp(lp + 1.96 * sqrt(v)))
  }))
  list(curve = tibble(cohort = cohort, B = grid, HR = out[, 1], lo = out[, 2], hi = out[, 3]),
       test = tibble(cohort = cohort, df_spline = kdf, P_nonlinear = p_nonlinear, P_interaction_overall = p_interaction_overall,
                     HR_int_linear = exp(cf[rB, 1]), P_int_linear = cf[rB, ncol(cf)]))
}
rU <- rcs_mortality("UKB", DU, cvU, 4)
rN <- rcs_mortality("NHANES", DN, cvN, 3)
write.csv(bind_rows(rU$curve, rN$curve), "mortality_spline_curve.csv", row.names = FALSE)
write.csv(bind_rows(rU$test, rN$test), "mortality_spline_tests.csv", row.names = FALSE)

cat("\n== Mortality attenuation, both cohorts ==\n")
print(as.data.frame(C1 %>% transmute(cohort, outcome, deaths, deaths_long,
  M2 = sprintf("%.2f (%.2f-%.2f)", HR_M2, M2_lo, M2_hi), M3 = sprintf("%.2f (%.2f-%.2f)", HR_M3, M3_lo, M3_hi),
  `attenuation%` = round(pct_attenuation, 1))), right = FALSE)
cat("\n== Spline tests ==\n"); print(as.data.frame(bind_rows(rU$test, rN$test)), right = FALSE)

## =============== Part B: modification by each indicator ====================
## IT: indicator metadata (key, domain, UKB/NHANES raw column names, log
## transform flags, orientation); Zs/W: single-indicator z-scores and their
## per-indicator NHANES weights, both already built in 02_subclinical_burden/.
IT <- S$IT

## ---- NHANES ----------------------------------------------------------------
EXPO_N <- tibble(
  key = c(names(S$NHANES$B$scores), IT$ikey),
  block = c(rep("Burden", 3), rep("Indicator", nrow(IT))),
  domain = c(rep("Burden", 3), IT$domain),
  label = c(names(S$NHANES$B$scores), IT$lab_N),
  wt = c(rep("analysis_weight", 3), IT$wt_N))
MORT_OUT <- tribble(~var, ~label, "AllCauseDeath", "All-cause mortality", "BroadCVDDeath", "Cardiovascular mortality")

res <- list()
for (k in seq_len(nrow(MORT_OUT))) {
  for (j in seq_len(nrow(EXPO_N))) {
    ## Burden-index scores are re-standardized here (scale()); the 10
    ## individual indicators already carry a population z-score from
    ## S$NHANES$Zs and are used as-is.
    zcol <- if (EXPO_N$block[j] == "Burden") as.numeric(scale(S$NHANES$B$scores[[EXPO_N$key[j]]])) else S$NHANES$Zs[, EXPO_N$key[j]]
    D <- data.frame(t = nd$FollowupMonths / 12, e = nd[[MORT_OUT$var[k]]], LS = nd$LS, Z = zcol,
                     w = nd[[EXPO_N$wt[j]]], psu = nd$SDMVPSU, str = nd$SDMVSTRA, nd[, COVN])
    D <- D[complete.cases(D) & D$t > 0 & D$w > 0, ]
    if (nrow(D) < 200 || sum(D$e == 1) < 25) next
    cv_vec <- pick(D, COVN)
    fit <- tryCatch(svycoxph(as.formula(paste0("Surv(t,e) ~ LS * Z + ", paste(cv_vec, collapse = " + "))), design = mk_design(D)), error = function(e) NULL)
    if (is.null(fit)) next
    s <- summary(fit)$coefficients; V <- vcov(fit)
    it <- grep("^LSlong:Z", rownames(s), value = TRUE)[1]; if (is.na(it)) next
    i1 <- which(rownames(s) == "LSlong"); i3 <- which(rownames(s) == it)
    b1 <- s["LSlong", 1]; b3 <- s[it, 1]; se3 <- sqrt(V[i3, i3])
    cond_hr <- function(z) { lg <- b1 + b3 * z; se <- sqrt(V[i1, i1] + z^2 * V[i3, i3] + 2 * z * V[i1, i3])
      c(exp(lg), exp(lg - 1.96 * se), exp(lg + 1.96 * se)) }
    zm1 <- cond_hr(-1); z0 <- cond_hr(0); zp1 <- cond_hr(1)
    res[[length(res) + 1]] <- tibble(cohort = "NHANES", outcome = MORT_OUT$label[k],
      block = EXPO_N$block[j], domain = EXPO_N$domain[j], indicator = EXPO_N$label[j],
      N = nrow(D), deaths = sum(D$e == 1), beta_sleep = b1, beta_int = b3,
      HR_int = exp(b3), HR_int_lo = exp(b3 - 1.96 * se3), HR_int_hi = exp(b3 + 1.96 * se3), P_int = s[it, ncol(s)],
      HR_z_minus1 = zm1[1], HR_z_minus1_lo = zm1[2], HR_z_minus1_hi = zm1[3],
      HR_z_0 = z0[1], HR_z_0_lo = z0[2], HR_z_0_hi = z0[3],
      HR_z_plus1 = zp1[1], HR_z_plus1_lo = zp1[2], HR_z_plus1_hi = zp1[3], n_cov = length(cv_vec))
  }
  cat(sprintf("  [NHANES %d/%d] %-26s cumulative %d models\n", k, nrow(MORT_OUT), MORT_OUT$label[k], length(res)))
}

## ---- UK Biobank --------------------------------------------------------------
EXPO_U <- tibble(
  key = c(names(S$UKB$B$scores), IT$ikey),
  block = c(rep("Burden", 3), rep("Indicator", nrow(IT))),
  domain = c(rep("Burden", 3), IT$domain),
  label = c(names(S$UKB$B$scores), IT$lab_U))
OUT_U <- tribble(~ev, ~tm, ~label,
  "new_onset_death_Any_Cause", "cox_time_death_Any_Cause", "All-cause mortality",
  "new_onset_death_cardiovascular_disease_any", "cox_time_death_cardiovascular_disease_any", "Cardiovascular mortality")
## UK Biobank indicators are not weighted (single-source measurement, unlike
## NHANES' cycle-specific examination sub-samples), so the same complete-case
## dataset is reused for every indicator/scheme.
du <- u %>% select(eid, long_sleep_category_10H_2cat, all_of(COVU),
                    new_onset_death_Any_Cause, cox_time_death_Any_Cause,
                    new_onset_death_cardiovascular_disease_any, cox_time_death_cardiovascular_disease_any) %>%
  filter(!is.na(long_sleep_category_10H_2cat)) %>%
  mutate(LS = factor(ifelse(long_sleep_category_10H_2cat == "long_sleep", "long", "normal"), levels = c("normal", "long")))
mb <- match(du$eid, S$UKB$d$eid)

for (k in seq_len(nrow(OUT_U))) {
  for (j in seq_len(nrow(EXPO_U))) {
    zcol <- if (EXPO_U$block[j] == "Burden") as.numeric(scale(S$UKB$B$scores[[EXPO_U$key[j]]][mb])) else S$UKB$Zs[mb, EXPO_U$key[j]]
    D <- data.frame(t = du[[OUT_U$tm[k]]], e = du[[OUT_U$ev[k]]], LS = du$LS, Z = zcol, du[, COVU])
    D <- D[complete.cases(D) & D$t > 0, ]
    if (nrow(D) < 200 || sum(D$e == 1) < 25) next
    cv_vec <- pick(D, COVU)
    fit <- tryCatch(coxph(as.formula(paste0("Surv(t,e) ~ LS * Z + ", paste(cv_vec, collapse = " + "))), data = D), error = function(e) NULL)
    if (is.null(fit)) next
    sm <- summary(fit)$coefficients; V <- vcov(fit)
    it <- grep("^LSlong:Z", rownames(sm), value = TRUE)[1]; if (is.na(it)) next
    i1 <- which(rownames(sm) == "LSlong"); i3 <- which(rownames(sm) == it)
    b1 <- sm["LSlong", 1]; b3 <- sm[it, 1]; se3 <- sqrt(V[i3, i3])
    cond_hr <- function(z) { lg <- b1 + b3 * z; se <- sqrt(V[i1, i1] + z^2 * V[i3, i3] + 2 * z * V[i1, i3])
      c(exp(lg), exp(lg - 1.96 * se), exp(lg + 1.96 * se)) }
    zm1 <- cond_hr(-1); z0 <- cond_hr(0); zp1 <- cond_hr(1)
    res[[length(res) + 1]] <- tibble(cohort = "UKB", outcome = OUT_U$label[k],
      block = EXPO_U$block[j], domain = EXPO_U$domain[j], indicator = EXPO_U$label[j],
      N = nrow(D), deaths = sum(D$e == 1), beta_sleep = b1, beta_int = b3,
      HR_int = exp(b3), HR_int_lo = exp(b3 - 1.96 * se3), HR_int_hi = exp(b3 + 1.96 * se3), P_int = sm[it, 5],
      HR_z_minus1 = zm1[1], HR_z_minus1_lo = zm1[2], HR_z_minus1_hi = zm1[3],
      HR_z_0 = z0[1], HR_z_0_lo = z0[2], HR_z_0_hi = z0[3],
      HR_z_plus1 = zp1[1], HR_z_plus1_lo = zp1[2], HR_z_plus1_hi = zp1[3], n_cov = length(cv_vec))
  }
  cat(sprintf("  [UKB %d/%d] %-26s cumulative %d models\n", k, nrow(OUT_U), OUT_U$label[k], length(res)))
}

res <- bind_rows(res) %>% group_by(cohort, outcome) %>% mutate(Q_int = p.adjust(P_int, "BH")) %>% ungroup() %>%
  mutate(direction = ifelse(HR_int < 1, "Attenuation (HR_int<1)", "Amplification (HR_int>1)"), sig_FDR = Q_int < 0.05) %>%
  arrange(cohort, outcome, block, P_int)
write.csv(res, "mortality_indicator_modification.csv", row.names = FALSE)

cat(sprintf("\n[indicator modification] %d models; FDR<0.05: %d\n", nrow(res), sum(res$sig_FDR)))
print(as.data.frame(res %>% transmute(cohort, outcome, block, indicator, deaths,
  HR_int = sprintf("%.3f (%.3f, %.3f)", HR_int, HR_int_lo, HR_int_hi),
  P = sprintf("%.3g", P_int), Q = sprintf("%.3g", Q_int),
  `HR at z=0` = sprintf("%.2f", HR_z_0), `HR at z=+1` = sprintf("%.2f", HR_z_plus1))), right = FALSE)
