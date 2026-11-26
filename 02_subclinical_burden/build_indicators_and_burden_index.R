# =============================================================================
# Subclinical indicators and the burden index (UK Biobank and NHANES)
#
# Implements the Methods subsection "Subclinical indicators and the burden
# index": the 10 subclinical indicators measured in both populations, the
# single-indicator z-scores used for the forward/reverse regressions, and the
# three burden-index scoring schemes (quantile/flag-based "main" index,
# continuous z-score index, clinical-threshold index), including the
# k >= 6-measured-indicators availability rule.
#
# Input objects (analysis-ready; not included in this repository):
#   main  UK Biobank main analytic sample, with the long-sleep flag, the 13
#         covariates, the 10 indicator columns named in IT$var_U below, and
#         p1160_i0, the baseline Field 1160 sleep duration in hours
#   n     NHANES main analytic sample, pooled across cycles, with
#         Long_sleep, Sleep_duration, the 10 covariates, the 10 indicator
#         columns and indicator-specific weights named in IT$var_N /
#         IT$wt_N below, the survey design variables, and Snoring (used by
#         01_accelerometry/nhanes_sensitivity.R)
#
# Output:
#   subclinical_burden_data.rds: list with indicator metadata (IT),
#     clinical-threshold metadata (TH), covariate name sets, and per-cohort
#     data, single-indicator z-scores, and burden-index objects. Consumed by
#     burden_models.R and burden_reverse_interaction.R in this folder.
# =============================================================================

suppressMessages({ library(data.table) })
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

# Minimum number of the 10 indicators that must be measured for a
# participant's burden index to be reported (Methods: "k >= 6").
MINK <- 6

## ---- Indicator metadata ----------------------------------------------------
# One row per subclinical indicator. ikey is the internal key used throughout;
# domain10 matches the indicator order/domain names in the Methods text.
# var_U/var_N are the raw-variable column names in the
# UK Biobank and NHANES input files; wt_N is the NHANES examination-weight
# column used for that indicator (each indicator has its own NHANES weight,
# because indicators were measured on different NHANES sub-samples/cycles).
# trans_*/dir_* encode, per Methods: which indicators are log-transformed
# before standardizing, and the orientation applied so that higher = worse
# health for every indicator (dir = -1 reverses a "higher = better" raw
# indicator). clin flags the 8 indicators that have a defined clinical
# threshold (cognition and FEV1 do not).
IT <- data.table(
  ikey   = c("CRP", "HbA1c", "HDL_C", "eGFR", "Albumin", "GGT", "RDW", "FEV1", "Cognition", "Grip"),
  domain = c("Inflammation", "Metabolic", "Metabolic", "Renal", "Hepatic", "Hepatic", "Haematologic",
             "Pulmonary", "Cognitive", "Physical"),
  domain10 = c("Inflammation", "Glycaemic metabolism", "Lipid metabolism", "Renal function", "Hepatic synthesis",
               "Hepatic metabolism", "Haematological status", "Pulmonary function", "Cognitive function",
               "Physical function"),
  lab_U  = c("CRP", "HbA1c", "HDL-C", "eGFR", "Albumin", "GGT", "RDW", "FEV1", "Reaction time", "Grip strength"),
  lab_N  = c("CRP", "HbA1c", "HDL-C", "eGFR", "Albumin", "GGT", "RDW", "FEV1", "DSST", "Grip strength"),
  var_U  = c("c_reactive_protein", "glycated_haemoglobin", "hdl_cholesterol", "eGFR_creat_cys_2012_i0", "albumin",
             "gamma_glutamyltransferase", "red_blood_cell_width", "fev1_best", "reaction_time", "mean_grip"),
  var_N  = c("CRP", "HbA1c", "HDL_C", "eGFR", "Albumin", "GGT", "RDW", "FEV1", "DSST", "Grip_strength"),
  wt_N   = c("CRP_weight", "HbA1c_weight", "HDL_C_weight", "eGFR_weight", "Albumin_weight", "GGT_weight",
             "analysis_weight", "FEV1_weight", "DSST_weight", "Grip_strength_weight"),
  trans_U = c("log", "log", "none", "none", "none", "log", "log", "none", "log", "none"),
  dir_U   = c(1, 1, -1, -1, -1, 1, 1, -1, 1, -1),
  unit_U  = c("mg/L", "mmol/mol", "mmol/L", "mL/min/1.73 m2", "g/L", "U/L", "%", "L", "ms", "kg"),
  clin    = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE))
# Cognition uses a different raw test in NHANES (DSST, higher = better) than
# in the UK Biobank (reaction time, higher = worse), so its NHANES
# transform/direction/unit are overridden here; all other indicators are
# defined identically in both cohorts.
IT[, `:=`(trans_N = replace(trans_U, ikey == "Cognition", "none"), dir_N = replace(dir_U, ikey == "Cognition", -1),
          unit_N = replace(unit_U, ikey == "Cognition", "score"))]

# Clinical-threshold scheme: 8 indicators with guideline cut-offs (men / women
# where sex-specific), as reported in Methods. rule is the comparison that
# counts as "beyond threshold" (gt/ge/lt).
TH <- data.table(ikey = c("CRP", "HbA1c", "HDL_C", "eGFR", "Albumin", "GGT", "RDW", "Grip"),
                 rule = c("gt", "ge", "lt", "lt", "lt", "gt", "gt", "lt"),
                 m = c(3, 39, 1.0, 90, 40, 55, 14.5, 27), f = c(3, 39, 1.3, 90, 40, 38, 14.5, 16))

# Covariate name sets (column names expected in the analytic samples).
# COV_A = UK Biobank 13-covariate set (Model A);
# COV_B = UK Biobank 10-covariate set matching NHANES (Model B, drops the
# 3 sleep-quality/circadian covariates not collected the same way in NHANES);
# COV_N = NHANES 10-covariate set.
COV_A <- c("Age", "Sex", "Race", "Income_cat", "Education_college", "Smoking", "Alcohol", "BMI_3cat", "PA",
           "sleep_chronotype1", "sleep_insomnia1", "sleep_snoring", "sleep_napping")
COV_B <- setdiff(COV_A, c("sleep_chronotype1", "sleep_snoring", "sleep_napping"))
COV_N <- c("Age", "Sex", "Race_ethnicity", "Poverty_income_ratio", "College_education",
           "Smoking_status", "Alcohol_intake", "BMI_category", "Physical_activity", "Insomnia")

## ---- Weighted quantile, and the three burden-index scoring schemes --------

# Weighted p-th quantile (used for the NHANES sex-specific 75th percentile,
# estimated with examination weights, per Methods).
wq <- function(x, w, p = .75) {
  o <- !is.na(x) & !is.na(w) & w > 0
  if (!any(o)) return(NA_real_)
  x <- x[o]; w <- w[o]; i <- order(x); x <- x[i]; w <- w[i]
  x[which(cumsum(w) / sum(w) >= p)[1]]
}

# Builds all three burden-index scoring schemes for one cohort.
#   raw:      n x 10 matrix of raw-unit indicator values (columns = IT$ikey order)
#   dir:      per-indicator orientation (+1/-1, so that raw*dir is "higher = worse")
#   trans:    per-indicator transform ("log" or "none"), applied before z-scoring
#   sex:      factor, used for sex-specific reference percentiles/z-parameters
#   ref:      logical vector flagging the reference group (7-9 h sleepers) used
#             to estimate the 75th-percentile cut-offs and the z-score mean/s.d.
#   W:        n x 10 matrix of per-indicator weights (UK Biobank: all 1; NHANES:
#             each indicator's own examination weight) used for the weighted
#             75th-percentile cut-off and the weighted z-score mean/s.d.
#   clin_raw: n x 8 matrix of raw values for the 8 clinical-threshold
#             indicators (columns in TH$ikey order)
build3 <- function(raw, dir, trans, sex, ref, W, clin_raw) {
  n <- nrow(raw); K <- colnames(raw)
  Q <- Z <- matrix(NA_real_, n, length(K), dimnames = list(NULL, K)); CUT <- list()
  for (i in seq_along(K)) {
    xo <- raw[, i] * dir[i]
    tr <- if (trans[i] == "log") ifelse(raw[, i] > 0, log(raw[, i]), NA_real_) else raw[, i]
    zo <- tr * dir[i]
    for (sx in levels(sex)) {
      ix <- sex == sx & !is.na(sex)
      # Scheme 1 (quantile/"main"): flag = 1 if oriented raw value exceeds the
      # sex-specific 75th percentile of the 7-9 h reference group.
      ct <- wq(xo[ref & ix], W[ref & ix, i])
      Q[ix, i] <- as.numeric(xo[ix] > ct)
      # Scheme 2 (continuous): oriented, (log-)transformed value standardized
      # to the weighted mean/s.d. of the same sex-specific 7-9 h reference
      # group (weights are all 1 in the UK Biobank), then truncated at +-5 s.d.
      ok <- ref & ix & !is.na(zo) & !is.na(W[, i]) & W[, i] > 0
      ww <- W[ok, i]; mu <- sum(ww * zo[ok]) / sum(ww)
      sg <- sqrt(sum(ww * (zo[ok] - mu)^2) / sum(ww) * sum(ok) / (sum(ok) - 1))
      Z[ix, i] <- pmin(pmax((zo[ix] - mu) / sg, -5), 5)
      CUT[[length(CUT) + 1]] <- data.table(ikey = K[i], sex = sx, p75_oriented = ct, p75_raw = ct * dir[i],
                                           z_mu = mu, z_sd = sg, n_ref = sum(ref & ix & !is.na(xo)))
    }
  }
  # Scheme 3 (clinical thresholds): fixed guideline cut-offs (TH), not
  # estimated from the reference group.
  C <- matrix(NA_real_, n, nrow(TH), dimnames = list(NULL, TH$ikey))
  for (i in seq_len(nrow(TH))) {
    x <- clin_raw[, TH$ikey[i]]; cut <- ifelse(sex == "Male", TH$m[i], TH$f[i])
    C[, i] <- switch(TH$rule[i], gt = as.numeric(x > cut), ge = as.numeric(x >= cut), lt = as.numeric(x < cut))
  }
  # Availability rule: a scheme's score is only reported when at least MINK
  # (= 6) of its indicators were measured for that participant.
  kq <- rowSums(!is.na(Q)); kz <- rowSums(!is.na(Z)); kc <- rowSums(!is.na(C))
  list(scores = list(`1 Quantile (main)`     = ifelse(kq >= MINK, 10 * rowSums(Q, na.rm = TRUE) / kq, NA_real_),
                     `2 Continuous (z)`      = ifelse(kz >= MINK, rowMeans(Z, na.rm = TRUE), NA_real_),
                     `3 Clinical thresholds` = ifelse(kc >= MINK, 10 * rowSums(C, na.rm = TRUE) / kc, NA_real_)),
       Q = Q, Z = Z, C = C, k = kq, cut = rbindlist(CUT))
}

# Single-indicator z-scores, used for the forward/reverse regressions on each
# indicator separately (Methods: "each indicator was standardized to the mean
# and s.d. of its population's analytic sample"). Unlike build3(), this
# standardizes over the whole analytic sample (not sex-specific, not
# restricted to the 7-9 h reference group).
z_single <- function(raw, dir, trans) {
  P <- list(); Zs <- raw
  sk <- function(z) { z <- z[!is.na(z) & is.finite(z)]; mean((z - mean(z))^3) / sd(z)^3 }
  for (i in seq_len(ncol(raw))) {
    x0 <- raw[, i]
    x <- if (trans[i] == "log") ifelse(x0 > 0, log(x0), NA_real_) else x0
    mu <- mean(x, na.rm = TRUE); sg <- sd(x, na.rm = TRUE); z <- (x - mu) / sg
    if (dir[i] < 0) z <- -z
    Zs[, i] <- z
    P[[i]] <- data.table(ikey = colnames(raw)[i], transform = trans[i],
                         direction = ifelse(dir[i] > 0, "higher=worse", "higher=better (reversed)"),
                         n_nonmiss = sum(!is.na(z)), pct_missing = 100 * mean(is.na(z)),
                         skew_raw = sk(x0), skew_after = sk(x), z_mean = mu, z_sd = sg)
  }
  list(Z = Zs, par = rbindlist(P))
}

## ---- UK Biobank -------------------------------------------------------------
# u: the UK Biobank analytic sample. p1160_i0 (Field 1160 hours) is used only
#   to build the 3-level sleep category "tier" used for descriptive/
#   sleep-category comparisons (not the binary exposure).
main <- as.data.table(main)
u <- main[!is.na(long_sleep_category_10H_2cat), c("eid", "long_sleep_category_10H_2cat", IT$var_U, COV_A, "p1160_i0"), with = FALSE]
u[, LS := factor(ifelse(long_sleep_category_10H_2cat == "long_sleep", "long", "normal"), levels = c("normal", "long"))]
u[, Age_2cat := factor(ifelse(Age < 60, "<60", ">=60"), levels = c("<60", ">=60"))]
# Sleep category ("tier"), UK Biobank: raw hours from Field 1160
# (7-9 / 10 / >=11 h).
u[, tier := factor(fcase(p1160_i0 >= 7 & p1160_i0 <= 9, "7-9h", p1160_i0 == 10, "mid", p1160_i0 >= 11, ">=11h"),
                   levels = c("7-9h", "mid", ">=11h"))]
RU <- as.matrix(u[, IT$var_U, with = FALSE]); colnames(RU) <- IT$ikey
zU <- z_single(RU, IT$dir_U, IT$trans_U)
CRU <- RU[, TH$ikey]
BU <- build3(RU, IT$dir_U, IT$trans_U, u$Sex, u$LS == "normal", matrix(1, nrow(RU), ncol(RU)), CRU)
cat(sprintf("[UKB] N=%d long=%d  burden(k>=6)=%d\n", nrow(u), sum(u$LS == "long"), sum(!is.na(BU$scores[[1]]))))

## ---- NHANES ------------------------------------------------------------------
# n: the NHANES analytic sample (pooled across cycles).
n <- as.data.table(n)
n[, LS := factor(ifelse(Long_sleep == 1, "long", "normal"), levels = c("normal", "long"))]
n[, Age_2cat := factor(ifelse(Age < 60, "<60", ">=60"), levels = c("<60", ">=60"))]
# Sleep category ("tier"), NHANES: derived from the continuous Sleep_duration
# field (7-9 / >9 to <11 / >=11 h).
n[, tier := factor(cut(Sleep_duration, c(6.99, 9, 10.99, Inf), labels = c("7-9h", "mid", ">=11h")), levels = c("7-9h", "mid", ">=11h"))]
RN <- as.matrix(n[, IT$var_N, with = FALSE]); colnames(RN) <- IT$ikey
WN <- as.matrix(n[, IT$wt_N, with = FALSE]); colnames(WN) <- IT$ikey
zN <- z_single(RN, IT$dir_N, IT$trans_N)
BN <- build3(RN, IT$dir_N, IT$trans_N, n$Sex, n$LS == "normal", WN, RN[, TH$ikey])
cat(sprintf("[NHANES] N=%d long=%d  burden(k>=6)=%d\n", nrow(n), sum(n$LS == "long"), sum(!is.na(BN$scores[[1]]))))

## ---- Save -------------------------------------------------------------------
saveRDS(list(IT = IT, TH = TH, COV_A = COV_A, COV_B = COV_B, COV_N = COV_N,
             UKB = list(d = u, raw = RU, Zs = zU$Z, zpar = zU$par, B = BU),
             NHANES = list(d = n, raw = RN, W = WN, Zs = zN$Z, zpar = zN$par, B = BN)),
        "subclinical_burden_data.rds")
