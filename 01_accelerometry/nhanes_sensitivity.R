# =============================================================================
# NHANES sensitivity analyses for the subjective (self-reported) long-sleep
# associations
#
# Re-estimates the NHANES main results under four alternative analytic
# choices, alongside the main analysis as a check. Outcomes: the 10
# subclinical indicators' forward beta (per s.d.), the burden-index beta
# (per s.d. and in points), and all-cause/cardiovascular mortality HRs for
# self-reported long sleep. Variants:
#
#   Main  all seven NHANES cycles (2005-2006 to 2017-March 2020), long sleep
#         defined as self-reported duration > 9 h (as in the rest of the
#         paper)
#   A     restricted to the six cycles from 2007-2008 onward (the physical-
#         activity questionnaire changed after the 2005-2006 cycle; see
#         Methods)
#   B     long sleep redefined as >= 10 h (participants with 9 < duration <
#         10 h are excluded from both groups; these are the 9.5 h responses
#         available from the 2015-2016 cycle onward)
#   C0/C1 restricted to the four cycles with a snoring item (2005-2006,
#         2007-2008, 2015-2016, 2017-March 2020): C0 without, C1 with,
#         adjustment for snoring frequency (NHANES SLQ030: 0-1 = never/rarely,
#         <= 2 nights/week; 2-3 = >= 3 nights/week; 7/9 = unknown, kept as its
#         own category rather than excluded)
#
# All five variants use the same 10-covariate adjustment set and the same
# survey design (svyglm / svycoxph on the full seven-cycle design, with each
# variant a subset() of that design so the variance accounts for the
# subsetting correctly); only the subset mask, the long-sleep definition, or
# the covariate set differs.
#
# Input objects (analysis-ready; not included in this repository):
#   X    output of 02_subclinical_burden/build_indicators_and_burden_index.R
#        (indicator metadata, NHANES covariate set, NHANES single-indicator
#        z-scores and burden-index scores); its NHANES data carry the
#        Snoring factor used by variant C1 (coded as described above)
#   nd   NHANES analytic sample (the same object used elsewhere in this
#        folder), with follow-up and death indicators
#
# Output:
#   nhanes_sensitivity.csv: one row per variant x outcome, with the
#     estimate (beta per s.d. for indicators/burden index, HR for mortality),
#     95% CI, P and FDR (within variant x measure type)
# =============================================================================

suppressMessages({ library(data.table); library(survey); library(survival) })
options(survey.lonely.psu = "adjust")
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

IT <- X$IT; COV_N <- X$COV_N
n <- as.data.frame(X$NHANES$d)
for (k in IT$ikey) n[[paste0("Z_", k)]] <- X$NHANES$Zs[, k]
n$B <- X$NHANES$B$scores[["1 Quantile (main)"]]   # burden index, main (quantile/flag) scoring scheme

## ---- snoring item (SLQ030) --------------------------------------------------
stopifnot("Snoring" %in% names(n))
SNORING_CYCLES <- c("2005-2006", "2007-2008", "2015-2016", "2017-March 2020")

## ---- alternative long-sleep threshold (variant B) --------------------------
n$LS10    <- factor(ifelse(n$Sleep_duration >= 10, "long", "normal"), levels = c("normal", "long"))
n$excl10  <- n$Sleep_duration > 9 & n$Sleep_duration < 10   # 9 < duration < 10 h: excluded from variant B

VARIANTS <- list(
  list(key = "Main", label = "Main analysis: seven cycles, >9 h",
       mask = function(D) rep(TRUE, nrow(D)), long_sleep_var = "LS", extra_covariates = character(0)),
  list(key = "A", label = "A. 2007-2020 cycles only",
       mask = function(D) D$cycle != "2005-2006", long_sleep_var = "LS", extra_covariates = character(0)),
  list(key = "B", label = "B. Long sleep >=10 h",
       mask = function(D) !D$excl10, long_sleep_var = "LS10", extra_covariates = character(0)),
  list(key = "C0", label = "C0. Four snoring cycles, without snoring",
       mask = function(D) D$cycle %in% SNORING_CYCLES, long_sleep_var = "LS", extra_covariates = character(0)),
  list(key = "C1", label = "C1. Four snoring cycles, adjusted for snoring",
       mask = function(D) D$cycle %in% SNORING_CYCLES, long_sleep_var = "LS", extra_covariates = "Snoring"))

pick_variable_covariates <- function(D, vs) vs[vapply(vs, function(v) length(unique(na.omit(D[[v]]))) >= 2, logical(1))]

fit_linear <- function(y, w, variant, outcome_label, sd_scale = FALSE) {
  D <- data.frame(y = y, wt = w, psu = n$SDMVPSU, str = n$SDMVSTRA,
                  n[, c(COV_N, "LS", "LS10", "cycle", "excl10", "Snoring")])
  D <- D[!is.na(D$y) & !is.na(D$wt) & D$wt > 0 & !is.na(D$psu) & complete.cases(D[, COV_N]), ]
  design <- svydesign(ids = ~psu, strata = ~str, weights = ~wt, data = D, nest = TRUE)
  mask <- variant$mask(D); mask[is.na(mask)] <- FALSE; Ds <- D[mask, ]
  if (nrow(Ds) < 200) return(NULL)   # measure not collected in this variant's cycles (e.g. DSST: 2011-2014 only)
  sub <- if (all(mask)) design else subset(design, mask)
  uc <- c(pick_variable_covariates(Ds, COV_N), variant$extra_covariates)
  fit <- svyglm(as.formula(paste("y ~", variant$long_sleep_var, "+", paste(uc, collapse = " + "))), design = sub)
  s <- summary(fit)$coefficients[paste0(variant$long_sleep_var, "long"), ]
  sd_y <- if (sd_scale) sd(Ds$y) else 1
  data.table(variant = variant$key, variant_label = variant$label, outcome = outcome_label,
             measure = if (sd_scale) "beta per s.d. of burden" else "beta (indicator s.d.)",
             N = nrow(Ds), n_long = sum(Ds[[variant$long_sleep_var]] == "long"),
             est = s[1] / sd_y, lo = (s[1] - 1.96 * s[2]) / sd_y, hi = (s[1] + 1.96 * s[2]) / sd_y, P = s[4],
             est_points = if (sd_scale) s[1] else NA_real_, SD_y = if (sd_scale) sd_y else NA_real_)
}

nd <- merge(as.data.frame(nd), n[, c("SEQN", "Snoring", "LS10", "excl10")], by = "SEQN", all.x = TRUE)
nd$LS <- factor(ifelse(nd$Long_sleep == 1, "long", "normal"), levels = c("normal", "long"))

fit_cox <- function(event_var, variant, outcome_label) {
  D <- data.frame(t = nd$FollowupMonths / 12, e = nd[[event_var]], w = nd$analysis_weight,
                  psu = nd$SDMVPSU, str = nd$SDMVSTRA,
                  nd[, c(COV_N, "LS", "LS10", "cycle", "excl10", "Snoring")])
  D <- D[complete.cases(D[, c("t", "e", "w", "psu", "str", COV_N, "LS")]) & D$t > 0 & D$w > 0, ]
  design <- svydesign(ids = ~psu, strata = ~str, weights = ~w, data = D, nest = TRUE)
  mask <- variant$mask(D); mask[is.na(mask)] <- FALSE
  sub <- if (all(mask)) design else subset(design, mask); Ds <- D[mask, ]
  uc <- c(pick_variable_covariates(Ds, COV_N), variant$extra_covariates)
  fit <- svycoxph(as.formula(paste("Surv(t, e) ~", variant$long_sleep_var, "+", paste(uc, collapse = " + "))), design = sub)
  S <- summary(fit)$coefficients; s <- S[paste0(variant$long_sleep_var, "long"), ]
  se <- sqrt(diag(vcov(fit)))[[paste0(variant$long_sleep_var, "long")]]; p <- s[ncol(S)]
  data.table(variant = variant$key, variant_label = variant$label, outcome = outcome_label, measure = "HR",
             N = nrow(Ds), n_long = sum(Ds[[variant$long_sleep_var]] == "long"),
             events = sum(Ds$e), events_long = sum(Ds$e[Ds[[variant$long_sleep_var]] == "long"]),
             est = exp(s[1]), lo = exp(s[1] - 1.96 * se), hi = exp(s[1] + 1.96 * se), P = p)
}

R <- rbindlist(lapply(VARIANTS, function(v) {
  cat("variant", v$key, "\n")
  rbind(
    rbindlist(lapply(seq_len(nrow(IT)), function(i) {
      y <- n[[paste0("Z_", IT$ikey[i])]]
      if (v$key %in% c("C0", "C1") && IT$ikey[i] == "FEV1") return(NULL)   # of the four snoring cycles, only 2007-2008 measured FEV1 -- too few PSUs alone
      fit_linear(y, n[[IT$wt_N[i]]], v, IT$ikey[i])
    })),
    fit_linear(n$B, n$analysis_weight, v, "Burden index", sd_scale = TRUE),
    fit_cox("AllCauseDeath", v, "All-cause mortality"),
    fit_cox("BroadCVDDeath", v, "Cardiovascular mortality"),
    fill = TRUE)
}), fill = TRUE)
R[, FDR := p.adjust(P, "BH"), by = .(variant, measure)]
fwrite(R, "nhanes_sensitivity.csv")

print(R[, .(variant, outcome, N, n_long, est = round(est, 3), lo = round(lo, 3), hi = round(hi, 3), P = signif(P, 2))])
print(table(n$Snoring[n$cycle %in% SNORING_CYCLES], n$LS[n$cycle %in% SNORING_CYCLES]))
