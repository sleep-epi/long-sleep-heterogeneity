# =============================================================================
# Follow-up-window and landmark Cox models, for the 278 FDR-significant
# outcomes
#
# Implements the "Follow-up windows" and "Landmark analysis" paragraphs of
# the Methods subsection "Statistical analysis" (disease side only; the
# mortality-by-window analysis is in mortality_by_window.R):
#
#   "Follow-up windows. Follow-up was divided into 0-2, 2-5, 5-10 and >10
#   years, and Cox models were fitted within each window with left
#   truncation. A window was not estimated with fewer than five events or
#   three events among long sleepers, and an outcome was not analysed with
#   fewer than 10 events in all or five among long sleepers. Early and late
#   estimates were compared by paired Wilcoxon signed-rank test, and the
#   trend across windows by inverse-variance-weighted regression of the log
#   HR on window midpoint (1, 3.5, 7.5 and 12 years).
#   A sensitivity analysis restricted to the 51 outcomes with more than 50
#   events among long sleepers in every window gave the same pattern of
#   declining HRs across windows."
#
#   "Landmark analysis. Each of the 278 outcomes was refitted with follow-up
#   starting at landmarks 0 to 10 years after baseline, excluding
#   participants with the outcome or censored before the landmark; the trend
#   was tested by inverse-variance-weighted regression of the log HR on
#   landmark year; 268 outcomes were estimable at all 11 landmarks."
#
# This script produces the per-window and per-landmark HR/CI/P/trend values
# that those two paragraphs describe, and,
# in its last section, the paired Wilcoxon comparison of early and late
# windows and the sensitivity restriction to the 51 outcomes with more than
# 50 events among long sleepers in every window.
#
# As in phewas_cox_and_lag.R, each outcome's own baseline-prevalent cases are
# excluded from its risk set before fitting, independently per outcome
# (Methods, "Incident disease and mortality").
#
# Input objects (analysis-ready; not included in this repository):
#   B               list with base (the UK Biobank base cohort with
#                   covariates and follow-up) and COV (the 13 covariate
#                   names), as in phewas_cox_and_lag.R
#   outcome_blocks  named list of per-block outcome-extract tables, as in
#                   phewas_cox_and_lag.R
#   P554            phenome-wide results, output of phewas_cox_and_lag.R
#                   (phewas_554.csv); subset to FDR_main < 0.05, the 278
#                   outcomes
#
# Output:
#   followup_windows.csv: one row per outcome x window (4 windows):
#     N/events/HR/CI/P within the window (left-truncated Cox, or NA if the
#     window's minimum-event rule is not met), plus p_trend (per outcome,
#     1/SE^2-weighted regression of log HR on window midpoint, when >=3
#     windows are estimable).
#   landmark.csv: one row per outcome x landmark year (0-10):
#     N/events/HR/CI/P from follow-up restarted at that landmark, the percent
#     reduction in excess hazard relative to landmark 0, and p_trend_landmark
#     (1/SE^2-weighted regression of log HR on landmark year, when >=3
#     landmarks after year 0 are estimable).
#   followup_windows_early_late.csv: for the outcomes estimable in all four
#     windows and for the 51-outcome restriction, the median HR per window,
#     the number with a lower HR in the last than in the first window, and
#     the paired Wilcoxon signed-rank P (0-2 y versus >10 y).
# =============================================================================

invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))
source("ch3_lib.R")

NC <- 10

base <- B$base; COV <- B$COV
P5 <- as.data.table(P554)[FDR_main < 0.05]
cat(sprintf("%d outcomes at FDR < 0.05 in the main phenome-wide analysis\n", nrow(P5)))

CUT <- c(2, 5, 10); WL <- c("0-2y", "2-5y", "5-10y", ">10y"); MID <- c(1, 3.5, 7.5, 12)

one <- function(dn, o) {
  d <- outcome_data(base, o, dn)
  d <- d[time > 0]
  d <- d[prev != 1]   # exclude this outcome's own baseline-prevalent cases

  # An outcome is only analysed here if it clears the Methods minimum
  # overall: >=10 events in all, >=5 among long sleepers.
  ok <- sum(d$event) >= 10 && sum(d$event[d$LS == "long"]) >= 5
  win <- NULL; lmk <- NULL
  if (ok) {
    ## ---- Four follow-up windows, left-truncated Cox within each ----------
    s <- as.data.table(survSplit(Surv(time, event) ~ ., data = as.data.frame(d[, c("LS", COV, "time", "event"), with = FALSE]),
                                 cut = CUT, episode = "w"))
    win <- rbindlist(lapply(1:4, function(k) {
      dw <- s[w == k]
      r <- list(n = nrow(dw), events = sum(dw$event), n_long = sum(dw$LS == "long"), events_long = sum(dw$event[dw$LS == "long"]),
                HR = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_)
      # Window-level minimum: >=5 events in the window, >=3 among long sleepers.
      if (r$events >= 5 && r$events_long >= 3) { q <- fit_ls(dw, COV, tvar = "time", start = "tstart"); r[c("HR", "lo", "hi", "P")] <- q[c("HR", "lo", "hi", "P")] }
      data.table(disease_name = dn, time_window = WL[k], mid = MID[k], n_total = r$n, n_events = r$events, n_exposed = r$n_long,
                 n_exposed_events = r$events_long, HR = r$HR, lower_CI = r$lo, upper_CI = r$hi, p_value = r$P)
    }))
    v <- win[!is.na(HR)]
    win[, p_trend := if (nrow(v) >= 3) { se <- (log(v$upper_CI) - log(v$lower_CI)) / (2 * 1.96)
      summary(lm(log(v$HR) ~ v$mid, weights = 1 / se^2))$coefficients[2, 4] } else NA_real_]

    ## ---- Landmark analysis, years 0-10 ------------------------------------
    lmk <- rbindlist(lapply(0:10, function(t) {
      dl <- if (t == 0) copy(d) else d[time > t]; dl[, time_lm := time - t]
      r <- list(n = nrow(dl), events = sum(dl$event), n_long = sum(dl$LS == "long"), events_long = sum(dl$event[dl$LS == "long"]),
                HR = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_)
      if (r$events >= 5 && r$events_long >= 3) { q <- fit_ls(dl, COV, tvar = "time_lm"); r[c("HR", "lo", "hi", "P")] <- q[c("HR", "lo", "hi", "P")] }
      data.table(disease_name = dn, landmark_year = t, n_total = r$n, n_events = r$events, n_exposed = r$n_long,
                 n_exposed_events = r$events_long, HR = r$HR, lower_CI = r$lo, upper_CI = r$hi, p_value = r$P)
    }))
    h0 <- lmk[landmark_year == 0, HR]
    # Percent reduction in the excess hazard (HR - 1) at the landmark, relative to landmark 0.
    lmk[, excess_risk_reduction_pct := fifelse(is.na(HR) | is.na(h0) | abs(h0 - 1) < 0.001, NA_real_, round((1 - (HR - 1) / (h0 - 1)) * 100, 1))]
    v <- lmk[!is.na(HR) & landmark_year > 0]
    lmk[, p_trend_landmark := if (nrow(v) >= 3) { se <- (log(v$upper_CI) - log(v$lower_CI)) / (2 * 1.96)
      summary(lm(log(v$HR) ~ v$landmark_year, weights = 1 / se^2))$coefficients[2, 4] } else NA_real_]
  }
  list(win = win, lmk = lmk)
}

RES <- list()
t0 <- Sys.time()
for (f in unique(P5$file)) {
  o <- outcome_blocks[[f]]
  dns <- P5[file == f, disease_name]
  r <- mclapply(dns, one, o = o, mc.cores = NC)
  bad <- vapply(r, inherits, logical(1), "try-error"); if (any(bad)) stop(r[[which(bad)[1]]])
  RES <- c(RES, r)
  cat(sprintf("[%5.1f min] %-38s %d outcomes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), f, length(dns)))
}
WIN_RES <- rbindlist(lapply(RES, `[[`, "win"))
fwrite(WIN_RES, "followup_windows.csv")
fwrite(rbindlist(lapply(RES, `[[`, "lmk")), "landmark.csv")

## ---- Early versus late windows, and the >50-event restriction --------------
# Outcomes estimable in all four windows: median HR per window, the number
# with a lower HR in the last (>10 y) than in the first (0-2 y) window, and a
# paired Wilcoxon signed-rank test of those two HRs. The same summary is
# repeated for the sensitivity restriction to outcomes with more than 50
# events among long sleepers in every window (51 outcomes).
HW <- dcast(WIN_RES, disease_name ~ time_window, value.var = "HR")
early_late <- function(ids, set) {
  h <- HW[disease_name %in% ids]
  data.table(outcome_set = set, n_outcomes = nrow(h),
             median_HR_0_2y = median(h[["0-2y"]]), median_HR_2_5y = median(h[["2-5y"]]),
             median_HR_5_10y = median(h[["5-10y"]]), median_HR_gt10y = median(h[[">10y"]]),
             n_lower_last = sum(h[[">10y"]] < h[["0-2y"]]),
             P_wilcoxon = wilcox.test(h[["0-2y"]], h[[">10y"]], paired = TRUE)$p.value)
}
all4 <- HW[complete.cases(HW[, WL, with = FALSE]), disease_name]
gt50 <- WIN_RES[, .(keep = all(n_exposed_events > 50)), by = disease_name][keep == TRUE, disease_name]
EL <- rbind(early_late(all4, "Estimable in all four windows"),
            early_late(gt50, ">50 events among long sleepers in every window"))
fwrite(EL, "followup_windows_early_late.csv")
print(EL)
cat("done\n")
