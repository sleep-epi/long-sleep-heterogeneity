# =============================================================================
# Phenome-wide Cox regression across the 554 outcomes, and the 2-year-lagged
# sensitivity analysis
#
# Implements the "Phenome-wide analysis" and "Lagged analysis" paragraphs of
# the Methods subsection "Statistical analysis":
#
#   "Phenome-wide analysis. For each of the 554 outcomes, a Cox model with
#   self-reported long sleep as a binary exposure and the 13 covariates was
#   fitted, with Wald confidence intervals and FDR correction across the 554
#   models. The 278 outcomes at FDR < 0.05 were carried into the following
#   analyses."
#
#   "Lagged analysis. All 554 outcomes were refitted after excluding
#   participants whose outcome occurred in the first 2 years. Agreement with
#   the main analysis was summarized by the Pearson correlation of log HRs
#   across the 278 outcomes and the Spearman correlation across all 554, both
#   of which were high."
#
# For every outcome, participants with a diagnosis before baseline are
# excluded from that outcome's risk set before fitting (per "Incident disease
# and mortality": "For each outcome, participants with a diagnosis before
# baseline were excluded"), applied independently outcome by outcome against
# a cohort-wide base table that is never itself filtered -- excluding
# participants prevalent for outcome A does not affect the risk set used for
# outcome B.
#
# Input objects (analysis-ready; not included in this repository):
#   B               list with base (the UK Biobank base cohort with LS, the
#                   13 covariates and follow-up, one row per participant) and
#                   COV (the 13 covariate names)
#   L               the 554-outcome list (disease_name and file, the outcome
#                   block holding it)
#   outcome_blocks  named list of per-block outcome-extract tables, one per
#                   value of L$file, with each outcome's baseline, incident,
#                   2-year and follow-up-time columns (see outcome_data() in
#                   ch3_lib.R)
#
# Output:
#   phewas_554.csv: one row per outcome: case counts, main-analysis
#     HR/CI/P and FDR (BH across 554), 2-year-lag HR/CI/P and FDR (BH across
#     554, independently of the main analysis).
#   Consumed by sex_age_stratified.R and followup_windows_and_landmark.R
#   (which both subset to FDR_main < 0.05) in this folder.
# =============================================================================

invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))
source("ch3_lib.R")

NC <- 6

base <- B$base; COV <- B$COV
L <- as.data.table(L)
t0 <- Sys.time()

res <- list()
for (f in unique(L$file)) {
  o <- outcome_blocks[[f]]
  dns <- L[file == f, disease_name]
  r <- mclapply(dns, function(dn) {
    d <- outcome_data(base, o, dn)
    cnt <- data.table(disease_name = dn, N = nrow(d), prevalent = sum(d$prev == 1), incident = sum(d$event == 1),
                      incident_excl_prev = sum(d$event == 1 & d$prev != 1))
    # Exclude this outcome's own baseline-prevalent cases before fitting.
    dm <- d[prev != 1]
    a <- fit_ls(dm, COV)                 # main analysis
    b <- fit_ls(dm[y2 != 1], COV)        # lagged: additionally exclude incident cases in the first 2 years
    cbind(cnt, setnames(as.data.table(a), paste0(names(a), "_main")), setnames(as.data.table(b), paste0(names(b), "_lag2")))
  }, mc.cores = NC)
  bad <- vapply(r, inherits, logical(1), "try-error"); if (any(bad)) stop(r[[which(bad)[1]]])
  res[[f]] <- rbindlist(r)
  cat(sprintf("[%5.1f min] %-38s %d outcomes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), f, length(dns)))
}
R <- merge(L, rbindlist(res), by = "disease_name", sort = FALSE)
R[, `:=`(FDR_main = p.adjust(P_main, "BH"), FDR_lag2 = p.adjust(P_lag2, "BH"))]
fwrite(R, "phewas_554.csv")
cat(sprintf("FDR<0.05: main analysis %d outcomes; still significant after the lag %d (same direction %d)\n",
            sum(R$FDR_main < .05), sum(R$FDR_main < .05 & R$FDR_lag2 < .05),
            sum(R$FDR_main < .05 & R$FDR_lag2 < .05 & sign(log(R$HR_main)) == sign(log(R$HR_lag2)))))
