# =============================================================================
# Sex- and age-stratified Cox models and LS x modifier interaction tests, for
# the 278 FDR-significant outcomes
#
# Implements the "Sex and age" paragraph of the Methods subsection
# "Statistical analysis":
#
#   "Sex and age. The 278 models were repeated within sex and within age
#   groups, omitting the stratifying variable, and multiplicative
#   interactions were tested by Wald test with FDR correction across the 278
#   outcomes for each modifier."
#
# As in phewas_cox_and_lag.R, each outcome's own baseline-prevalent cases are
# excluded from its risk set before fitting (Methods, "Incident disease and
# mortality": "For each outcome, participants with a diagnosis before
# baseline were excluded"), independently per outcome.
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
#   sex_age_stratified.csv: one row per outcome: N/events/HR/CI/P
#     within females, males, age <60 and age >=60 (each omitting the
#     stratifying covariate and with BH-FDR across the 278 outcomes computed
#     separately within each stratum), plus the LS x Sex and LS x Age_group
#     interaction beta/P (BH-FDR across the 278 outcomes, separately for each
#     modifier).
# =============================================================================

invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))
source("ch3_lib.R")

NC <- 10

base <- B$base; COV <- B$COV
P5 <- as.data.table(P554)[FDR_main < 0.05]
cat(sprintf("%d outcomes at FDR < 0.05 in the main phenome-wide analysis\n", nrow(P5)))

one <- function(dn, o) {
  d <- outcome_data(base, o, dn)
  d <- d[time > 0]
  d <- d[prev != 1]   # exclude this outcome's own baseline-prevalent cases
  cs <- setdiff(COV, "Sex"); ca <- setdiff(COV, "Age")
  f <- fit_ls(d[Sex == "Female"], cs)
  m <- fit_ls(d[Sex == "Male"], cs)
  y <- fit_ls(d[Age_group == "<60"], ca)
  od <- fit_ls(d[Age_group == ">=60"], ca)
  ps <- p_int(d, cs, "Sex"); pa <- p_int(d, ca, "Age_group")
  data.table(disease_name = dn,
    Female_N = f$n, Female_Event = f$events, Female_HR = f$HR, Female_lo = f$lo, Female_hi = f$hi, Female_P = f$P,
    Male_N = m$n, Male_Event = m$events, Male_HR = m$HR, Male_lo = m$lo, Male_hi = m$hi, Male_P = m$P,
    P_int_sex = ps[["P_int"]], beta_int_sex = ps[["beta_int"]],
    Young_N = y$n, Young_Event = y$events, Young_HR = y$HR, Young_lo = y$lo, Young_hi = y$hi, Young_P = y$P,
    Old_N = od$n, Old_Event = od$events, Old_HR = od$HR, Old_lo = od$lo, Old_hi = od$hi, Old_P = od$P,
    P_int_age = pa[["P_int"]], beta_int_age = pa[["beta_int"]])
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
st <- rbindlist(RES)
for (k in c("Female", "Male", "Young", "Old")) st[, paste0(k, "_FDR_P") := p.adjust(get(paste0(k, "_P")), "BH")]
st[, `:=`(P_int_sex_FDR = p.adjust(P_int_sex, "BH"), P_int_age_FDR = p.adjust(P_int_age, "BH"))]
fwrite(st, "sex_age_stratified.csv")
cat("done\n")
