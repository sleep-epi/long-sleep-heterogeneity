# Daytime sleepiness and the long-sleep mortality hazard: nested Cox models
# (UK Biobank, all-cause and cardiovascular mortality only).
#
# Implements the Methods sentence: "In the UK Biobank, its [sleepiness's]
# attenuation of the long-sleep hazard for all-cause and cardiovascular
# mortality used the same nested-model approach as the SRI."
#
#   lsA   long sleep (>9h vs. 7-9h), adjusted for the 13 UK Biobank covariates
#         (Age at baseline in place of age at accelerometer wear -- see
#         lib_sleepiness_cox.R for why)
#   lsB   as lsA, additionally adjusted for sleepiness (binary); also reports
#         sleepiness's own HR in this model
#
# Attenuation is summarised as the percentage reduction in the long-sleep log
# HR going from lsA to lsB: 100 * (log HR_A - log HR_B) / log HR_A.
#
# Scope: UK Biobank mortality only (all-cause and cardiovascular); unlike the
# SRI attenuation analysis elsewhere in this repository, there is no
# disease-outcome component. Only the two mortality outcomes are needed,
# already carried by the analysis-ready data set.
#
# Input objects (analysis-ready; not included in this repository):
#   ukb  UK Biobank main analytic sample (data.table) with eid, the binary
#        sleepiness exposure, long sleep LS (numeric 0/1), the 13 covariates
#        and the re-censored mortality columns (new_onset_death_*/
#        cox_time_death_*)
#
# Output: sleepiness_mortality_long.csv        (per outcome x model x term)
#         sleepiness_mortality_attenuation.csv (lsA vs. lsB per outcome)

suppressMessages({ library(data.table); library(survival) })

source("lib_sleepiness_cox.R")

# ---- Population and exposure: sleepiness and long-sleep status non-missing,
#      plus all 13 covariates non-missing -------------------------------------
base <- ukb[!is.na(sleepiness) & !is.na(LS)]
base <- base[complete.cases(base[, ..COVS])]
stopifnot(is.numeric(base$LS), all(base$LS %in% 0:1))
cat(sprintf("Analytic population: %d participants, %d with long sleep; Spearman rho(sleepiness, long sleep) = %.2f\n",
            nrow(base), sum(base$LS), cor(base$sleepiness, base$LS, method = "spearman")))

# ---- Outcomes: all-cause and cardiovascular mortality only -------------------
# event_col/time_col name the pre-computed event-flag + follow-up-time pair
# already carried by the analysis-ready data set (the same re-censored-to-
# 2024-06-30 mortality outcomes used in 03_phenome_wide_disease/ and
# 04_burden_adjustment/) -- no date arithmetic is needed here, see
# surv_data_precomputed() in lib_sleepiness_cox.R.
outcomes <- data.table(
  event_col = c("new_onset_death_Any_Cause", "new_onset_death_cardiovascular_disease_any"),
  time_col  = c("cox_time_death_Any_Cause", "cox_time_death_cardiovascular_disease_any"),
  outcome   = c("All-cause death", "Cardiovascular death"))

KEEP <- c("eid", "LS", "sleepiness", COVS)
MODELS <- list(
  lsA = list(rhs = "LS",                  terms = "LS"),
  lsB = list(rhs = c("LS", "sleepiness"), terms = c("LS", "sleepiness")))

long <- rbindlist(lapply(seq_len(nrow(outcomes)), function(i) {
  o <- outcomes[i]
  rbindlist(lapply(names(MODELS), function(m) {
    M <- MODELS[[m]]
    d <- surv_data_precomputed(base, o$event_col, o$time_col, KEEP)
    r <- cox_hr(d, M$rhs, COVS, M$terms)
    if (is.null(r)) return(NULL)
    cbind(o[, .(outcome)], analysis = m, r, ls_events = d[LS == 1, sum(event)])
  }))
}))
fwrite(long, "sleepiness_mortality_long.csv", bom = TRUE)

# ---- Attenuation of the long-sleep HR after adjusting for sleepiness --------
att <- merge(long[analysis == "lsA", .(outcome, hrA = hr, loA = lo, hiA = hi, ls_events)],
             long[analysis == "lsB" & term == "LS", .(outcome, hrB = hr, loB = lo, hiB = hi)], by = "outcome")
att[, pct_atten := 100 * (log(hrA) - log(hrB)) / log(hrA)]
fwrite(att, "sleepiness_mortality_attenuation.csv", bom = TRUE)

# ---- Print -------------------------------------------------------------------
cat("\n== lsA/lsB: long sleep (and sleepiness, in lsB) for mortality ==\n")
print(long[, .(outcome, analysis, term, hr = round(hr, 3), lo = round(lo, 3), hi = round(hi, 3),
               p = signif(p, 2), events)])
cat("\n== Attenuation of the long-sleep HR after adjusting for sleepiness (%) ==\n")
print(att[, .(outcome, hrA = round(hrA, 2), hrB = round(hrB, 2), pct_atten = round(pct_atten, 1), ls_events)])
