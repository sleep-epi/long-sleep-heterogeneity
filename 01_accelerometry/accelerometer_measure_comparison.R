# =============================================================================
# Accelerometer-derived sleep measures: group comparison and the burden-index
# regression
#
# Implements the Methods subsection "Accelerometry" (data processing is
# summarized there; this script covers everything downstream of a harmonized
# person-level measures file) and the "Accelerometry." paragraph of
# "Statistical analysis":
#
#   "Long sleepers were compared with the 7-9 h group by the standardized mean
#   difference, SMD = (x_>9h - x_7-9h) / sqrt((s^2_>9h + s^2_7-9h)/2), with a
#   Welch t-test in the UK Biobank and, in NHANES, survey-weighted means and
#   variances and a design-based test, and FDR correction across the 18
#   measures within population. A measure was
#   considered replicated if it reached FDR < 0.05 in both populations in the
#   same direction with |SMD| >= 0.10 in each (10 of 18)."
#
#   "The burden index was regressed on each of eight accelerometer measures,
#   per s.d. higher value, among participants reporting 7-9 h or more than
#   9 h."
#
# Also covers the per-group descriptive summary that the "18 measures" and
# the recovery-ratio analysis (recovery_bootstrap.R) are built from, and the
# "comparisons across reported sleep groups included participants reporting
# less than 7 h" sentence of the "Accelerometry" data-processing paragraph
# (the <7 h group is carried through the group summary and the SMD table;
# its contrast with the 7-9 h group is FDR-corrected across the same 18
# measures within population, and the >9 h
# long-sleep contrast is the one reported in the main text).
#
# Note: the harmonized file carries 25 accelerometer measures; 7 (the
# architecture, timing and nocturnal-movement domains, plus the self-report-
# minus-accelerometer discrepancy measure) are excluded from the reported
# 18-measure set. FDR is therefore computed twice: once across all 25 (used
# only for the full source-data table) and once restricted to the reported
# 18 (the number Methods reports).
#
# Input objects (analysis-ready; not included in this repository):
#   H    harmonized accelerometer measures, UK Biobank and NHANES
#        (person-level, GGIR-derived, one row per participant; carries
#        participant_id, cohort and grp, the reported-duration group)
#   DIC  accelerometer measure dictionary (metric_key, metric_label,
#        domain), provided in data/objective_sleep_metric_dictionary.csv
#   DM   NHANES demographic and examination-weight data (SEQN, WTMEC2YR,
#        PSU, strata)
#   S    subclinical burden-index scores, both cohorts, output of
#        02_subclinical_burden/build_indicators_and_burden_index.R (scheme
#        "1 Quantile (main)")
#   UU   UK Biobank analytic sample (eid and the 13 covariates)
#   ND   NHANES analytic sample (SEQN and the 10 covariates)
#
# Output:
#   group_summary.csv        descriptive group means/SD/median/IQR per metric
#   smd_vs_7_9h.csv          SMD with its 95% CI (large-sample in the UK
#                             Biobank, design-based in NHANES), Welch/design-
#                             based test, FDR (25 measures, both contrasts;
#                             the intermediate table)
#   smd_18_measures.csv      the same table restricted to the 18 reported
#                             measures, both contrasts, with FDR recomputed
#                             across those 18 within cohort and contrast
#   replicated_measures.csv  cross-cohort replication flag on the 18 measures
#   accel_vs_burden.csv      burden-index-per-SD regression on 8 accelerometer
#                             measures
# =============================================================================

suppressMessages({ library(dplyr); library(tidyr); library(survey) })
options(survey.lonely.psu = "adjust")
invisible(Sys.setlocale("LC_ALL", "en_US.UTF-8"))

MET <- DIC$metric_key                                   # 25 accelerometer measures

## NHANES complex-sample weight. GGIR and the harmonized file carry no survey
## weight, so it is attached here by SEQN from the demographic file.
## Accelerometer wear covers only the 2011-2012 and 2013-2014 NHANES cycles,
## so the combined weight is the two-cycle MEC weight, WTMEC2YR x 2/4 (not
## the seven-cycle formula used for the subjective-report analyses elsewhere in
## this repository). The UK Biobank is a volunteer cohort with no
## sampling weight, so UK Biobank analyses below are unweighted.
WT <- DM %>% transmute(participant_id = as.character(SEQN),
                       w = WTMEC2YR * 2 / 4, psu = PSU, strata = strata) %>%
  filter(!is.na(w), w > 0)

## ---- reported-duration groups ----------------------------------------------
## grp: "<7 h", "7-9 h" (reference), ">9 h" (long sleep). The < 7 h group is
## retained for the group-descriptive table and the recovery-ratio analysis,
## per Methods ("Comparisons across reported sleep groups included
## participants reporting less than 7 h; analyses involving the burden index
## did not").
H <- H %>%
  filter(!is.na(grp)) %>%
  mutate(participant_id = as.character(participant_id)) %>%
  left_join(WT, by = "participant_id")
cat("[sample sizes by reported-duration group]\n")
print(as.data.frame(H %>% count(cohort, grp) %>%
                      pivot_wider(names_from = grp, values_from = n)), row.names = FALSE)

smd2 <- function(a, b) {
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  if (length(a) < 2 || length(b) < 2) return(NA_real_)
  s <- sqrt((var(a) + var(b)) / 2)
  if (!is.finite(s) || s == 0) return(NA_real_)
  (mean(a) - mean(b)) / s
}
welch_p <- function(a, b) {
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  if (length(a) < 2 || length(b) < 2) return(NA_real_)
  tryCatch(t.test(a, b)$p.value, error = function(e) NA_real_)
}

## ---- A. group descriptive summary ------------------------------------------
## Unweighted mean/SD/median/IQR per metric x group x cohort; for NHANES the
## MEC-weighted mean (svyby) is reported alongside and is the value used
## downstream (recovery ratios, Methods-reported group means). The UK Biobank
## has no survey weight, so its unweighted mean is the value used.
gs_unw <- H %>% select(cohort, grp, all_of(MET)) %>%
  pivot_longer(all_of(MET), names_to = "metric_key", values_to = "v") %>%
  filter(is.finite(v)) %>% group_by(cohort, grp, metric_key) %>%
  summarise(n = n(), mean_unweighted = mean(v), sd = sd(v), median = median(v),
            q25 = quantile(v, .25), q75 = quantile(v, .75), .groups = "drop")
NH_design <- H %>% filter(grepl("NHANES", cohort), !is.na(w), w > 0, !is.na(psu))
des <- svydesign(ids = ~psu, strata = ~strata, weights = ~w, data = NH_design, nest = TRUE)
gs_wtd <- bind_rows(lapply(MET, function(m) {
  r <- tryCatch(as.data.frame(svyby(as.formula(paste0("~`", m, "`")), ~grp, des, svymean, na.rm = TRUE)),
                error = function(e) NULL)
  if (is.null(r)) return(NULL)
  tibble(cohort = "NHANES", grp = as.character(r$grp), metric_key = m,
         mean_weighted = r[[2]], se_weighted = r[[3]])
}))
GS <- gs_unw %>% mutate(grp = as.character(grp)) %>%
  left_join(gs_wtd, by = c("cohort", "grp", "metric_key")) %>%
  mutate(weighted = grepl("NHANES", cohort) & !is.na(mean_weighted),
         mean = ifelse(weighted, mean_weighted, mean_unweighted)) %>%
  left_join(DIC, by = "metric_key")
write.csv(GS, "group_summary.csv", row.names = FALSE)

## ---- B. SMD vs the 7-9 h reference group -----------------------------------
## UK Biobank: unweighted means and variances, Welch t-test, and the
## large-sample standard error of the SMD,
## sqrt((n1 + n2) / (n1 * n2) + SMD^2 / (2 * (n1 + n2))).
## NHANES: survey-weighted means and variances. The mean difference, its
## standard error and Wald P come from svyglm on the complex-sample design;
## the 95% CI of the SMD is the CI of the mean difference (t distribution,
## design degrees of freedom) divided by the weighted pooled s.d., so it
## excludes zero exactly when P < 0.05.
CT <- bind_rows(lapply(unique(as.character(H$cohort)), function(co) {
  d <- H[H$cohort == co, ]; ref <- d[d$grp == "7-9 h", ]
  weighted_cohort <- grepl("NHANES", co)
  bind_rows(lapply(c("<7 h", ">9 h"), function(g) {
    case <- d[d$grp == g, ]
    bind_rows(lapply(MET, function(m) {
      x <- case[[m]]; y <- ref[[m]]
      if (weighted_cohort) {
        dd <- d[d$grp %in% c("7-9 h", g) & is.finite(d[[m]]) & !is.na(d$w) & d$w > 0 & !is.na(d$psu), ]
        dd$.y <- dd[[m]]; dd$.g <- factor(dd$grp, levels = c("7-9 h", g))
        de <- tryCatch(svydesign(ids = ~psu, strata = ~strata, weights = ~w, data = dd, nest = TRUE),
                       error = function(e) NULL)
        f  <- if (is.null(de)) NULL else tryCatch(svyglm(.y ~ .g, design = de), error = function(e) NULL)
        mean_case <- tryCatch(as.numeric(svymean(~.y, subset(de, .g == g), na.rm = TRUE)), error = function(e) NA_real_)
        mean_ref  <- tryCatch(as.numeric(svymean(~.y, subset(de, .g == "7-9 h"), na.rm = TRUE)), error = function(e) NA_real_)
        if (is.null(f)) {
          mean_diff <- NA_real_; p_value <- NA_real_; smd <- NA_real_; smd_se <- NA_real_; smd_lo <- NA_real_; smd_hi <- NA_real_
        } else {
          sf <- summary(f); cf <- sf$coefficients; rn <- grep("^\\.g", rownames(cf), value = TRUE)[1]
          mean_diff <- cf[rn, 1]; p_value <- cf[rn, 4]
          v_case <- as.numeric(svyvar(~.y, subset(de, .g == g), na.rm = TRUE))
          v_ref  <- as.numeric(svyvar(~.y, subset(de, .g == "7-9 h"), na.rm = TRUE))
          s_pooled <- sqrt((v_case + v_ref) / 2); t_crit <- qt(0.975, sf$df.residual)
          smd <- mean_diff / s_pooled; smd_se <- cf[rn, 2] / s_pooled
          smd_lo <- (mean_diff - t_crit * cf[rn, 2]) / s_pooled
          smd_hi <- (mean_diff + t_crit * cf[rn, 2]) / s_pooled
        }
      } else {
        mean_diff <- mean(x[is.finite(x)]) - mean(y[is.finite(y)]); p_value <- welch_p(x, y)
        mean_case <- mean(x[is.finite(x)]); mean_ref <- mean(y[is.finite(y)])
        n1 <- sum(is.finite(x)); n2 <- sum(is.finite(y))
        smd <- smd2(x, y); smd_se <- sqrt((n1 + n2) / (n1 * n2) + smd^2 / (2 * (n1 + n2)))
        smd_lo <- smd - 1.96 * smd_se; smd_hi <- smd + 1.96 * smd_se
      }
      tibble(cohort = co, contrast = paste(g, "vs 7-9 h"), metric_key = m, weighted = weighted_cohort,
             n_case = sum(is.finite(x)), n_reference = sum(is.finite(y)),
             mean_case = mean_case, mean_reference = mean_ref, mean_difference = mean_diff,
             smd = smd, smd_se = smd_se, smd_lo = smd_lo, smd_hi = smd_hi, p_value = p_value)
    }))
  }))
})) %>%
  group_by(cohort, contrast) %>% mutate(fdr_all_measures = p.adjust(p_value, "BH")) %>% ungroup() %>%
  left_join(DIC, by = "metric_key") %>%
  mutate(material_effect = !is.na(smd) & abs(smd) >= 0.10)
write.csv(CT, "smd_vs_7_9h.csv", row.names = FALSE)

## ---- restrict to the 18 reported measures and recompute FDR ---------------
## Domains carried in the main 18-measure comparison; the four dropped
## domains are listed in the header comment above. FDR is recomputed across
## the 18 measures within each cohort and contrast (<7 h and >9 h, each
## versus 7-9 h).
KEPT_DOMAINS <- c("duration", "sleep_window", "regularity", "variability",
                   "continuity", "weekday_weekend")
SMD18 <- CT %>%
  filter(domain %in% KEPT_DOMAINS) %>%
  group_by(cohort, contrast) %>% mutate(fdr = p.adjust(p_value, "BH")) %>% ungroup() %>%
  mutate(statistically_supported = !is.na(fdr) & fdr < 0.05)
stopifnot(nrow(SMD18) == 18 * 2 * length(unique(SMD18$cohort)))
write.csv(SMD18, "smd_18_measures.csv", row.names = FALSE)

## ---- C. cross-cohort replication (18 measures, long-sleep contrast) -------
## "Replicated": FDR < 0.05 in both populations, same direction, |SMD| >= 0.10
## in each.
## Replicated in both cohorts: 10 of 18.
RP <- SMD18 %>% filter(contrast == ">9 h vs 7-9 h") %>%
  group_by(metric_key, metric_label, domain) %>%
  summarise(n_cohort = n(), both_significant = all(statistically_supported),
            same_direction = n_distinct(sign(smd)) == 1, both_material = all(abs(smd) >= 0.10),
            smd_UKB = smd[grepl("UK", cohort)][1], smd_NHANES = smd[grepl("NHANES", cohort)][1],
            .groups = "drop") %>%
  mutate(replicated = n_cohort == 2 & both_significant & same_direction & both_material) %>%
  arrange(desc(replicated))
write.csv(RP, "replicated_measures.csv", row.names = FALSE)
cat(sprintf("\n[C] replicated across cohorts: %d of %d\n", sum(RP$replicated), nrow(RP)))

## ---- D. burden index regressed on each accelerometer measure ---------------
## "The burden index was regressed on each of eight accelerometer measures,
## per s.d. higher value, among participants reporting 7-9 h or more than
## 9 h." (the <7 h group is excluded here, per Methods)
COV_UKB    <- c("Age", "Sex", "Race", "Income_cat", "Education_college", "Smoking", "Alcohol", "BMI_3cat", "PA",
                "sleep_chronotype1", "sleep_insomnia1", "sleep_snoring", "sleep_napping")
COV_NHANES <- c("Age", "Sex", "Race_ethnicity", "Poverty_income_ratio", "College_education",
                "Smoking_status", "Alcohol_intake", "BMI_category", "Physical_activity", "Insomnia")
pick_variable_covariates <- function(d, v) v[vapply(v, function(x) length(unique(na.omit(d[[x]]))) >= 2, logical(1))]
BURDEN_MEASURES <- c("sleep_regularity_index", "sleep_onset_sd_h", "sleep_duration_sd_h", "waso_ad_h",
                      "wake_blocks", "sleep_efficiency", "objective_sleep_h", "spt_h")

CC <- bind_rows(lapply(unique(H$cohort), function(co) {
  d <- H[H$cohort == co, ]
  if (grepl("UK", co)) {
    cv <- COV_UKB
    d$B <- S$UKB$B$scores[["1 Quantile (main)"]][match(d$participant_id, S$UKB$d$eid)]
    d <- bind_cols(d, UU[match(d$participant_id, UU$eid), cv])
  } else {
    cv <- COV_NHANES
    d$B <- S$NHANES$B$scores[["1 Quantile (main)"]][match(d$participant_id, S$NHANES$d$SEQN)]
    d <- bind_cols(d, ND[match(d$participant_id, ND$SEQN), cv])
  }
  bind_rows(lapply(BURDEN_MEASURES, function(m) {
    d2 <- d[is.finite(d$B) & is.finite(d[[m]]), ]
    if (nrow(d2) < 200) return(NULL)
    d2$z <- as.numeric(scale(d2[[m]])); uc <- pick_variable_covariates(d2, cv)
    fo <- as.formula(paste("B ~ z +", paste(uc, collapse = " + ")))
    if (grepl("UK", co)) {
      f <- tryCatch(lm(fo, d2), error = function(e) NULL); weighted_fit <- FALSE
    } else {
      d3 <- d2[!is.na(d2$w) & d2$w > 0 & !is.na(d2$psu), ]; weighted_fit <- TRUE
      de <- tryCatch(svydesign(ids = ~psu, strata = ~strata, weights = ~w, data = d3, nest = TRUE),
                     error = function(e) NULL)
      f  <- if (is.null(de)) NULL else tryCatch(svyglm(fo, design = de), error = function(e) NULL)
      d2 <- d3
    }
    if (is.null(f)) return(NULL)
    s <- summary(f)$coefficients
    crit <- if (weighted_fit) qt(0.975, f$df.residual) else 1.96
    tibble(cohort = co, metric_key = m, n = nrow(d2), n_covariates = length(uc), weighted = weighted_fit,
           beta = s["z", 1], se = s["z", 2],
           lo = s["z", 1] - crit * s["z", 2], hi = s["z", 1] + crit * s["z", 2], p_value = s["z", 4])
  }))
})) %>%
  group_by(cohort) %>% mutate(fdr = p.adjust(p_value, "BH")) %>% ungroup() %>%
  left_join(DIC, by = "metric_key")
write.csv(CC, "accel_vs_burden.csv", row.names = FALSE)

cat("\n[B] 18 reported measures, >9 h vs 7-9 h\n")
print(as.data.frame(SMD18 %>% filter(contrast == ">9 h vs 7-9 h") %>%
  transmute(cohort, metric = substr(metric_label, 1, 34), n_case,
            mean_case = round(mean_case, 2), mean_reference = round(mean_reference, 2),
            SMD = round(smd, 3), FDR = signif(fdr, 2), significant = statistically_supported,
            material = material_effect) %>% arrange(metric, cohort)), right = FALSE, row.names = FALSE)
cat("\n[D] burden index per 1 s.d. higher accelerometer measure\n")
print(as.data.frame(CC %>% transmute(cohort, metric = substr(metric_label, 1, 32), n,
  beta_ci = sprintf("%+.3f (%.3f, %.3f)", beta, lo, hi), FDR = signif(fdr, 2)) %>% arrange(metric, cohort)),
  right = FALSE, row.names = FALSE)
