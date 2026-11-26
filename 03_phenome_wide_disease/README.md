# 03_phenome_wide_disease

Code for "Incident disease and mortality" and the "Phenome-wide analysis",
"Follow-up windows", "Landmark analysis", "Lagged analysis" and "Sex and
age" parts of "Statistical analysis": the phenome-wide Cox analysis of 554
UK Biobank incident disease outcomes against self-reported long sleep, and
the mortality-by-window analysis in both cohorts.

## Files

- `ch3_lib.R`: shared helper functions.
- `phewas_cox_and_lag.R`: Cox model per outcome, FDR correction, and the
  lagged (2-year exclusion) sensitivity analysis.
- `sex_age_stratified.R`: sex and age-group interaction tests for the 278
  FDR-significant outcomes.
- `followup_windows_and_landmark.R`: time-window and landmark analyses,
  the paired Wilcoxon comparison of early and late windows, and the
  51-outcome restriction.
- `mortality_by_window.R`: mortality by follow-up window, both cohorts,
  including the NHANES three-window trend.
