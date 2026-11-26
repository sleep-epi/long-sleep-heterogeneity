# 04_burden_adjustment

Code for the "Burden and disease risk" part of Statistical analysis: how
much of self-reported long sleep's excess disease and mortality risk is
attenuated by adjusting for the baseline subclinical-burden index, and how
that excess risk varies with burden.

## Files

- `01_attenuation_M2_M3.R`: M2 (13 covariates) vs M3 (M2 + burden index)
  Cox models and the attenuation percentage.
- `02_bootstrap_CI_attenuation.R`: bootstrap 95% CIs for attenuation (type
  2 diabetes and both mortality outcomes).
- `03_scheme_and_timewindow_sensitivity.R`: attenuation under the two
  alternative burden-index scoring schemes and by follow-up window.
- `04_interaction_spline_model.R`: long-sleep × burden interaction model,
  conditional hazard ratios, and a non-linearity test.
- `05_mortality_spline_and_indicator_modification.R`: mortality-specific
  spline model, and modification of the mortality association by each of
  the 10 individual indicators.
- `06_absolute_risk_by_tertile.R`: within sex-specific tertiles of baseline
  burden, the long-sleep Cox HR (additionally adjusted for the continuous
  index), the long-sleep × tertile interaction tests (trend and
  categorical), and crude absolute risks.

`06_` also uses `01_`'s outcome ranking to select its outcomes.
