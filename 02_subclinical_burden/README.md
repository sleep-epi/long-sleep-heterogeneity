# 02_subclinical_burden

Code for "Subclinical indicators and the burden index" and the "Subclinical
burden" part of "Statistical analysis": the 10 subclinical indicators, the
three burden-index scoring schemes, and their regression on self-reported
long sleep in both cohorts.

## Files

- `build_indicators_and_burden_index.R`: standardizes the 10 indicators
  (CRP, HbA1c, HDL-C, eGFR, albumin, GGT, RDW, FEV1, cognition, grip
  strength) and computes the three burden-index scores. Writes
  `subclinical_burden_data.rds`.
- `burden_models.R`: forward (indicator ~ long sleep) and reverse
  (long sleep ~ indicator) models, overall and by sex/age, with FDR
  correction, including the interaction FDR across the 10 indicators and
  three index scorings; sleep-category comparisons.
- `burden_reverse_interaction.R`: reverse-direction sex/age interaction
  test for the burden index (complements `burden_models.R`).

`build_indicators_and_burden_index.R` comes first; the other two scripts
start from its output.

Indicator field definitions and clinical thresholds are listed in the `IT`/`TH`
tables at the top of `build_indicators_and_burden_index.R`.
